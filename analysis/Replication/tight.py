"""Tighter outer limits using additional published counts. No synthetic individual records."""
from pathlib import Path
import pandas as pd,numpy as np,openpyxl as xl,sys
from scipy.optimize import milp,LinearConstraint,Bounds
src,out=map(Path,sys.argv[1:3])
cells=pd.read_csv(out/'jp_cells.csv')
caps=pd.read_csv(out/'jp_family.csv')
base=pd.read_csv(out/'jp_bounds.csv')
def num(v):
 if str(v).strip() in ('-','－'):return 0
 assert int(v)==v
 return int(v)
def calc(C,R,F,d):
 # C: reason by informal help (yes/no/unknown), R: reason by response incl missing
 # F: all people reporting informal help yes/no by response incl missing (upper limits).
 dim=(2,3,R.shape[1]);sz=np.prod(dim)
 I=np.eye(sz).reshape((*dim,sz))
 eq=np.vstack([I.sum(2).reshape(-1,sz),I.sum(1).reshape(-1,sz)])
 rhs=np.r_[C.ravel(),R.ravel()]
 ub=I.sum(0)[:2].reshape(-1,sz)
 w=C.sum(0)/np.maximum(C,1)
 s=np.array([-1.,1.])[:,None]*w*d
 cost=np.zeros(dim);cost[:,:,0]=s;cost[:,:,-1]=np.minimum(0,s)
 m=milp(cost.ravel(),integrality=1,bounds=Bounds(0,np.inf),constraints=[LinearConstraint(eq,rhs,rhs),LinearConstraint(ub,-np.inf,F.ravel())],options={'mip_rel_gap':0.0})
 assert m.success and abs(m.fun-m.mip_dual_bound)<1e-6
 z=m.x.round().reshape(dim)
 assert (z.sum(2)==C).all() and (z.sum(1)==R).all() and (z.sum(0)[:2]<=F).all() and z.min()>=0
 return d*(np.sum(z*cost)+np.minimum(0,s[C==0]).sum())
res=[]
for y,t,start,k in [(2022,15,88,1),(2023,18,20,1),(2024,23,18,3),(2025,23,20,1)]:
 q=list(xl.load_workbook(src/f'{y}L.xlsx',read_only=True,data_only=True)[f'1-{t}'].values)
 a=caps.query('year==@y').sort_values('age')
 for me,pos,n in [('direct',6,6),('scale',1,5)]:
  v=cells[(cells.year==y)&(cells.measure==me)&(~cells.stratum.isin(['all','male','female']))]
  lo=hi=0
  for j,(_,g) in enumerate(v.groupby('stratum')):
   x=a.iloc[j];C=x[['family_no_need','family_other','nofamily_no_need','nofamily_other','unknown_no_need','unknown_other']].values.reshape(3,2).T
   R=g.sort_values('level')[['no_need','other']].values.T
   R=np.column_stack([R,C.sum(1)-R.sum(1)])
   F=[]
   for h in range(2):
    row=q[start+4*j+2*h]
    assert ['受けている','受けていない'][h] in str(row[k-1])
    f=[num(u) for u in row[k+pos:k+pos+n]]
    assert sum(f)==num(row[k])>=C[:,h].sum()
    F.append(f)
   lo+=calc(C,R,np.array(F),1);hi+=calc(C,R,np.array(F),-1)
  denom=(a.no_need+a.other).sum();res.append([y,me,lo/denom*100,hi/denom*100])
r=pd.DataFrame(res,columns=['year','measure','lower3','upper3']).merge(base[['year','measure','lower','upper']],on=['year','measure'])
assert ((r.lower3>=r.lower-1e-5)&(r.upper3<=r.upper+1e-5)&(r.lower3<=r.upper3)).all()
r.to_csv(out/'jp_tighter.csv',index=False)
print(r.round(3).to_string(index=False))
