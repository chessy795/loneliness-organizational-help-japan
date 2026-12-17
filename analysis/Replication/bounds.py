from pathlib import Path
import numpy as np,pandas as pd,openpyxl as xl,sys
from scipy.optimize import linprog
src,out=map(Path,sys.argv[1:3])
a=pd.read_csv(out/'jp_cells.csv')
r=pd.read_csv(out/'jp_results.csv')
rows=[];margins=[]
def num(x):
 if str(x).strip() in ['-','－']:return 0
 assert isinstance(x,(int,float)) and x>=0 and x==int(x), x
 return int(x)
def solve(C,K,direction):
 # C rows are eight age bands. Each column is an informal help category.
 # Allocate K cases subject to observed group capacities, cross-check via linear programming.
 w=pool/np.where(C==0,1,C)
 free=(pool[C==0].sum() if direction<0 else 0)
 val=free
 for c,k,v in zip(C,K,w):
  assert 0<=k<=sum(c)
  for j in np.argsort(direction*v):
   n=min(c[j],k);val+=v[j]*n;k-=n
  assert k==0
 ans=linprog(direction*w.ravel(),A_eq=np.kron(np.eye(8),np.ones((1,C.shape[1]))),b_eq=K,bounds=[(0,k) for k in C.ravel()],method='highs')
 assert ans.success and abs(val-free-direction*ans.fun)<1e-8
 return val
for y,(t,f,help_sheet,ix) in enumerate([(20,24,19,7),(23,28,22,18),(24,30,23,16),(28,34,27,18)],2022):
 b=xl.load_workbook(src/f'{y}S.xlsx',read_only=True,data_only=True)
 T,F,H=[list(b[f'4-{j}'].values)for j in (t,f,help_sheet)]
 k=3 if y==2024 else 1;h=18 if k==3 else 20
 def pair(row):
  n,x=map(num,row[k:k+2]);return np.array([x,n-x])
 c=[]
 for i in range(8):
  N=pair(T[ix+i*2]);p=pair(F[h+4*i]);q=pair(F[h+4*i+2])
  c.append([p,q,N-p-q])
  margins.append([y,i,*N,*p,*q,*(N-p-q)])
 c=np.array(c)
 assert c.min()>=0
 u=c.sum(axis=(0,1))
 assert (u==pair(F[4])).all()
 assert (c.sum(axis=0)[:2]==np.stack([pair(F[h-13 if k==1 else 6]),pair(F[h-11 if k==1 else 8])])).all()
 for me in ['direct','scale']:
  d=a[(a.year==y)&(a.measure==me)&(~a.stratum.isin(['all','male','female']))]
  z=d.groupby('stratum')[['no_need','other']].sum().values
  Y=d[d.level==0].sort_values('stratum')[['no_need','other']].values
  miss=c.sum(axis=1)-z
  assert miss.min()>=0 and len(z)==8
  pool=c.sum(axis=2)/c.sum()
  lo=100*(solve(c[:,:,1],Y[:,1],1)-solve(c[:,:,0],(Y+miss)[:,0],-1))
  hi=100*(solve(c[:,:,1],(Y+miss)[:,1],-1)-solve(c[:,:,0],Y[:,0],1))
  x=r[(r.year==y)&(r.measure==me)].iloc[0]
  # Compare advisory/information recipients only
  m=next(j for j,w in enumerate(H[3]) if '相談支援' in str(w))
  start=next(i for i,g in enumerate(H)if ('しばしば' if me=='direct' else '10～12') in str(g))
  ys=H[start:start+(10 if me=='direct' else 8):2]
  assert sum(num(v[m-4])for v in ys)==x.n_rec
  count=sum(num(v[m])for v in ys);pos=num(ys[0][m])
  pno=c.sum(0)[0]/u
  rows.append([y,me,lo,hi,c.min(),*pno*100,x.pct-x.received,x.other-x.received,count,pos,100*pos/count])
pd.DataFrame(margins,columns='year age no_need other family_no_need family_other nofamily_no_need nofamily_other unknown_no_need unknown_other'.split()).to_csv(out/'jp_family.csv',index=False)
g=pd.DataFrame(rows,columns='year measure lower upper mincell help_no_need help_other all_minus_received other_minus_received advice_n advice_high advice_rate'.split())
g.to_csv(out/'jp_bounds.csv',index=False)
print(g.round(3).to_string(index=False))
