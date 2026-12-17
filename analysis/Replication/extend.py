"""Run with cache containing original subfolders and extra/ for new data, and output dir."""
from pathlib import Path
import os,sys,zipfile
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import pandas as pd,numpy as np
from scipy.stats import t,chi2
from reader import parse,codes
cache,out=map(Path,sys.argv[1:3]);out.mkdir(exist_ok=True,parents=True)
extra=cache/'extra'
def design(w,h,u):
 c,ii=np.unique(np.stack([h,u],axis=1),axis=0,return_inverse=True)
 ii=ii.flatten()
 _,s,n=np.unique(c[:,0],return_inverse=True,return_counts=True)
 def calc(y,d):
  y=np.asarray(y&d,float)
  p=w@y/(w@d)
  a=np.bincount(ii,w*(y-p*d)/(w@d))
  z=a-np.bincount(s,a)[s]/n[s]
  z[n[s]==1]=a[n[s]==1]-a.mean()
  return p,z*np.sqrt(n[s]/np.maximum(1,n[s]-1))
 return calc,len(c)-len(n)
def rep(W):
 def calc(y,d):
  p=(W@(y&d))/(W@d)
  return p[0],(p[1:]-p[0])*np.sqrt(4/80)
 return calc,np.inf
def analysis(tag,D,S,L,measures={},tests={}):
 f,df=D;crit=t.ppf(.975,df)
 v=(S>=1)&(S<=5)&(L>=1)&(L<=5)
 freq=L<=2
 masks=[v&(S==4),v&(S==5)]
 a,b=masks
 rows=[]
 def record(key,p,z,y=None,d=None):
  se=np.linalg.norm(z)
  rows.append([tag,key,None if d is None else int((d&y).sum()),None if d is None else int(d.sum()),100*p,100*se,100*(p-crit*se),100*(p+crit*se),df])
 def rate(key,y,d):
  p,z=f(y,d);record(key,p,z,y,d)
  return p,z
 def contrast(key,y,domain=v,groups=masks):
  (p,x),(q,z)=[rate(key+name,y,g&domain) for name,g in zip(['_rare','_never'],groups)]
  record(key,p-q,x-z)
  return p,x,q,z
 p,u,q,z=contrast('gap',freq)
 for base in [0,.05,.10]:
  key='required'+str(round(100*base))
  if p>base:
   record(key,(p-q)/(p-base),(q-base)*u/(p-base)**2-z/(p-base))
 cells=[]
 for j in range(1,6):
  pr,ur,pn,un=contrast('L'+str(j),L==j)
  cells.append(1-pn/pr)
  record('bound'+str(j),1-pn/pr,pn*ur/pr**2-un/pr)
 w=[];cols=[]
 for j in range(1,5):
  pr,ur,pn,un=contrast('cond'+str(j),L==j,v&(L!=5))
  w.append(pr-pn);cols.append(ur-un)
 w=np.array(w[:3]);M=np.array(cols[:3]);V=M@M.T
 assert np.linalg.matrix_rank(V)==3
 stat=w@np.linalg.solve(V,w)
 contrast('condfreq',freq,v&(L!=5))
 pr,ur,pn,un=contrast('alwaysAmongFrequent',L==1,v&freq)
 for key,(y,d) in measures.items():
  contrast(key,y,d)
  contrast(key+'_L5',y,d&(L==5))
  rate(key+'_L12S5',y,d&b&freq)
 for key,d in tests.items():contrast(key,freq,d)
 pd.DataFrame(rows,columns=['sample','key','count','denom','value','se','lo','hi','df']).to_csv(out/(tag+'_extra.csv'),index=False)
 summary=[tag,len(S),int(v.sum()),int((a|b).sum()),100*p,100*q,100*(p-q),100*(1-q/p),100*max(cells),int(np.argmax(cells)+1),stat,chi2.sf(stat,3),2*t.sf(abs(pr-pn)/np.linalg.norm(ur-un),df)]
 print(tag,summary[1:4],np.round(summary[4:],3),flush=True)
 return summary
def first(tag):
 y=int(tag[1:])
 if tag.startswith('B'):
  d=parse(cache/f'BRFSS_{y}/LLCP{y}XPT.zip')
  d=d[d._STATE.isin(codes[y])]
  h=pd.factorize(pd.MultiIndex.from_frame(d[['_STATE','_STSTR']]))[0]
  D=design(d._LLCPWT.values,h,d._PSU.values)
  return analysis(tag,D,d.EMTSUPRT.values,d.SDLONELY.values)
 with zipfile.ZipFile(cache/f'NHIS_{y}/adult{y%100}csv.zip') as zz:d=pd.read_csv(zz.open(zz.namelist()[0]),low_memory=False)
 D=design(d.WTFA_A.values,d.PSTRAT.values,d.PPSU.values)
 S,L=d.SUPPORT_A.values,d.LONELY_A.values
 C=d[['MHTHND_A','MHTHDLY_A','MHTHRPY_A']].values
 unmet=C[:,0]==1;valid=np.isin(C[:,0],[1,2])
 anyyes=(C==1).any(axis=1);anyok=np.isin(C,[1,2]).all(axis=1)
 m={'unmet':(unmet,valid),'anycare':(anyyes,anyok),'therapy':(C[:,2]==1,np.isin(C[:,2],[1,2]))}
 tests={'unmetY':unmet,'unmetN':C[:,0]==2,'careY':anyok&anyyes,'careN':anyok&~anyyes,'self':d.PROXYFLAG_A.values==2}
 if y==2025:
  A,B=d.SCONNECT1_A.values,d.SCONNECT2_A.values
  valid=(A<=3)&(B<=3)
  P,Q=d.PARENTCON1_A.values,d.PARENTCON2_A.values
  m.update(lowcontact=((A==0)&(B==0),valid),highparent=(Q<=2,Q<=5),parenthelp=(P<=2,P<=5))
  tests.update(lowcontactY=(A==0)&(B==0),lowcontactN=valid&((A>0)|(B>0)))
 return analysis(tag,D,S,L,m,tests)

def pulse(j):
 p,=extra.glob(f'*Cycle{j:02d}_PUF_CSV.zip')
 with zipfile.ZipFile(p) as z:
  a,b=z.namelist()[:2]
  d=pd.read_csv(z.open(a),usecols='SCRAM SOCIAL1 SOCIAL2 SUPPORT1 SUPPORT2 PWEIGHT'.split(),dtype={'SCRAM':str})
  keys=['PWEIGHT'+str(i) for i in range(1,81)]
  r=pd.read_csv(z.open(b),usecols=['SCRAM']+keys,dtype={'SCRAM':str})
  assert len(d)==len(r) and d.SCRAM.is_unique and r.SCRAM.is_unique
  r=r.set_index('SCRAM').loc[d.SCRAM,keys].to_numpy()
  W=np.column_stack((d.PWEIGHT.values,r)).T.copy()
  assert np.isfinite(W).all() and W.min()>=0
  A,B=d.SUPPORT1.values,d.SUPPORT2.values
  valid=(A>=1)&(B>=1)
  low=(A==1)&(B==1)
  return analysis(f'H{j:02}',rep(W),d.SOCIAL1.values,d.SOCIAL2.values,{'lowcontact':(low,valid)},{'lowcontactY':low,'lowcontactN':valid&~low})
if __name__=='__main__':
 a=[first(x) for x in ['N2024','N2025','B2023','B2024','B2025']]+[pulse(i) for i in range(1,10)]
 r=pd.DataFrame(a,columns='sample in_scope paired compared rare never gap minimum_pct all_categories_pct limiting_category chisq p copy_p'.split())
 r['holm']=0.
 for idx in [r.index[:5],r.index[5:]]:
  ix=r.loc[idx].sort_values('p').index
  r.loc[ix,'holm']=np.minimum(1,np.maximum.accumulate(r.loc[ix,'p'].values*np.arange(len(ix),0,-1)))
 ix=r.sort_values('copy_p').index
 r.loc[ix,'copy_holm']=np.minimum(1,np.maximum.accumulate(r.loc[ix,'copy_p'].values*np.arange(len(ix),0,-1)))
 r.to_csv(out/'tests.csv',index=False)



