from reader import *
import hashlib
from scipy.stats import t
from scipy.special import expit,logit
folder=Path(sys.argv[1]);dest=Path(sys.argv[2]);dest.mkdir(exist_ok=True)
def process(src):
 yr=int(src[1:]);us=src[0]=='N'
 if us:
  f=folder/f'NHIS_{yr}/adult{str(yr)[-2:]}csv.zip'
  cols='WTFA_A PSTRAT PPSU SUPPORT_A LONELY_A AGEP_A SEX_A EDUCP_A MARITAL_A DEPFREQ_A PHSTAT_A PCNTADLT_A PCNTKIDS_A MLTFAMFLG_A'.split()
  if yr==2024:cols+=['K6SPD_A']
  with zipfile.ZipFile(f)as z:d=pd.read_csv(z.open(z.namelist()[0]),usecols=cols)
  n0=len(d);w=d.WTFA_A.values
  S,L=d.SUPPORT_A.values,d.LONELY_A.values
  H=d.PSTRAT.values;U=d.PPSU.values;region=np.ones(len(d))
  age=np.digitize(d.AGEP_A,[25,35,45,55,65])+1;sex=d.SEX_A.values;edu=d.EDUCP_A.values;mar=d.MARITAL_A.values
  mental=np.where(d.DEPFREQ_A<=5,d.DEPFREQ_A<=2,np.nan)
  health=d.PHSTAT_A.values
  alone=(d.PCNTADLT_A.eq(1)&d.PCNTKIDS_A.eq(0)&d.MLTFAMFLG_A.eq(2)).values
 else:
  f=folder/f'BRFSS_{yr}/LLCP{yr}XPT.zip'
  a=parse(f);n0=len(a)
  assert (a.EMTSUPRT==1).sum()=={2023:110198,2024:96541,2025:50954}[yr]
  assert (a.SDLONELY==1).sum()=={2023:5962,2024:5064,2025:2981}[yr]
  d=a[a._STATE.isin(codes[yr])].reset_index(drop=True)
  region=d._STATE.values;w=d._LLCPWT.values;S=d.EMTSUPRT.values;L=d.SDLONELY.values
  assert d._STATE.nunique()==len(codes[yr])
  H=pd.factorize(pd.MultiIndex.from_frame(d[['_STATE','_STSTR']]))[0];U=d._PSU.values
  age=d._AGE_G.values;sex=d.SEXVAR.values;edu=d.EDUCA.values;mar=d.MARITAL.values
  mental=np.where(d.MENTHLTH.between(1,30)|d.MENTHLTH.eq(88),d.MENTHLTH.between(14,30),np.nan)
  health=d.GENHLTH.values
 assert np.all(np.isfinite(U+H+w))and (w>0).all()
 valid=(S>=1)&(S<=5)&(L>=1)&(L<=5)
 F=L<=2;lo=S==4;no=S==5;sub=valid&(lo|no)
 clu,inv=np.unique(np.stack([H,U],1),axis=0,return_inverse=True);inv=inv.ravel()
 _,hi,n=np.unique(clu[:,0],return_inverse=True,return_counts=True)
 df=len(clu)-len(n);crit=t.ppf(.975,df);single=n[hi]==1
 def se(v):
  a=np.bincount(inv,v);u=a-np.bincount(hi,a)[hi]/n[hi];u[single]=a[single]-a.mean()
  return np.sqrt(np.sum(u**2*(n/np.maximum(n-1,1))[hi]))
 rows=[]
 def output(k,x,v,num=None,den=None,prop=False):
  sd=se(v)
  l,h=expit(logit(x)+np.array([-1,1])*crit*sd/(x*(1-x))) if prop and 0<x<1 else (x-crit*sd,x+crit*sd)
  rows.append(dict(sample=src,key=k,count=num,denominator=den,estimate=100*x,lower=100*l,upper=100*h,se=100*sd))
  return x,v
 def rate(k,flag,den):
  a=flag&den;total=w[den].sum();x=w[a].sum()/total
  return output(k,x,w*(a.astype(float)-den*x)/total,int(a.sum()),int(den.sum()),True)
 def compare(k,flag,mask=valid):
  a,v=rate(k+'_rare',flag,mask&lo);b,z=rate(k+'_never',flag,mask&no)
  return output(k,a-b,v-z)
 for i in range(1,6):
  rate('support'+str(i),F,valid&(S==i))
  for j in range(1,6):rate('cell%d%d'%(i,j),L==j,valid&(S==i))
 compare('usually',L==2);compare('gap',F);compare('always',L==1);compare('broad',L<=3);compare('any',L<=4)
 compare('lonely_rare',L==4);compare('lonely_never',L==5)
 compare('mental',mental==1,valid&np.isfinite(mental))
 compare('health',health>=4,valid&(health<=5))
 if us:
  compare('solo',alone)
  rate('missed',~alone&(S<4),valid&F);rate('supported_together',~alone&(S==1),valid&F)
  if yr==2024:compare('k6',d.K6SPD_A.eq(1).values,valid&d.K6SPD_A.isin([1,2]).values)
 else:
  compare('english',F,valid&(d.QSTLANG.values==1))
 rate('forward',S==1,valid&F);rate('reverse',F,valid&(S==1))
 rate('regular',S<=2,valid&F)
 rate('merged',F,sub)
 # common weight on all interviews answering rarely or never, identity-link survey regression
 x=pd.DataFrame(dict(age=age,sex=sex,education=edu,partner=mar,site=region))[sub].fillna(-1).astype(str)
 X=np.column_stack([np.ones(len(x)),lo[sub],pd.get_dummies(x,drop_first=True).values]).astype(float)
 wt=w[sub];wt=wt/wt.mean();Z=X.T*wt
 assert np.linalg.matrix_rank(X)==X.shape[1]
 bread=np.linalg.inv(Z@X)
 def adjust(k,flag):
  y=flag[sub].astype(float);coef=bread@(Z@y);lin=np.zeros(len(w));lin[sub]=(bread[1]@Z)*(y-X@coef)
  output(k,coef[1],lin)
 adjust('adjusted',F)
 # Worst case for missing loneliness among those answering support
 for label,flag in [('rare',lo),('never',no)]:
  bad=flag&~valid
  rate('min_'+label,F&valid,flag);rate('max_'+label,(F&valid)|bad,flag)
 # distribution gap contributions, retaining every cell
 rate('nonnever_rare',F,valid&lo&(L<5));rate('nonnever_never',F,valid&no&(L<5))
 # symmetric arithmetic decomposition of the rate gap, on complete pairs
 p,v=compare('nonzero',L<5)
 a,x=rate('a',L<5,valid&lo);b,z=rate('b',L<5,valid&no)
 g,l=rate('g',F,valid&lo&(L<5));j,m=rate('j',F,valid&no&(L<5))
 output('margin',(a-b)*(g+j)/2,((x-z)*(g+j)+(a-b)*(l+m))/2)
 output('rest',(a+b)*(g-j)/2,((x+z)*(g-j)+(a+b)*(l-m))/2)
 assert abs((a-b)*(g+j)/2+(a+b)*(g-j)/2-a*g+b*j)<1e-10
 # restrict within mental health categories
 for q in [0,1]:compare('among_mh'+str(q),F,valid&(mental==q))
 for q in [1,2]:compare('sex'+str(q),F,valid&(sex==q))
 for q,pick in enumerate([age<=2,(age>2)&(age<=5),age==6]):compare('age'+str(q),F,valid&pick)
 for name,flag in [('high_wt',w<=np.percentile(w,99))]:compare(name,F,valid&flag)
 state=[]
 def diff(mask):
  return 100*(np.average(F[mask&lo],weights=w[mask&lo])-np.average(F[mask&no],weights=w[mask&no]))
 if not us:
  for g in np.unique(region):
   m=valid&(region==g)
   state.append([src,int(g),int(sum(m&lo)),int(sum(m&no)),diff(m),diff(valid&~m)])
  pd.DataFrame(state,columns=['sample','fips','rare_n','never_n','gap','without']).to_csv(dest/(src+'_sites.csv'),index=False)
 flow=dict(sample=src,source=n0,scope=len(w),complete=sum(valid),n_strata=len(n),n_psu=len(clu),lonely_missing_after_support=sum((S>=1)&(S<=5)&~valid),singles=sum(single),hash=hashlib.sha256(f.read_bytes()).hexdigest())
 pd.DataFrame([flow]).to_csv(dest/(src+'_flow.csv'),index=False)
 a=pd.DataFrame(rows);a.to_csv(dest/(src+'.csv'),index=False)
 print(src,flow['complete'],flow['singles'],a[a.key.isin(['gap','adjusted','always','mental','broad','forward'])][['key','estimate','lower','upper']].round(2).to_string(index=False),flush=True)
for s in sys.argv[3:]:process(s)

