from pathlib import Path as P
import numpy as np,pandas as pd,sys,zipfile,csv,io
cache,out=map(P,sys.argv[1:3])
T=pd.read_csv(out/'tests.csv').set_index('sample')
assert T.paired.sum()==1144992 and T.compared.sum()==134247
for k,r in T.iterrows():
 a=pd.read_csv(out/(k+'_extra.csv')).set_index('key')
 def check(x,y):np.testing.assert_allclose(x,y,rtol=1e-7,atol=1e-7)
 if k[0]=='H':
  f,=(cache/'extra').glob('*Cycle'+k[1:]+'*.zip')
  with zipfile.ZipFile(f) as z:
   def read(i,keys):
    return pd.read_csv(z.open(z.namelist()[i]),usecols=['SCRAM']+keys,dtype={'SCRAM':str}).set_index('SCRAM')
   p=read(0,['SOCIAL1','SOCIAL2','PWEIGHT'])
   w=read(1,['PWEIGHT'+str(i)for i in range(1,81)])
   data=p[p.SOCIAL1.isin([4,5])&p.SOCIAL2.between(1,5)].join(w,validate='one_to_one')
   assert len(data)==r.compared and not data.isna().any().any()
   c=data.groupby(['SOCIAL1','SOCIAL2']).sum().values.reshape(2,5,81)
   ratios=c/c.sum(axis=1,keepdims=True)
   for label,g in [('gap',ratios[:,:2].sum(1)),('alwaysAmongFrequent',c[:,0]/c[:,:2].sum(1))]:
    h=100*(g[0]-g[1])
    check([a.loc[label,'value'],a.loc[label,'se']],[h[0],np.sqrt(np.mean((h[1:]-h[0])**2)*4)])
   x=ratios[:,:,0]
 else:
  b=pd.read_csv(out/(k+'.csv')).set_index('key')
  check(a.loc['gap',['value','se']].values,b.loc['gap',['estimate','se']].values)
  x=np.array([[b.loc[f'cell{i}{j}','estimate']/100 for j in range(1,6)]for i in (4,5)])
 check(x.sum(1),[1,1])
 check(x[:,:2].sum(1)*100,[r.rare,r.never])
 check(x[:,0]/x[:,:2].sum(1)*100,a.loc[['alwaysAmongFrequent_rare','alwaysAmongFrequent_never'],'value'])
 h=r.all_categories_pct/100;z=(x[1]-(1-h)*x[0])/h
 assert min(z)>-1e-10 and abs(min(z))<1e-10 and abs(sum(z)-1)<1e-10
 check(100*(1-r.never/r.rare),r.minimum_pct)
 if k=='N2025':
  with zipfile.ZipFile(cache/'NHIS_2025/adult25csv.zip') as zz:
   dd=[q for q in csv.DictReader(io.TextIOWrapper(zz.open(zz.namelist()[0]))) if q['SUPPORT_A']=='5' and q['PARENTCON1_A'] in list('12345') and q['LONELY_A'] in list('12345')]
   assert len(dd)==171 and sum(q['PARENTCON1_A'] in ('1','2')for q in dd)==60
   check(100*sum(float(q['WTFA_A'])for q in dd if q['PARENTCON1_A'] in ('1','2'))/sum(float(q['WTFA_A'])for q in dd),a.loc['parenthelp_never','value'])
print('Verified all five-category identities, parent counts, and replicate estimates of the two Pulse gaps')
