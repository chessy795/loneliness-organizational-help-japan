from extend import *
from scipy.special import expit,logit
data=[]
for suff in ['','_B','_C','_D','_E']:
 s=pd.read_sas(extra/f'SSQ{suff}.xpt',format='xport')
 d=pd.read_sas(extra/f'DEMO{suff}.xpt',format='xport')
 assert s.columns[15].endswith('N') and s.columns[16].startswith(('SSQ03','SSD03'))
 v=pd.DataFrame(dict(SEQN=s.SEQN,avail=s.iloc[:,1],nobody=s.iloc[:,15]==23,named=s.iloc[:,2:15].isin(range(10,23)).any(axis=1),more=s.iloc[:,16]))
 assert not (v.named&v.nobody).any() and v.loc[v.avail!=1,'more'].isna().all()
 d=d.merge(v,validate='1:1',how='left',on='SEQN')
 d['weight']=.4*d.WTINT4YR if suff in ('','_B') else .2*d.WTINT2YR
 data.append(d[['weight','RIDAGEYR','SDMVSTRA','SDMVPSU','SDDSRVYR','avail','nobody','named','more']])
d=pd.concat(data,ignore_index=True)
assert np.isfinite(d.weight).all() and d.weight.min()>0
assert d.groupby('SDMVSTRA').SDDSRVYR.nunique().max()==1
f,df=design(d.weight.values,d.SDMVSTRA.values,d.SDMVPSU.values)
assert df>0
c=t.ppf(.975,df)
age=d.RIDAGEYR.values
avail=d.avail.values
named=d.named.eq(True).values
none=d.nobody.eq(True).values
more=d.more.values
valid=np.isin(avail,[1,2,3])
follow=np.isin(more,[1,2])
rows=[]
for label,grp in [('age60',age>=60),('age40to59',(age>=40)&(age<60)&(d.SDDSRVYR.values>=3)),('elig',valid)]:
 def rate(k,y,m):
  den=m&grp
  p,z=f(y,den)
  se=np.linalg.norm(z)
  lo,hi=expit(logit(p)+np.array([-1,1])*c*se/(p*(1-p)))
  rows.append([label,k,int((y&den).sum()),int(den.sum()),100*p,100*se,100*lo,100*hi,df,(p*(1-p)/se**2)])
  return p,z
 rate('no_need',avail==3,valid)
 rate('nobody_available',avail==2,valid)
 rate('need_code_among_non_yes',avail==3,(avail==2)|(avail==3))
 rate('no_helper',none,(none|named)&(avail==1))
 rate('more_among_available',more==1,(avail==1)&follow)
 p,x=rate('more_if_nobody_named',more==1,(avail==1)&none&follow)
 q,z=rate('more_if_somebody_named',more==1,(avail==1)&named&follow)
 se=np.linalg.norm(x-z)
 rows.append([label,'difference',None,None,100*(p-q),100*se,100*(p-q-c*se),100*(p-q+c*se),df,None])
r=pd.DataFrame(rows,columns='group key count denom value se lo hi df effective'.split())
r.to_csv(out/'nhanes.csv',index=False)
print(r[r.group!='elig'].round(2).to_string(index=False))

