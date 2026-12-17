from extend import *
rows=[]
for yr in (2024,2025):
 with zipfile.ZipFile(cache/f'NHIS_{yr}/adult{yr%100}csv.zip') as zz:d=pd.read_csv(zz.open(zz.namelist()[0]),low_memory=False)
 f,df=design(d.WTFA_A.values,d.PSTRAT.values,d.PPSU.values)
 c=t.ppf(.975,df)
 S,L,C=d.SUPPORT_A.values,d.LONELY_A.values,d.MHTHND_A.values
 V=(S<=5)&(L<=5);N=V&(S==5)
 def rate(key,y,m):
  p,z=f(y,m);se=np.linalg.norm(z)
  rows.append([yr,key,int((m&y).sum()),int(m.sum()),100*p,100*se,100*(p-c*se),100*(p+c*se)])
  return p,z
 def diff(key,y,m,z):
  p,x=rate(key+'_a',y,m);q,v=rate(key+'_b',y,z);se=np.linalg.norm(x-v)
  rows.append([yr,key,None,None,100*(p-q),100*se,100*(p-q-c*se),100*(p-q+c*se)])
  return p-q,x-v
 diff('unmet_by_lonely',C==1,N&(C<=2)&(L<=2),N&(C<=2)&(L==5))
 if yr==2025:
  A=d.PARENTCON1_A.values;D=d.PARENTCON2_A.values
  ok=V&(A<=5)
  for i in range(1,6):
   rate('never_parent_response'+str(i),A==i,ok&N)
  rate('parent_reliable_all',A<=2,(S==5)&(A<=5))
  rate('parent_reliable_self',A<=2,N&(A<=5)&(d.PROXYFLAG_A.values==2))
  a1,z1=diff('general_paired_parents',L<=2,ok&(S==4),ok&(S==5))
  a2,z2=diff('specific_paired_parents',L<=2,ok&(A==4),ok&(A==5))
  se=np.linalg.norm(z1-z2);rows.append([yr,'paired_change',None,None,100*(a1-a2),100*se,100*(a1-a2-c*se),100*(a1-a2+c*se)])
  diff('specific_difficulty',D<=2,ok&(D<=5)&(A==4),ok&(D<=5)&(A==5))
a=pd.DataFrame(rows,columns='year key count denom value se lo hi'.split())
a.to_csv(out/'contexts.csv',index=False)
print(a.round(2).to_string(index=False))

