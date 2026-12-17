"""Japan Cabinet Office aggregate tables. No imputation of unseen intersections."""
from pathlib import Path
import numpy as np,pandas as pd,openpyxl as xl,sys
src,out=map(Path,sys.argv[1:3]);out.mkdir(exist_ok=True,parents=True)
def num(x):
 if str(x).strip() in ['-','－']:return 0
 assert isinstance(x,(int,float)) and x>=0 and x==int(x), x
 return int(x)
groups=['all','male','female','16-19','20-29','30-39','40-49','50-59','60-69','70-79','80+']
rows=[];univ=[]
def add(y,group,i,rec,none,n,m,miss,how):
 assert n<=none and m<=none
 rows.append([y,group,'scale' if i<4 else 'direct',i if i<4 else i-4,rec,none,n,none-n,m,miss,how])
for y,(status,reason) in enumerate([(14,26),(17,30),(20,32),(20,36)],2022):
 b=xl.load_workbook(src/f'{y}S.xlsx',read_only=True,data_only=True)
 s,t=[list(b[f'4-{i}'].values)for i in (status,reason)]
 k=4 if y==2024 else 1
 assert '受けていない' in s[3][k+9] and '必要ではない' in t[3][k+1] and '我慢' in t[3][k+2]
 miss=next(j for j,v in enumerate(t[3]) if v and '無回答' in str(v))
 how=next(j for j,v in enumerate(t[3]) if v and '受け方' in str(v))
 assert s[6][k+9]==t[4][k]
 univ.append([y,s[6][k],s[6][k+1],t[4][k],t[4][k+1],t[4][k+2],t[4][miss]])
 for vs in [s,t]:
  assert len([a for a in vs if '10～12' in str(a)])==11
 starts=[j for j,a in enumerate(t) if '10～12' in str(a)]
 for g,start in zip(groups,starts):
  for i in range(9):
   r=start+2*i;a=s[r+2];q=t[r]
   assert a[k-1].strip()==q[k-1].strip()
   assert num(a[k+9])==num(q[k]),(y,r)
   assert num(a[k])==sum(num(a[col]) for col in [k+1,k+9,k+10,k+11])
   if num(q[k]):
    assert abs(100*num(q[k+1])/num(q[k])-float(num(t[r+1][k+1]) if str(t[r+1][k+1]).strip()=='-' else t[r+1][k+1]))<=.051
   add(y,g,i,*[num(v)for v in (a[k+1],q[k],q[k+1],q[k+2],q[miss],q[how])])
# 2021 asked irrespective of worries. Use only first block of eight disjoint age bands.
s=list(xl.load_workbook(src/'2021L.xlsx',read_only=True,data_only=True)['第１-15表'].values)
u=[]
for g,h in zip(groups[3:],range(7,342,42)):
 assert '受けている' in s[h][0] and '必要ではない' in s[h+24][0]
 a=np.array([[num(v)for v in s[h+j][1:14]]for j in [0,22,24,26,28]])
 assert (a[:,0]==a[:,6]).all() and (a[:,1:6].sum(1)==a[:,0]).all() and (a[:,7:].sum(1)==a[:,0]).all()
 u.append(a)
for g,a in zip(['all']+groups[3:],[np.sum(u,axis=0)]+u):
 for i,j in enumerate([1,2,3,4,7,8,9,10,11]):add(2021,g,i,*a[:4,j],np.nan,a[4,j])
univ.insert(0,[2021,None,*np.sum(u,axis=0)[:4,0],None])
names='year stratum measure level received none no_need other bearable blank how'.split()
a=pd.DataFrame(rows,columns=names)
a.to_csv(out/'jp_cells.csv',index=False)
u=pd.DataFrame(univ,columns='year routed received none no_need bearable blank'.split())
u.to_csv(out/'jp_eligible.csv',index=False)
R=[];B=[]
for (y,me),d in a.groupby(['year','measure']):
 groupsums=d.groupby(['stratum','level'])[names[4:]].sum()
 e=groupsums.loc['all']
 ages=d[d.stratum.isin(groups[3:])]
 assert np.allclose(e,ages.groupby('level')[names[4:]].sum())
 w=ages.groupby('stratum').none.sum();w=w/w.sum()
 n=e.sum();v=e.iloc[0]
 rates=v/n
 q=ages[ages.level==0].set_index('stratum')
 prop=q[names[4:]]/ages.groupby('stratum')[names[4:]].sum()
 assert prop[['no_need','other']].notna().all().all()
 adj=prop.mul(w,axis=0).sum()
 agegap=prop.other-prop.no_need
 diff=rates.other-rates.no_need
 err=1.96*np.sqrt(sum(rates[k]*(1-rates[k])/n[k] for k in ('other','no_need')))
 total=u[u.year==y].iloc[0]
 lo=v.other/(total.none-total.no_need)-(v.no_need+total.no_need-n.no_need)/total.no_need
 valid=(v.other-v.blank)/(n.other-n.blank) if y>2021 else np.nan
 assert all(total[k]>=n[k]for k in ['no_need','none','received'])
 R.append([y,me,*[int(n[k])for k in ('none','no_need','other','received','bearable')],*[int(v[k])for k in ('none','no_need','other','received','bearable')],*[100*x for x in [rates.none,rates.no_need,rates.other,rates.received,rates.bearable,diff,diff-err,diff+err,adj.other-adj.no_need,valid-rates.no_need,lo,agegap.min(),agegap.max(),v.no_need/v.none,e.iloc[-1].no_need/e.iloc[-1].none, rates.how]]])
 for k in groups:
  if k in groupsums.index:
   h=groupsums.loc[k];tot=h.sum()
   B.append([y,me,k,*[100*h.iloc[0][j]/tot[j] if tot[j] else None for j in ['no_need','other','received']]])
r=pd.DataFrame(R,columns='year measure n n_no n_other n_rec n_bear high high_no high_other high_rec high_bear pct no_need other received bearable gap srs_lo srs_hi adjusted drop_blank_gap worst_gap min_age_gap max_age_gap no_need_given_high no_need_given_low how'.split())
r.to_csv(out/'jp_results.csv',index=False)
pd.DataFrame(B,columns='year measure stratum no_need other received'.split()).to_csv(out/'jp_groups.csv',index=False)
print(u.to_string(index=False));print(r.round(2).to_string(index=False))
