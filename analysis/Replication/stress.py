"""Review checks on the published Japanese margins. Inputs world folder and results."""
from pathlib import Path
import sys,pandas as pd,numpy as np, openpyxl as xl
src,out=map(Path,sys.argv[1:3])
c=pd.read_csv(out/'jp_cells.csv')
r=pd.read_csv(out/'jp_results.csv')
u=pd.read_csv(out/'jp_eligible.csv').set_index('year')
def num(v):
 if str(v).strip() in ['-','－']:return 0
 assert int(v)==v
 return int(v)
def pair(a,n,b,m):
 d=100*(a/n-b/m);e=196*np.sqrt(a/n*(1-a/n)/n+b/m*(1-b/m)/m)
 return [d,d-e,d+e]
res=[];bands=[]
for y,t in enumerate([26,30,32,36],2022):
 b=xl.load_workbook(src/f'{y}S.xlsx',read_only=True,data_only=True)
 x=list(b[f'4-{t}'].values)
 k=4 if y==2024 else 1
 last=next(i for i,z in enumerate(x[3]) if '無回答' in str(z))
 starts=[i for i,z in enumerate(x) if '10～12' in str(z)][3:]
 assert len(starts)==8
 for me,off,lv in [('direct',4,5),('scale',0,4)]:
  g=c.query('year==@y and measure==@me and stratum not in ["all","male","female"]').sort_values(['stratum','level'])
  a=g.groupby('stratum')[['received','none','other','no_need']].sum()
  h=g[g.level==0].set_index('stratum')
  w=a.sum(axis=1)*0+a.none+a.received
  assert (a.received>0).all()
  adj=(h[a.columns]/a).mul(w/w.sum(),axis=0).sum()*100
  for i,st in enumerate(starts):
   for j in range(lv):
    q=x[st+2*(off+j)]
    N,A,*z,B=[num(m) for m in q[k:last+1]]
    v=g.iloc[lv*i+j]
    assert (N,A,B)==(v.none,v.no_need,v.blank)
    valid=N-B
    # Number marking only no need = valid minus union of all competing reasons.
    low=max(0,valid-sum(z));hi=min(A,valid-max(z))
    assert 0<=low<=hi<=A
    bands.append([y,me,v.stratum,j,N,A,B,sum(z),max(z),low,hi])
  L=pd.DataFrame(bands[-lv*8:],columns='year measure age level n selected blank sum_other max_other low high'.split())
  p=L[L.level==0];q=L[L.level>0]
  z=r.query('year==@y and measure==@me').iloc[0]
  a1,L1,A1=z.high_no,z.high_other,z.high_rec
  E0,E1,E2=z.n_no,z.n_other,z.n_rec
  excmin=p.low.sum()/(p.low.sum()+q.high.sum())
  excmax=p.high.sum()/(p.high.sum()+q.low.sum())
  full=(L1-p.blank.sum())/(E1-L.blank.sum())
  # Treat blank reasons as unobserved, allocating frequent cases to no need and all others to remainder.
  worst=(L1-p.blank.sum())/(E1-p.blank.sum())-(a1+p.blank.sum())/(E0+p.blank.sum())
  tipping=(z.other-z.received)/(z.other-z.no_need)
  # Missing loneliness among known recipients and nonrecipients
  U=u.loc[y]
  pre_lo=z.high/U.none-(A1+U.received-E2)/U.received
  pre_hi=(z.high+U.none-z.n)/U.none-A1/U.received
  post_lo=L1/(U.none-U.no_need)-(A1+U.received-E2)/U.received
  post_hi=(L1+U.none-U.no_need-E1)/(U.none-U.no_need)-A1/U.received
  res.append([y,me,100*E0/z.n,100*tipping,adj.none-adj.received,adj.other-adj.received,100*pre_lo,100*pre_hi,100*post_lo,100*post_hi,L.low.sum(),L.high.sum(),100*excmin,100*excmax,100*full,100*worst,*pair(z.high,z.n,A1,E2),*pair(L1,E1,A1,E2)])
df=pd.DataFrame(res,columns='year measure selected tipping age_before age_after min_before max_before min_after max_after exclusive_min_n exclusive_max_n exclusive_min_pct exclusive_max_pct nonblank_other blank_reason_worst before srs_before_low srs_before_high after srs_after_low srs_after_high'.split())
df.to_csv(out/'stress.csv',index=False)
pd.DataFrame(bands,columns='year measure age level n selected blank sum_other max_other low high'.split()).to_csv(out/'reason_bounds.csv',index=False)
print(df.query("measure=='direct'").set_index('year').drop(columns='measure').T.round(3).to_string())
