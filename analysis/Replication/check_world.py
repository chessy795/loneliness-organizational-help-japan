import sys,re,openpyxl as xl,numpy as np,pandas as pd,pymupdf as fitz
from pathlib import Path
s,o=map(Path,sys.argv[1:3])
c=pd.read_csv(o/'jp_cells.csv');r=pd.read_csv(o/'jp_results.csv')
assert len(c)==(4*11+9)*9 and len(r)==10
def num(x):
 if str(x).strip()=='-':return 0
 assert int(x)==x
 return int(x)
# Separate official workbooks have outcomes in columns and support as rows.
for y,t,start,k in [(2022,15,7,1),(2023,18,53,1),(2024,23,50,3),(2025,23,53,1)]:
 q=list(xl.load_workbook(s/f'{y}L.xlsx',read_only=True,data_only=True)[f'1-{t}'].values)
 for offset,col in ((0,'received'),(2,'none')):
  v=q[start+offset]
  for measure,i,n in [('scale',1,4),('direct',6,5)]:
   b=c.query('year==@y and measure==@measure and stratum=="all"').sort_values('level')
   assert list(map(num,v[k+i:k+i+n]))==b[col].to_list()
   assert sum(vv for vv in b[col])+num(v[k+i+n])==num(v[k])
# Verify totals from sex-specific rows independently for 2021 by summing reported age rows.
b=list(xl.load_workbook(s/'2021L.xlsx',read_only=True,data_only=True)['第１-15表'].values)
assert all(num(b[i][1])==num(b[i][7]) for i in range(7,342,42))
levels=[];overlap=[]
for (y,m),d in c[c.stratum=='all'].groupby(['year','measure']):
 d=d.sort_values('level');n=d.sum(numeric_only=True)
 for cut in range(len(d)-1):
  v=d.iloc[:cut+1].sum(numeric_only=True)
  p=v/n
  levels.append([y,m,cut+1,*[100*p[x] for x in ['no_need','other','none','received','bearable','how']],100*(p.other-p.no_need),100*(p.none-p.received),100*(p.other-p.received)])
 # Fréchet bounds for how many could give both "no need" and "needed but bearable"
 # The latter selection cannot be assumed mutually exclusive with the first.
 sel=d.no_need+d.bearable
 minover=np.maximum(0,sel-d.none+d.blank.fillna(0));maxover=np.minimum(d.no_need,d.bearable)
 overlap.append([y,m,int(minover.sum()),int(maxover.sum()),int(n.no_need),int(n.bearable),int(n.no_need-maxover.sum())])
pd.DataFrame(levels,columns='year measure top_bands no_need other none received bearable how gap crude_vs_received other_vs_received'.split()).to_csv(o/'jp_thresholds.csv',index=False)
pd.DataFrame(overlap,columns='year measure min_both max_both no_need bearable min_no_need_without_bearable'.split()).to_csv(o/'jp_overlap.csv',index=False)
# Verify the Scottish report's displayed percentages and exact reported counts.
d=fitz.open(s/'scotland.pdf')
a=' '.join(d[37].get_text().split());b=' '.join(d[39].get_text().split())
for q in ['n=102','n=863','76%','44%','n = 965']:assert q in a
for q in ['62% (40) of the 65','48% (461) of the 965']:assert q in b
pairs=[(i,461-i)for i in range(103)if round(i*100/102)==76 and round((461-i)*100/863)==44]
assert pairs==[(78,383)]
g=pd.DataFrame([['no need',40,65,'reported'],['needed any',461,965,'reported'],['insufficient',78,102,'inferred'],['enough',383,863,'inferred']],columns=['answer','lonely','denominator','count_source'])
g['percent']=100*g.lonely/g.denominator
g.to_csv(o/'scotland.csv',index=False)
print('Official status margins match. Scottish arithmetic verified.')
print(pd.read_csv(o/'jp_thresholds.csv').query('year>=2022 and measure=="direct"')[['year','top_bands','gap','crude_vs_received','other_vs_received']].round(2).to_string(index=False))
print(r.query('year>=2022 and measure=="direct"')[['n','n_no','high_no','high_other','n_other']].sum())
