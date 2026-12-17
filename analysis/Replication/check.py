"""A second implementation, using the transport layout directly rather than pandas."""
from pathlib import Path
import numpy as np,zipfile,sys,csv,io,statistics,math
from collections import defaultdict,Counter
def unpack(f):
 with zipfile.ZipFile(f)as z,z.open(z.namelist()[0])as h:
  b=h.read(80000);start=b.index(b'HEADER RECORD*******NAMESTR')
  layout=b[start+80:];n=int(b[start+54:start+58])
  offsets={};w=0
  for i in range(n):
   rec=layout[i*140:(i+1)*140];k=rec[8:16].decode().strip();m=int.from_bytes(rec[4:6],'big')
   offsets[k]=(w,m);w+=m
  h.seek(b.index(b'HEADER RECORD*******OBS')+80)
  while True:
   buf=h.read(w*16000);n=len(buf)//w
   if not n:break
   def column(key):
    a,l=offsets[key];assert l==8
    x=np.ndarray((n,),dtype='>u8',buffer=buf,offset=a,strides=(w,)).astype('uint64')
    mant=x&((1<<56)-1)
    return np.ldexp(mant.astype(float),((x>>56).astype('int32')-64)*4-56)
   arr=[column(k) for k in ['_STATE','EMTSUPRT','SDLONELY','_LLCPWT','_STSTR','_PSU','MENTHLTH']]
   yield from zip(*arr)
def nh(f):
 with zipfile.ZipFile(f)as z:
  for row in csv.DictReader(io.TextIOWrapper(z.open(z.namelist()[0]))):
   yield (1,*[float(row[k])for k in ['SUPPORT_A','LONELY_A','WTFA_A','PSTRAT','PPSU','DEPFREQ_A']])
def check(k):
 y=k[1:];us=k[0]=='N'
 m={r['key']:r for r in csv.DictReader((out/(k+'.csv')).open())}
 t=defaultdict(lambda:defaultdict(lambda:np.zeros(12)))
 seen=set();ct=Counter()
 gen=nh(root/('NHIS_'+y)/('adult'+y[2:]+'csv.zip')) if us else unpack(root/('BRFSS_'+y)/('LLCP'+y+'XPT.zip'))
 eligible={int(r['fips'])for r in sites[k]} if not us else set()
 for a,s,l,w,h,u,q in gen:
  if not us and a not in eligible:continue
  row=t[a,h][u]
  if s not in range(1,6) or l not in range(1,6):continue
  ct[int(s),int(l)]+=1
  if s not in (4,5):continue
  j=0 if s==4 else 6
  row[j]+=w;row[j+1]+=w*(l<3);row[j+2]+=w*(l==1);row[j+3]+=w*(l==2)
  if (us and q in range(1,6))or(not us and (1<=q<=30 or q==88)):
   row[j+4]+=w;row[j+5]+=w*((q<3)if us else 14<=q<=30)
 for (i,j),v in ct.items():assert int(float(m['cell%d%d'%(i,j)]['count']))==v
 total=sum(sum(g.values()) for g in t.values())
 for label,den,num in [('gap',0,1),('always',0,2),('cell42',0,3),('mental',4,5)]:
  def fun(x):
   def e(i):return (x[i+num]-x[i+den]*total[i+num]/total[i+den])/total[i+den]
   return e(0)-e(6)
  est=100*(total[num]/total[den]-total[6+num]/total[6+den])
  if label=='cell42':
   assert abs(est-float(m['cell42']['estimate'])+float(m['cell52']['estimate']))<1e-7
   continue
  var=0
  for g in t.values():
   r=[fun(x) for x in g.values()]
   var+=len(r)*sum((v-sum(r)/len(r))**2 for v in r)/(len(r)-1) if len(r)>1 else r[0]**2
  assert abs(est-float(m[label]['estimate']))<1e-7
  assert abs(math.sqrt(var)*100-float(m[label]['se']))<1e-7
 print(k,'verified counts, contrasts and design standard errors',flush=True)
root,out=map(Path,sys.argv[1:3]);sites={k.stem[:5]:list(csv.DictReader(k.open())) for k in out.glob('B*_sites.csv')}
for k in sys.argv[3:]:check(k)
