"""python reproduce.py CACHE NEW_RESULTS. Use an empty cache for fresh downloads."""
from pathlib import Path
import csv,sys,os,subprocess,hashlib
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
import requests
import pandas as pd
here=Path(__file__).resolve().parent
cache,dest=map(lambda s:Path(s).resolve(),sys.argv[1:3])
if dest.exists() and any(dest.iterdir()):raise ValueError('Use a new output directory')
for row in csv.DictReader((here/'sources.csv').open(encoding='utf8')):
 f=cache/row['file'];f.parent.mkdir(parents=True,exist_ok=True)
 if not f.exists():
  with requests.get(row['url'],stream=True,timeout=180) as r:
   r.raise_for_status()
   with f.with_suffix('.part').open('wb') as dst:
    for b in r.iter_content(1024**2):dst.write(b)
  f.with_suffix('.part').rename(f)
 if hashlib.sha256(f.read_bytes()).hexdigest()!=row['sha256']:raise ValueError('File version mismatch '+str(f))
 print(f.name,'verified',flush=True)
names='N2024 N2025 B2023 B2024 B2025'.split()
for fn in ['analyse','check']:
 subprocess.run([sys.executable,'-B',str(here/(fn+'.py')),str(cache),str(dest)]+names,check=True)
rows=[]
for k in names:
 z=pd.read_csv(dest/(k+'.csv')).set_index('key').estimate
 h=z.gap/z.cell55
 assert abs(z.gap-z.usually-z.always)<1e-7 and abs(z.gap-z.margin-z.rest)<1e-7
 assert abs(z.support5+h*z.cell55-z.support4)<1e-7
 rows.append([k,z.gap,z.cell55,100*h])
pd.DataFrame(rows,columns=['sample','gap_pp','double_never_pct_of_never_support','percent_to_reclassify']).to_csv(dest/'tipping.csv',index=False)
for fn in ['extend','nhanes','contexts','verify']:
 subprocess.run([sys.executable,'-B',str(here/(fn+'.py')),str(cache),str(dest)],check=True)
for fn in ['jp','bounds','check_world','tight','stress']:
 subprocess.run([sys.executable,'-B',str(here/(fn+'.py')),str(cache/'world'),str(dest)],check=True)
assert {p.name for p in dest.glob('*.csv')}=={p.name for p in (here.parent/'Results').glob('*.csv')}
for f in dest.glob('*.csv'):
 pd.testing.assert_frame_equal(pd.read_csv(f),pd.read_csv(here.parent/'Results'/f.name),rtol=1e-7,atol=1e-7)
print('Matched archived tables')

