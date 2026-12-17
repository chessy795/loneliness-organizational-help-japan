import sys,zipfile,io
from pathlib import Path
import pandas as pd,numpy as np
from pandas.io.sas import sas_xport as xp
# Only jurisdictions designated in the CDC annual combined file, no version files.
codes={2023:[1,2,4,5,6,9,10,11,13,15,16,17,18,19,20,22,23,25,27,28,29,30,32,33,34,35,37,38,72,44,45,49,51,54,55],
2024:[1,2,4,5,6,10,11,13,15,16,18,19,20,22,24,25,27,28,30,33,34,35,37,38,72,44,45,46,49,50,78,54,55]}
codes[2025]=[10,13,66,15,19,20,23,25,29,31,35,38,42,72,47,49,54,55,56]
def parse(f):
 with zipfile.ZipFile(f)as z,z.open(z.namelist()[0])as h:
  x=xp.XportReader(h)
  cols=['_STATE','_LLCPWT','EMTSUPRT','SDLONELY','_PSU','_STSTR','_AGE_G','SEXVAR','EDUCA','MARITAL','MENTHLTH','GENHLTH','QSTLANG']
  # same XPT layout and numeric conversion as pandas, selecting only required fields
  a=[]
  for _ in range(0,x.nobs,10000):
   n=min(10000,x.nobs-_)
   buf=h.read(n*x.record_length)
   raw=np.frombuffer(buf,dtype=x._dtype,count=n)
   d={}
   for name in cols:
    j=x.columns.index(name)
    v=xp._handle_truncated_float_vec(raw['s'+str(j)].copy(),x.fields[j]['field_length'])
    miss=x._missing_double(v);num=xp._parse_float_vec(v);num[miss]=np.nan;d[name]=num
   a.append(pd.DataFrame(d))
  return pd.concat(a,ignore_index=True)
