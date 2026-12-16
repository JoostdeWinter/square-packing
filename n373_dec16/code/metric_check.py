"""Generate decimal coordinates and check against the pinned Kaggle notebook."""
from pathlib import Path
import csv,sys,hashlib,types,json,io
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from decimal import Decimal as D, getcontext
import mpmath as mp
import pandas as pd
mp.mp.dps=120;getcontext().prec=100
def load_code(path):
 b=Path(path).read_bytes()
 if str(path).endswith('.ipynb'):
  b=''.join(next(c for c in json.loads(b)['cells'] if c['cell_type']=='code')['source']).encode()
 if hashlib.sha256(b).hexdigest()!='d269f24b02d5f33fbd2149f76b83414b3b446be4d02776560e04631af3365ccf':raise ValueError('Wrong metric digest')
 mod=types.ModuleType('packing_metric');sys.modules[mod.__name__]=mod
 exec(compile(b,'metric', 'exec'),mod.__dict__)
 return mod
def export(p,scale='1.0000000000000000000000000000000000000000000000000000000000000000000001',center=True):
 lines=Path(p).read_text().splitlines();n,L,d=map(int,lines[0].split())
 s=io.StringIO();w=csv.writer(s,lineterminator='\n');w.writerow(['id','n','square_id','x','y','angle'])
 def fmt(z):return mp.nstr(z,85,strip_zeros=True,min_fixed=-8,max_fixed=95)
 for j,line in enumerate(lines[1:]):
  x,y,t=map(int,line.split());h=L if center else 0
  u=mp.mpf(scale)/(2*d)
  w.writerow([n*(n-1)//2+j,n,j,fmt((2*x-h)*u),fmt((2*y-h)*u),fmt(2*mp.atan(mp.mpf(t)/d))])
 return n,s.getvalue()
def test(mod,n,s,mode):
 opts={'decimal':{'dtype':{'x':str,'y':str,'angle':str}},'pandas':{},'roundtrip':{'float_precision':'round_trip'}}[mode]
 df=pd.read_csv(io.StringIO(s),**opts)
 text=df.drop(columns=['id']).to_csv(index=False)
 rows=mod._parse_submission_csv(text)[n]
 _,score,side,msg=mod.evaluate_single_puzzle(n,rows)
 return score,side,msg
if __name__=='__main__':
 mod=load_code(sys.argv[1])
 for p in sys.argv[2:]:
  n,s=export(p)
  for mode in ['decimal','pandas','roundtrip']:
   print(n,mode,*test(mod,n,s,mode),flush=True)
