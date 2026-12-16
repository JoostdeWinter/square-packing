from polish import *
from pathlib import Path
from statistics import median
for n in map(int,sys.argv[1:]):
 base=Path('proofs')
 a=base/f'flat{n}';a.mkdir(exist_ok=True)
 orig=loadpath(base/f'{n}.txt');old=F(Q((base/f'{n}.cert').open().readline().split()[1]));kg=F(next(r['kaggle'] for r in csv.DictReader(open("data/base.csv")) if int(r['n'])==n))
 best=old
 for eps in (['1e-7','1e-4','1e-5','1e-8','1e-14'] if n==232 else ['2e-5','1e-4','1e-6','1e-8']):
  p=orig.copy();B=F(eps)
  if n==271:
   common=median(p[:,2][p[:,2]<-.35])
   for row in p:
    if abs(row[2]-common)<B:row[2]=common
  for row in p:
   if abs(row[2])<B:row[2]=F(0)
  L=packcheck(p)[1];print(n,eps,'start',L,flush=True)
  d=int(eps.split('-')[-1]);done=False
  for h,k in enumerate([max(3,d-1)]*6+list(range(d,15))+[16,18,21,24,27,30,33,36,39,42,45,48,51,54,57,60,63,66,69,71]):
   try:p,L=iterate(p,L,F('1e-'+str(k)),reg=2e-9,quiet=True)
   except ValueError as ex:print(ex,flush=True);break
   c=rational(p,L,75);m=F(c[0])
   if not h%4 or k==71:print(n,eps,k,'vs old %.7g kg %.7g'%(old-m,kg-m),flush=True)
   if m<best:
    best=m;np.savetxt(a/f'{n}.txt',p,fmt='%s');writecert(a/f'{n}.cert',c)
   if k==71:done=True
  if done and best<kg:break
