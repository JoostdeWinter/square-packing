from polish import *
from pathlib import Path
import numpy as np
from novel.geometry308.relax import solve,score
def curve(z,L,mode=0,steps=110):
 r=.0025
 top=L+.001;best=z.copy();stall=0;gain=0.
 for j in range(steps):
  a=solve(z,L,r,reg=[.00001,.001,.012,.0002][mode])
  if a is None:
   r*=1.6
   if r>.03:break
   continue
  candidates=[]
  for h in [1.,.75,.50,.33,.2,.1,.05]:
   q=z+a[:-1].reshape(-1,3)*h;b=L+a[-1]*h
   width,gap,wall=score(q,b);err=max(0.,-gap,-wall)
   K=(b+err*[3.,.85,5.,.04][mode],b,h,err)
   if not candidates or K<candidates[0]:candidates=[K,q]
   if h==1 and err<2e-12:break
  (_,V,h,err),q=candidates
  if V+err*22<top:top=V+err*22;best=q.copy()
  stall=stall+1 if abs(V-L)<3.e-12 else 0
  if stall>4:break
  if h<.49:r*=.48
  elif h<.99:r*=.8
  elif abs(V-L)>.0001*r:r*=1.23
  elif err>1.e-9:r*=.74
  else:r*=.98
  r=min(.018,max(1e-7,r))
  z,L=q,V
  if j%15==0:print(j,L,err,top,r,flush=True)
 return best,top
if __name__=='__main__':
 path=sys.argv[1]
 a=Path(sys.argv[2]);a.mkdir(exist_ok=True,parents=True)
 p=np.loadtxt(path);n=len(p)
 data={int(r['n']):r for r in csv.DictReader(open("data/base.csv"))}
 L=score(p)[0];old=F(Q(data[n]['verified_exact']));kg=F(data[n]['kaggle'] or '0')
 print(path,L,flush=True);best=old
 for mode in [0,2,1,3]:
  q,l=curve(p,L,mode=mode)
  print('mode',mode,l,score(q,l),flush=True)
  if l<float(best):
   y=np.vectorize(F,otypes=[object])(q);cert=rational(y,F(l),75)
   if F(cert[0])<best:
    best=F(cert[0]);np.savetxt(a/f'{n}.txt',y,fmt='%s');writecert(a/f'{n}.cert',cert)
  if l<float(kg)+1.e-10: break
 p=loadpath(a/f'{n}.txt');L=packcheck(p)[1]
 for power in (4,4,4,4,5,5,5,6,6,7,8,10,12,15,18,21,24,27,30,33,36,39,42,45,48,51,54,57,60,63,66,69,71):
  p,L=iterate(p,L,F("1e-"+str(power)),reg=1e-6,quiet=True)
  cert=rational(p,L,75);print(power,format(F(cert[0]),'.74f'),'prev %.6g, kg %.6g'%(old-F(cert[0]),kg-F(cert[0])),flush=True)
  if F(cert[0])<best:
   best=F(cert[0]);np.savetxt(a/f'{n}.txt',p,fmt='%s');writecert(a/f'{n}.cert',cert)
