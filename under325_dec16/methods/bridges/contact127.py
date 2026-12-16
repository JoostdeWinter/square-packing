import sys,os,time,itertools,random
from pathlib import Path
from qp import *

def projection(n,groups):
 C=np.arange(3*n+1)
 for group in groups:
  w=np.array(group,dtype=int)*3+2;v=np.unique(C[w]);C[np.isin(C,v)]=min(v)
 _,k=np.unique(C,return_inverse=True)
 return sp.csc_matrix((np.ones(len(C)),(np.arange(len(C)),k)))
def run(p,L,groups,r,reg,tag):
 p=p.copy();n=len(p)
 for h in groups:p[h,2]=np.mean(p[h,2])
 A=projection(n,groups)
 opt=solve
 best=L;temp=None;U=r;hold=9
 for j in range(30):
  d=opt(p,L,r,reg,proj=(A if j<hold else None))
  if d is None:
   if j and r<.01:r*=3.;continue
   return temp,best
  z=p+d[:-1].reshape(n,3);l=L+d[-1];w,g,wall=score(z,l)
  h=w-max(1,w)*min(g,0)
  if h<best:best=h;temp=z
  if j>hold+4 and abs(d[-1])<5.e-13 and min(g,wall)>-5.e-12:break
  if j>hold and j>15 and l>best+1e-6 and d[-1]>-1e-8:break
  if j<hold and abs(d[-1])<1e-12 and w-l<1e-10 and g>-1e-10:hold=j+1
  p,L=z,l
  if j==hold:r=U
  elif j>=hold+6 or abs(d[-1])<1.e-9 or w-l>1.e-7:r=max(1.e-8,r*.4)
 return temp,best

if __name__ == '__main__':
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('start127.txt')
    p=np.loadtxt(path)
    if p.shape != (127,3):raise ValueError('Expected 127 rows')
    q,b=run(p,score(p)[0],[[92,93]],0.005704873659776932,.0001,0)
    if q is None:raise ArithmeticError('Failed to align the two squares')
    print('127 after temporary angle constraint',b)
    np.savetxt('aligned127.txt',q,fmt='%.17g')
