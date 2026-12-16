import os,sys,math,glob,json,csv
import numpy as np
from scipy.spatial import cKDTree
import scipy.sparse as sp,clarabel
from gmpy2 import mpfr as F,mpq as Q,get_context,cos,sin,atan2,tan,const_pi,ceil
from itertools import product
get_context().precision=360
def ceil(x):return -((-x.numerator)//x.denominator)
signs=[(1,1),(1,-1),(-1,1),(-1,-1)]
def packcheck(p):
 n=len(p); x,y,t=p.T; c=[cos(a) for a in t];s=[sin(a) for a in t];h=[(abs(u)+abs(v))/2 for u,v in zip(c,s)]
 z=min(min(a-u,b-u) for a,b,u in zip(x,y,h));w=max(max(a+u,b+u) for a,b,u in zip(x,y,h))
 scale=F(1);m=F(10)
 for i,j in cKDTree(np.array(p[:,:2],float)).query_pairs(1.7):
  dx=x[i]-x[j];dy=y[i]-y[j]
  dist=max(abs(dx*c[k]+dy*s[k]) for k in [i,j]);dist=max(dist,*[abs(dy*c[k]-dx*s[k]) for k in [i,j]])
  sep=(1+abs(c[i]*c[j]+s[i]*s[j])+abs(c[i]*s[j]-s[i]*c[j]))/2
  m=min(m,dist-sep);scale=max(scale,sep/dist)
 return z,w,m,scale
def loadpath(path):
 p=np.array([[F(h) for h in l.split()] for l in open(path) if l.strip()],object)
 return p
def iterate(p,L,r,reg=1e-4,quiet=True):
 n=len(p);x,y,t=p.T;c=[cos(a) for a in t];s=[sin(a) for a in t]
 nr=3*n+1;rows=[];cols=[];vals=[];b=[];op=8*r
 def add(jj,aa,h):
  if h>op:return
  cols.extend(jj);rows.extend([len(b)]*len(jj));vals.extend(aa);b.append(float(h/r))
 for i,j in cKDTree(np.array(p[:,:2],float)).query_pairs(min(2.5,1.42+float(op))):
  dx=x[i]-x[j];dy=y[i]-y[j]
  D,a,h,k=max((abs(D),a*(1 if D>=0 else -1),h*(1 if D>=0 else -1),k)
       for k in (i,j) for a,h in ((c[k],s[k]),(-s[k],c[k])) for D in (dx*a+dy*h,))
  if D>1.21+op:continue
  C=c[i]*c[j]+s[i]*s[j];S=s[i]*c[j]-c[i]*s[j]
  if D-(1+abs(C)+abs(S))/2>op:continue
  e=dy*a-dx*h
  for ca,sa in signs:
   m=D-(1+ca*C+sa*S)/2
   if m>op:continue
   f=(sa*C-ca*S)/2
   add([3*i,3*i+1,3*i+2,3*j,3*j+1,3*j+2],[-a,-h,f-(e if k==i else 0),a,h,-f-(e if k==j else 0)],m)
 for i in range(n):
  if min(x[i],y[i],L-x[i],L-y[i])>.71+op:continue
  for ca,sa in signs:
   h=(ca*c[i]+sa*s[i])/2;f=(sa*c[i]-ca*s[i])/2
   for k,a in enumerate((x[i],y[i])):
    add([3*i+k,3*i+2],[-1,f],a-h);add([3*i+k,3*i+2,nr-1],[1,f,-1],L-a-h)
 if min(b)<-30:raise ValueError(('too large residual',min(b)))
 A=sp.csc_matrix((np.array(vals,float),(rows,cols)),shape=(len(b),nr));I=sp.eye(nr,format="csc")
 settings=clarabel.DefaultSettings()
 settings.verbose=False; settings.max_iter=110;settings.max_threads=1
 settings.tol_gap_abs=1e-12;settings.tol_gap_rel=1e-11;settings.tol_feas=1e-11
 P=I*reg;q=np.zeros(nr);q[-1]=1;B=sp.vstack([A,I,-I],format="csc")
 prob=clarabel.DefaultSolver(P,q,B,np.r_[b,np.ones(2*nr)], [clarabel.NonnegativeConeT(B.shape[0])],settings)
 sol=prob.solve()
 if sol.status not in (clarabel.SolverStatus.Solved,clarabel.SolverStatus.AlmostSolved,clarabel.SolverStatus.InsufficientProgress):
  raise ValueError(f"{sol.status} {min(b)} {r}")
 z=np.array([F(a)*r for a in sol.x],object)
 if not quiet:print('step',sol.status,'%.4e'%sol.x[-1],'%.4e'%max(abs(j) for j in sol.x),'%.3g'%min(b))
 return p+z[:-1].reshape(n,3), L+z[-1]
def rational(p,L,d=32):
 # Round half-angle and center coordinates, then expand by the exact needed factor and translate.
 from gmpy2 import mpz
 den=mpz(10)**d
 v=[]
 for x,y,t in p:
  a=Q(round(den*tan(t/2)),den)
  v.append((Q(round(den*x),den),Q(round(den*y),den),a,(1-a*a)/(1+a*a),2*a/(1+a*a)))
 k=Q(1)
 for i,j in cKDTree(np.array(p[:,:2],float)).query_pairs(1.55):
  x,y,t,c,s=v[i];X,Y,T,C,S=v[j];x-=X;y-=Y
  a=1+abs(c*C+s*S)+abs(c*S-s*C)
  b=2*max(abs(x*c+y*s),abs(x*C+y*S),abs(y*c-x*s),abs(y*C-x*S))
  k=max(k,a/b)
 k=Q(ceil(k*den),den)
 u=[(x*k,y*k,t,(abs(c)+abs(s))/2) for x,y,t,c,s in v]
 x0=min(x-h for x,y,t,h in u);y0=min(y-h for x,y,t,h in u)
 x0=Q(-ceil(-x0*den),den);y0=Q(-ceil(-y0*den),den)
 side=max(max(x-x0,y-y0)+h for x,y,t,h in u)
 return Q(ceil(side*den),den),[(x-x0,y-y0,t) for x,y,t,h in u]
def writecert(out,c):
 side,v=c
 with open(out,'w') as f:
  print(len(v),side,file=f)
  for line in v: print(*line,file=f)
if __name__=="__main__":
 data={int(r['n']):r for r in csv.DictReader(open("data/base.csv"))}
 for f in sys.argv[1:]:
  p=loadpath(f);n=len(p);L=packcheck(p)[1];old=F(Q(data[n]['verified_exact']));kg=F(data[n]['kaggle'] or '0');print(f,L,'\n',packcheck(p)[2])
  for power in os.environ.get("RADS","9 10 12 14 17 20 24 28 33 37 42 46 50 54 58 62 66 70").split():
   p,L=iterate(p,L,F("1e-"+power),reg=1e-5,quiet=True)
   cert=rational(p,L,75);print(power,format(F(cert[0]),'.74f'),'prev %.6g, kg %.6g'%(old-F(cert[0]),kg-F(cert[0])),flush=True)
   np.savetxt(f"best/{n}.txt",p,fmt="%s");writecert(f"best/{n}.cert",cert)
