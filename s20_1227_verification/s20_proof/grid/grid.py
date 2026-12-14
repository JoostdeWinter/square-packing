from localLP import *
from chain import parse,trig,slope,bounds
from fractions import Fraction as F
import sys
def up(x):return Q(ceil(x*1000),1000)
@cache
def min_width_excess(w):
 return min(sum(trig(t))-1 for t in (w,w+1))/2

def profile(n,filename,verbose=True,check_paths=False):
 init=list(parse(Path(filename).read_bytes(),extrema=True))
 a,b,S=bounds(init)
 pts=[(int(sum(x)/2),int(sum(y)/2)) for x,y in zip(a,b)]
 v=tuple(j for i in range(5)for j in range(5)if(i,j)not in pts)
 assert len(v)==5 and len(set(v))==5 and len({i for i in range(5)for j in range(5)if(i,j)not in pts})==5
 assert len(set(pts))==20 and all(v[x]!=y for x,y in pts)
 sign={(p,k):1 if p[k]<(v.index(p[1]) if k==0 else v[p[0]]) else -1 for p in pts for k in (0,1)}
 P=init
 X,Y=a,b
 E=up(max(S))
 lo=1-E*E/2;mul=1+E*E/4;mul2=1+E*E/2
 cap={};D={};beta={};U={}
 for i,p in enumerate(pts):
  for k in (0,1):
   d=sign[p,k]
   D[p,k]=max(0,max(d*(a-p[k]-F(1,2)) for a in (X,Y)[k][i]))
   L=F(0)
   for w,row in P[i].items():
    mn=min_width_excess(w)
    L=max(L,d*((max if d==1 else min)(r[k] for r in row)-p[k]-F(1,2))-mn)
   cap[p,k]=up(L)
 for p in pts:
  for k in (0,1):
   U[p,k]=max([0]+[D[r,k] for r in pts if p[k]==r[k] and (p[1-k]-r[1-k])*sign[p,1-k]>0 and sign[p,k]==sign[r,k]])
   beta[p,k]=up(mul2*(U[p,k]+E/2))
 W=up(max(sum(max([0]+[D[p,1-k] for p in pts if p[1-k]==y and sign[p,1-k]==d]) for d in (-1,1)) for y in range(5) for k in (0,1)))
 gamma=(1-3*E/2-E**2/2)/(2*(1+E*E)**2)
 pen=-up(-gamma+W/2+E/4)
 if verbose:print(filename,'E,W,D,U,beta,pen',*[round(float(x),4) for x in (E,W,max(D.values()),max(U.values()),max(beta.values()),pen)],flush=True)
 assert E<=F(19,100) and E>0 and pen>0
 assert max(beta.values())<F(1,2)
 assert (1-E)**2>4*max(U.values())**2*(1+E*E)**3, 'inward derivative'
 assert max(D.values())<F(2,5)
 # Work first with raw boxes, without assuming the signs.
 for i,p in enumerate(pts):
  assert all(p[k] < (X,Y)[k][i][0] <= (X,Y)[k][i][1]<p[k]+1 for k in (0,1))
 for k,(A,B0) in enumerate([(X,Y),(Y,X)]):
  for y in range(5):
   ids=[i for i,p in enumerate(pts) if p[1-k]==y]
   w=max(B0[i][1] for i in ids)-min(B0[i][0] for i in ids)
   assert w<2*gamma and w<F(2,5),('raw spread',k,y,w)
   for i,j in permutations(ids,2):
    if pts[j][k]!=pts[i][k]+1:continue
    assert A[j][0]-A[i][1]>E*w
    assert w+E*(A[j][1]-A[i][0])<1,('straight',i,j)
 data=(E,pen,cap,beta,lo,mul,mul2,D,gamma)
 if check_paths:_check_paths(filename,verbose,v,data,X,Y,S)
 return v,data

def paths(n,filename,verbose=True):
 profile(n,filename,verbose,check_paths=True)

def _check_paths(filename,verbose,v,data,X,Y,S):
 E,pen,cap,beta,lo,mul,mul2,D,gamma=data
 pts=sorted({p for p,k in D})
 q0={ (int(sum(x)/2),int(sum(y)/2)):i for i,(x,y) in enumerate(zip(X,Y)) }
 sign={(p,k):1 if p[k]<(v.index(p[1]) if k==0 else v[p[0]]) else -1 for p in pts for k in (0,1)}
 for k in (0,1):
  for b in range(4):
   path=[next(p for p in pts if p[k]==j and p[1-k] in (b,b+1) and sign[p,1-k]==(1 if p[1-k]==b else -1)) for j in range(5)]
   coeff={};prior={};base=F(1,2)/mul
   for j,p in enumerate(path):
    for d in (-1,1):
     earlier=[r for r in pts if p[k]==r[k] and (p[1-k]-r[1-k])*sign[p,1-k]>0]
     W=max([F(0)]+[D[r,k]*(sign[r,k]==d)+D[p,k]*(sign[p,k]!=d) for r in earlier])
     coeff[j,d]=W+S[q0[p]]/2
     prior[j,d]=max([F(0)]+[D[r,k]*(sign[r,k]==d) for r in earlier])
   def best_loss(j,d):
    e=S[q0[path[j]]]
    if j-d not in range(5):
     assert coeff[j,d]<base
     return F(0)
    K=coeff[j,d];A=base-K
    t=e if A<=0 else min(e,K*S[q0[path[j-d]]]/(2*A))
    return max(0,K*S[q0[path[j-d]]]*t-A*t*t)
   for step in range(6):
    previous=coeff.copy()
    loss=[max(best_loss(j,d) for d in (-1,1)) for j in range(5)]
    for j,p in enumerate(path):
     e=S[q0[p]]
     for d in (-1,1):
      R=prior[j,d]
      prev=sum(loss[:j] if d==1 else loss[j+1:])
      cost=coeff[j,d]*e*S[q0[path[j-d]]] if j-d in range(5) else F(0)
      beta2=max(e/2,R+prev+cost+e**2*(1+e)/4)
      coeff[j,d]=min(coeff[j,d],up(beta2))
    if coeff==previous:break  # The entire update has reached a fixed point.
   # The leading minors use only a prefix of the five signs. Compute each
   # prefix once and extend it in both directions. All 32 leaves are tested.
   entries={(j,d):base-coeff[j,d] for j in range(5) for d in (-1,1)}
   off2={(j,a,d):(max(coeff[j,1] if d==1 else 0,
                        coeff[j-1,-1] if a==-1 else 0)*F(1,2))**2
         for j in range(1,5) for a in (-1,1) for d in (-1,1)}
   prefix=[(F(1),entries[0,d],d) for d in (-1,1)]
   for j in range(1,5):
    assert all(m1>0 for m0,m1,a in prefix)
    prefix=[(m1,m1*entries[j,d]-m0*off2[j,a,d],d)
            for m0,m1,a in prefix for d in (-1,1)]
   assert len(prefix)==32 and all(m1>0 for m0,m1,a in prefix)
 if verbose:print("PASS 8 inward paths and their 256 matrices for",filename)
if not __debug__:raise RuntimeError('Assertions required')
