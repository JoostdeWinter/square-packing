"""Rebuild the endpoint duals. Requires reference.py, SymPy and SciPy."""
from pathlib import Path
import math, json, struct, sys
from fractions import Fraction as Q
import reference as U
from reference import I,D,require
here=Path(__file__).resolve().parent
S=10**14
S2=S*S
cuts=list(map(int,(here/'grid_192_48.h').read_text().split('={')[1].split('}')[0].split(',')))
require(len(cuts)==193 and cuts[0]==0 and cuts[-1]==4096 and
        all(0<b-a<=34 for a,b in zip(cuts,cuts[1:])),'grid')
F=[(26,27,1),(26,28,2),(27,29,2),(27,30,2),(28,29,1),(29,30,1),
   (30,31,2),(30,32,1),(31,33,1),(32,34,1),(33,35,1),(36,37,2),
   (37,39,3),(38,39,2),(39,40,2)]
SHORT=(29,31,2)
C=[(18,27,3,2),(26,14,0,0),(26,8,3,3),(30,22,0,0),(34,39,1,1),
   (35,40,1,1),(36,25,0,0),(38,24,0,0),(5,31,1,0)]
W=[(28,1,0),(37,0,3),(40,0,3)]
SLIDE={32:0,33:0,34:0,35:0,36:1,38:1}
IDS=[(i,k)for i in range(26,41) for k in range(3) if SLIDE.get(i)!=k]
HALF=I('.5')
def iv(x):return x if isinstance(x,I) else I(x)
def J(v):return (-v[1],v[0])
def dot(v,w):return v[0]*w[0]+v[1]*w[1]
def add(v,w):return v[0]+w[0],v[1]+w[1]
def sub(v,w):return v[0]-w[0],v[1]-w[1]
def N(P,base,i,k):
 n=base[P[i][2]]
 for _ in range(k%4):n=J(n)
 return n
def offset(P,base,i,m):
 r=add(N(P,base,i,m+2),N(P,base,i,m+3))
 return r[0]/2,r[1]/2
def identities():
 from sympy import QQ
 from sympy.polys.fields import field
 K,H,p,q=field('H,p,q',QQ)
 E,b,P=U.geometry(H,p,q)
 box=U.certify_root(E)
 def zero(g):U.certify_zero(g,E,box)
 for c,s in b:require(c*c+s*s==1,'basis')
 for i,j,k in F+[SHORT]:
  require(P[i][2]==P[j][2],'frames')
  zero(dot(N(P,b,i,k),sub(P[j],P[i]))-1)
 require(P[26][2]==P[29][2],'extra frame')
 for i,j,k,m in C:
  zero(dot(N(P,b,i,k),add(sub(P[j],P[i]),offset(P,b,j,m)))-K(1)/2)
 for i,k,m in W:zero(H+P[i][k]+offset(P,b,i,m)[k])
 for j,(x,y) in {8:(H-1,1-H),14:(H-1,H-5),22:(H-3,H-4),
                    24:(H-4,H-2),25:(H-5,H-1)}.items():
  require(P[j][2]==0,'grid')
  pt=add(P[j],offset(P,b,j,3 if j==8 else 0))
  zero(pt[0]-x);zero(pt[1]-y)
 zero(P[5][1]+H-K(1)/2)
 zero(P[18][1]-H+K(7)/2)
 return box
_,base,P=U.geometry(*[I(I(a).lo-U.RADIUS,I(a).hi+U.RADIUS) for a in U.CENTRE])
fixed=C+[(-1,i,k,m)for i,k,m in W]
moving=[r for r,(i,j,k,m)in enumerate(fixed)if j>=26]
ids=IDS+[(i,3)for i in range(26,41)]+[(s,r)for r in moving for s in ('n','r')]
require(len(ids)==68,'dimension')
def ceil(a,b):return -((-a)//b)
def down(b):return b.lo//(D//S)
def up(b):return ceil(b.hi,D//S)
def dec(z):return I(Q(z,S))
def nrm(i,k=0):return N(P,base,i if i>=26 else 0,k)
def off(i,m):return offset(P,base,i,m)
def corner(r,m):
 a=r
 for _ in range(m%4):a=J(a)
 x,y=add(a,J(a))
 return -x/2,-y/2
def angle(k):
 t=Q(cuts[k],4096)
 return I((1-t*t)/(1+t*t)),I(2*t/(1+t*t))
def load(file):
 data=file.read_bytes();p=0;z={i:{}for i in range(26,41)}
 while p<len(data):
  i,k,n,l=struct.unpack_from('<iiii',data,p);p+=16
  require(0<=i<41 and 0<=k<192 and 3<=n<=16 and i==l,'label')
  v=struct.unpack_from('<%df'%(2*n),data,p);p+=8*n
  if i not in z:continue
  require(k not in z[i]and all(x==int(x) and abs(x)<14000000 for x in v),'polygon')
  z[i][k]=list(zip(map(int,v[:n]),map(int,v[n:])))
 require(all(z.values()),'missing label')
 return z
def hull(values):
 seq=list(values)
 return I(min(q.lo for q in seq),max(q.hi for q in seq))
class Data:
 def __init__(self,z):
  self.points={};self.g={};self.ext={}
  for i,bins in z.items():
   r=nrm(i);samples=[]
   for b,V in bins.items():
    X=[sub((I(Q(x,4000000)),I(Q(y,4000000))),P[i])for x,y in V]
    for k in (b,b+1):
     u=angle(k);c=dot(r,u);s=dot(J(r),u)
     require(c.lo>0 and (s/c).mag()*2<D,'slope')
     samples.append((X,u,s/c))
   self.points[i]=samples
   self.save((i,2),hull(t for X,u,t in samples))
   self.save((i,3),I(0,ceil(max(t.mag()for X,u,t in samples)**2,4*D)))
   for k in range(2):
    if (i,k) not in ids:continue
    a=nrm(i,k)
    self.save((i,k),hull(dot(a,x)+t*dot(J(a),x) for X,u,t in samples for x in X))
  for r in moving:
   i,j,k,m=fixed[r];a=nrm(i,k)
   self.save(('n',r),self.project(j,m,a))
   self.save(('r',r),self.project(j,m,J(a)))
 def save(self,key,b):self.g[key]=down(b),up(b)
 def project(self,i,m,n):
  m=m%4
  key=i,m,tuple((v.lo,v.hi)for v in n)
  if key not in self.ext:
   O=off(i,m)
   def values():
    for A,r,t in self.points[i]:
     v=dot(n,sub(corner(r,m),O))
     for x in A:yield dot(n,x)+v
   G=hull(values())
   loss=I('.000035').hi
   require((I(Q(68,4096))*I(Q(68,4096))/8).hi<=loss,'interpolation')
   self.ext[key]=I(G.lo-loss,G.hi+loss)
  return self.ext[key]
class Form(dict):
 def __add__(a,b):
  out=Form(a)
  if not isinstance(b,dict):b={None:iv(b)}
  for i,x in b.items():out[i]=out[i]+x if i in out else x
  return out
 __radd__=__add__
 def __mul__(a,y):return Form((i,x*y)for i,x in a.items())
 __rmul__=__mul__
 def __neg__(a):return a*(-1)
 def __sub__(a,b):return a+(-b)
 def __rsub__(a,b):return (-a)+b
def var(key):return Form({key:I(1)})
def unit(i,k):return var((i,k))if i>=26 else Form()
def t(i):return unit(i,2)
def h(i):return unit(i,3)
def face(i,k,y):return unit(i,k%2)*(1 if k%4<2 else -1)-t(i)*y
def extrema(f,g):
 s=I(0)
 for k,x in f.items():
  if k is None:s=s+x
  else:
   a,b=g[k];s=s+x*I(a*(D//S),b*(D//S))
 return down(s),up(s)
def env(f,g,x,y):
 l,u=map(dec,x);a,b=map(dec,y)
 return (f*a+g*l-a*l,f*b+g*u-b*u),(f*b+g*l-b*l,f*a+g*u-a*u)
def edge(data,i,j,k):
 n=nrm(i,k);p=sub(P[j],P[i])
 y=dot(J(n),p)
 def w(v,m):return data.project(v,m,J(n))
 a=max(w(i,k+1).hi,(y+w(j,k)).hi)
 b=min(w(i,k+2).lo,(y+w(j,k+3)).lo)
 l=I(a,a)-HALF;u=I(b,b)+HALF
 f=face(i,k,l)+face(j,k+2,y-l)
 if (i,j,k) not in F+[SHORT]:f=f+1-dot(n,p)
 return f,l,u
def cornerrow(r):
 i,j,k,m=fixed[r]
 n=nrm(i,k);w=off(j,m)
 l=dot(J(n),add(sub(P[j],P[i]),w)) if i>=26 else I(0)
 A=face(i,k,l)
 B,C=Form(),Form()
 for v in [m+2,m+3]:
  b=nrm(j,v)
  f=face(j,v,dot(J(b),w))
  B=B+f*dot(n,b)
  C=C+f*dot(J(n),b)
 return A,B,C
def build(data,g,case):
 rows=[];special={}
 for i in range(26,41):
  l,u=map(dec,g[i,2])
  for k in range(6):
   a=(l*(5-k)+u*k)/10
   c=(1-a*a)/(1+a*a);s=2*a/(1+a*a)
   rows.append((t(i)*s+c-1)*I('.5')-h(i))
  rows.append(h(i)-(t(i)*(l+u)-l*u)*I('.25'))
 for i,j,k in F+[(29,31,2 if case=='AA'else 1),(26,29,2)]:
  f,l,u=edge(data,i,j,k);d=t(i)-t(j)
  f=f+h(i)+h(j)
  if l.hi<=u.lo:
   rows.extend([f,f-d*(u-l)])
  else:
   x,y=map(dec,extrema(d,g))
   if x.lo>=0:rows.append(f)
   elif y.hi<=0:rows.append(f-d*(u-l))
   else:rows.append(f-(-d+y)*((u-l)*x/(y-x)))
 for r,(i,j,k,m)in enumerate(fixed):
  A,B,C=cornerrow(r);A=A+h(i)
  if j<26:
   rows.append(A)
   continue
  for v in [m+2,m+3]:
   b=nrm(j,v)
   B=B+h(j)*dot(nrm(i,k),b)
   C=C+h(j)*dot(J(nrm(i,k)),b)
  N,R=var(('n',r)),var(('r',r))
  X,Y=g['n',r],g['r',r]
  for L,U in zip(*env(t(j),R,g[j,2],Y)):
   rows.extend([N+L-B,B-N-U])
  for L,U in zip(*env(t(j),N,g[j,2],X)):
   rows.extend([C+L-R,R-C-U])
  if i>=26:
   for U in env(t(i),R,g[i,2],Y)[1]:rows.append(A-N-U)
  else:rows.append(-N)
  d=t(j)-t(i)
  key='d',r
  rg=g.get(key,extrema(d,g))
  for L in env(d,R,rg,Y)[0]:rows.append(A-B+L)
  special[key]=d
 return rows,special
def simplify(rows,keys):
 index={k:i for i,k in enumerate(keys)}
 out=[]
 for row in rows:
  rhs=0;lhs={}
  for k,v in row.items():
   if k is None:rhs-=down(v)
   else:
    j=index[k];l,u=down(v),up(v)
    if l:lhs[j]=l
    rhs+=u-l
  out.append((lhs,rhs))
 return out
class Oracle:
 def __init__(self,src):
  self.src=src;self.count=0
 def start(self,rows,g,keys=ids):
  self.idx={k:i for i,k in enumerate(keys)}
  self.A=simplify(rows,keys);self.bounds=[g[k]for k in keys]
  require(all(-S<=l<=u<=S for l,u in self.bounds),'coordinate exceeds unit')
  self.src.start(self.A,self.bounds)
 def upper(self,target):
  f={}
  for k,v in target.items():
   require(k in self.idx and v.lo==v.hi and not v.lo%D,'target')
   f[self.idx[k]]=v.lo//D
  mult=self.src.weights(f);self.count+=1
  require(isinstance(mult,list)and len(mult)%2==0,'weights')
  coef=[0]*len(self.bounds)
  for k,v in f.items():coef[k]=v*S2
  constant=0;prev=-1
  for j,w in zip(mult[::2],mult[1::2]):
   require(type(j)==type(w)==int and prev<j<len(self.A)and w>0,'multiplier value')
   prev=j
   a,b=self.A[j];constant+=b*w
   for k,v in a.items():coef[k]-=v*w
  residue=sum(max(c*l,c*u) for c,(l,u)in zip(coef,self.bounds))
  return ceil(constant*S+residue,S2)
 def tighten(self,g,special):
  out=dict(g)
  targets={k:var(k)for k in ids if k[0]in ('n','r')or k[1]==2}
  targets.update(special)
  for k,f in targets.items():
   l,u=g.get(k,extrema(f,g))
   x,y=-self.upper(-f),self.upper(f)
   l,u=max(l,x),min(u,y)
   require(l<=u,'inconsistent bounds')
   out[k]=l,u
  return out
def final(data,g,oracle):
 for part in (0,1):
  rows=[]
  for i,j,k in F+[SHORT]:
   f,l,u=edge(data,i,j,k)
   other=f-(t(i)-t(j))*(u-l)
   if l.hi<=u.lo:rows.extend([f,other])
   else:
    require((i,j,k)==SHORT,'other short edge')
    rows.append([f,other][part])
  for r,(i,j,k,m)in enumerate(fixed):
   A,B,C=cornerrow(r)
   if j<26:rows.append(A);continue
   for v in [m+2,m+3]:
    require(dot(nrm(i,k),nrm(j,v)).hi<0,'secant sign')
   y=max(map(abs,g['r',r]))
   rows.append(A-B-dec(y*(2 if i>=26 else 1)))
  oracle.start(rows,{k:(-S,S)for k in IDS},IDS)
  limit=max(oracle.upper(var(k)*sign)for k in IDS for sign in (-1,1))
  print('Normalized direction',part,'maximum millionths',ceil(limit*10**6,S))
  require(limit<S,'homogeneous contradiction')
def run(case,src,rounds):
 z=load(here/('p'+case+'1.remain'))
 data=Data(z);g=data.g
 a=Oracle(src)
 for n in range(rounds):
  rows,spec=build(data,g,case)
  a.start(rows,g)
  if case=='AB'and n+1==rounds:
   value=a.upper(Form())
   print('AB contradiction in billionths',(-value*10**9)//S)
   require(value<0,'AB is open')
   break
  g=a.tighten(g,spec)
  print(case,'round',n+1,'maximum transverse displacement in millionths',
        ceil(max(max(map(abs,g['r',r]))for r in moving)*10**6,S),flush=True)
 if case=='AA':final(data,g,a)
 src.finish()
 print('PASS',case,a.count,'combinations')
class Reader:
 def __init__(self,case):
  self.data=iter(json.loads((here/(case+'.json')).read_text()))
 def start(self,*args):pass
 def weights(self,f):return next(self.data)
 def finish(self):require(next(self.data,'END')=='END','unused data')
class Solver:
 def __init__(self,case):self.data=[];self.case=case
 def start(self,A,bounds):
  import numpy as np
  self.A=np.zeros((len(A),len(bounds)))
  self.b=np.zeros(len(A))
  for j,(row,rhs) in enumerate(A):
   self.b[j]=rhs/S
   for k,v in row.items():self.A[j,k]=v/S
  self.box=[(l/S,u/S) for l,u in bounds]
 def weights(self,f):
  from scipy.optimize import linprog
  import numpy as np
  X=self.A;box=self.box
  c=np.zeros(len(box))
  if not f:
   X=np.column_stack([X,-np.ones(len(X))])
   box=box+[(None,None)]
   c=np.append(c,1.)
  else:
   for j,v in f.items():c[j]=-v
  sol=linprog(c,A_ub=X,b_ub=self.b,bounds=box,method='highs',
              options={'primal_feasibility_tolerance':1e-9,
                       'dual_feasibility_tolerance':1e-9})
  require(sol.success,str(sol.message))
  terms=[]
  for j,v in enumerate(sol.ineqlin.marginals):
   w=int(round(-v*S))
   if w>0:terms.extend([j,w])
  self.data.append(terms)
  return terms
 def finish(self):
  (here/(self.case+'.json')).write_text(json.dumps(self.data))
if __name__=='__main__':
 identities()
 for case in ('AA','AB'):
  rounds={'AA':21,'AB':20}[case]
  if '--make' in sys.argv:
   from fast import Fast
   run(case,Fast(case),rounds)
  run(case,Reader(case),rounds)
