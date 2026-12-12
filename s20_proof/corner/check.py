from fractions import Fraction as R
from pathlib import Path
if not __debug__: raise RuntimeError("Run with assertions enabled")
import sys
data=Path(sys.argv[1]).read_bytes()
lines=iter(data.splitlines())
assert list(map(int,next(lines).split()))==[64,22,5000000]
def poly():
 n,*p=map(int,next(lines).split())
 assert len(p)==2*n
 return [(R(x,10**6),R(y,10**6))for x,y in zip(p[::2],p[1::2])]
def read():
 poly()
 return [poly()for _ in range(64)]
raw=[read() for _ in range(20)]
per=[11,1,6,16,4,14,2,9,19,7,12,0,10,17,5,15,3,13,18,8]
M=R(1,1000)
for swap in [0,1]:
 T=[]
 for i in range(20):
  t=[]
  for j,P in enumerate(raw[per[i] if swap else i]):
   if not P:continue
   u=R(j,64);v=R(j+1,64)
   def slope(a):return 2*a/(1-a*a)if j<=25 else (a*a-1)/(2*a)
   if j==26:lo,hi=-1,1
   elif swap:lo,hi=slope(u),slope(v)
   else:lo,hi=-slope(v),-slope(u)
   A=max(abs(lo),abs(hi))
   pts=list(zip(*P))
   x,y=pts[swap],pts[1-swap]
   t.append((min(x),max(x),min(y),max(y),A,lo,hi))
  assert t
  T.append(t)
 def bounds(i):
  a,b,c,d,e,*_=zip(*T[i])
  return min(a),max(b),min(c),max(d),max(e)
 for i,cap in [(7,160),(9,160),(14,130),(19,230),(0,230),(5,130)]:
  assert bounds(i)[4]<=cap*M
 for i in [2,7,9,14,19]:
  for x,X,y,Y,a,lo,hi in T[i]:
   low,high=(R(5,2)-Y,R(5,2)-y) if i<9 else(y-R(3,2),Y-R(3,2))
   assert high<={2:520,7:92,9:701,14:92,19:432}[i]*M
   if i==2 and low>=150*M:continue
   assert a<=750*M
   if a<=63*M:continue
   if hi<=0:assert low>=0
   else:
    assert lo>=0
    # (1-c)(1+a-1/c)/a increasing. c at bin endpoint is rational.
    from math import isqrt
    b=1+a*a
    c=R(isqrt(b.denominator),isqrt(b.numerator))
    assert c*c*b==1
    assert low>=(1-c)*(1+a-1/c)/a,(swap,i,a,low)
 for i,j in [(9,14),(14,19),(0,2),(5,7)]:
  for x,X,y,Y,a,l,h in T[i]:
   for u,U,v,V,b,L,H in T[j]:
    if i in (0,5) and b>63*M:continue
    D,W=(U-x,max(V-y,Y-v))if i in (9,14)else(Y-v,max(U-x,X-u))
    assert (X<u if i in (9,14) else y>V)
    assert W+max(a,b)*D<1,(swap,i,j,float(W),float(max(a,b)),float(D))
 for i,j in [(3,0),(8,5),(6,9),(11,14),(16,19),(2,7)]:
  a,A,b,B,*_=bounds(i);c,C,d,D,*_=bounds(j)
  assert (A<c if i==2 else (b>D if i in (3,8) else B<d))
  assert (max(B-d,D-b) if i==2 else max(A-c,C-a))<=(522 if i in (6,2) else 433)*M
 for path in [(3,0,2),(8,5,7),(6,9),(11,14),(16,19)]:
  s=1 if path[-1]<9 else -1
  X=[(bounds(i)[0],bounds(i)[1])if s==1 else (-bounds(i)[1],-bounds(i)[0]) for i in path]
  assert max(r for l,r in X)-min(l for l,r in X)<=702*M
  if path[0]==6:
   assert all(b>=2070*M for b,B,y,Y,a,l,h in T[6]if a!=1 and l<=230*M and h>=-230*M)
   assert bounds(9)[1]<=2502*M
  else:assert max(r for l,r in X[:-1])-X[-1][0]<=433*M
 assert bounds(7)[1]<bounds(9)[0] and bounds(7)[2]>bounds(9)[3]
 assert bounds(7)[3]-bounds(9)[2]<1010*M
 print('verified',swap)
