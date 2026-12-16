"""Exact vertex test. Each row after n L gives a center and t = tan(theta/2).
Usage: python cornercheck.py [file.cert ...]
"""
from pathlib import Path
import itertools,sys,math
try:
 from gmpy2 import mpq as Q,mpz
except ImportError:
 from fractions import Fraction as Q
 mpz=int
def reject_unless(condition,reason):
 if not condition:raise ValueError(reason)
def vertices(row,L):
 x,y,t=map(Q,row.split())
 u,v=t.numerator,t.denominator
 a,b,w=v*v-u*u,2*u*v,u*u+v*v
 den=mpz(math.lcm(x.denominator,y.denominator,2*w))
 X=den//x.denominator*x.numerator;Y=den//y.denominator*y.numerator
 A=a*(den//(2*w));B=b*(den//(2*w))
 corners=((X-A+B,Y-B-A),(X+A+B,Y+B-A),(X+A-B,Y+B+A),(X-A-B,Y-B+A))
 reject_unless(4*(A*A+B*B)==den*den,"not a unit square")
 reject_unless(all(0<=p and p*L.denominator<=den*L.numerator for pt in corners for p in pt),"outside")
 return den,corners,((a,b),(-b,a),(-a,-b),(b,-a)),(X-abs(A)-abs(B),X+abs(A)+abs(B),Y-abs(A)-abs(B),Y+abs(A)+abs(B))
def separate(P,Q):
 d,p,e,_=P
 f,q,_,_=Q
 for (x,y),(a,b) in zip(p,e):
  v=(a*y-b*x)*f
  if all((a*Y-b*X)*d<=v for X,Y in q):return True
 return False
def check(path):
 with open(path,encoding='utf-8') as fp:
  m,l=fp.readline().split();L=Q(l);n=int(m)
  reject_unless(n>=1 and L>0,"invalid header")
  squares=[vertices(line,L) for line in fp if line.strip()]
 reject_unless(len(squares)==n,"count error")
 total=0;direct=0
 for i,j in itertools.combinations(range(n),2):
  p,q=squares[i],squares[j];a,b=p[-1],q[-1];d,f=p[0],q[0]
  total+=1
  if a[1]*f<=b[0]*d or b[1]*d<=a[0]*f or a[3]*f<=b[2]*d or b[3]*d<=a[2]*f:continue
  direct+=1
  reject_unless(separate(p,q) or separate(q,p),f"interior overlap {i+1}, {j+1}")
 reject_unless(total==n*(n-1)//2,"skipped pairs")
 return (n,L,total,direct)
if __name__=="__main__":
 for path in sys.argv[1:] or sorted(Path('certificates').glob("*.cert")):
  n,side,nt,nd=check(path);print(n,"PASS",nt,nd,flush=True)
