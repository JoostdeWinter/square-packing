"""Exact separating-axis test for rational .pin files.
First line n side_numerator common_denominator. Each row x y t where
coordinates are x/D,y/D and t/D=tan(theta/2).
"""
from pathlib import Path
from fractions import Fraction
import sys
def require(test,*info):
 if not test:raise ValueError(info)
def verify(path):
 with Path(path).open() as f:
  n,L,D=map(int,f.readline().split()); rows=[tuple(map(int,s.split())) for s in f if s.strip()]
 require(n==len(rows)>0 and L>0 and D>0,'header')
 known=[]
 for i,(x,y,t) in enumerate(rows):
  c,s,q=D*D-t*t,2*D*t,D*D+t*t
  require(2*q*min(x,y,L-x,L-y)>=D*(abs(c)+abs(s)),'wall',i)
  for j,(X,Y,C,S,Q) in enumerate(known):
   a,b=x-X,y-Y
   if a*a+b*b>=2*D*D:continue
   w=D*(q*Q+abs(c*C+s*S)+abs(c*S-s*C))
   require(2*max(abs(a*c+b*s)*Q,abs(a*s-b*c)*Q,abs(a*C+b*S)*q,abs(a*S-b*C)*q)>=w,'overlap',i,j)
  known.append((x,y,c,s,q))
 return n,Fraction(L,D),n*(n-1)//2
if __name__=='__main__':
 for f in sys.argv[1:]:print(Path(f).name,*verify(f),'PASS')
