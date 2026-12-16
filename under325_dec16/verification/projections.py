"""Verify a square-packing certificate by integer projections.

The header gives the square count and the container side. Each remaining row
gives the center x, center y and tangent of half the rotation angle. Supply
one or more certificate paths on the command line. Python 3.9 or newer
suffices. The verifier checks feasibility at the stated side.
"""
from fractions import Fraction
from itertools import combinations
from math import lcm
from pathlib import Path
import sys

def verify(path, verbose=True):
 lines=Path(path).read_text().splitlines()
 n,b=lines[0].split()
 n=int(n);b=Fraction(b)
 if n<1 or len(lines)!=n+1 or not b>0:raise ValueError('invalid header')
 data=[tuple(Fraction(v) for v in line.split()) for line in lines[1:]]
 den=lcm(b.denominator,*(v.denominator for x,y,t in data for v in (x,y)))
 if den.bit_length()>22000:raise ValueError('large shared denominator')
 side=b.numerator*(den//b.denominator)
 tiles=[]
 for i,(x,y,t) in enumerate(data):
  v,w=t.numerator,t.denominator
  # The two unit normals are (C,S)/D and (-S,C)/D.
  C=w*w-v*v;S=2*v*w;D=w*w+v*v
  X=x.numerator*(den//x.denominator);Y=y.numerator*(den//y.denominator)
  if 2*D*min(X,Y,side-X,side-Y)<den*(abs(C)+abs(S)):raise ArithmeticError(('wall',i))
  tiles.append((X,Y,C,S,D))
 ct=0
 for i,j in combinations(range(n),2):
  x,y,c,s,d=tiles[i];X,Y,C,S,D=tiles[j]
  u=X-x;v=Y-y
  # In common units, p and q give the largest projected center distance
  # in the first and second square's frames. The combined half-width
  # after projection is r/2 for all four axes. Equality permits touching.
  p=D*max(abs(u*c+v*s),abs(u*s-v*c))
  q=d*max(abs(u*C+v*S),abs(u*S-v*C))
  r=den*(d*D+abs(c*C+s*S)+abs(c*S-s*C))
  if 2*max(p,q)<r:raise ArithmeticError(('pair',i,j))
  ct+=1
 if verbose:print(path,'valid',n,'walls',4*n,'pairs',ct,'side',b,flush=True)
 return n,b,ct
if __name__=='__main__':
 if len(sys.argv)<2:raise SystemExit('Supply at least one certificate path.')
 for path in sys.argv[1:]:verify(path)
