"""Strict separation and ownership of the placements lost by the earlier rule."""
from fractions import Fraction as Q
from pathlib import Path
here=Path(__file__).resolve().parents[1]
cuts=list(map(int,(here/'grid_192_48.h').read_text().split('={')[1].split('}')[0].split(',')))
marks=[tuple(map(Q,line.split()))for line in (here/'m41.txt').read_text().splitlines()]
def dot(a,b):return a[0]*b[0]+a[1]*b[1]
def sub(a,b):return a[0]-b[0],a[1]-b[1]
def axis(k):
 t=(cuts[k]+Q(1,1000))/4096
 assert Q(cuts[k],4096)<t<Q(cuts[k+1],4096)
 x,y=(1-t*t)/(1+t*t),2*t/(1+t*t)
 assert x*x+y*y==1
 return (x,y),(-y,x)
P=(Q(0),Q(1,4))
T=(Q(4354477,4000000),Q(-915254,4000000))
A,B=axis(1),axis(24)
for i,p,a in [(22,P,A),(23,T,B)]:
 d=[max(abs(dot(sub(p,m),v)) for v in a) for m in marks]
 assert d[i]<Q('.4943') and d[i]<min(d[:i]+d[i+1:])
 assert max(map(abs,p))+(abs(a[0][0])+abs(a[0][1]))/2<Q('6.92669')/2
u=sub(T,P)
gap=max(abs(dot(u,n))-sum(abs(dot(n,m))for m in A+B)/2 for n in A+B)
assert gap>Q('.000031334')
print('PASS strict nearest marks, interior placement, exact gap > 0.000031334')
