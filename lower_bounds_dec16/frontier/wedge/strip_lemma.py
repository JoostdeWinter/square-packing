"""Rational strip parameters and adjacent-interval coverage, Python 3.10+."""
import math
from functools import lru_cache
from itertools import accumulate
if not __debug__:raise SystemExit('Enable assertions')
P=1024
R=2048
@lru_cache(None)
def width(c):
    # Bound r*(1-r)/sqrt(1+r*r)+d*r by 2*j/P on each bin.
    assert 0<c<=P//8 and R%2==0
    j=1
    for i in range(R):
        p=i+1 if i<R//2 else i
        h=p*(R-p)*P
        def ok():
            v=2*j*R-c*(i+1)
            return v>=0 and v*v*(R*R+i*i)>=h*h
        while not ok():j+=1
        assert ok()
    a=math.isqrt(P*P-c*c)
    assert a*a+c*c<=P*P and 0<j<a<=P
    return j,a

def pad(V,j,a):
    # Cover every interval of length a/P against either neighboring wedge.
    n=len(V)+j
    t=list(accumulate(V,initial=0))
    def total(i):
        return t[min(len(V),max(0,i+j))]-t[min(len(V),max(0,i))]
    need=[max(total(i-j),total(i+a)) for i in range(n)]
    h=[0]*n
    mass=0
    for i,u in enumerate(need):
        # Earlier additions are all at indices <= i+a-1, so only one cell leaves.
        last=min(n-1,i+a-1)
        if i:mass-=h[i-1]
        if mass<u:
            h[last]+=u-mass
            mass=u
    g=list(accumulate(h,initial=0))
    assert min(h)>=0 and all(g[min(n,i+a)]-g[i]>=u for i,u in enumerate(need))
    return h

