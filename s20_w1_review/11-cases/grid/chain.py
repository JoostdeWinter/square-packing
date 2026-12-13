"""Read regenerated coordinate extrema, in units of 10^-7.
Each process checks a single grid. Compare the ray map in geometry.hpp.
"""
from fractions import Fraction as F
from functools import cache

def require(test,reason):
    if not test: raise ValueError(reason)
def parse(data,extrema=False):
    global g
    lines=iter(data.splitlines())
    g,n,d=map(int,next(lines).split())
    require(g in (120,240) and n==20 and d==10**7 and extrema,'bad grid header')
    trig.cache_clear()
    slope.cache_clear()
    for _ in range(n):
        live={}
        for k in range(g):
            count,*v=map(int,next(lines).split())
            if not count:
                require(not v,'bad empty bin')
                continue
            x,X,y,Y=v
            require(count>0 and 0<=x<=-X<=5*d and 0<=y<=-Y<=5*d,'bad extrema')
            live[k]=[(F(x,d),F(y,d)),(F(-X,d),F(-Y,d))]
        require(live,'empty domain on grid route')
        yield live
    require(next(lines,None) is None,'trailing grid data')
@cache
def trig(k):
    z=min(k,g-k)
    u=4*g
    v=min(z,g//6)+2*max(0,min(z,g//3)-g//6)+9*max(0,z-g//3)
    if 2*k>g:v=u-v
    return F(u*u-v*v,u*u+v*v), F(2*u*v,u*u+v*v)
@cache
def slope(k):
    c,s=trig(k);C,S=trig(k+1)
    if C>S:return S/C
    if c<s:return c/s
    return F(1)
def bounds(poses):
    X=[];Y=[];E=[]
    for p in poses:
        x,y=zip(*(z for a in p.values() for z in a))
        X.append((min(x),max(x)));Y.append((min(y),max(y)));E.append(max(map(slope,p)))
    return X,Y,E
