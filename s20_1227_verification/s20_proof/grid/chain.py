"""Exact chord and projection inequalities conditional on a supplied pose enclosure."""
from fractions import Fraction as F
from pathlib import Path
from functools import cache
Q=10**6
def require(test,reason):
    if not test:raise ValueError(reason)
def parse(data,extrema=False):
    rows=iter(data.decode().splitlines())
    require(next(rows).split()==['64','22','5000000'],'header')
    def poly():
        n,*v=map(int,next(rows).split())
        require(len(v)==2*n and all(0<=x<=5*Q for x in v),'polygon')
        # profile() uses only coordinate extrema, never actual edges.
        # Convert the two opposite box corners to fractions in that mode.
        if extrema and n:
            x,y=v[::2],v[1::2]
            return [(F(min(x),Q),F(min(y),Q)),(F(max(x),Q),F(max(y),Q))]
        return [(F(x,Q),F(y,Q)) for x,y in zip(v[::2],v[1::2])]
    for i in range(20):
        poly()
        yield {j:p for j in range(64) if (p:=poly())}
    require(next(rows,None) is None,'trailing data')
@cache
def trig(k):
    # quarter-turn chart t in [k/64,(k+1)/64]
    u,v=64,k
    return F(u*u-v*v,u*u+v*v), F(2*u*v,u*u+v*v)
@cache
def slope(k):
    c,s=trig(k);C,S=trig(k+1)
    if C>S:return S/C
    if c<s:return c/s
    return F(1)
def halo(k):
    # (1-w(1+w))/2 decreases with width w+1=c+s.
    c,s=trig(k);C,S=trig(k+1)
    if (c-s)*(C-S)<=0:w=F(415,1000)
    else:w=max(c+s,C+S)-1
    return (1-w*(1+w))/2
def bounds(poses):
    X=[];Y=[];E=[]
    for p in poses:
        x,y=zip(*(z for a in p.values() for z in a))
        X.append((min(x),max(x)));Y.append((min(y),max(y)));E.append(max(map(slope,p)))
    return X,Y,E
