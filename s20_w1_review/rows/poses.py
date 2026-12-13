"""Small common input reader. All centre coordinates are exact board units."""
from fractions import Fraction as F
from dataclasses import dataclass
from hashlib import sha256
from functools import cache
from pathlib import Path
import json

def check(ok,why):
    if not ok: raise ValueError(why)

def domain(path,expected):
    it=iter(path.read_bytes().splitlines())
    n,tiles,scale=map(int,next(it).split())
    check((n,tiles,scale)==(expected,20,10**7),'header')
    result=[]
    for tile in range(tiles):
        bins=[]
        for j in range(n):
            count,*b=map(int,next(it).split())
            if count==0:
                check(not b,'empty bin')
                continue
            x,X,y,Y=b
            check(count>0 and 0<=x<=-X<=5*scale and 0<=y<=-Y<=5*scale,'extrema')
            bins.append(Box(j,(F(x,scale),F(y,scale)),(F(-X,scale),F(-Y,scale)),n))
        check(bins,'empty tile')
        result.append(bins)
    check(next(it,None) is None,'trailing records')
    return result

@cache
def direction(j,n):
    # Piecewise-linear half-angle chart, evaluated with fractions.
    x=F(min(j,n-j),n)
    t=x/4+max(0,x-F(1,6))/4+7*max(0,x-F(1,3))/4
    if 2*j>n:t=1-t
    return (1-t*t)/(1+t*t),2*t/(1+t*t)

@dataclass(frozen=True)
class Box:
    j: int
    lo: tuple
    hi: tuple
    n: int

    def transposed(self):
        return Box(self.j,self.lo[::-1],self.hi[::-1],self.n)
    @property
    def tilt(self):
        # Maximum absolute near-horizontal slope and its associated cosine.
        c,s=direction(self.j,self.n)
        d,t=direction(self.j+1,self.n)
        if d>=t: return t/d,d
        if s>=c: return c/s,s
        return F(1),None
    @property
    def minimum_f(self):
        return (min(sum(direction(j,self.n)) for j in (self.j,self.j+1))-1)/2

def extent(rows):
    return Box(-1,tuple(min(p.lo[d] for p in rows) for d in (0,1)),
                  tuple(max(p.hi[d] for p in rows) for d in (0,1)),rows[0].n)
