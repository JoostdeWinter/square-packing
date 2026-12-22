"""Verify the strict 29-tile controls with rational arithmetic."""
from fractions import Fraction as Q
import itertools
from pathlib import Path
D=10**6

def dot(x,y,u,v): return x*u+y*v
def det(x,y,u,v): return x*v-y*u

def test(data):
    for x,y,t,c,s in data:
        if c*c+s*s!=1 or min(x,y,6*D-x,6*D-y)<=Q(D,2)*(c+s)+10000:
            raise ValueError('frame or wall')
    for (x,y,t,c,s),(X,Y,T,C,S) in itertools.combinations(data,2):
        u,v=x-X,y-Y
        if max(abs(w) for a,b in [(c,s),(C,S)] for w in [dot(u,v,a,b),det(u,v,a,b)])<=Q(D,2)*(1+abs(dot(c,s,C,S))+abs(det(c,s,C,S))):
            raise ValueError('separation')

def controls():
    raw=[tuple(map(int,x.split())) for x in Path('check29.txt').read_text().splitlines()]
    if len(raw)!=29:raise ValueError('count')
    for inv in [False,True]:
        for turns in range(4):
            data=[]
            for x,y,j in raw:
                t=Q(j,2**16)
                if inv:
                    x=-x
                    t=(1-t)/(1+t)
                for _ in range(turns): x,y=-y,x
                data.append((x+3*D,y+3*D,t,(1-t*t)/(1+t*t),2*t/(1+t*t)))
            test(data)
            yield data

if __name__=='__main__':
    for packing in controls():
        for x,y,t,_,_ in packing: print(x,y,t.numerator,t.denominator)
