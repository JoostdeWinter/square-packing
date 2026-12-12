"""Sparse integer polynomial equations for the contact construction."""
from collections import defaultdict
class P(dict):
    @staticmethod
    def var(i):
        return P({(i,):1})
    @staticmethod
    def poly(a):
        return a if isinstance(a,P) else P({():a}) if a else P()
    def __add__(a,b):
        r=P(a)
        for k,v in P.poly(b).items():
            r[k]=r.get(k,0)+v
            if not r[k]:del r[k]
        return r
    __radd__=__add__
    def __neg__(a):
        return P({k:-v for k,v in a.items()})
    def __sub__(a,b):
        return a+(-b)
    def __rsub__(a,b):
        return -a+b
    def __mul__(a,b):
        r=defaultdict(int)
        for k,v in a.items():
            for j,w in P.poly(b).items():
                r[tuple(sorted(k+j))]+=v*w
        return P({k:v for k,v in r.items() if v})
    __rmul__=__mul__
    def grad(a):
        out=defaultdict(lambda:defaultdict(int))
        for m,c in a.items():
            for i,j in enumerate(m):
                out[j][m[:i]+m[i+1:]]+=c
        return {j:P(p) for j,p in out.items()}
    def renumber(a,idx):
        return P({tuple(sorted(idx[i] for i in m)):c for m,c in a.items()})
    def val(a,x):
        r=0
        for m,c in a.items():
            v=c
            for i in m:v*=x[i]
            r+=v
        return r

def polynomials(data):
    # v[0] is the box side. Each Z is twice a projected centre coordinate.
    raw=data['frames']
    T=[P.var(i) if i else P() for i in raw]
    if data.get('centered'):
        Z=[(2*g*P.var(i) if i>=0 else P())+d+h*P.var(0) for i,d,g,h in data['terms']]
    else:
        Z=[(2*P.var(i) if i>=0 else P())+d for i,d in data['terms']]
    out=[]
    for i,k,j,sg in data['walls']:
        t=T[i];c=1-t*t;s=2*t;h=1+t*t
        u,v=Z[2*i:2*i+2];q=(c*u-s*v if k==0 else s*u+c*v)
        if data.get("centered"):q+=(P.var(0)+data.get("pivot",0))*h
        out.append((2*P.var(0)*h-q if j else q)-c-sg*s)
    for i,j,k,w,a,b in data['pairs']:
        t=T[i];r=T[j]
        c=(1-t*t)*(1-r*r)+4*t*r
        s=2*(r-t)*(1+r*t);h=(1+t*t)*(1+r*r)
        u,v=Z[2*j:2*j+2];q=(c*u-s*v if k==0 else s*u+c*v)
        out.append(w*(q-Z[2*i+k]*h)-h-a*c-b*s)
    return out

def equations(data):
    pp=basis(polynomials(data))
    active=sorted(set(k for p in pp for m in p for k in m))
    idx={k:i for i,k in enumerate(active)}
    sys=[p.renumber(idx) for p in pp]
    if data['stationary']:
        n=len(active)
        g=[P.poly(-1)]+[P() for _ in range(n-1)]
        for j,p in enumerate(sys):
            for i,d in p.grad().items():
                g[i]+=P.var(n+j)*d
        sys+=g
    return active,sys

def basis(pp):
    # All rows are integer polynomials. Drop only exact linear consequences.
    from fractions import Fraction
    pivots={};out=[]
    for p in pp:
        t=P({m:Fraction(c) for m,c in p.items()})
        while t:
            k=min(t)
            if k not in pivots:
                pivots[k]=t*(1/t[k]);out.append(p);break
            t=t-pivots[k]*t[k]
    return out
