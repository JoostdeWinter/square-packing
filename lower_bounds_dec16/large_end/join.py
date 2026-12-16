"""Exact joins of rational periodic certificates, with optional central trimming.

The caller supplies cert.Witness and integral k>=w.k0. The horizontal and
vertical shifts are d/w.S, with seam [A/w.S,A/w.S+PAD] in each coordinate.
The maximum is used independently along both seams.
"""
from fractions import Fraction as Q
from bisect import bisect_right
from collections import defaultdict
from functools import lru_cache

if not __debug__: raise RuntimeError("Enable assertions.")
PAD=Q(1414214,10**6)
assert PAD**2>2

def joined_mass(w,k,d,A):
    """Slow direct partition and exact tensor integration. No floating point."""
    assert all(type(v) is int for v in (k,d,A))
    assert k>=w.k0
    S=w.S
    p=int(S*PAD)
    assert Q(p,S)==PAD
    b,g=w.start,w.step
    B=A+p
    x=[*range(b),*(list(range(b,b+g))*(k-w.k0)),*range(b,w.N)]
    z=[0]
    for i in x:z.append(z[-1]+w.w[i])
    L=z[-1]
    assert Q(L,S)==k+w.alpha
    assert max(0,d)+w.m*S<=A<B<=min(L,L+d)-w.m*S
    cuts=sorted({0,A,B,L+d}|{v for v in z if 0<v<B}|{v+d for v in z if A<v+d<L+d})
    widths=defaultdict(int)
    for lo,hi in zip(cuts,cuts[1:]):
        indices=set()
        for shift in ([0] if hi<=A else [d] if lo>=B else [0,d]):
            i=bisect_right(z,lo-shift)-1
            assert 0<=i<len(x) and z[i]<=lo-shift<hi-shift<=z[i+1]
            indices.add(x[i])
        widths[tuple(sorted(indices))]+=hi-lo
    assert sum(widths.values())==L+d
    total=0
    for ii,u in widths.items():
        for jj,v in widths.items():
            total+=u*v*max(w.a[i][j] for i in ii for j in jj)
    answer=Q(total,S*S*w.D)
    if w.trim:
        # Central square has constant density even after both joins.
        # On the smaller core any touching tile stays inside the central square.
        core=Q(L+d-2*w.m*S-2*p,S)
        if core>0:answer-=core*core*(w.uniform-1)
    return answer

class Fast:
    """Optional seam search for certificates with uniform central density."""
    def __init__(self,w):
        assert w.trim
        self.w=w; S=w.S; self.p=p=int(S*PAD); assert Q(p,S)==PAD
        b,g=w.start,w.step
        I=range(b,b+g)
        self.z=[w.Z[i]-w.m*S for i in I]
        self.level=[sum(x*v for x,v in zip(w.w[:b],w.a[i])) for i in I]
        self.excess=[[sum(x*max(v-u,0) for x,u,v in zip(w.w[:b],w.a[i],w.a[j])) for j in I] for i in I]
        self.base={}
        self.ds=S*S*w.D
    def best_seam(self,d):
        # The wall terms vary linearly until a seam meets a discontinuity.
        w=self.w; S=w.S; p=self.p; z=self.z; e=self.excess; h=self.level
        az=sorted(set(z)|{(x+d)%S for x in z}); arr=az+[S]
        dc=[];acc=[0];last=0
        # The difference in a wall is the integral of [W(y-d)-W(y)]_+
        # over the seam plus the signed integral of W over [B-d,B].
        plus=[e[bisect_right(z,x)-1][bisect_right(z,(x-d)%S)-1] for x in az]
        def integral(xs,ys):
            cumulative=[0]
            for u,v,r in zip(xs,xs[1:]+[S],ys):cumulative.append(cumulative[-1]+(v-u)*r)
            def value(t):
                q,r=divmod(t,S);i=bisect_right(xs,r)-1
                return q*cumulative[-1]+cumulative[i]+(r-xs[i])*ys[i]
            return value
        U=integral(az,plus);V=integral(z,h)
        def delta(A):
            B=A+p
            return U(B)-U(A)+V(B)-V(B-d)
        assert abs(d)<S
        first=w.m*S+max(0,d)
        points={first+(a-first)%S for x in az for a in (x,x-p)}
        best,A=min((delta(A),A) for A in points)
        assert A+p<=w.V-w.m*S+min(0,d)
        return best,A
    def minmass(self,k,d):
        w=self.w;S=w.S
        if k not in self.base:
            self.base[k]=int(w.mass(k)*self.ds)
            assert self.base[k]==w.mass(k)*self.ds
        best,A=self.best_seam(d)
        # Difference between two squares of side t and t+d.
        width=w.V+(k-w.k0)*S-2*w.m*S
        u=w.a[w.start][w.start]
        assert width+d>2*self.p
        out=self.base[k]+4*best+u*d*(2*width+d)-(u-w.D)*d*(2*width-4*self.p+d)
        return out,A
    def best(self,k,n,d0=0,places=7):
        """Greedy feasible displacement. Failure to improve is inconclusive."""
        w=self.w; S=w.S;assert S%10**places==0
        scale=S//10**places
        lo=d0//scale; hi=(S-w.V%S)//scale
        while hi-lo>1:
            mid=(lo+hi)//2
            val,A=self.minmass(k,mid*scale)
            if val<n*self.ds:lo=mid
            else:hi=mid
        d=lo*scale; val,A=self.minmass(k,d)
        if val>=n*self.ds:return None
        mass=Q(val,self.ds)
        assert mass==joined_mass(w,k,d,A)
        return k+w.alpha+Q(d,S),d,A,mass
