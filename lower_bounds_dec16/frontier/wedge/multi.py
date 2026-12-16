"""Successive parallel displacements with independent caps at repeated seams."""
from fractions import Fraction as Q
import math
import phase_period as phase
from strip_lemma import P
if not __debug__:raise SystemExit('Enable assertions')
CAPS=(1,2,4,8,16,32,64,128)
def count(w,k,s):
    assert w.k0==2*w.m+3 and k>=w.k0 and 0<=s<w.step
    left=Q(w.Z[w.start+s],w.S)+1
    right=k+w.alpha-w.m-1
    n=math.floor(right-left)+1
    assert n>=1 and w.m+1<=left<=left+n-1<=right<left+n
    return n
def joined_mass(w,k,d,A):
    assert all(type(u) is int for u in (k,d,A))
    assert 641<=A<641+32*len(CAPS)
    i,s=divmod(A-641,32)
    c=CAPS[i]
    n=count(w,k,s)
    assert w.trim and 0<abs(d) and Q(abs(d),w.S)<=min(Q(1,8),Q(c*n,P))
    x=Q(d,w.S)
    v=phase.offset(w,c,s,d<0)
    return w.mass(k)+x*(2*k+v+x)
def improve(w,n,k,d,A):
    assert 129<=A<=640
    ix,s=divmod(A-129,128)
    assert 0<=s<min(32,w.step)
    length=count(w,k,s)
    mp=w.mass(k)
    t=n-mp
    candidates=[(d,A)]
    # Only cap sizes needed to improve the supplied displacement.
    c0=phase.CAPS[ix]
    for i,c in enumerate(CAPS):
        if c>=c0:break
        limit=min(w.S//8,c*length*w.S//P)
        if limit<=d:continue
        y=2*k+phase.offset(w,c,s,d<0)
        e=phase.solve(y,t,w.S,limit,d<0)
        if e and e>d:
            mark=641+32*i+s
            assert joined_mass(w,k,e,mark)<n
            candidates.append((e,mark))
    return max(candidates)
def refine(w,table):
    """Tighten previous phase rows. Input and output map n to (side,d,A)."""
    out=table.copy()
    for n,(side,d,A) in table.items():
        if not 129<=A<=640:continue
        k=math.isqrt(n)
        assert k+w.alpha+Q(d,w.S)==side
        e,B=improve(w,n,k,d,A)
        if e>d:out[n]=side+Q(e-d,w.S),e,B
    return out
