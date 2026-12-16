"""A tighter reduction of the constant central square for periodic fields.

See PADCUT.md. Marker 1000+A uses the previous join A and this refinement.
The geometry uses the unchanged finite-board prover. All decisions are exact.
"""
import math
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import sys
if not __debug__:
    raise SystemExit('Enable Python assertions')
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'frontier'/'wedge'))
import signed,phase_period,multi
from strip_lemma import P
U=10**6
PAD=Q(1414214,U)
HALF=Q(1,2)
assert PAD**2>2 and PAD==signed.PAD and 1-2*(PAD-1)/(PAD+1)>Q(13,20)


def nonnegative(a,b,c,width):
    # Check a*t^2 + b*t + c on the closed interval [0,width].
    assert width>0
    if c<0 or c+width*(b+a*width)<0:
        return False
    return not (a>0 and b<0<b+2*a*width and 4*a*c<b*b)


@lru_cache(maxsize=100)
def wall(w):
    assert w.trim and w.uniform>=1 and w.m>=1
    b=w.start
    assert w.Z[b]==w.m*w.S and w.Z[b+w.step]==(w.m+1)*w.S
    out=[]
    for j in reversed(range(b)):
        lo=w.m-Q(w.Z[j+1],w.S)
        hi=w.m-Q(w.Z[j],w.S)
        val=Q(min(w.a[j][b:b+w.step]),w.D)-1
        out.append((lo,hi,val))
        if hi>=PAD-1:
            break
    assert out[0][0]==0 and out[-1][1]>=PAD-1
    return out


def adequate(w,H):
    """Exact piecewise quadratic test on every wall penetration s in [0,PAD-H]."""
    assert 1<=H<=PAD
    e=w.uniform-1
    if 4*H**2>5:
        # At most one wall reached. Budget e*(H^2 + 2Hs - 1)/2.
        A,B,C=0,e*H,e*(H*H-1)*HALF
    else:
        # At most two walls reached. Budget (13/40)*e*((H+s)^2 - 1)/2 per wall.
        A=Q(13,80)*e
        B,C=2*A*H,A*(H*H-1)
    F=G=0
    for lo,hi,value in wall(w):
        if lo>=PAD-H:
            break
        d=min(hi,PAD-H)-lo
        # At lo, F and G are the first and second primitives of wall minimum minus 1.
        if not nonnegative(A+value*HALF,B+2*A*lo+F,C+lo*(B+A*lo)+G,d):
            return False
        G+=d*(F+value*d*HALF)
        F+=value*d
    return True


@lru_cache(maxsize=200)
def pad(w):
    # Only the final positive test is needed. Search in increments of one millionth.
    lo,hi=U-1,1414214
    while lo+1<hi:
        j=(lo+hi)//2
        if adequate(w,Q(j,U)):
            hi=j
        else:
            lo=j
    H=Q(hi,U)
    assert adequate(w,H)
    return H


def old_mass(w,k,d,A):
    if A==0:
        assert d==0 and k>=w.k0
        return w.mass(k)
    assert 1<=A<=896 and 0<abs(d) and 8*abs(d)<=w.S
    return (signed if A<=128 else phase_period if A<=640 else multi).joined_mass(w,k,d,A)


def joined_mass(w,k,d,A):
    assert all(type(z) is int for z in (k,d,A))
    assert 1000<=A<=1896 and w.trim
    original=old_mass(w,k,d,A-1000)
    size=k+w.alpha+Q(d,w.S)-2*w.m
    H=pad(w)
    assert size>2*PAD and 1<=H<=PAD and w.uniform>=1
    return original-(w.uniform-1)*((size-2*H)**2-(size-2*PAD)**2)


def cap(w,k,A):
    if A<=128:
        c=A
    elif A<=640:
        c=phase_period.CAPS[(A-129)//128]
    else:
        i,s=divmod(A-641,32)
        c=multi.CAPS[i]*multi.count(w,k,s)
    return min(w.S//8,c*w.S//P)


def improve(w,table):
    """Optional search on previously selected markers. Same table format as multi.refine."""
    if not w.trim or w.uniform==1:
        return table
    out=table.copy()
    H=pad(w)
    for n,(old,d,A) in table.items():
        if not 1<=A<=896:
            continue
        k=math.isqrt(n)
        assert k+w.alpha+Q(d,w.S)==old
        B=A+1000
        S=w.S
        maximum=cap(w,k,A) if d>0 else -1
        if maximum<=d and d>0:
            continue
        if d<0 and joined_mass(w,k,0,1000)<n:
            e,B=0,1000
        else:
            # The mass after the new reduction is quadratic in x=d/S with leading coefficient 1.
            M=joined_mass(w,k,0,1000)
            x=Q(d,S)
            slope=(joined_mass(w,k,d,B)-M)/x-x
            e=phase_period.solve(slope,n-M,S,cap(w,k,A),d<0)
            assert e is not None and e>=d
        if e>d:
            assert joined_mass(w,k,e,B)<n
            out[n]=(k+w.alpha+Q(e,S),e,B)
    return out
