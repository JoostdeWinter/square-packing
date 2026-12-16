"""Both directions of the central-strip join for cert.Witness with uniform center."""
from fractions import Fraction as Q
import math
from functools import lru_cache
from strip_lemma import width,pad,P
if not __debug__:raise SystemExit('Enable assertions')
PAD=Q(1414214,10**6)
assert PAD**2>2
CAPS=(16,64,128)

@lru_cache(maxsize=32)
def variation(w):
    b=w.start
    V=[0]*(w.m*P)
    M=m=0
    assert w.trim and w.uniform>=1 and w.Z[b]==w.m*w.S
    for i in range(b):
        row=w.a[i][b:b+w.step]
        hi,lo=max(row),min(row)
        M+=hi*w.w[i]
        m+=lo*w.w[i]
        for j in range((w.Z[i]*P)//w.S,(w.Z[i+1]*P+w.S-1)//w.S):
            V[j]=max(V[j],hi-lo)
    return V,Q(M,w.S*w.D),Q(m,w.S*w.D)

@lru_cache(maxsize=512)
def offsets(w,c):
    V,M,m=variation(w)
    j,a=width(c)
    h=pad(V,j,a)
    assert Q(len(h),P)==w.m+Q(j,P)<w.m+Q(1,2)
    assert Q(3,2)-1>Q(j,P) and 3-Q(c,P)>Q(a+2*j,P)
    assert 3-Q(c,P)>2*PAD
    G=Q(sum(h),P*w.D)
    t=2*(w.alpha-2*w.m)+4*PAD*(w.uniform-1)
    return t+4*(M+G),t+4*(m-G)
def joined_mass(w,k,d,c):
    assert all(type(u) is int for u in (k,d,c))
    assert k>=w.k0 and 0<abs(d) and Q(abs(d),w.S)<=Q(c,P)
    x=Q(d,w.S)
    v=offsets(w,c)[d<0]
    return w.mass(k)+x*(2*k+v+x)
def search(w,ks,base,caps=CAPS):
    if not w.trim:return {}
    out={}
    S=w.S
    for c in caps:
        plus,minus=offsets(w,c)
        high=c*S//P
        for k in ks:
            if k<w.k0:continue
            L=k+w.alpha
            m=w.mass(k)
            x=2*k+plus
            y=2*k+minus
            assert x>0
            limit=Q(high,S)
            for n in range(max(k*k+1,int(m-y*limit) if y>0 else int(m)),min((k+1)**2,1001)):
                if n not in base:continue
                threshold=max(base[n],out.get(n,(0,))[0])
                t=n-m
                if t>0:
                    if L+limit<=threshold:continue
                    a=max(1,int((threshold-L)*S)+1)
                    if a>high or Q(a,S)*(x+Q(a,S))>=t:continue
                    d=math.floor((math.isqrt(int((x*x+4*t)*S*S))-x*S)/2)
                    d=min(d+1,high)
                    while d>=a and Q(d,S)*(x+Q(d,S))>=t:d-=1
                    assert d>=a
                    z=x
                else:
                    if L<=threshold or y<=0:continue
                    lo=min(high,math.ceil(y*S/2),math.ceil((L-threshold)*S)-1)
                    if lo<=0:continue
                    def ok(i):return Q(i,S)*(Q(i,S)-y)<t
                    if not ok(lo):
                        lo-=1
                        if lo<=0 or not ok(lo):continue
                    a=0
                    while a+1<lo:
                        mid=(a+lo)//2
                        if ok(mid):lo=mid
                        else:a=mid
                    d=-lo
                    z=y
                u=Q(d,S)
                assert u*(z+u)<t and L+u>threshold
                assert d==high or (u+Q(1,S))*(z+u+Q(1,S))>=t
                out[n]=(L+u,d,c)
    return out
