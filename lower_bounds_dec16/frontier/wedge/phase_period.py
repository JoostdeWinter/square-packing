"""Optional phase-aware strip certificate for generic constant-center periodic fields."""
from fractions import Fraction as Q
import math
from functools import lru_cache
from itertools import accumulate
from strip_lemma import width,P
from signed import variation,PAD
if not __debug__:raise SystemExit('Enable assertions')
CAPS=(4,16,64,128)
R=512
Z=64

@lru_cache(None)
def classes(c):
    _,A=width(c)
    bins={}
    for i in range(R):
        p=i+1 if i<R//2 else i
        h=p*(R-p)*P
        def ok(j):
            v=2*j*R-c*(i+1)
            return v>=0 and v*v*(R*R+i*i)>=h*h
        j=0
        while not ok(j):j+=1
        assert ok(j)
        def far(z):
            v=2*P*R*R*z-Z*c*(R*R+(i+1)**2)
            return v>=0 and v*v >= (P*Z*(R-i))**2*(R*R+i*i)
        z=1
        while not far(z):z+=1
        assert far(z)
        bins[z]=max(bins.get(z,0),j)
    kept={z:j for z,j in bins.items() if not any(w>z and t>=j for w,t in bins.items())}
    assert all(any(w>=z and t>=j for w,t in kept.items()) for z,j in bins.items())
    J=max(kept.values())
    assert Q(J,P)<Q(1,5) and min(kept)>0 and max(kept)<Z
    assert Q(4,5)+Q(J,P)<1 and Q(A+2*J,P)<Q(5,2)
    assert 3-Q(c,P)>2*PAD
    assert Q(4,5)>Q(1,16) and (Q(4,5)-Q(1,16))**2>Q(1,2)
    return A,J,kept

def marker(c,s):
    assert 0<=s<128
    return 129+128*CAPS.index(c)+s

def variation_rows(w,s,c,neg):
    b,g=w.start,w.step
    assert w.trim and 0<=s<g and w.Z[b+g]-w.Z[b]==w.S
    A,J,bins=classes(c)
    records={}
    for reverse in (False,True):
        for z,j in bins.items():
            seq=[]
            length=0
            while length*Z<z*w.S:
                i=(s-1-len(seq) if reverse else s+len(seq))%g
                seq.append(b+i)
                length+=w.w[b+i]
            if neg:seq.reverse()
            key=tuple(seq)
            records[key]=max(records.get(key,0),j)
    vectors=[]
    for seq,j in records.items():
        def rise(row):
            a=row[seq[0]]
            r=0
            for i in seq[1:]:
                v=row[i]
                if v<a:a=v
                elif v-a>r:r=v-a
            return r
        v=tuple(map(rise,w.a[:b]))
        if max(v)>0:vectors.append((j,v))
    assert 3-Q(c,P)>2*PAD
    return A,J,vectors

def profile(w,s,c,neg):
    A,J,vectors=variation_rows(w,s,c,neg)
    n=w.m*P+J
    need=[0]*n
    active=[]
    # Earlier active vectors have at least this height.
    for j,v in sorted(set(vectors),reverse=True):
        if any(all(r<=t for r,t in zip(v,q)) for _,q in active):continue
        active.append((j,v))
        V=[0]*(w.m*P)
        for i,r in enumerate(v):
            for x in range((w.Z[i]*P)//w.S,(w.Z[i+1]*P+w.S-1)//w.S):
                if V[x]<r:V[x]=r
        prefix=list(accumulate(V,initial=0))
        C=[0]*j+prefix+[prefix[-1]]*(n+A+j+1)
        for i in range(n):
            value=C[i+j]-C[i]
            if need[i]<value:need[i]=value
            value=C[i+A+2*j]-C[i+A+j]
            if need[i]<value:need[i]=value
    h=[0]*n
    mass=0
    # All prior additions went at or before i+A-1, so only one cell leaves.
    for i,u in enumerate(need):
        if i:mass-=h[i-1]
        if mass<u:
            h[min(n-1,i+A-1)]+=u-mass
            mass=u
    g=list(accumulate(h,initial=0))
    assert min(h)>=0 and all(g[min(n,i+A)]-g[i]>=u for i,u in enumerate(need))
    return Q(g[-1],P*w.D)

def seam(w,k,s):
    assert 0<=s<w.step
    L=k+w.alpha
    t=Q(w.Z[w.start+s],w.S)
    v=t+math.floor(L/2-t+Q(1,2))
    assert min(v,L-v)>=w.m+1
    return v

@lru_cache(maxsize=256)
def offset(w,c,s,neg):
    _,M,m=variation(w)
    G=profile(w,s,c,neg)
    E=m-G if neg else M+G
    return 2*(w.alpha-2*w.m)+4*(E+PAD*(w.uniform-1))

def joined_mass(w,k,d,A):
    assert all(type(u) is int for u in (k,d,A))
    assert 129<=A<129+128*len(CAPS)
    i,s=divmod(A-129,128)
    c=CAPS[i]
    assert w.trim and k>=w.k0 and 0<abs(d) and Q(abs(d),w.S)<=Q(c,P)
    assert w.k0==2*w.m+3 and 0<w.alpha<1
    seam(w,k,s)
    x=Q(d,w.S)
    return w.mass(k)+x*(2*k+offset(w,c,s,d<0)+x)

def solve(y,t,S,h,neg):
    # Largest integer d with d^2 + S*y*d - S^2*t < 0 inside a prescribed range.
    a=math.lcm(y.denominator,t.denominator)
    b=int(S*y*a)
    c=-int(S*S*t*a)
    D=b*b-4*a*c
    if D<=0:return None
    d=(math.isqrt(D-1)-b)//(2*a)
    d=min(d,-1 if neg else h)
    if d<(-h if neg else 1) or (a*d+b)*d+c>=0:return None
    return d

def search(w,ks,base,caps=CAPS):
    if not w.trim or w.step>128:return {}
    ks=tuple(ks)
    out={}
    S=w.S
    _,M,m=variation(w)
    for c in caps:
        for neg in (False,True):
            bound=2*(w.alpha-2*w.m)+4*((m if neg else M)+PAD*(w.uniform-1))
            h=c*S//P
            todo=[]
            for k in ks:
                if k<w.k0:continue
                L=k+w.alpha
                mass=w.mass(k)
                y=2*k+bound
                for n in range(max(k*k+1,int(mass-y*Q(h,S))) if neg else max(k*k+1,int(mass)+1),min((k+1)**2,1001)):
                    if n not in base or (neg and n>mass):continue
                    goal=max(base[n],out.get(n,(0,))[0])
                    if L+(0 if neg else Q(h,S))<=goal:continue
                    d=solve(y,n-mass,S,h,neg)
                    if d and L+Q(d,S)>goal:todo.append((k,n,n-mass,goal))
            if not todo:continue
            val,s=min(((-1 if neg else 1)*offset(w,c,i,neg),i) for i in range(w.step))
            if neg:val=-val
            for k,n,t,goal in todo:
                d=solve(2*k+val,t,S,h,neg)
                if d and k+w.alpha+Q(d,S)>goal:
                    mark=marker(c,s)
                    assert joined_mass(w,k,d,mark)<n
                    out[n]=(k+w.alpha+Q(d,S),d,mark)
    return out
