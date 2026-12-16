"""Signed parallel seams using the full pair of incident edges.

See README.md. Results use exact integer and rational arithmetic. The caller supplies
a cert.Witness for a general periodic grid, or the mesh-16 wall array for cost().
"""
from fractions import Fraction as Q
from pathlib import Path
from functools import lru_cache
from itertools import accumulate,groupby
from bisect import bisect_left,bisect_right
import math,sys

ROOT=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(ROOT/'large_end'),str(ROOT/'frontier/wedge')]
import multi,phase_period,padcut
if not __debug__:raise SystemExit('Enable assertions.')
P=128
START=2305
CAPS=multi.CAPS

@lru_cache(maxsize=20)
def profiles(c,S,R,Q0,tilt=Q(0)):
    """Endpoint intervals rounded outward to units of 1/S."""
    def band(lo,hi):
        assert hi>lo and hi>0
        return max(0,math.floor(lo*S)),math.ceil(hi*S)
    assert 1<=c<=128
    C=Q(c,1024)
    A0=math.isqrt(int(P**2*(1-C*C)))
    if tilt:
        # The branch threshold is shifted by tilt times t in the local tile frame.
        J=25
        assert P==128 and abs(tilt) in (Q(1,4),Q(1,2))
        assert c<=16 or abs(tilt)==Q(1,4)
        assert (Q(4,5)-C/2)**2>(1+tilt*tilt)/2
        assert (1+abs(tilt)+C)**2<=8*(1+abs(tilt))*Q(J,P)
        assert abs(tilt)+Q(3,2)*C<1
    else:
        J=math.ceil(Q(phase_period.classes(c)[1]*P,1024))
    assert Q(J,P)<Q(1,5) and Q(A0,P)**2+C*C<=1
    classes=[]
    for i in range(R):
        r,s=Q(i,R),Q(i+1,R)
        hi=Q(math.isqrt(10**12*R*R//(R*R+i*i))+1,10**6)
        assert hi*hi*(1+r*r)>=1
        tau=(1+tilt)*(1-r)*hi/2+C/2
        assert tau<1
        lo=Q(math.isqrt(10**12*(R*R+i*i)//(R*R)),10**6)
        assert lo**2<=1+r*r
        A=max(A0,math.floor(P*(lo-s*C)))
        assert 2*(A+2*J)<5*P and A<=3*P//2
        # Ascending term (sqrt(1+r^2)-w)/r, descending term D+r*w.
        # Take both into account throughout the full available crossing.
        bars=[]
        for t in range(A):
            low=lo-Q(t+1,P)
            high=Q(math.isqrt(10**12*((i+1)**2+R*R)//(R*R))+1,10**6)-Q(t,P)
            assert (high+Q(t,P))**2>=1+s*s
            lower=low/s if low>=0 else low/r if r else -1
            upper=high/s if high<=0 else high/r if r else 3
            bars.append((max(lower,0),upper))
        for j in range(Q0):
            x,y=Q(j,Q0),min(Q(j+1,Q0),tau)
            if x>=y:continue
            a,b=(1+r*r)*x,(1+s*s)*y
            gains=[]
            for t,(lower,upper) in enumerate(bars):
                v=min(a+r*t/P,lower)-C
                V=min(b+s*(t+1)/P,upper)
                gains.append(band(v,V))
            losses=[]
            for t in range(J):
                if Q(t,P)>=s*y:break
                X=band(t/(s*P)-C,min(y,(t+1)/(P*r) if r else y))
                Y=band(a-s*(t+1)/P-C,b-r*t/P)
                losses.append((X,Y))
            classes.append((A,tuple(gains),tuple(losses)))
    return J,classes


def windows(W,Y,Z,S,D,c,s,neg,R,Q0,plain,tilt=Q(0)):
    """Profile mass at one end. Y and Z are transverse and period knots."""
    J,classes=profiles(c,S,R,Q0,tilt)
    b=len(Y)-1
    g=len(Z)-1
    assert b==len(W)>0 and 0<=s<g and all(len(row)==g for row in W)
    assert 0==Y[0]==Z[0] and Z[-1]==S and Y[-1]*P%S==0
    assert all(y>x for v in (Y,Z) for x,y in zip(v,v[1:]))
    assert min(map(min,W))>=0
    n=Y[-1]*P//S+J
    hi=max(map(max,W))
    # Each lane reserves a guard bit for the signed difference of two sums.
    lanes=max(8,8*((4*P*hi).bit_length()//8+1))
    guard=1<<(lanes-1)
    assert 4*P*hi<guard
    bias=guard*((1<<(n*lanes))-1)//((1<<lanes)-1)
    need={A:([0]*n if plain else 0) for A,_,_ in classes}
    # Each wall row with positive overlap influences the cell envelope.
    rows=[[] for _ in range(n-J)]
    for i in range(b):
        for j in range(Y[i]*P//S,(Y[i+1]*P+S-1)//S):
            rows[j].append(i)
    assert all(rows)
    blocks=[(indices,len(list(group))) for indices,group in groupby(rows)]
    def encode(values,bound):
        assert min(values)>=0 and max(values)<=hi
        if plain:return [bound(values[i] for i in js) for js in rows]
        parts=(bound(values[i] for i in js).to_bytes(lanes//8,'little')*count
               for js,count in blocks)
        return int.from_bytes(b''.join(parts),'little')


    for reverse in (False,True):
        # Reflection exchanges the two center tests, reversing the displacement.
        bound,classes=profiles(c,S,R,Q0,-tilt if reverse else tilt)
        assert J==bound
        seq=tuple(((s-1-i) if reverse else (s+i))%g for i in range(2*g))
        knots=list(accumulate((Z[i+1]-Z[i] for i in seq),initial=0))
        assert knots[-1]==2*S
        def cells(lo,hi):
            assert 0<=lo<hi<=knots[-1]
            return bisect_right(knots,lo)-1,bisect_left(knots,hi)
        groups=set()
        for A,gains,losses in classes:
            gs=tuple(cells(*v) for v in gains)
            ls=tuple((cells(*x),cells(*y)) for x,y in losses)
            groups.add((A,gs,ls))
        # For contraction negate the row, turning a drop into a rise.
        sign=-1 if neg else 1
        U=[[sign*row[v] for v in seq] for row in W]
        @lru_cache(None)
        def gain(v):
            x,X=v
            return encode([max(row)-max(row[x:X]) for row in U],min)
        @lru_cache(None)
        def loss(v):
            (x,X),(y,Y)=v
            return encode([max([0]+[row[j]-row[i] for i in range(x,X)
                                 for j in range(max(y,i+1),Y)]) for row in U],max)
        @lru_cache(maxsize=4096)
        def term(sgn,key,t):
            value=loss(key) if sgn>0 else gain(key)
            return value>>(lanes*t) if t>=0 else value<<(-lanes*t)
        for A,gs,ls in groups:
            if not any(loss(v) for v in ls):continue
            for orient in (0,1):
                if plain:
                    total=[0]*n
                    def add(sgn,v,t):
                        for i in range(max(0,-t),min(n,len(v)-t)):
                            total[i]+=sgn*v[i+t]
                    for t,key in enumerate(ls):
                        add(1,loss(key),A+t if orient else -1-t)
                    for t,key in enumerate(gs):
                        add(-1,gain(key),A-1-t if orient else t)
                    for i,d in enumerate(total):
                        if need[A][i]<d:need[A][i]=d
                else:
                    x=bias-need[A]
                    for t,key in enumerate(ls):
                        x+=term(1,key,A+t if orient else -1-t)
                    for t,key in enumerate(gs):
                        x-=term(-1,key,A-1-t if orient else t)
                    # In every lane, add the positive part of demand minus need.
                    mask=x&bias
                    need[A]+=x&(mask-(mask>>(lanes-1)))

    if not plain:
        z=lanes//8
        for A,v in need.items():
            data=memoryview(v.to_bytes(n*z,'little'))
            need[A]=[int.from_bytes(data[z*i:z*(i+1)],'little') for i in range(n)]
    # Prefix differences are the extra nonnegative densities.
    g=[0]*(n+1)
    for i in range(n):
        g[i+1]=max(g[i],g[i+1])
        for A,val in need.items():
            j=min(n,i+A)
            g[j]=max(g[j],g[i]+val[i])
    assert all(g[i]<=g[i+1] for i in range(n))
    for A,val in need.items():
        assert all(g[min(n,i+A)]-g[i]>=u for i,u in enumerate(val))
    return Q(g[-1],P*D)

def cost(W,c,s,plain=False):
    """Mesh-16 variant, with finer angular and offset bins."""
    assert len(W)==116 and all(len(row)==16 for row in W)
    return windows(W,list(range(117)),list(range(17)),16,10**10,c,s,False,24,64,plain)

def profile(w,s,c,neg,plain=False,arm=0):
    """Nonuniform variant for the generic periodic fields."""
    b=w.start
    assert w.trim and w.Z[b]==w.m*w.S
    W=[row[b:b+w.step] for row in w.a[:b]]
    Z=[z-w.Z[b] for z in w.Z[b:b+w.step+1]]
    return windows(W,w.Z[:b+1],Z,w.S,w.D,c,s,neg,16,48,plain,Q(arm,4))

@lru_cache(maxsize=256)
def offset(w,c,s,neg,arm=0):
    _,M,m=phase_period.variation(w)
    G=profile(w,s,c,neg,arm=arm)
    E=m-G if neg else M+G
    return 2*(w.alpha-2*w.m)+4*(E+padcut.pad(w)*(w.uniform-1))

def decode(A):
    """Return cap numerator, knot index and signed threshold offset in quarters."""
    assert type(A) is int and START<=A<START+768
    block,t=divmod(A-START,256)
    i,s=divmod(t,32)
    c=CAPS[i]
    if block==0:return c,s,0
    wide,s=divmod(s,16)
    assert not wide or c<=16
    return c,s,(1+wide)*(1 if block==1 else -1)

def joined_mass(w,k,d,A):
    """Verification entry point for markers 2305 through 3072."""
    assert all(type(x) is int for x in (k,d,A)) and w.trim
    c,s,arm=decode(A)
    n=multi.count(w,k,s)
    x=Q(d,w.S)
    assert 0<abs(x)<=min(Q(1,8),Q(c*n,1024))
    assert k+w.alpha+x-2*w.m>2*padcut.PAD
    return padcut.joined_mass(w,k,0,1000)+x*(2*k+offset(w,c,s,d<0,arm)+x)

def improve(w,table):
    """Optional search using previous phase choices as seeds."""
    out=table.copy()
    for n,(side,d,A) in table.items():
        if 1129<=A<=1896:A-=1000
        if 2049<=A<=2304:A-=1408
        if not 129<=A<=896:continue
        if A<=640:
            j,s=divmod(A-129,128)
            i=CAPS.index(phase_period.CAPS[j])
        else:i,s=divmod(A-641,32)
        if s>=32:continue
        k=math.isqrt(n)
        assert k+w.alpha+Q(d,w.S)==side
        cap=CAPS[i]
        h=min(w.S//8,cap*multi.count(w,k,s)*w.S//1024)
        M=padcut.joined_mass(w,k,0,1000)
        y=2*k+offset(w,cap,s,d<0)
        e=phase_period.solve(y,n-M,w.S,h,d<0)
        if e and e>d:
            B=START+32*i+s
            assert joined_mass(w,k,e,B)<n
            out[n]=side+Q(e-d,w.S),e,B
    return out

@lru_cache(None)
def version():
    """Discovery cache fingerprint. The verifier needs no cache files."""
    import hashlib
    digest=hashlib.sha256()
    for path in (Path(__file__),ROOT/'large_end/padcut.py',
                 ROOT/'frontier/wedge/multi.py',ROOT/'frontier/wedge/signed.py',
                 ROOT/'frontier/wedge/phase_period.py',ROOT/'frontier/wedge/strip_lemma.py'):
        digest.update(path.read_bytes())
    return digest.hexdigest()

def proposals(w):
    """Candidate records for the search only, keyed by witness and source hash."""
    import json
    path=Path(__file__).resolve().parent/'proposals-v2'/(w.sha+'.json')
    if not path.is_file():return {}
    packet=json.loads(path.read_text())
    if packet['version']!=version() or packet['sha']!=w.sha:return {}
    out={}
    for n,d,A in packet['choices']:
        assert all(type(i) is int for i in (n,d,A))
        k=math.isqrt(n)
        assert k>=w.k0 and 0<abs(d)*8<=w.S and START<=A<START+768
        out[n]=(k+w.alpha+Q(d,w.S),d,A)
    return out
