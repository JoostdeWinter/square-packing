"""Signed parallel strips with full-crossing gains on nonuniform grids.

See NET.md. Input is cert.Witness. All proof decisions use exact arithmetic.
"""
from pathlib import Path
from fractions import Fraction as Q
from itertools import accumulate, groupby
from functools import lru_cache
from bisect import bisect_left,bisect_right
import sys, math
ROOT=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(ROOT/'large_end'),str(ROOT/'frontier/wedge')]
import multi,phase_period,padcut
if not __debug__: raise SystemExit('Enable assertions.')
P=128
R=16
Q0=48
START=2049
CAPS=multi.CAPS

@lru_cache(maxsize=32)
def bands(c,S):
    """Bounds in old knot units for the gain and loss above and below p."""
    def band(lo,hi):
        assert hi>lo and hi>0
        return max(0,math.floor(lo*S)),math.ceil(hi*S)
    C = Q(c, 1024)
    A = math.isqrt(int(P**2*(1-C*C)))
    J = math.ceil(Q(phase_period.classes(c)[1]*P, 1024))
    assert 1 <= c <= 128 and Q(A, P) >= Q(1, 2) and Q(J, P) < Q(1, 5)
    assert Q(J, P)+Q(4, 5) < 1 and Q(A, P)**2+C*C <= 1
    assert 2*(J+P//2)**2 < P**2 and 2*(A+2*J) < 5*P
    classes = []
    for i in range(R):
        r, s = Q(i, R), Q(i+1, R)
        hi = Q(math.isqrt(10**12*R*R//(R*R+i*i))+1, 10**6)
        assert hi*hi*(1+r*r) >= 1
        tau = (1-r)*hi/2 + C/2
        assert tau < 1
        for j in range(Q0):
            x, y = Q(j, Q0), min(Q(j+1, Q0), tau)
            if x >= y:
                continue
            a, b = (1+r*r)*x, (1+s*s)*y
            gains = []
            for t in range(P//2):
                gains.append(band(a+r*t/P-C, b+s*(t+1)/P))
            losses = []
            for t in range(J):
                if Q(t, P) >= s*y:
                    break
                X = band(t/(s*P)-C, min(y, (t+1)/(P*r) if r else y))
                Y = band(a-s*(t+1)/P-C, b-r*t/P)
                losses.append((X,Y))
            classes.append((gains, losses))
    return A, J, classes


def geometry(w,s,c,reverse):
    """Locate all cells meeting the interior of each range."""
    b,g=w.start,w.step
    assert w.trim and g>0 and 0<=s<g and w.Z[b+g]-w.Z[b]==w.S
    A,J,groups=bands(c,w.S)
    seq=tuple(b+((s-1-i) if reverse else (s+i))%g for i in range(2*g))
    knots=list(accumulate((w.w[i] for i in seq),initial=0))
    assert knots[-1]==2*w.S and min(w.w[i] for i in seq)>0
    def cells(lo,hi):
        assert 0<=lo<hi<=knots[-1]
        return bisect_right(knots,lo)-1,bisect_left(knots,hi)
    results=set()
    for gains,losses in groups:
        gs=tuple(cells(*v) for v in gains)
        ls=tuple((cells(*x),cells(*y)) for x,y in losses)
        results.add((gs,ls))
    return A,J,seq,results

def profile(w,s,c,neg,plain=False):
    """The extra mass at one end per unit seam width, before trimming."""
    b=w.start
    A,J,_=bands(c,w.S)
    n=w.m*P+J
    hi=max(max(row[b:b+w.step]) for row in w.a[:b])
    # Each lane reserves a guard bit for the signed difference of two sums.
    lanes=max(8,8*((2*P*hi).bit_length()//8+1))
    guard=1<<(lanes-1)
    assert P*2*hi<guard
    bias=guard*((1<<(n*lanes))-1)//((1<<lanes)-1)
    need=[0]*n if plain else 0
    # Each wall row with positive overlap influences the cell envelope.
    rows=[[] for _ in range(w.m*P)]
    for i in range(b):
        for j in range(w.Z[i]*P//w.S,(w.Z[i+1]*P+w.S-1)//w.S):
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
        _,_,seq,groups=geometry(w,s,c,reverse)
        # For contraction negate the row, turning a drop into a rise.
        sign=-1 if neg else 1
        U=[[sign*row[v] for v in seq] for row in w.a[:b]]
        @lru_cache(None)
        def gain(v):
            x,X=v
            return encode([max(row)-max(row[x:X]) for row in U],min)
        @lru_cache(None)
        def loss(v):
            (x,X),(y,Y)=v
            return encode([max([0]+[row[j]-row[i] for i in range(x,X)
                                 for j in range(max(y,i+1),Y)]) for row in U],max)
        @lru_cache(None)
        def term(sgn,key,t):
            value=loss(key) if sgn>0 else gain(key)
            return value>>(lanes*t) if t>=0 else value<<(-lanes*t)
        for gs,ls in groups:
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
                        if need[i]<d:need[i]=d
                else:
                    x=bias-need
                    for t,key in enumerate(ls):
                        x+=term(1,key,A+t if orient else -1-t)
                    for t,key in enumerate(gs):
                        x-=term(-1,key,A-1-t if orient else t)
                    # In every lane, add the positive part of demand minus need.
                    mask=x&bias
                    need+=x&(mask-(mask>>(lanes-1)))
    if not plain:
        z=lanes//8
        data=memoryview(need.to_bytes(z*n,'little'))
        need=[int.from_bytes(data[z*i:z*(i+1)],'little') for i in range(n)]
    # Cover every window, then check the final profile again.
    h=[0]*n
    mass=0
    for i,u in enumerate(need):
        if i:mass-=h[i-1]
        if mass<u:
            h[min(n-1,i+A-1)]+=u-mass
            mass=u
    g=list(accumulate(h,initial=0))
    assert min(h)>=0 and all(g[min(n,i+A)]-g[i]>=u for i,u in enumerate(need))
    return Q(g[-1],P*w.D)

@lru_cache(maxsize=256)
def offset(w,c,s,neg):
    _,M,m=phase_period.variation(w)
    G=profile(w,s,c,neg)
    E=m-G if neg else M+G
    return 2*(w.alpha-2*w.m)+4*(E+padcut.pad(w)*(w.uniform-1))

def joined_mass(w,k,d,A):
    """Verification entry point for markers 2049 through 2304."""
    assert all(type(x) is int for x in (k,d,A))
    i,s=divmod(A-START,32)
    assert 0<=i<len(CAPS) and w.trim
    c=CAPS[i]
    n=multi.count(w,k,s)
    x=Q(d,w.S)
    assert 0<abs(x)<=min(Q(1,8),Q(c*n,1024))
    assert k+w.alpha+x-2*w.m>2*padcut.PAD
    return padcut.joined_mass(w,k,0,1000)+x*(2*k+offset(w,c,s,d<0)+x)

def improve(w,table):
    """Optional search using previous phase choices as seeds."""
    out=table.copy()
    for n,(side,d,A) in table.items():
        if 1129<=A<=1896:A-=1000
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
    path=Path(__file__).resolve().parent/'proposals'/(w.sha+'.json')
    if not path.is_file():return {}
    packet=json.loads(path.read_text())
    if packet['version']!=version() or packet['sha']!=w.sha:return {}
    out={}
    for n,d,A in packet['choices']:
        assert all(type(i) is int for i in (n,d,A))
        k=math.isqrt(n)
        assert k>=w.k0 and 0<abs(d)*8<=w.S and START<=A<START+32*len(CAPS)
        out[n]=(k+w.alpha+Q(d,w.S),d,A)
    return out
