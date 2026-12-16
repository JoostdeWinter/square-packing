"""Supplemental audit of periodic-grid compression, joins and geometric envelopes.

Use Python 3.10+ without -O. This does not prove finite-board pose coverage.
"""
import argparse, bisect, csv, math, sys
from collections import Counter
from fractions import Fraction as F
from functools import cache
from pathlib import Path

if not __debug__:
    raise SystemExit('Enable assertions')
sys.dont_write_bytecode = True
p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
root = p.parse_args().root.resolve()
sys.path[:0] = [str(root/d) for d in ('.','large','large_end','frontier/wedge')]
from cert import Witness
import join, padcut, phase_period, strip_lemma
from frontier.polish import net
from frontier.strict import windows
PAD = F(1414214, 10**6)
assert PAD**2 > 2
stats = Counter()

def compressed(w):
    # Recover the represented density by a two-dimensional finite difference.
    N = w.N
    index = {F(z,w.S):i for i,z in enumerate(w.Z)}
    d = [[0]*(N+1) for _ in range(N+1)]
    for (x,y,X,Y),mass in w.rows():
        a,b,c,e = (index[t] for t in (x,y,X,Y))
        v = mass*w.D/((X-x)*(Y-y))
        assert v > 0 and v.denominator == 1
        v = int(v)
        d[a][b] += v
        d[c][e] += v
        d[a][e] -= v
        d[c][b] -= v
    end = w.L/2 + F(3,4)
    for i in range(N):
        for j in range(N):
            if i: d[i][j] += d[i-1][j]
            if j: d[i][j] += d[i][j-1]
            if i and j: d[i][j] -= d[i-1][j-1]
            assert 0 <= d[i][j] <= w.a[i][j]
            if max(w.Z[i],w.Z[j]) < end*w.S:
                assert d[i][j] == w.a[i][j]
    # Test periodicity against the first copy including the partial final copy.
    b = w.start
    for i in range(b,N-b):
        t = b + (i-b)%w.step
        assert (w.Z[i]-w.Z[t])%w.S == 0 and w.w[i] == w.w[t]
        assert w.a[i] == w.a[t]
    stats['compressed boards'] += 1

@cache
def witness(path):
    return Witness(path)

def check_cut(w):
    # Integrate the wall minimum minus one as a sum of squared positive parts.
    H = padcut.pad(w)
    e = w.uniform - 1
    assert 1 <= H <= PAD and e >= 0
    if 4*H*H > 5:
        A,B,C = 0,2*H*e,(H*H-1)*e
    else:
        A = F(13,40)*e
        B,C = 2*H*A,(H*H-1)*A
    old = 1
    b = w.start
    for i in reversed(range(b)):
        a = w.m-F(w.Z[i+1],w.S)
        z = min(PAD-H,w.m-F(w.Z[i],w.S))
        if a >= z: break
        m = F(min(w.a[i][b:b+w.step]),w.D)
        q,old = m-old,m
        A,B,C = A+q,B-2*q*a,C+q*a*a
        for u in (a,z):
            assert A*u*u+B*u+C >= 0
        if A>0 and 2*a*A < -B < 2*z*A:
            assert 4*A*C >= B*B
    stats['wall pads'] += 1

def overlap(w,k,d,A):
    # Integrate the max-join as four corners, four periodic walls and one core.
    S = w.S
    L = w.V + (k-w.k0)*S
    m = w.m*S
    b = w.start
    B = A + int(PAD*S)
    assert w.trim and B-A == PAD*S and m+max(0,d) <= A < B <= L-m+min(0,d)
    core = L+d-2*m
    assert core >= 2*PAD*S
    z = w.Z[b:b+w.step]
    cuts = {m,A,B,L+d-m}
    for off in (0,d):
        for t in z:
            x = m+(t+off-m)%S
            cuts.update(range(x,L+d-m,S))
    corners = sum(w.a[i][j]*w.w[i]*w.w[j] for i in range(b) for j in range(b))
    wall = 0
    order = sorted(cuts)
    for x,y in zip(order,order[1:]):
        index = []
        for off in ([0] if y<=A else [d] if x>=B else [0,d]):
            r = m + (x-off-m)%S
            j = b+bisect.bisect_right(z,r)-1
            assert w.Z[j] <= r < r+y-x <= w.Z[j+1]
            index.append(j)
        wall += (y-x)*sum(w.w[i]*max(w.a[i][j] for j in index) for i in range(b))
    mass = F(4*(wall+corners),S*S*w.D) + F(core,S)**2*w.uniform
    mass -= (F(core,S)-2*PAD)**2*(w.uniform-1)
    assert mass == join.joined_mass(w,k,d,A)
    stats['overlap integrals'] += 1
    return mass

@cache
def height(cap,arm,P,pairs,Z=0):
    # Check that a single pair simultaneously covers wedge height and reach
    # on each of 2048 slope intervals. Z=0 omits the phase reach condition.
    R = 2048
    for i in range(R):
        u = i+1 if i<R//2 else i
        h = (4+arm)*256*P*u*(R-u)
        for z,j in pairs:
            t = 2*j*1024*R-cap*P*(i+1)
            if t<0 or t*t*(R*R+i*i)<h*h: continue
            t = 2*z*1024*R*R-Z*cap*(R*R+(i+1)**2)
            if t>=0 and t*t >= (1024*Z*(R-i))**2*(R*R+i*i): break
        else:
            raise ValueError(('angular bound',cap,arm,i))
    stats['slope checks'] += R

@cache
def ranges(method,cap,arm,S):
    # Compare every range emitted by the proof to higher precision integer
    # enclosures. Distances are measured in units 1/T on a common lattice.
    R,Q,P,U = 16,48,128,10**10
    E = math.lcm(8*R*U,2048,Q,P*R,S)
    T = E*R*R
    C = cap*(T//1024)
    full = method=='windows'
    assert (F(4,5)-F(cap,2048))**2 > (1+F(arm,4)**2)/2
    assert 2*abs(arm)*256+3*cap < 2048
    if full:
        J,groups = windows.profiles(cap,S,R,Q,F(arm,4))
    else:
        A,J,groups = net.bands(cap,S)
        assert 2*(J+P//2)**2 < P**2 and A >= P//2
    height(cap,arm,P,((0,J),))
    assert 5*J < P
    def encloses(bounds,lo,hi):
        a,b = bounds
        assert 0<=a<b and a*(T//S)<=max(0,lo) and b*(T//S)>=hi
    it = iter(groups)
    for i in range(R):
        a,b = R*R+i*i,R*R+(i+1)**2
        inv = math.isqrt(U*U*R*R//a)+1
        tau = (4+arm)*(R-i)*inv*(E//(8*R*U)) + cap*(E//2048)
        assert 0 < tau < E
        L = math.isqrt(a*U*U//(R*R))*(T//U)
        H = (math.isqrt(b*U*U//(R*R))+1)*(T//U)
        for j in range((tau*Q+E-1)//E):
            x,y = j*(E//Q),min(tau,(j+1)*(E//Q))
            if full: A,gain,loss = next(it)
            else: gain,loss = next(it)
            assert (A*(T//P))**2+C*C<=T*T or A*(T//P)+(i+1)*(C//R)<=L
            assert len(gain)==(A if full else P//2) and 2*(A+2*J)<5*P
            for t,g in enumerate(gain):
                lo,hi = a*x+i*t*(T//(P*R)), b*y+(i+1)*(t+1)*(T//(P*R))
                if full:
                    lo = min(lo,(L-(t+1)*(T//P))*R//(i+1))
                    if i: hi = min(hi,-((t*(T//P)-H)*R//i))
                encloses(g,lo-C,hi)
            assert len(loss)<=J
            assert len(loss)==J or len(loss)*R*E >= (i+1)*y*P
            for t,(left,right) in enumerate(loss):
                lo = t*R*(T//P)//(i+1)
                hi = y*R*R
                if i: hi = min(hi,-(-(t+1)*R*(T//P)//i))
                encloses(left,lo-C,hi)
                encloses(right,a*x-(i+1)*(t+1)*(T//(P*R))-C,b*y-i*t*(T//(P*R)))
            stats['interval enclosures'] += len(gain)+2*len(loss)
    assert next(it,None) is None

def locations(w,k,d,cap,phase,multiple):
    # Enumerate admissible old seams instead of computing their count by division.
    # Work in grid units and apply changes from right to left.
    L = (k-w.k0)*w.S+w.V
    guard = (w.m+1)*w.S
    if phase is None:
        seams = [F(L,2)]
    else:
        assert 0 <= phase < w.step
        x = w.Z[w.start+phase]
        seams = [c for c in range(x,L,w.S) if guard<=c<=L-guard]
        assert seams
        if not multiple:
            seams = [min(seams,key=lambda c:(abs(2*c-L),-c))]
    delta = F(d,len(seams))
    assert abs(delta)*1024 <= cap*w.S
    previous = L
    for c in reversed(seams):
        assert guard <= c <= L-guard
        assert 5*(previous-c) > 4*w.S
        previous = c+min(delta,0)
        L += delta
    assert L == (k-w.k0)*w.S+w.V+d
    stats['signed rows'] += 1

def check():
    fields = {p.stem:p for d in ('large','large_end','frontier/fam') for p in (root/d/'fields').glob('*.txt')}
    seen = set()
    padded = set()
    for table in ('best','standalone','economy'):
        with (root/(table+'.csv')).open() as f:
            for row in csv.DictReader(f):
                if not row['proof'].startswith('period/'): continue
                name = row['proof'].split('/')[1]
                w = witness(fields[name])
                if name not in seen:
                    compressed(w)
                    seen.add(name)
                k,d,A = (int(row[s]) for s in ('k','d','A'))
                assert k>=w.k0 and k+w.alpha+F(d,w.S)==F(row['side'])+int(row['border'])
                stats['periodic rows'] += 1
                if A>3072:
                    assert overlap(w,k,d,A)<int(row['source'])
                    continue
                if A>=1000 and name not in padded:
                    check_cut(w)
                    padded.add(name)
                if 1000<=A<=1896: A -= 1000
                if A==0:
                    assert d==0
                    continue
                assert w.trim and 0<8*abs(d)<=w.S
                if A<=128:
                    locations(w,k,d,A,None,False)
                    j,a = strip_lemma.width(A)
                    height(A,0,1024,((0,j),))
                    assert a*a+A*A<=1024**2
                    continue
                arm = 0
                if A<=640:
                    cap = (4,16,64,128)[(A-129)//128]
                    phase = (A-129)%128
                else:
                    base = 641 if A<=896 else 2049+256*((A-2049)//256)
                    assert base>=2049 or A<=896
                    cap = 1<<((A-base)//32)
                    phase = (A-base)%32
                    if base>=2561:
                        arm,phase = 1+phase//16,phase%16
                locations(w,k,d,cap,phase,A>640)
                if A<=896:
                    a,j,z = phase_period.classes(cap)
                    height(cap,0,1024,tuple(z.items()),64)
                    assert a*a+cap*cap<=1024**2 and 5*j<1024
                else:
                    for steer in {arm,-arm}:
                        ranges('net' if A<=2304 else 'windows',cap,steer,w.S)
    assert seen
    print('PASS',dict(stats))

if __name__=='__main__':
    check()
