from fractions import Fraction as Q
import math
from itertools import accumulate
from functools import lru_cache
from pathlib import Path
import sys,io,csv
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'periodic'))
sys.dont_write_bytecode=True
import audit as old
if not __debug__:raise SystemExit('Enable assertions')
M=16
D=10**10
P=1024
R=2048
T=Q(116,16)
@lru_cache(None)
def classes(c):
    assert 0<c<=P//8 and R%2==0
    js={}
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
            v=2*P*R*R*z-M*c*(R*R+(i+1)**2)
            return v>=0 and v*v >= (P*M*(R-i))**2*(R*R+i*i)
        z=1
        while not far(z):z+=1
        assert far(z)
        js[z]=max(js.get(z,0),j)
    kept={z:j for z,j in js.items() if not any(w>z and t>=j for w,t in js.items())}
    assert all(any(w>=z and t>=j for w,t in kept.items()) for z,j in js.items())
    return kept
def rises(row,s,z,sign):
    v=[row[(s+i if sign>0 else s-1-i)%M] for i in range(z)]
    return max(v[i]-min(v[:i+1]) for i in range(len(v)))
def charge(W,s,c):
    a=math.isqrt(P*P-c*c)
    assert a*a+c*c<=P*P
    angles=classes(c)
    n=len(W)*P//M+max(angles.values())
    assert Q(n,P)<Q(37,5) and Q(a+2*max(angles.values()),P)<Q(5,2)
    need=[0]*n
    for z,j in angles.items():
        for sign in (-1,1):
            v=[rises(r,s,z,sign) for r in W]
            cumulative=list(accumulate((u for u in v for _ in range(P//M)),initial=0))
            C=[0]*j+cumulative+[cumulative[-1]]*(n+a+j+1)
            for i in range(n):
                need[i]=max(need[i],C[i+j]-C[i],C[i+a+2*j]-C[i+a+j])
    h=[0]*n
    mass=0
    for i,u in enumerate(need):
        last=min(n-1,i+a-1)
        if i:mass-=h[i-1]
        if mass<u:
            h[last]+=u-mass
            mass=u
    g=list(accumulate(h,initial=0))
    assert min(h)>=0 and all(g[min(n,i+a)]-g[i]>=u for i,u in enumerate(need))
    return Q(sum(h),P*D)
def threshold(slack,k,v,c):
    lo,hi=0,c*old.TICK//P+1
    def passes(z):
        d=Q(z,old.TICK)
        return d<=Q(c,P) and d*(2*k+v+d)<slack
    while lo+1<hi:
        mid=(lo+hi)//2
        if passes(mid):lo=mid
        else:hi=mid
    assert lo>0 and passes(lo) and not passes(lo+1)
    return Q(lo,old.TICK)
@lru_cache(None)
def optimize(W,c):
    # Reflection interchanges phases s and 16-s, including the two comparison branches.
    assert all(r==r[::-1] for r in W)
    options=[(charge(W,s,c),s) for s in range(M//2+1)]
    return min(options)
def run(strong=False):
    C,W=old.read()
    assert old.M==M and old.D==D and Q(len(W),M)==T
    beta=Q('0.00028' if strong else '0.00056')
    base=4*(T*T-Q(sum(map(sum,C)),M*M*D))-Q(21,4)
    assert base==Q(429974120139,640000000000)
    mu=old.supplement()/(4*Q(old.B,D))
    assert 0<mu<70 and old.fits(0)
    S=base-4*beta*mu
    smaller=base-4*beta*70
    mt=Q(sum(max(r) for r in W),M*D)
    gains={}
    phases={}
    for c in (6,7,8,12,16,24,32,48,64,96,128):
        best,s=optimize(tuple(tuple(r) for r in W),c)
        v=1-4*T+4*(mt+best)
        phases[c]=s
        assert v>0
        gains[c]=v
        print('cap',c,'phase',s,'classes',classes(c),'constant',v,flush=True)
    slope,offset,cap=(Q('3.371'),100,7) if strong else (Q('3.884'),115,6)
    t=slope*17+offset
    assert 1/t<=Q(cap,P) and smaller*t>34+gains[cap]+1/t
    assert slope*smaller>2 and t<4*17+114 and slope<4
    print('PASS uniform phase inequalities')
    records=[]
    assert (Q(4,5)-Q(1,16))**2>Q(1,2)
    for k in range(17,32):
        L=k+Q(1,2)
        for r in range(9):
            n=k*k+k-5+r
            d,c=max((threshold(S+r,k,v,c),c) for c,v in gains.items())
            v=gains[c]
            phase=phases[c]
            residue=T+Q(phase,M)
            seam=residue+math.floor(L/2-residue+Q(1,2))
            assert abs(seam-L/2)<=Q(1,2)
            assert min(seam,L-seam)>=Q(33,4)>Q(4,5)+Q(37,5)
            assert ((seam-T)*M)%M==phase
            mass=Q(k*k+k-5)-S+d*(2*k+v+d)
            assert mass<n and d>1/(slope*k+offset)>Q(1,4*k+114)
            records.append(dict(n=n,side=old.dec(L+d),k=k,j=r,cap=c,phase=phase,seam=seam,constant=v,mass=mass,slack=n-mass,beta=beta))
    path=ROOT/('phase-strong.csv' if strong else 'phase.csv')
    s=io.StringIO()
    w=csv.DictWriter(s,fieldnames=records[0].keys(),lineterminator='\n')
    w.writeheader()
    w.writerows(records)
    if path.exists():assert path.read_bytes()==s.getvalue().encode()
    else:path.write_bytes(s.getvalue().encode())
    print('PASS phase arithmetic',len(records),'strict endpoint checks',flush=True)
if __name__=='__main__':
    run('--strong' in sys.argv)
    if '--both' in sys.argv:run(True)
