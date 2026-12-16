"""Arithmetic for the central strip joining lemma in README.md. Python 3.10+."""
from pathlib import Path
import sys,math,csv,io,subprocess
from fractions import Fraction as Q
from strip_lemma import width,pad,P
ROOT=Path(__file__).resolve().parent
BASE=ROOT.parent/'periodic'
sys.path.insert(0,str(BASE))
sys.dont_write_bytecode=True
import audit as old
if not __debug__:raise SystemExit('Enable assertions')
TICK=10**12
D=10**10
CAPS=(6,8,12,16,24,32,48,64,96,128)
assert old.D==D and old.M==16 and old.H==116
M=old.M
T=Q(old.H,M)
def coeff(W,c):
    j,a=width(c)
    V=[max(r)-min(r) for r in W for _ in range(P//M)]
    h=pad(V,j,a)
    assert Q(len(h),P)==T+Q(j,P)<8
    # In a board of side at least 18.5 the central strip is clear of both end profiles.
    assert Q(37,4)-1>8 and Q(37,2)-16>Q(a+2*j,P)
    A=Q(sum(max(r) for r in W),M*D)+Q(sum(h),P*D)
    v=1-4*T+4*A
    assert v>0
    return v,j,a

def choose(s,k,gain,c):
    assert s>0
    lo,hi=0,c*TICK//P+1
    def valid(i):
        d=Q(i,TICK)
        return d<=Q(c,P) and (2*k+gain+d)*d<s
    while lo+1<hi:
        mid=(lo+hi)//2
        if valid(mid):lo=mid
        else:hi=mid
    assert lo>0 and valid(lo) and not valid(lo+1)
    return Q(lo,TICK)
def run(strong):
    C,W=old.read()
    b=2800000 if strong else 5600000
    base=4*(T*T-Q(sum(map(sum,C)),M*M*D))-Q(21,4)
    assert base==Q(429974120139,640000000000)
    mu=old.supplement()/(4*Q(old.B,D))
    assert 0<mu<70 and old.fits(0)
    S=base-4*Q(b,D)*mu
    smaller=base-4*Q(b,D)*70
    gains={c:coeff(W,c) for c in CAPS}
    for c,(v,j,a) in gains.items():
        print('strip cap',c,'wedge',j,'crossing',a,'linear constant',v,flush=True)
    slope,offset=(Q('3.371'),Q('115')) if strong else (Q('3.884'),Q('132.5'))
    t=slope*18+offset
    assert 1/t<=Q(6,P) and smaller*t>36+gains[6][0]+1/t
    assert slope*smaller>2 and t<4*18+131
    assert slope<4
    print('PASS uniform inequalities')
    records=[]
    for k in range(18,32):
        for r in range(9):
            n=k*k+k-5+r
            d,c=max((choose(S+r,k,v,c),c) for c,(v,j,a) in gains.items())
            v,j,a=gains[c]
            assert d>1/(slope*k+offset)>Q(1,4*k+131)
            mass=Q(k*k+k-5)-S+d*(2*k+v+d)
            assert mass<n
            records.append(dict(n=n,side=old.dec(k+Q(1,2)+d),k=k,j=r,cap=c,wedge=j,crossing=a,
                constant=v,mass=mass,slack=n-mass,beta=Q(b,D)))
    path=ROOT/('strong.csv' if strong else 'endpoints.csv')
    s=io.StringIO()
    w=csv.DictWriter(s,fieldnames=records[0].keys(),lineterminator='\n')
    w.writeheader()
    w.writerows(records)
    if path.exists():assert path.read_bytes()==s.getvalue().encode()
    else:path.write_bytes(s.getvalue().encode())
    print('PASS strip arithmetic',len(records),'strict endpoint checks',flush=True)
if __name__=='__main__':
    run('--strong' in sys.argv)
