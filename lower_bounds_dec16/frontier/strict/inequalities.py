"""Uniform and finite arithmetic for the corrected corner and directed wedge."""
from pathlib import Path
import csv,io,math,sys
from fractions import Fraction as Q
sys.dont_write_bytecode=True
import windows as directed
import phase as ph
if not __debug__:raise SystemExit('Enable assertions')
ROOT=Path(__file__).resolve().parent
from parameters import B, EXTRA as extra, TIP as tip, PATCH as patch
def arithmetic():
    C,W=ph.old.read()
    T=ph.T; M=ph.M; D=ph.D
    assert T==Q(116,16) and M==16 and D==10**10 and ph.old.TICK==10**12
    assert len(W)==116 and min(map(min,W))>=0
    for i,j,x in extra:
        assert 0<=i<j<116 or 0<=j<i<116
        assert x>0
        C[i][j]+=x; C[j][i]+=x
    assert tip>0 and patch==(Q(123,16),Q(123,16),Q(125,16),Q(125,16))
    beta=Q(B,D)
    assert B==60000 and beta>0
    base=4*(T*T-Q(sum(map(sum,C)),M*M*D)-tip)-Q(21,4)
    mu=ph.old.supplement()/(4*Q(ph.old.B,D))
    assert 0<mu<70 and ph.old.fits(0)
    S=base-4*beta*mu
    smaller=base-4*beta*70
    print('Slack',S,'conservative slack',smaller,flush=True)
    mt=Q(sum(max(r) for r in W),M*D)
    gains={}
    phase=8
    # Only this standalone arithmetic process uses the finer height mesh.
    # Clear the profiles before changing their denominator.
    directed.profiles.cache_clear()
    original_P=directed.P
    directed.P=256
    for c in (9,16,32,64,96):
        if c==9:
            best=directed.windows(W,list(range(117)),list(range(17)),16,D,
                                  c,phase,False,48,96,'--plain' in sys.argv)
        else:
            best=directed.cost(W,c,phase,plain='--plain' in sys.argv)
        directed.profiles.cache_clear()
        v=1-4*T+4*(mt+best)
        assert v>0
        gains[c]=v
        print('cap',c,'phase',phase,'cost',best,'constant',v,flush=True)
    directed.P=original_P
    slope,offset,cap=Q('3'),77,9
    t=slope*17+offset
    assert 1/t<=Q(cap,1024) and smaller*t>34+gains[cap]+1/t
    assert slope*smaller>2
    assert Q(1,16)<Q(4,5) and (Q(4,5)-Q(1,16))**2>Q(1,2)
    print('PASS uniform inequality')
    records=[]
    for k in range(17,32):
        L=k+Q(1,2)
        copies=k-16
        first=Q(35,4)
        assert min(first,L-first-copies+1)>=T+1
        assert ((first-T)*M)%M==phase
        for r in range(9):
            n=k*k+k-5+r
            d,c=max((ph.threshold(S+r,k,v,min(c*copies,128)),c) for c,v in gains.items())
            v=gains[c]
            assert 0<d<=Q(1,8) and d/copies<=Q(c,1024)
            mass=Q(k*k+k-5)-S+d*(2*k+v+d)
            assert mass<n and d>1/(slope*k+offset)
            records.append(dict(n=n,side=ph.old.dec(L+d),k=k,j=r,copies=copies,cap=c,first=first,constant=v,mass=mass,slack=n-mass))
    path=ROOT/'endpoints.csv'
    s=io.StringIO()
    wr=csv.DictWriter(s,fieldnames=records[0].keys(),lineterminator='\n')
    wr.writeheader();wr.writerows(records)
    if path.exists():assert path.read_bytes()==s.getvalue().encode()
    else:path.write_bytes(s.getvalue().encode())
    print('PASS directed arithmetic',len(records),'strict endpoints',flush=True)
if __name__=='__main__':arithmetic()
