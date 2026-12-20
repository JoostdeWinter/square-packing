"""Cross-check the decimal tables. Cited lower bounds are inputs, not verified here."""
import csv
from fractions import Fraction as Q
from pathlib import Path
import contraction
root=Path(__file__).resolve().parent
def get(path):
    with (root/path).open(encoding='ascii') as f:
        return list(csv.DictReader(f))

def verify():
    sources={int(r['n']):(r['side'],'area') for r in get('area/bounds.csv')}
    sources.update({k*k-d:(L,'contraction') for k,d,w,b,L,x in contraction.cases})
    sources[316]=('17.975','line')
    rows=get('bounds.csv')
    assert [int(r['n']) for r in rows]==sorted(sources) and len(rows)==14
    for r in rows:
        k,d,n=[int(r[v]) for v in ('k','d','n')]
        assert k*k-d==n and d in (8,9) and 0<n<1000
        assert r['relation']=='>' and (r['side'],r['method'])==sources[n]
        L,old,public=map(Q,(r['side'],r['previous_known_endpoint'],r['public_endpoint']))
        assert L>old>=public and L*L-n==Q(r['area_minus_n'])
        assert L-old==Q(r['gain_vs_previous']) and L-public==Q(r['gain_vs_public'])
        if n==112:assert L*L-n>Q(25,4)
        if n==188:assert L*L-n>Q(20,3)
    print('PASS 14 endpoints, gains and empty areas')
    ev=get('eight.csv')
    assert [int(r['k']) for r in ev]==list(range(10,32))
    ratios=[]
    for r in ev:
        k,n,L=int(r['k']),int(r['n']),Q(r['endpoint'])
        assert n==k*k-8 and r['relation'] in ('>','>=')
        if n in sources:
            assert r['source']=='this work' and Q(sources[n][0])==L
        else:
            assert r['source']==('#1325' if k==10 else '#1330')
        c=k*(k-L)
        assert c==Q(r['k_times_shrink'])<Q(19,20)
        assert L**2-n==Q(r['area_minus_n'])>Q(61,10)
        if k>=29:assert L**2-n>Q(49,8)
        if k>=31:assert L**2-n>Q(25,4)
        ratios.append((c,k))
    assert max(ratios)==(Q('0.946'),22)
    print('PASS 10 <= k <= 31. Largest k(k-L) = 0.946 at k=22, using the cited premises.')
    assert sum(r['source']=='this work' for r in ev)==8
    print('For k >= 32 run contraction.py and read Sections 2 through 8.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Turn on assertions')
    verify()
