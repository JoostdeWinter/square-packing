"""Independent arithmetic cross-check from the compressed coefficients and receipts.
This check does not solve the continuous placement problem. Use verify.py for that.
"""
import csv
import hashlib
from fractions import Fraction as F
from pathlib import Path

root = Path(__file__).resolve().parent
scale = 2**48

def read(name):
    with (root/name).open() as f:
        return list(csv.DictReader(f))

def grid(n):
    info, knots, values = (root/f'data/{n}.txt').read_text().splitlines()
    m, extent, count, units, divisor = map(int, info.split())
    x = [int(a) for a in knots.split()]
    v = [int(a) for a in values.split()]
    assert n == m and min(extent, units, divisor, count) > 0
    assert len(x)==count+1 and x[0]==0 and x[-1]==extent
    lengths = [b-a for a,b in zip(x,x[1:])]
    assert lengths==lengths[::-1] and min(lengths)>0
    # Merge reflected strips and count off-diagonal cells twice.
    w = [2*a for a in lengths[:count//2]]
    if count%2:
        w.append(lengths[count//2])
    assert sum(w)==extent and len(v)==len(w)*(len(w)+1)//2 and min(v)>=0
    coeff = iter(v)
    total = sum(next(coeff)*w[i]*w[j]*(1 if i==j else 2)
                for j in range(len(w)) for i in range(j+1))
    return F(extent,units), F(total, divisor*units*units)

def ledger(n):
    log=(root/f'logs/{n}.txt').read_text().splitlines()
    assert log.pop()=='END 0 1'
    seen, pairs, bins, leaves = [], {}, set(), 0
    for line in log:
        cols = line.split()
        if cols[0]!='D':
            seq, count, num, low, splits, depth=map(int,cols)
            assert seq==len(seen) and count>=num>0 and min(low,splits,depth)>=0
            seen.append(seq)
            leaves+=num
            continue
        seq,x,y,d,*rest=map(int,cols[1:])
        assert seq==seen[-1] and len(rest)==6 and 0<d<=scale
        bins.add((x,y))
        # One diagonal cell gives four possible reflected copies.
        # A pair of distinct cells gives eight, each charged the larger loss.
        key=tuple(sorted((x,y)))
        value=(4 if x==y else 8)*d
        pairs[key]=max(pairs.get(key,0),value)
    assert len(seen)==84
    return sum(pairs.values()), len(bins), leaves

def main():
    if not __debug__:
        raise SystemExit('Python assertions must be enabled.')
    for line in (root/'SHA256SUMS').read_text().splitlines():
        digest,path=line.split('  ',1)
        assert hashlib.sha256((root/path).read_bytes()).hexdigest()==digest, path
    new, old = read('bounds.csv'), read('prior.csv')
    known = {}
    for r in new+old:
        n = int(r['n'])
        assert n not in known
        side, mass = grid(n)
        d,b,t = ledger(n)
        assert (d,b,t)==tuple(int(r[key]) for key in ('debit_ticks','bins','leaves'))
        assert r['relation']=='>' and side==F(r['side'])
        assert mass==F(r['mass']) and n-mass-F(d,scale)==F(r['margin'])>0
        assert side-F(r['previous'])==F(r['gain'])>0 and F(r['previous'])>=F(r['public'])
        assert side**2-n==F(r['empty_area'])
        known[n]=side
    direct = {int(r['n']):F(r['side']) for r in new}
    earlier = {int(r['n']):F(r['side']) for r in old}
    for r in new:
        n=int(r['n'])
        assert F(r['previous']) >= max(v for j,v in earlier.items() if j<n)
    gains = read('improvements.csv')
    coverage = read('capacity.csv')
    assert [int(r['proof_n']) for r in coverage] == sorted(direct)
    affected=set()
    for r in coverage:
        n=int(r['proof_n'])
        limit=int(r['previous_capacity_limit'])
        assert limit>=n and int(r['improved_capacity_limit'])==n-1
        assert int(r['reduction'])==limit-n+1
        assert F(r['left_open']) < direct[n] == F(r['right_closed']) < F(r['previous_next_endpoint'])
        affected.update(range(n,limit+1))
    assert [int(r['n']) for r in gains] == sorted(affected)
    for r in gains:
        n,source = int(r['n']),int(r['proof_n'])
        a=F(r['side'])
        assert source<=n and a==direct[source]==max(L for j,L in direct.items() if j<=n)
        assert r['method']==('direct' if source==n else 'monotonicity')
        assert r['relation']=='>' and a-F(r['previous'])==F(r['gain'])>0
        assert a*a-n==F(r['empty_area'])
    print(len(gains),'improvements including',len(gains)-len(direct),'by monotonicity.')
    rows = read('intervals.csv')
    expected=[(k,n) for k in range(9,21) for n in range(k*k+1,(k+1)**2-6)]
    assert [(int(r['k']),int(r['n'])) for r in rows]==expected
    lines={351,352,353,391,392,432,433}
    for r,(k,n) in zip(rows,expected):
        a=F(r['side'])
        assert a>0 and a*a-n==F(r['empty_area'])>F(49,8)
        if k>=19:
            assert a*a-n>=F('6.12654081')
            if a*a-n==F('6.12654081'):
                assert r['relation']=='>'
        if k<18:
            assert r['source']=='#1325'
        elif n in lines:
            _,r0,m,d,*_=map(int,(root/f'lines/data/{n}/params').read_text().split())
            g=10**9 if r0<=10 else 997920000
            assert m==n and k+1-F(d,g)==a and r['relation']=='>'
        elif n in (354,393,434):
            assert a==k+1 and r['relation']=='='
        else:
            assert a==known[n] and r['relation']=='>'
    assert len(rows)==276 and len(old)==32
    print('Arithmetic and file integrity pass.',len(new),'new endpoints,',len(old),'prior,',len(rows),'interval entries.')
    print('Run verify.py for geometric coverage. The cited results remain external premises.')
if __name__=='__main__':
    main()
