"""Independent arithmetic and completeness check for the bundled v2 receipts.

For a new geometric replay run replay.py.
"""
from pathlib import Path
import csv
from collections import defaultdict
from fractions import Fraction
import quick

ROOT=Path(__file__).resolve().parent
M=1<<48


def schedule(n,total):
    # Reconstruct a proposed symmetric schedule from v1 maxima.
    old=defaultdict(int)
    for line in (ROOT/f'benchmark/fast/{n}.txt').read_text().splitlines():
        if line.startswith('D '):
            _,i,j,d,*rest=map(int,line.split()[1:])
            key=min(i,j),max(i,j)
            old[key]=max(old[key],d)
    used=sum((4 if i==j else 8)*v for (i,j),v in old.items())
    pairs=sum(1 if i==j else 2 for i,j in old)
    headroom=((n-total)*M-used)*19//20
    plus=(headroom*11//(200*pairs)) if pairs else 0
    common=(headroom-4*pairs*plus)//n
    table=(ROOT/f'allowances/{n}.txt').read_text().splitlines()
    p,bins=map(int,table.pop(0).split())
    assert p==common and 0<=p<M and bins==pairs==len(table)
    paid=0
    seen=set()
    for line in table:
        i,j,d=map(int,line.split())
        assert (i,j) not in seen and 0<=min(i,j)<=max(i,j)<32 and 0<d<M-p
        assert (min(i,j),max(i,j)) in old and old[min(i,j),max(i,j)]+plus==d
        seen.add((i,j))
        paid+=4*d
    assert seen=={(j,i) for i,j in seen}
    gap=n-total-Fraction(n*p+paid,M)
    assert gap>0
    return p,paid,gap


def receipt(path):
    lines=path.read_text().splitlines()
    assert len(lines)==85 and lines.pop()=='END 0 1'
    count=0
    leaves=0
    for j,line in enumerate(lines):
        idx,t,l,bound,splits,depth=map(int,line.split())
        assert idx==j and 0<l<=t and bound>=M and 0<=splits<=t and 0<=depth<=94
        count+=t
        leaves+=l
    return count,leaves


def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    ids=set()
    for family,expected in [('bounds',57),('prior',32)]:
        gaps=[]
        before=after=0
        with (ROOT/f'{family}.csv').open() as f:
            for row in csv.DictReader(f):
                n=int(row['n'])
                assert n not in ids
                ids.add(n)
                side,total=quick.grid(n)
                assert Fraction(row['mass'])==total and Fraction(row['side'])==side
                base,extras,gap=schedule(n,total)
                gaps.append((gap,n))
                size,leaves=receipt(ROOT/f'measurements/roots/{n}.txt')
                old=sum(int(l.split()[1]) for l in (ROOT/f'benchmark/fast/{n}.txt').read_text().splitlines()
                        if l[0].isdigit())
                if n in [426,628,731]:
                    print(f'{n}   visits {old} -> {size}   paid ticks {n*base+extras}   margin {float(gap):.12g}')
                before+=old
                after+=size
        assert len(gaps)==expected
        low,idx=min(gaps)
        print(f'{family}   {len(gaps)} schedules   {before} -> {after} visits   minimum margin {float(low):.12g} at {idx}')
    assert len(ids)==89
    print('PASS 89 exact budgets and 7476 archived v2 roots. Geometry is checked separately by replay.py.')


if __name__=='__main__':
    main()

