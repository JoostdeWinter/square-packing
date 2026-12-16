"""A smaller central density on shortened boards. Requires the refit geometry.

With --audit, also reconstruct the original integer measures and their joins.
With --family, check an additional inequality against the entire best ledger.
"""
import argparse
import csv
from fractions import Fraction
from pathlib import Path

if not __debug__:
    raise SystemExit("Enable assertions")
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SOURCE = ROOT / 'analytical/eighteen'
G = 10**9
T = 999970000
R = 1414213563
P = 58 * G // 10
B = 1588349580
A = 187000000
LOW, HIGH = 16000000, 180000000
HEADER = ['n', 'lower', 'k', 'shift_1e9', 'margin_1e18']


def lines(k):
    return 207174271716 + 23200002328 * (k - 15)


def terms(k):
    patch = k*G - 2*P
    constant = lines(k)*G + patch**2
    slope = 2*patch + 4*(B-A)
    # The gain in the margin increases with the shift on this interval.
    assert patch - 2*R > HIGH
    assert (slope - 2*HIGH)*G > 2*(G-T)*(patch-2*R)
    return patch-2*R, constant, slope


def improved():
    """All mass margins inside the bisection are in units of 1/G^3."""
    assert (R-1)**2 < 2*G**2 < R**2 and 0 < T < G
    prior = {}
    with (SOURCE/'refit.csv').open(newline='') as f:
        reader = csv.DictReader(f)
        assert reader.fieldnames == HEADER
        for row in reader:
            n, k, d = (int(row[j]) for j in ('n','k','shift_1e9'))
            assert 16 <= k <= 31 and LOW < d <= HIGH and n not in prior
            assert Fraction(row['lower'])*G == k*G-d
            inner, constant, slope = terms(k)
            assert n*T*G - constant + d*(slope-d) == int(row['margin_1e18']) > 0
            prior[n] = d
    result = []
    for k in range(16,32):
        inner, constant, slope = terms(k)
        for n in range(k*k-7, (k-1)**2, -1):
            def margin(d):
                return (n*T*G - constant + d*(slope-d))*G + (G-T)*(inner-d)**2
            if margin(HIGH) <= 0:
                break
            lo, hi = LOW, HIGH
            while hi-lo > 1:
                mid = (lo+hi)//2
                if margin(mid) > 0:
                    hi = mid
                else:
                    lo = mid
            assert LOW < hi < prior[n] and (lo == LOW or margin(lo) <= 0)
            # The table stores the margin rounded down to 1/G^2.
            surplus = margin(hi)//G
            assert surplus > 0
            unit, tail = divmod(k*G-hi,G)
            result.append((n, f'{unit}.{tail:09d}', k, hi, surplus))
    assert {r[0] for r in result} == set(prior) and len(result) == 80
    return sorted(result)


def family():
    """Use only after the bounds in best.csv have been verified."""
    with (ROOT/'best.csv').open(newline='') as f:
        ledger = {int(r['n']):Fraction(r['side']) for r in csv.DictReader(f)}
    gains = []
    for k in range(10,33):
        for n in range((k-1)**2+1, min(k*k-7,1000)+1):
            j = k*k-n
            target = k - Fraction(4*j-25,8*(k-9))
            assert ledger[n] > target, n
            gains.append((ledger[n]-target,n))
    gap,n = min(gains)
    print('PASS finite inequality on',len(gains),'ledger rows. Smallest margin',gap,'at n',n)


def audit():
    """Independently reconstruct the underlying arrays and all axis charges."""
    import hashlib, itertools, re, sys
    raw = (SOURCE/'FundedData.lean').read_bytes()
    assert hashlib.sha256(raw).hexdigest() == '3b253964687e9abe2e8d7640263b278ee6fbf7f2d25acdbc24bbd7803b346470'
    numbers = re.findall(r'List ℕ := \[([\d,\s]+)\]',raw.decode())
    assert len(numbers) == 72
    codes = [int(w) for part in numbers for w in part.split(',')]
    assert len(codes) == 4549
    diffs = [[0]*141 for _ in range(141)]
    for code in codes:
        p, l, length = ((code//141**i)%141 for i in range(3))
        w = code//141**3
        assert w > 0 and 0 < length <= 140-l
        for y,x in {(p,l), (140-p,l), (p,140-l-length), (140-p,140-l-length)}:
            diffs[y][x] += w
            diffs[y][x+length] -= w
    ref = [list(itertools.accumulate(r)) for r in diffs]
    assert all(r.pop()==0 for r in ref)
    assert sum(map(sum,ref)) == 92046836362
    # Compare with the actual input generation of both geometry implementations.
    sys.path.insert(0,str(SOURCE))
    import verify, refit
    assert verify.decode() == ref
    seam = {}
    for line in (SOURCE/'seam12.txt').read_text().splitlines():
        i,j,w = map(int,line.split())
        assert (i,j) not in seam and 0 <= w <= G
        seam[i,j] = w
    corner = [list(map(int,r.split())) for r in (SOURCE/'refit.txt').read_text().splitlines()]
    assert len(corner)==68 and all(len(r)==68 for r in corner)

    def board(k,change):
        m = 10*k
        # Fold the outer 6 units. Inside, use just one period on the near side.
        def index(i, is_column):
            d = min(i, m-i-is_column)
            if d + is_column <= 60:
                return d
            return (60 + i%10) if is_column or i%10 else 70
        cols = [index(j,1) for j in range(m)]
        out = [[ref[index(i,0)][j] for j in cols] for i in range(m+1)]
        if change or k==12:
            updates = seam if k==12 else {(i,j):v for i,r in enumerate(corner) for j,v in enumerate(r)}
            for (i,j),w in updates.items():
                assert 0 <= w <= G
                if change and max(i,j)>=60:
                    assert out[i][j] <= w
                for p in {i,m-i}:
                    out[p][j] = out[p][m-1-j] = w
        assert out == out[::-1] and all(r==r[::-1] for r in out)
        return out

    def axes(grid,k):
        # The mass at any center in a tenth-cell is at least the bilinear
        # interpolation of the four values including only common lines.
        q = 5*k
        hor = [[0]*(q+2)]
        for r in grid[:q+5]:
            pref = list(itertools.accumulate(r,initial=0))
            hor.append([x+y for x,y in zip(hor[-1],[0]*5+[pref[c+5]-pref[c-5] for c in range(5,q+1)])])
        over = [max(0,min(c+5,10*k-58)-max(c-5,58)) for c in range(q+1)]
        least = 2*G
        for i in range(5,q):
            for j in range(5,q):
                for x in (i,i+1):
                    for y in (j,j+1):
                        val = hor[j+6][x]-hor[j-4][x]+hor[i+6][y]-hor[i-4][y]
                        least = min(least,val+over[x]*over[y]*(G//100))
        assert least >= T, (k,least)
        return least

    boards = {}
    margins = []
    for k in range(12,32):
        grid = board(k,False)
        assert grid == (verify.seam12(ref) if k==12 else verify.make(ref,k))
        if k in (12,13,15):
            boards[k] = grid
        cost = 2*sum(map(sum,grid))+(10*k-116)**2*(G//100)
        cost += 8*100000 + (8*340000 if k==12 else 225*495000)
        target = 999475000 if k==12 else T
        margins.append(((k*k-6)*target-cost,k))
        axes(grid,k)
        if k < 15:
            continue
        revised = board(k,True)
        assert revised == refit.build(ref,k) and 2*sum(map(sum,revised)) == lines(k)
        if k == 15:
            axes(revised,k)
            first = revised
            continue
        assert all(r[:76]==s[:76] for r,s in zip(first[:76],revised[:76]))
        p = 10*(k//2)
        assert grid[p] == revised[p]
        assert all(r[p-1:p+1] == s[p-1:p+1] for r,s in zip(grid,revised))
        assert not any(revised[p][p-1:p+1])
        for j in (p-1,p):
            assert 10*sum(r[j] for r in revised) == 2*B
        for i in range(p-16,p+17):
            assert grid[i][:58] == ref[70+i%10][:58]
            assert all(x>=y for x,y in zip(revised[i][:58],grid[i][:58]))
            assert all(revised[h][i] >= grid[h][i] == ref[h][70+i%10] for h in range(59))
    assert min(margins)==(716612,12)
    for k,w in ((12,56),(13,70)):
        assert all(r[:w]==s[:w] for r,s in zip(boards[k][:w],boards[15][:w]))
    print('PASS integer weights, axes, seam overlaps and shifted wall profiles for the refitted boards')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--audit',action='store_true')
    parser.add_argument('--family',action='store_true')
    args=parser.parse_args()
    rows = improved()
    with (HERE/'kminus.csv').open(newline='') as f:
        assert list(csv.reader(f)) == [HEADER]+[[str(v) for v in r] for r in rows]
    print('PASS arithmetic for',len(rows),'reduced-density bounds. Requires the integer, fractional and refit geometry.')
    if args.audit:
        audit()
    if args.family:
        family()


if __name__ == '__main__':
    main()
