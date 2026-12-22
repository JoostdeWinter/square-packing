"""Cross-check the center-basis YAML witnesses against the integer certificates.

Optional independent pass. Requires PyYAML. For a standard-library-only
verification of the geometry and all claims, run verify.py instead.
"""
from pathlib import Path
from fractions import Fraction as F
import yaml
import csv
from verify import require

ROOT = Path(__file__).resolve().parent
with (ROOT / 'scores.csv').open(encoding='utf-8', newline='') as fh:
    BOUND = {int(r['n']): F(r['upper_12']) for r in csv.DictReader(fh)}

def verify_basis(n):
    rows = (ROOT / 'certificates' / f'n{n}.pin').read_text().splitlines()
    N, H, D = map(int, rows[0].split())
    path = ROOT / 'witnesses' / f'n{n}-basis.yaml'
    w = yaml.safe_load(path.read_text())['witness']
    require(n == N == w['n'] == len(w['squares']) == len(rows)-1, 'count')
    require(w['representation']=='center-basis' and F(w['square_size'])==1, 'units')
    require(F(w['side']) == F(H,D) <= F(BOUND[n]), 'side')
    known = []
    for i, (square, row) in enumerate(zip(w['squares'], rows[1:]), 1):
        x,y,t = map(int, row.split())
        a,b = map(F, square['center'])
        u,v = map(F, square['basis'])
        q = D*D + t*t
        require(square['id']==i and (a,b)==(F(x,D),F(y,D)), 'center', i)
        require((u,v)==(F(D*D-t*t,q),F(2*D*t,q)), 'basis', i)
        require(u*u+v*v==1, 'unit', i)
        require(2*min(a,b,F(H,D)-a,F(H,D)-b)>=abs(u)+abs(v), 'wall', i)
        for j,(X,Y,U,V) in enumerate(known,1):
            # Circumdisks with radius sqrt(2)/2 are an exact fast filter.
            if (x-X)**2 + (y-Y)**2 >= 2*D*D:
                continue
            dx,dy = F(x-X,D),F(y-Y,D)
            # Separation along a normal of either square suffices. For unit
            # squares the sum of the half-widths is the same on all four axes.
            distance = max(abs(dx*u+dy*v), abs(dx*v-dy*u),
                           abs(dx*U+dy*V), abs(dx*V-dy*U))
            width = (1 + abs(u*U+v*V) + abs(u*V-v*U))/2
            require(distance>=width, 'overlap', j, i)
        known.append((x,y,u,v))
    r=w['certificate']['result']
    require(r['verification_passed'] is True and not r['failures'], 'result')
    require((r['n'],F(r['side']),r['pairs_tested'])==(n,F(H,D),n*(n-1)//2),'receipt')
    print(f'PASS  {path.name}  {len(known)} squares  {n*(n-1)//2:,} pairs')

if __name__ == '__main__':
    for count in BOUND:
        verify_basis(count)
