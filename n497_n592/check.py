"""Exact check of the packings in coordinates/: every square lies in the closed
container and no two squares overlap in their interiors (contact is allowed).
Standard library only. Run: python3 check.py"""
from fractions import Fraction as F
from pathlib import Path
import sys

def load(p):
    lines = Path(p).read_text().split('\n')
    n, side = lines[0].split()
    sq = [tuple(map(F, l.split())) for l in lines[1:] if l.strip()]
    assert len(sq) == int(n), 'count'
    return int(n), F(side), sq

def corners(x, y, c, d):
    assert c * c + d * d == 1, 'unit direction'
    h = F(1, 2)
    return [(x + s * h * c + t * h * (-d), y + s * h * d + t * h * c) for s in (-1, 1) for t in (-1, 1)]

def check(p):
    n, L, sq = load(p)
    C = [corners(*q) for q in sq]
    for cs in C:
        for x, y in cs:
            assert 0 <= x <= L and 0 <= y <= L, 'outside the container'
    axes = [((q[2], q[3]), (-q[3], q[2])) for q in sq]
    order = sorted(range(n), key=lambda i: sq[i][0])
    pairs = 0
    for a in range(n):
        i = order[a]
        for b in range(a + 1, n):
            j = order[b]
            if sq[j][0] - sq[i][0] > F(3, 2): break
            if abs(sq[j][1] - sq[i][1]) > F(3, 2): continue
            pairs += 1
            ok = False
            for ux, uy in axes[i] + axes[j]:
                pi = [x * ux + y * uy for x, y in C[i]]
                pj = [x * ux + y * uy for x, y in C[j]]
                if max(pi) <= min(pj) or max(pj) <= min(pi):
                    ok = True; break
            assert ok, f'overlap {i} {j}'
    print(f'PASS n={n} side={float(L):.15f} close pairs checked={pairs}')

for p in sys.argv[1:] or sorted(Path(__file__).parent.glob('coordinates/*.txt')):
    check(p)
