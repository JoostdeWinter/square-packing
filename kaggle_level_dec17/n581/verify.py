#!/usr/bin/env python3
"""Verify the submitted upper bounds, old packings and numerical comparisons exactly.

Python 3.9 or later. No third-party packages, network requests or floating-point
geometry. Run this script after unpacking the archive.
"""
import argparse
import csv
from fractions import Fraction as Q
import hashlib
import json
from math import lcm
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parent
COUNTS = (581,)
REVISION = "95cef1654a567b5ace2ffef36370c3ec4dba0223"


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def compact(path):
    with path.open(encoding="ascii") as f:
        n, H, D = map(int, next(f).split())
        rows = [tuple(map(int, row.split())) for row in f]
    return n, H, D, rows


def fixed(x, places=18, up=False):
    """Floor or ceiling with a fixed number of decimal places."""
    scale = 10**places
    m, rem = divmod(x.numerator*scale, x.denominator)
    m += int(up and rem != 0)
    sign = "-" if m < 0 else ""
    return f"{sign}{abs(m)//scale}.{abs(m)%scale:0{places}d}"


def decimal(x):
    """Expand a terminating rational without rounding."""
    num, den = x.numerator, x.denominator
    m, rest = divmod(abs(num), den)
    s = ("-" if num < 0 else "") + str(m)
    if not rest:
        return s
    digits = []
    while rest:
        require(len(digits) < 500, "expected a short terminating decimal")
        k, rest = divmod(10 * rest, den)
        digits.append(str(k))
    return s + "." + "".join(digits)


def ratio(dx, dy, D, a, b, d, A, B, e):
    """Return the numerator and denominator of the least separating centre scale.

    The centre difference is (dx,dy)/D. One edge direction from each square
    is (a,b)/d and (A,B)/e respectively. Both lengths have already been checked.
    """
    p = max(e*abs(a*dx+b*dy), e*abs(a*dy-b*dx),
            d*abs(A*dx+B*dy), d*abs(A*dy-B*dx))
    width = D*(d*e + abs(a*A+b*B) + abs(a*B-b*A))
    return width, 2*p


class Grid:
    """Cell width 2. A skipped pair is farther than 2 in some coordinate."""
    def __init__(self, D, exhaustive):
        self.divisor = 2*D
        self.exhaustive = exhaustive
        self.cells = {}
        self.previous = []

    def nearby(self, x, y, item):
        if self.exhaustive:
            yield from self.previous
            self.previous.append(item)
        else:
            u, v = x//self.divisor, y//self.divisor
            for i in range(u-1, u+2):
                for j in range(v-1, v+2):
                    yield from self.cells.get((i, j), ())
            self.cells.setdefault((u, v), []).append(item)


def candidate(n, H, D, rows, witness=None, exhaustive=False):
    """Check all walls and unordered pairs. Tangency is allowed."""
    require(n > 0 and H > 0 and D > 0 and len(rows) == n, "bad header or count")
    if witness is not None:
        w = witness["witness"]
        require(witness["softschema"]["contract"] == "packing.squares:Witness/v2", "schema")
        require(w["n"] == n and w["side"] == str(Q(H, D)), "wrong n or side")
        require(w["representation"] == "corners" and w["scalar"]["kind"] == "rational"
                and w["square_size"] == "1" and len(w["squares"]) == n, "wrong witness data")
        require(w["certificate"]["exact_side"] == w["side"], "certificate side")
        require(w["coordinates"] == {"origin": "lower-left", "axes": "x-right-y-up",
                                    "angle_unit": "not-applicable"}, "coordinate frame")
    grid = Grid(D, exhaustive)
    near = seen = 0
    twice_D2 = 2 * D * D
    for i, (x, y, t) in enumerate(rows, 1):
        a, b, d = D*D - t*t, 2*D*t, D*D + t*t
        require(a*a + b*b == d*d, "invalid basis")
        require(2*d*min(x, y, H-x, H-y) >= D*(abs(a)+abs(b)), f"wall at square {i}")
        if witness is not None:
            pts = []
            for j, k in ((-1,-1), (1,-1), (1,1), (-1,1)):
                X = Q(2*d*x + D*(j*a - k*b), 2*D*d)
                Y = Q(2*d*y + D*(j*b + k*a), 2*D*d)
                pts.append([str(X), str(Y)])
            require(w["squares"][i-1] == {"id": i, "corners": pts}, f"corner mismatch {i}")
        for j, X, Y, A, B, e in grid.nearby(x, y, (i, x, y, a, b, d)):
            seen += 1
            dx, dy = x-X, y-Y
            # Circumscribed disks of radius sqrt(2)/2.
            if not exhaustive and dx*dx + dy*dy >= twice_D2:
                continue
            near += 1
            u, v = ratio(dx, dy, D, a, b, d, A, B, e)
            require(u <= v, f"overlap of squares {j} and {i}")
    total = n*(n-1)//2
    require(near <= seen <= total, "pair accounting")
    if exhaustive:
        require(near == total, "incomplete exhaustive pass")
    return Q(H, D), total-near, near


def old_geometry(path, n, expected_sha):
    """Parse only the fixed centre/basis encoding in these pinned snapshots."""
    require(sha(path) == expected_sha, f"reference hash differs for {n}")
    text = path.read_text(encoding="utf-8")
    if text.lstrip().startswith("{"):
        w = json.loads(text)["witness"]
        require(w["n"] == n and w["square_size"] == "1" and
                w["representation"] == "center-basis" and len(w["squares"]) == n,
                "reference format")
        poses = []
        for i, sq in enumerate(w["squares"], 1):
            require(sq["id"] == i, "reference ID")
            poses.append(tuple(map(Q, sq["center"] + sq["basis"])))
        return Q(w["side"]), poses
    lines = text.splitlines()
    def one(name):
        prefix = "  " + name + ": "
        value, = (s[len(prefix):] for s in lines if s.startswith(prefix))
        return value.strip("'")
    require(one("n") == str(n) and one("square_size") == "1", "reference header")
    require(one("representation") == "center-basis", "reference format")
    start = lines.index("  squares:") + 1
    poses = []
    for i in range(n):
        pos = start + 7*i
        row = lines[pos:pos+7]
        require(row[0] == f"  - id: {i+1}" and row[1] == "    center:"
                and row[4] == "    basis:", "reference layout")
        def read(j):
            require(row[j].startswith("    - "), "reference scalar")
            return Q(row[j][6:].strip("'"))
        poses.append(tuple(map(read, (2, 3, 5, 6))))
    require(lines[start+7*n] == "  claim:", "reference count")
    return Q(one("side")), poses


def contract(L, poses, exhaustive=False):
    """Check the previous packing and find its exact first-contact side."""
    D = lcm(L.denominator, *(v.denominator for p in poses for v in p[:2]))
    H = int(L*D)
    grid = Grid(D, exhaustive)
    num, den, pair = 0, 1, None
    halfwidths = []
    for i, (X, Y, c, s) in enumerate(poses, 1):
        x, y = int(X*D), int(Y*D)
        d = lcm(c.denominator, s.denominator)
        a, b = int(c*d), int(s*d)
        require(a*a+b*b == d*d, "invalid reference basis")
        require(2*d*min(x, y, H-x, H-y) >= D*(abs(a)+abs(b)), "reference wall")
        halfwidths.append(Q(abs(a)+abs(b), 2*d))
        for j, u, v, A, B, e in grid.nearby(x, y, (i, x, y, a, b, d)):
            dx, dy = x-u, y-v
            if not exhaustive and max(abs(dx), abs(dy)) >= 2*D:
                continue
            r, t = ratio(dx, dy, D, a, b, d, A, B, e)
            require(r <= t, f"reference overlap of squares {j} and {i}")
            if r*den > num*t or (r*den == num*t and (j, i) < pair):
                num, den, pair = r, t, (j, i)
    # Pairs skipped by the grid stay disjoint: (3/4) * 2 > sqrt(2).
    factor = Q(num, den)
    require(Q(3, 4) <= factor <= 1, "invalid reference or unsafe grid cutoff")
    def span(k):
        centres = [factor*p[k] for p in poses]
        return (max(x+h for x,h in zip(centres, halfwidths)) -
                min(x-h for x,h in zip(centres, halfwidths)))
    return factor, max(span(0), span(1)), pair


def load():
    n = 581
    prefix = 'n-0581'
    p = ROOT/'witnesses'/(prefix+'.txt')
    y = p.with_suffix('.yaml')
    old = ROOT/'references'/(prefix+'.yaml')
    k = json.loads((ROOT/'audit'/'leaderboard.json').read_bytes())
    sm = json.loads((ROOT/'audit'/'squaremath.json').read_bytes())
    require(k['n'] == sm['n'] == n and k['team']=='Sunstone North Lab', 'benchmark')
    require(k['L_full']=='24.59377488178651707292144384885118582521640615186371','score')
    require(sm['sha256']=='e0c0f356623983619a20d9c63dcaefe99ce81d6a8a6a4b219b3c8ee33b05a015','reference')
    w = json.loads(y.read_bytes())
    j,H,D,rows = compact(p)
    require(j==n and H==245937748817863849602048 and D==10**22, 'wrong rational')
    S, skip, tested = candidate(n,H,D,rows,w,exhaustive=True)
    require(skip==0 and tested==168490, 'incomplete candidate check')
    require(sha(p)=='60d0e802bb3f12356b0b9c713cb7f66417839b17bafc82ea9bfbcd708f39967d','compact file changed')
    require(sha(y)=='559ee0f8989b1cd4368fb036ac2588569f23d33c5fc866f56626197fae206ac1','corner file changed')
    R,previous = old_geometry(old,n,sm['sha256'])
    require(R==Q(sm['side_exact']), 'wrong listed side')
    lam, contracted, pair = contract(R,previous,exhaustive=True)
    now = [(Q(x,D),Q(y,D),Q(D*D-t*t,D*D+t*t),Q(2*t*D,D*D+t*t)) for x,y,t in rows]
    return S, Q(k['L_full']), R, contracted, previous, now

def turned(poses):
    # Absolute sine of twice the angle is unchanged by any symmetry of the box,
    # by a quarter turn of a unit square and by uniform centre contraction.
    samples = [abs(2*c*s) for x,y,c,s in poses]
    require(all(r<Q(3,100) or r>Q(96,100) for r in samples),'unexpected intermediate angle')
    return sum(r>Q(96,100) for r in samples)

def main():
    S, K, R, contact, before, after = load()
    require(S<K<contact<=R, 'comparison failed')
    require(S<=Q('24.5937748817864')<K,'short ceiling')
    require((turned(before),turned(after))==(93,94),'tilt signature')
    print('PASS    581 exact unit squares. All four walls and 168,490 pairs per packing.')
    print('Side   ',decimal(S))
    print('Kaggle ',decimal(K))
    print('Saving ',decimal(K-S),'against the printed score')
    print('Listed ',decimal(R))
    print('Saving ',decimal(R-S),'against the listed SquareMath side')
    print('Saving ',fixed(contact-S,24),'after uniform centre contraction, rounded down')
    print('PASS    93 strongly tilted squares before and 94 now')
    data = list(csv.DictReader((ROOT/'audit'/'screen.csv').open(encoding='utf-8')))
    require(len({t['collection'] for t in data})==62,'collection count')
    require(len({t['sha256'] for t in data})==120,'file count')
    require(all(int(t['n'])==581 and Q(t['adjusted'])-K==Q(t['adjusted_minus_Kaggle']) for t in data),'screen')
    best = min(Q(t['adjusted']) for t in data)
    require(best-S>Q('.00226823'),'screened estimate')
    print('Saving ',decimal(best-S),'against the best estimate in the included public survey')
    print('The survey rows are comparison data. This script does not redownload the public files.')

if __name__=='__main__':
    main()
