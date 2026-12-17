#!/usr/bin/env python3
"""Verify the submitted upper bounds, old packings and contracted reference exactly.

Python 3.9 or later. No third-party packages, network requests or floating-point
geometry. Run this script after unpacking the archive.
"""
from fractions import Fraction as Q
import hashlib
import json
from math import lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parent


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


def candidate(n, H, D, rows, witness):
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
    prior = []
    near = 0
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
        for j, X, Y, A, B, e in prior:
            dx, dy = x-X, y-Y
            near += 1
            u, v = ratio(dx, dy, D, a, b, d, A, B, e)
            require(u <= v, f"overlap of squares {j} and {i}")
        prior.append((i, x, y, a, b, d))
    return Q(H, D), near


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


def contract(L, poses):
    """Check all reference pairs. Keep centre denominators local to each pair."""
    num, den, pair = 0, 1, None
    halfwidths, prior = [], []
    for i, (X, Y, c, s) in enumerate(poses, 1):
        m = lcm(X.denominator, Y.denominator)
        x, y = int(X*m), int(Y*m)
        d = lcm(c.denominator, s.denominator)
        a, b = int(c*d), int(s*d)
        require(a*a+b*b == d*d, "invalid reference basis")
        half = Q(abs(a)+abs(b), 2*d)
        require(min(X,Y,L-X,L-Y) >= half, "reference wall")
        halfwidths.append(half)
        for j, u, v, k, A, B, e in prior:
            if k == m:
                dx, dy, D = x-u, y-v, m
            else:
                dx, dy, D = x*k-u*m, y*k-v*m, m*k
            r, t = ratio(dx, dy, D, a, b, d, A, B, e)
            require(r <= t, f"reference overlap of squares {j} and {i}")
            if r*den > num*t or (r*den == num*t and (j, i) < pair):
                num, den, pair = r, t, (j, i)
        prior.append((i,x,y,m,a,b,d))
    factor = Q(num, den)
    require(0 < factor <= 1, "invalid contraction")
    def span(k):
        centres = [factor*p[k] for p in poses]
        return (max(x+h for x,h in zip(centres, halfwidths)) -
                min(x-h for x,h in zip(centres, halfwidths)))
    return factor, max(span(0), span(1)), pair


def strong_tilt(poses):
    # This invariant is unaffected by D4 and centre contraction.
    return sum(abs(2*c*s) > Q(1,2) for x,y,c,s in poses)


def main():
    n = 907
    path = ROOT/'witnesses'/'n-0907.txt'
    corners = path.with_suffix('.yaml')
    require(sha(path) == '7f842a7752c6d73fc17beaee88c7723e48729b18b111c16a638adc6f66480179', 'compact witness has changed')
    require(sha(corners) == '5de6b9fcb3aaa3caec48e6e09c29ddce5d4ee449ccdd5342466e403bebe9821d', 'corner witness has changed')
    count, H, D, rows = compact(path)
    require(count == n and H == 305988016279579713003520 and D == 10000000000000000000000, 'wrong side or count')
    side, pairs = candidate(n,H,D,rows,json.loads(corners.read_bytes()))
    require(pairs == n*(n-1)//2, 'missing pairs')
    print(f'PASS  {n} unit squares, both exact encodings, four walls, {pairs:,} pairs')
    print('Side                        ', decimal(side))
    print('12-place upper bound        ', fixed(side,12,up=True))
    ref = ROOT/'references'/'n-0907.yaml'
    listed, old = old_geometry(ref,n,'58fecea4ff5ca54354bd9c9f8ce797111fe12b70e13a91bfcecd3ce696ee7614')
    factor, contact, pair = contract(listed,old)
    require(listed == Q('306024799071827903/10000000000000000'), 'wrong listed side')
    require(side < contact <= listed, 'no strict improvement beyond contraction')
    print(f'PASS  Reference walls, {pairs:,} pairs, first-contact pair {pair}')
    print('Listed, rounded down        ',fixed(listed,22))
    print('Contracted, rounded down    ',fixed(contact,22))
    print('Gain beyond contraction >=  ',fixed(contact-side,22))
    poses = [(Q(x,D),Q(y,D),Q(D*D-t*t,D*D+t*t),Q(2*t*D,D*D+t*t)) for x,y,t in rows]
    before, after = strong_tilt(old), strong_tilt(poses)
    print(f'Tilted more than 15 degrees       {before} before, {after} after')
    # The mathematical checks above depend only on the two witnesses.
    # These final comparisons use the archived leaderboard data for context.
    board = json.loads((ROOT/'audit'/'leaderboard.json').read_bytes())
    require(board['n'] == n, 'wrong puzzle in score file')
    k = Q(board['L_full'])
    print('Kaggle score minus new side ', decimal(k-side))
    print('Archived leaderboard         version', board['version'], board['team'])


if __name__ == '__main__':
    main()
