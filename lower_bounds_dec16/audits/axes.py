"""Exact axis-only audit of both charge certificates, independent of positive tilts.

Run with python3 -B audits/axes.py from the archive root.
"""
import argparse
from pathlib import Path
from itertools import product

if not __debug__:
    raise SystemExit("Run with assertions enabled")
G = 10**9
D = G // 10
H = G // 2
KNOTS = (-20, -7, -2, 0, 2, 7)
NORMALS = [(20, z) for z in KNOTS] + [(-z, 20) for z in KNOTS]


def numbers(file):
    return [tuple(map(int, row.split())) for row in file.read_text().splitlines()]


def orbits(file, length):
    """Return each charge with a list of upper bounds on signed center projections."""
    head, *selectors = numbers(file / 'selectors.txt')
    assert head == (len(selectors),)
    (n, threshold), *points = numbers(file / 'points.txt')
    assert n == len(points) and threshold > 0
    # A point uses only the horizontal and vertical inequalities.
    charges = []
    for x, y, weight in points:
        charges.append((weight, [(1, 0, x*G//20), (0, 1, y*G//20)]))
    for weight, *scalars in selectors:
        assert len(scalars) == len(NORMALS)
        charges.append((weight, [(a, b, 20*z) for (a, b), z in zip(NORMALS, scalars)]))
    payments = []
    for weight, tests in charges:
        assert weight >= 0
        for sx, sy, swap in product((-1, 1), (-1, 1), (False, True)):
            cuts = []
            # Test the original charge on a transformed center.
            for a, b, c in tests:
                shift = length*((a if sx < 0 else 0) + (b if sy < 0 else 0))
                radius = H*(abs(a) + abs(b))
                u, v = a*sx, b*sy
                if swap:
                    u, v = v, u
                cuts.append((u, v, c-shift+radius))
                cuts.append((-u, -v, shift-c+radius))
            payments.append((weight, cuts))
    return payments, threshold


def verify(board, length, count):
    lines = numbers(board / 'lines.txt')
    assert len(lines) == 10*length + 1 and lines == lines[::-1]
    assert all(len(row) == 10*length and row == row[::-1] and min(row) >= 0 for row in lines)
    payments, threshold = orbits(board, length*G) if length == 10 else ([], G)
    total = 2*sum(map(sum, lines)) + sum(weight for weight, cuts in payments)
    assert 0 <= total < count*threshold
    k = 5*length
    # Constant guaranteed set of ten crossing lines on a center interval of width 0.1.
    tab = {(i, j):sum(sum(lines[m][j-5:j+5]) for m in range(i-4, i+6))
           for i in range(5,k) for j in range(5,k+1)}
    bins = {(i,j):[] for i in range(5,k) for j in range(5,k)}
    for weight, cuts in payments:
        # Cell index prefilter. Dropping nonnegative payments can only weaken the estimate.
        x0 = y0 = 5
        x1 = y1 = k-1
        for a, b, c in cuts:
            if not b:
                if a > 0:
                    x1 = min(x1, c//(a*D))
                else:
                    x0 = max(x0, c//(a*D)-1)
            if not a:
                if b > 0:
                    y1 = min(y1, c//(b*D))
                else:
                    y0 = max(y0, c//(b*D)-1)
        for i in range(x0, x1+1):
            for j in range(y0, y1+1):
                bins[i,j].append((weight, cuts))

    visited = 0
    leaf_min = count*threshold*D
    depth = 0
    for (i, j), initial in bins.items():
        slope_x = tab[j,i+1] - tab[j,i]
        slope_y = tab[i,j+1] - tab[i,j]
        offset = (tab[j,i] + tab[i,j] - i*slope_x - j*slope_y)*D
        # Positions are integers in units of 1/G. Every rectangle is closed.
        # Scores have common denominator G*D.
        stack = [(i*D, (i+1)*D, j*D, (j+1)*D, 0, initial, 0)]
        while stack:
            x, X, y, Y, paid, candidates, level = stack.pop()
            visited += 1
            assert visited <= 1_000_000
            depth = max(depth, level)
            low = offset + min(x*slope_x, X*slope_x) + min(y*slope_y, Y*slope_y)
            pending = []
            if low + D*paid < threshold*D:
                for weight, cuts in candidates:
                    guaranteed = True
                    for a, b, c in cuts:
                        if (a*x if a >= 0 else a*X) + (b*y if b >= 0 else b*Y) > c:
                            break
                        if (a*X if a >= 0 else a*x) + (b*Y if b >= 0 else b*y) > c:
                            guaranteed = False
                    else:
                        if guaranteed:
                            paid += weight
                        else:
                            pending.append((weight, cuts))
            if low + D*paid >= threshold*D:
                leaf_min = min(leaf_min, low + D*paid)
                continue
            assert pending and max(X-x, Y-y) > 1, (i, j, x, X, y, Y, low+D*paid)
            if X-x >= Y-y:
                m = (x+X)//2
                children = [(x,m,y,Y),(m,X,y,Y)]
            else:
                m = (y+Y)//2
                children = [(x,X,y,m),(x,X,m,Y)]
            stack.extend((*p,paid,pending,level+1) for p in children)
    print(f'PASS zero tilt n={count} cost={total}/{G} threshold={threshold}/{G} '
          f'roots={len(bins)} nodes={visited} depth={depth} min={leaf_min}/{G*D}')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    root = p.parse_args().root
    verify(root/'analytical/ninetyfour', 10, 94)
    verify(root/'eleven', 11, 115)
