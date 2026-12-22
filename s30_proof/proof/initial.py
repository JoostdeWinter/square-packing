#!/usr/bin/env python3
"""Verify the starting polygons from initial-64 alone. See Initial.md."""

from functools import cache
from math import gcd
import sys

U, H, K = 6000000, 500000, 64
MARKS = [(i*H, 875000 + r*850000) for i in range(1, 12)
         for r in range(i % 2, 6, 2)]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def frame(j, m):
    """Four signed normals at parameter j/m, then their common denominator."""
    c, s = m*m - j*j, 2*m*j
    return ((c, s), (-s, c), (-c, -s), (s, -c)), m*m + j*j


def dot(a, p):
    return a[0]*p[0] + a[1]*p[1]


def value(h, p):
    """Point p=(X,Y,W) denotes (X/W,Y/W), with W>0. Keep value <= 0."""
    return dot(h, p) - h[2]*p[2]


def clip(poly, h):
    """Intersect a convex polygon with one closed half-plane."""
    if not poly:
        return ()
    out = []
    a = poly[-1]
    u = value(h, a)
    for b in poly:
        v = value(h, b)
        if u*v < 0:
            s, t = abs(v), abs(u)
            x = s*a[0] + t*b[0]
            y = s*a[1] + t*b[1]
            w = s*a[2] + t*b[2]
            g = gcd(x, y, w)
            out.append((x//g, y//g, w//g))
        if v <= 0:
            out.append(b)
        a, u = b, v
    return tuple(out)


def base(ends, mid, mark):
    # Wall clearance is least at an endpoint.
    r, d = U, 1
    for axes, den in ends:
        v = H*sum(axes[0])
        if v*d < r*den:
            r, d = v, den
    q = U*d - r
    poly = ((r, r, d), (q, r, d), (q, q, d), (r, q, d))
    # Support along each midpoint direction is greatest at an endpoint.
    for a in mid:
        r, d = 0, 1
        for axes, den in ends:
            v = H*(abs(dot(a, axes[0])) + abs(dot(a, axes[1])))
            if v*d > r*den:
                r, d = v, den
        poly = clip(poly, (a[0]*d, a[1]*d, dot(a, mark)*d + r))
    return poly


def rules(ends, mark):
    """Each yielded tuple is a disjunction of six necessary alternatives."""
    for other in MARKS:
        if sum((a-b)**2 for a, b in zip(other, mark)) > (4*H)**2:
            continue  # skipping competitors only forgoes cuts
        for i in range(4):
            rows = []
            for axes, _ in ends:
                a = axes[i]
                if dot(a, other) <= dot(a, mark):
                    break
                for b in axes:
                    if b != a:
                        rows.append((a[0]-b[0], a[1]-b[1],
                                     dot(a, mark) - dot(b, other)))
            else:
                yield tuple(rows)


def edges(Q):
    """Check strict convexity and generate the target half-planes."""
    n = len(Q)
    require(n >= 3, "degenerate polygon")
    for j, (x, y) in enumerate(Q):
        k = (j+1) % n
        X, Y = Q[k]
        h = (Y-y, x-X, x*Y-X*y)
        require(all(dot(h, p) < h[2] for i, p in enumerate(Q) if i != j and i != k),
                "edge fails the strict supporting half-plane check")
        yield h


def prove(poly, goals, cuts):
    @cache
    def children(P, p):
        for rows in cuts:
            if all(value(row, p) > 0 for row in rows):
                return tuple(clip(P, row) for row in rows)
        raise ValueError(f"unresolved vertex {p}")

    roots = splits = depth = 0
    for h in goals:
        roots += 1
        todo = [(poly, 0)]
        while todo:
            P, d = todo.pop()
            depth = max(depth, d)
            for p in P:
                if value(h, p) > 0:
                    splits += 1
                    todo.extend((child, d+1) for child in children(P, p))
                    break
    return roots, splits, depth


def check(path):
    polygons = roots = splits = depth = 0
    with open(path, encoding="ascii") as f:
        def line():
            raw = f.readline()
            values = list(map(int, raw.split()))
            require(values and " ".join(map(str, values)) + "\n" == raw,
                    "bad integer record")
            return values

        def points():
            n, *v = line()
            require(len(v) == 2*n and all(-U <= x <= U for x in v), "bad point list")
            return list(zip(v[::2], v[1::2]))

        require(line() == [U, 2*H, K, len(MARKS)], "bad header")
        for mark in MARKS:
            require(points() == [mark], "bad mark")
        for k in range(K):
            ends = frame(k, K), frame(k+1, K)
            mid, _ = frame(2*k+1, 2*K)
            # Ignored by the packing checker too. Verify lengths and field ranges.
            for _ in range(4):
                axis = line()
                require(len(axis) == 3 and all(-2**63 <= x < 2**63 for x in axis),
                        "bad axis record")
            points()
            for i, mark in enumerate(MARKS):
                try:
                    Q = points()
                    require(all(x >= 0 and y >= 0 for x, y in Q), "outside container")
                    P = base(ends, mid, mark)
                    a, b, d = prove(P, edges(Q), tuple(rules(ends, mark)))
                except ValueError as err:
                    raise ValueError(f"bin {k}, mark {i}: {err}") from err
                polygons += 1
                roots += a
                splits += b
                depth = max(depth, d)
        require(not f.read(1), "extra data")
    print(f"PASS polygons={polygons} edges={roots} splits={splits} max_depth={depth}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: python3 initial.py PATH_TO_INITIAL_64")
    check(sys.argv[1])
