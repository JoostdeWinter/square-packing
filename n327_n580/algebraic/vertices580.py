"""Independent exact check of the 580-square algebraic certificate.
Run with python -I -S -B vertices580.py /path/to/packing580.json.
Only integer polynomial calculations are used. Coordinates stay unreduced
until an ambiguous sign has to be proved exactly zero at the root.
"""
import json
import sys
from itertools import combinations
from pathlib import Path

P = (1, -3, 1, -1, -1, 3, -9, 1)
Q = (-1481, 965, 1220, 468, 2302, 2024, 523, 41)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def add(x, y, coefficient=1):
    a = list(x) + [0] * max(0, len(y) - len(x))
    for j, b in enumerate(y):
        a[j] += b * coefficient
    return tuple(a)


def times(x, y):
    p = [0] * (len(x) + len(y) - 1)
    for i, a in enumerate(x):
        if a:
            for j, b in enumerate(y):
                p[i + j] += a * b
    return tuple(p)


def evaluate(x, a, d):
    # Return d^deg(x) times the value at a/d.
    v, t = 0, 1
    for b in reversed(x):
        v = v * a + b * t
        t *= d
    return v


def remainder(x):
    p = list(x)
    while len(p) > 7:
        lead = p.pop()
        for i in range(7):
            p[len(p) - 7 + i] -= lead * P[i]
    return tuple(p)


def parse(x):
    require(isinstance(x, list) and 1 <= len(x) <= 8 and
            all(type(v) is int for v in x) and x[0] > 0, "Invalid coordinate")
    return tuple(x[1:] or [0]), x[0]


def check(data):
    a, d = data["root_lo"], data["scale"]
    require(type(a) is int and type(d) is int and 0 < a < a + 1 < d,
            "Invalid root bracket")
    require(evaluate(P, a, d) * evaluate(P, a + 1, d) < 0, "No sign change")
    # Positive-root interval arithmetic, with distinct lower and upper
    # evaluations chosen term by term according to the coefficient signs.
    basis = {}

    def sign(x):
        k = len(x) - 1
        if k not in basis:
            basis[k] = tuple((a**i * d**(k - i), (a + 1)**i * d**(k - i))
                             for i in range(k + 1))
        lo = hi = 0
        for b, (l, h) in zip(x, basis[k]):
            if b >= 0:
                lo += l * b
                hi += h * b
            else:
                lo += h * b
                hi += l * b
        if lo > 0:
            return 1
        if hi < 0:
            return -1
        require(not any(remainder(x)), "Unresolved sign")
        return 0

    H, HD = parse(data["H"])
    f = add(H, (24 * HD,), -1)
    require(sign(f) > 0, "Nonpositive fractional part")
    check_q = (0,)
    for i, c in enumerate(reversed(Q)):
        check_q = add(times(check_q, f), (c * HD**i,))
    require(sign(check_q) == 0, "Side equation")
    require(sign(add(times(f, (1, 2, -1)), (HD, -2*HD, 5*HD), -1)) == 0,
            "Incorrect angle-to-side relation")
    rows = data["squares"]
    require(type(rows) is list and len(rows) == 580, "Count")
    polygons, centers = [], []
    wall_count = 0
    for i, (x, y, t) in enumerate(rows, 1):
        X, da = parse(x)
        Y, db = parse(y)
        if t == "z":
            C, S, D = (1, 0, -1), (0, 2), (1, 0, 1)
        else:
            q, r = parse(t)
            require(len(q) == 1, "Expected rational angle or z")
            b = q[0]
            C, S, D = (r*r - b*b,), (2*r*b,), (r*r + b*b,)
        require(sign(D) > 0 and
                sign(add(add(times(C, C), times(S, S)), times(D, D), -1)) == 0,
                "Unit edges")
        den = times((2*da*db,), D)
        cx = times(times(X, D), (2*db,))
        cy = times(times(Y, D), (2*da,))
        vertices = []
        for u, v in [(-1, -1), (1, -1), (1, 1), (-1, 1)]:
            # Vertex on a unit square with axes (C,S)/D and (-S,C)/D.
            xx = add(add(cx, C, u*da*db), S, -v*da*db)
            yy = add(add(cy, S, u*da*db), C, v*da*db)
            for coordinate in [xx, yy]:
                left = sign(coordinate)
                right = sign(add(times(H, den), coordinate, -HD))
                require(min(left, right) >= 0, f"Wall violation at {i}")
                wall_count += int(left == 0) + int(right == 0)
            vertices.append((xx, yy))
        polygons.append((vertices, den))
        centers.append(((X, da), (Y, db)))

    def far(i, j):
        # The radius about each center is sqrt(2)/2, less than 3/4.
        for (u, a0), (v, b0) in zip(centers[i], centers[j]):
            delta = add(times(u, (2*b0,)), v, -2*a0)
            threshold = 3*a0*b0
            if sign(add(delta, (-threshold,))) >= 0:
                return True
            if sign(add(delta, (threshold,))) <= 0:
                return True
        return False

    def outside(i, j):
        # The four vertices are in counterclockwise order. Check whether
        # the entire second square lies to the right of a directed edge.
        A, da = polygons[i]
        B, db = polygons[j]
        for (x, y), (xx, yy) in zip(A, A[1:] + A[:1]):
            dx, dy = add(xx, x, -1), add(yy, y, -1)
            for X, Y in B:
                ux = add(times(X, da), times(x, db), -1)
                uy = add(times(Y, da), times(y, db), -1)
                if sign(add(times(dx, uy), times(dy, ux), -1)) > 0:
                    break
            else:
                return True
        return False

    distant = edges = 0
    for i, j in combinations(range(len(rows)), 2):
        if far(i, j):
            distant += 1
        else:
            require(outside(i, j) or outside(j, i),
                    f"Overlap at {i+1}, {j+1}")
            edges += 1
    require(distant + edges == 167910, "Pair count")
    print(f"PASS. Verified {4*len(rows)} vertices. "
          f"{wall_count} vertex-wall incidences. "
          f"{distant} distant pairs and {edges} edge-separated pairs.")


if __name__ == "__main__":
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("packing580.json")
    check(json.loads(path.read_text()))
