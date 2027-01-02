"""Random unit squares and small steps downhill, with code that is separate from verify.cpp and follows the definition in PROOF.md.

python3 random_tiles.py ../tables/37.dat 200        (needs numpy, 200 = number of squares)

The least claim that is found must stay above the threshold in the table.
"""
import sys

import numpy as np

words = open(sys.argv[1]).read().split()
S, U, nh, ns, W = map(int, words[:5]); K = S / U
at = 5
heights = np.array(words[at:at + nh], float) / U; at += nh
ends = np.array(words[at:at + ns + 1], float) / U; at += ns + 1
rows = int(words[at]); at += 1
table = np.array(words[at:at + 17 * rows], float).reshape(rows, 17); at += 17 * rows
n, tn, td = map(int, words[at:at + 3])
threshold = tn / td
h, a, b = heights[table[:, 0].astype(int)], ends[table[:, 1].astype(int)], ends[table[:, 1].astype(int) + 1]
w, f = table[:, 2] / W, table[:, 3:] / 128
rays = np.array([(8, 1), (4, 1), (2, 1), (1, 1), (1, 2), (1, 4), (1, 8)], float)
fan = np.vstack([[1, 0], rays, [0, 1]])


def shift(v):
    """f(v) for every row of the table, v in the upper half plane."""
    half = 0 if v[0] >= 0 else 7
    values = np.c_[np.zeros(rows), f[:, half:half + 7], np.zeros(rows)]
    for i in range(8):
        c = np.linalg.solve(np.array([fan[i], fan[i + 1]]).T, [abs(v[0]), v[1]])
        if c.min() >= -1e-12:
            return c[0] * values[:, i] + c[1] * values[:, i + 1]


def claimed(x, y, angle):
    """For every row the interval of X on [a,b] that the square claims."""
    u = np.array([np.cos(angle), np.sin(angle)]); v = np.array([-u[1], u[0]])
    lo, hi, meets = a.copy(), b.copy(), np.ones(rows, bool)
    tests = [((1., 0.), 0.), ((0., 1.), 0.)]
    tests += [((s * r[0], r[1]), f[:, i + (0 if s > 0 else 7)]) for s in (1, -1) for i, r in enumerate(rays)]
    tests += [(tuple(d if d[1] > 0 else -d), None) for d in (u, v)]
    for d, value in tests:
        d = np.array(d)
        if value is None:
            value = shift(d)
        half = (abs(d @ u) + abs(d @ v)) / 2
        rest = h * d[1] + value - x * d[0] - y * d[1]          # |X d0 + rest| <= half
        if abs(d[0]) < 1e-14:
            meets &= np.abs(rest) <= half
        else:
            e = np.sort([(-half - rest) / d[0], (half - rest) / d[0]], axis=0)
            lo, hi = np.maximum(lo, e[0]), np.minimum(hi, e[1])
    return lo, np.where(meets, hi, lo - 1)


def images(x, y, angle):
    for g in range(8):
        p, q, t = x, y, angle
        if g & 4: p, q, t = q, p, np.pi / 2 - t
        if g & 1: p, t = K - p, np.pi - t
        if g & 2: q, t = K - q, -t
        yield g, p, q, t % (np.pi / 2)


def claim(x, y, t):
    """Total weight that the unit square with centre (x,y) and slope t claims."""
    total = 0.
    for g, *q in images(x, y, np.arctan(t)):
        lo, hi = claimed(*q); total += (w * np.maximum(hi - lo, 0)).sum()
    return total


weight = 8 * (w * (b - a)).sum()
rng = np.random.default_rng(1); count, steps = int(sys.argv[2]) if len(sys.argv) > 2 else 200, 40; least = np.inf
for i in range(count):
    t = rng.uniform(0, 1) if i % 3 else 10 ** rng.uniform(-6, 0)
    inside = lambda c, t: min(K / 2, max(c, (1 + t) / 2 / np.sqrt(1 + t * t)))
    p = [inside(rng.uniform(.5, K / 2), t), inside(rng.uniform(.5, K / 2), t), t]; best = claim(*p); size = .05
    for _ in range(steps):
        s = min(1., max(1e-7, p[2] + min(size, p[2] / 3) * rng.uniform(-1, 1)))
        q = [inside(p[0] + size * rng.uniform(-1, 1), s), inside(p[1] + size * rng.uniform(-1, 1), s), s]; v = claim(*q)
        if v < best: p, best = q, v
        else: size *= .93
    least = min(least, best)
good = least >= threshold and weight < n * threshold
print(f"{n} squares, side {K}: total weight {weight:.6f}, {n} x threshold {n * threshold:.6f}, {count} random squares, least claim {least:.6f}, threshold {threshold:.6f}: {'passed' if good else 'FAILED'}")
sys.exit(int(not good))
