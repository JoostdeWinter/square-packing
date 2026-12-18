"""Sequential contact optimization for unit-square packings.

Run python optimize.py seed.pin output.pin. This is a numerical search. The
result still needs verification with the exact checker. Requirements are
NumPy, SciPy with HiGHS, and mpmath.
"""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
import sys
import warnings
from tempfile import TemporaryDirectory
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
import mpmath as mp
import scipy.optimize as so
import scipy.sparse as sp
warnings.filterwarnings('ignore', category=so.OptimizeWarning)
mp.mp.dps = 90
f = mp.mpf

def basis(t):
    return ((1 - t * t) / (1 + t * t), 2 * t / (1 + t * t))

def sgn(v):
    return 1 if v >= 0 else -1

def near(z):
    return cKDTree(np.array([a[:2] for a in z], float)).query_pairs(1.48, output_type='ndarray')

def gaps(L, z, close=None):
    u = [basis(k[2]) for k in z]
    for i, (x, y, t) in enumerate(z):
        a, b = u[i]
        h = (a + abs(b)) / 2
        for k, g in enumerate([x - h, y - h, L - x - h, L - y - h]):
            yield (g, (i, -1 - k), [g], h)
    if close is None:
        close = near(z)
    for i, j in close:
        a, b = u[i]
        c, d = u[j]
        dx = z[j][0] - z[i][0]
        dy = z[j][1] - z[i][1]
        h = (1 + abs(a * c + b * d) + abs(a * d - b * c)) / 2
        v = [abs(dx * x + dy * y) - h for x, y in [(a, b), (-b, a), (c, d), (-d, c)]]
        yield (max(v), (i, j), v, h)

def pin(p, L, z, nd=60):
    """Dilate, round to a rational grid, and translate to the lower left corner."""
    D = 10 ** nd
    rows = []
    g = sorted(gaps(L, z), key=lambda q: q[0])
    fac = max([1 / (1 + x / d) for x, _, _, d in g] + [f(0)]) + f(16) / D

    def quant(x):
        return int(mp.nint(x * D))
    for x, y, t in z:
        a, b, k = [quant(m) for m in [x * fac, y * fac, t]]
        q = D * D + k * k
        r = (D * (abs(D * D - k * k) + abs(2 * D * k)) + 2 * q - 1) // (2 * q)
        rows.append((a, b, k, r))
    X = min((a - r for a, b, k, r in rows))
    Y = min((b - r for a, b, k, r in rows))
    U = max((max(a - X, b - Y) + r for a, b, k, r in rows))
    Path(p).write_text(f'{len(z)} {U} {D}\n' + ''.join((f'{a - X} {b - Y} {k}\n' for a, b, k, r in rows)))
    return f(U) / D

def frompin(p):
    with open(p) as g:
        n, L, D = map(int, g.readline().split())
        z = [[f(int(x)) / D for x in s.split()] for s in g if s.strip()]
    for a in z:
        t = a[2]
        while abs(t) > mp.sqrt(2) - 1:
            k = sgn(t)
            t = (t - k) / (1 + t * k)
        a[2] = t
    return (f(L) / D, z)

def readz(p):
    L, z = frompin(p)
    z = np.array(z, float)
    z[:, 2] = 2 * np.arctan(z[:, 2])
    return (float(L), z)

def zapis(p, L, z):
    return pin(p, f(L), [[f(x), f(y), mp.tan(f(t) / 2)] for x, y, t in z], 60)

def sat(a, L, R):
    """Evaluate the two choices of separating normal and their first derivatives."""
    n = len(a)
    i, j = cKDTree(a[:, :2]).query_pairs(1.425 + R * 3, output_type='ndarray').T
    dx, dy = (a[j, :2] - a[i, :2]).T
    q = np.column_stack([a[i, 2], a[i, 2] + np.pi / 2, a[j, 2], a[j, 2] + np.pi / 2])
    x = np.cos(q)
    y = np.sin(q)
    p = dx[:, None] * x + dy[:, None] * y
    x *= np.sign(p)
    y *= np.sign(p)
    p = np.abs(p)
    d = a[j, 2] - a[i, 2]
    H = (1 + np.abs(np.cos(d)) + np.abs(np.sin(d))) * 0.5
    f = p - H[:, None]
    ks = np.argsort(-f, axis=1)
    ix = np.arange(len(i))
    full = []
    for b in range(4):
        k = ks[:, b]
        u = x[ix, k]
        v = y[ix, k]
        c = x * u[:, None] + y * v[:, None]
        s = y * u[:, None] - x * v[:, None]
        mask = (np.arange(4)[None, :] < 2) != (k[:, None] < 2)
        l = np.argmax(c * mask, axis=1)
        r = -dx * v + dy * u
        B = x[ix, l]
        C = y[ix, l]
        r1 = -dx * C + dy * B
        sin = s[ix, l]
        cos = c[ix, l]
        rs = np.where(r + r1 >= 0, 1.0, -1.0)
        ab = np.where(k < 2, 1, -1)
        ca = np.column_stack([i * 3, i * 3 + 1, i * 3 + 2, j * 3, j * 3 + 1, j * 3 + 2])
        VV = []
        FF = []
        for t, w, m, r0, sign in [(u, v, k, r, -rs), (B, C, l, r1, rs)]:
            dg = (sign * cos - sin) * 0.5 * ab
            gap = t * dx + w * dy - (1 + cos + sign * sin) * 0.5
            vv = np.column_stack([t, w, -dg - r0 * (m < 2), -t, -w, dg - r0 * (m >= 2)])
            VV.append(vv)
            FF.append(gap)
        full.append((np.stack(VV, axis=1), np.stack(FF, axis=1), k, l))
    return (full, ca, i, j, p, H)

def rows(a, L, R, alt={}):
    n = len(a)
    full, ca, i, j, p, H = sat(a, L, R)
    VV, FF, k, l = full[0]
    if alt:
        for (m, o), b in alt.items():
            r = (i == m) & (j == o)
            VV[r] = full[b][0][r]
            FF[r] = full[b][1][r]
    c = np.cos(a[:, 2])
    s = np.sin(a[:, 2])
    ids = np.arange(n) * 3
    vals = []
    rhs = []
    cols = []
    for sig in (-1, 1):
        h = (c + sig * s) / 2
        hd = (-s + sig * c) / 2
        for d in (0, 1):
            for j0 in (0, 1):
                r = j0 * 2 - 1
                F = j0 * L - a[:, d] * r - h
                rhs.append(F)
                vals.append(np.column_stack([np.full(n, r), hd, np.full(n, -j0), np.zeros((n, 3))]))
                cols.append(np.column_stack([ids + d, ids + 2, np.full((n, 4), 3 * n)]))
    f = np.r_[FF.ravel(), np.concatenate(rhs)]
    v = np.vstack([VV.reshape(-1, 6), *vals])
    C = np.vstack([np.repeat(ca, 2, axis=0), *cols])
    A = sp.coo_matrix((v.ravel(), (np.repeat(np.arange(len(f)), 6), C.ravel())), shape=(len(f), 3 * n + 1)).tocsr()
    return (A, f, full, i, j, p, H)

def run(a, L, R, alt={}, free=True, fixall=False, go=False, detail=False, cost=None):
    """Solve the sparse LP for changes to centers, angles and side."""
    n = len(a)
    A, f, full, i, j, p, H = rows(a, L, R, alt)
    ix = f < R * 10
    bds = np.zeros((n * 3 + 1, 2))
    bds[:, 0] = -1
    bds[:, 1] = 1
    if not free:
        bds[np.where(abs(a[:, 2]) < 1e-10)[0] * 3 + 2] = 0
    if fixall:
        bds[2::3] = 0
    obj = np.r_[np.zeros(n * 3), 1.0]
    if go:
        obj = np.r_[np.zeros(n * 3 + 1), 1.0]
        M = sp.csr_matrix(np.ones((ix.sum(), 1)) * -1.0)
        B = sp.hstack((A[ix], M))
        bds = np.vstack((bds, [0.0, 10.0]))
        bds[-2, 1] = 0.0
    else:
        B = A[ix]
    if cost is not None:
        obj = cost
    opt = so.linprog(obj, A_ub=B, b_ub=f[ix] / R, bounds=bds, method='highs-ds', options={'threads': 1, 'primal_feasibility_tolerance': 1e-09, 'dual_feasibility_tolerance': 1e-09})
    if not opt.success:
        return None
    w = np.zeros(len(f))
    w[ix] = -opt.ineqlin.marginals
    ww = w[:len(i) * 2].reshape(-1, 2).sum(1)
    if detail:
        print(n, L, R, opt.fun, 'active', (ww > 1e-07).sum())
        best, l = full[0][2:]
        for x in range(1, 4):
            k = full[x][2]
            mask = (k != l) & (ww > 1e-08)
            gap = H - p[np.arange(len(i)), k]
            print(x, 'alt', mask.sum(), '<=0', (mask & (gap < 1e-08)).sum(), '<=.03', (mask & (gap < 0.03)).sum(), '<=.15', (mask & (gap < 0.15)).sum())
        arg = np.where((ww > 1e-09) & (H - p.max(1) > 1e-05))[0]
        print('non-contact active', list(zip(i[arg], j[arg]))[:30])
        print('orig worst', f.min())
    return (opt, ww, i, j, full, p, H)

def slp(L, z, R, free=0, radius=36, rng=np.random.default_rng(42), twist=None):
    """Repeat the LP on high-precision residuals, updating angles by the tangent addition identity."""
    n = len(z)
    u = [basis(a[2]) for a in z]
    A = []
    B = []
    I = []
    J = []
    signs = []

    def add(rhs, pairs):
        if rhs / R > 20 * radius:
            return
        for j, v in pairs:
            I.append(len(B))
            J.append(j)
            A.append(float(v))
        B.append(float(rhs / R))
    for i, (x, y, t) in enumerate(z):
        a, b = u[i]
        h = (a + abs(b)) / 2
        for d, w in enumerate((x, y)):
            for s in (-1, 1) if abs(b) < 10 * radius * R else (sgn(b),):
                h = (a + s * b) / 2
                dh = (-b + s * a) / 2
                add(w - h, [(3 * i + d, -1), (3 * i + 2, dh)])
                add(L - w - h, [(3 * i + d, 1), (3 * i + 2, dh), (3 * n, -1)])
    for i, j in near(z):
        (a, b), (c, d) = (u[i], u[j])
        dx = z[j][0] - z[i][0]
        dy = z[j][1] - z[i][1]
        cs = a * c + b * d
        sn = a * d - b * c
        h = (1 + abs(cs) + abs(sn)) / 2
        coord = [(a, b), (-b, a), (c, d), (-d, c)]
        h0 = [dx * x + dy * y for x, y in coord]
        p = [abs(a) for a in h0]
        best = max(p)
        if best - h > 20 * radius * R:
            continue
        options = [k for k in range(4) if best - p[k] < R * radius * 2]
        k = max(range(4), key=p.__getitem__)
        if twist is not None and len(options) > 1:
            k = twist(options, i, j, p, h0)
        for s in (-1, 1) if abs(sn) < 10 * radius * R else (sgn(sn),):
            t = sgn(cs)
            K = k
            if len(options) > 1 and k % 2 + 2 in options and (k % 2 in options) and (abs(sn) < 10 * radius * R):
                xx, yy = coord[k]
                r = (-dx * yy + dy * xx) * sgn(h0[k])
                K = k % 2 + 2 * int(r * s > 0)
            x, y = coord[K]
            x *= sgn(h0[K])
            y *= sgn(h0[K])
            g = p[K] - (1 + t * cs + s * sn) / 2
            r = -dx * y + dy * x
            dg = (s * cs - t * sn) / 2
            add(g, [(3 * i, x), (3 * i + 1, y), (3 * j, -x), (3 * j + 1, -y), (3 * i + 2, -dg - (K < 2) * r), (3 * j + 2, dg - (K >= 2) * r)])
    A = sp.coo_matrix((A, (I, J)), shape=(len(B), 3 * n + 1)).tocsr()
    b = np.array(B)
    bds = np.zeros((3 * n + 1, 2))
    bds[:, 0] = -radius
    bds[:, 1] = radius
    for i in range(n):
        if not free or (free == 1 and abs(z[i][2]) < 1e-17):
            bds[3 * i + 2] = 0
    opt = so.linprog(np.r_[np.zeros(3 * n), 1.0], A_ub=A, b_ub=b, bounds=bds, method='highs-ds', options={'threads': 1, 'primal_feasibility_tolerance': 1e-10, 'dual_feasibility_tolerance': 1e-10, 'small_matrix_value': 1e-12})
    if not opt.success:
        return None
    d = opt.x[:-1].reshape(-1, 3)
    p = []
    for i, (x, y, t) in enumerate(z):
        r = f(d[i, 2]) * R / 2
        p.append([x + R * d[i, 0], y + R * d[i, 1], (t + r) / (1 - r * t)])
    return (L + R * opt.x[-1], p, opt)


def improve(path, output):
    # First optimize the contact configuration in double precision.
    length, squares = readz(path)
    radius = 0.03
    for _ in range(17):
        squares[:, 2] = (squares[:, 2] + np.pi/4) % (np.pi/2) - np.pi/4
        result = run(squares, length, radius, free=True)
        if result is None:
            radius *= 1.5
            if radius > .3:
                raise RuntimeError("The LP could not find a feasible step")
            continue
        step = result[0]
        length += radius * step.x[-1]
        squares += radius * step.x[:-1].reshape(-1, 3)
        if radius < 2e-12:
            break
        radius *= 0.82 if abs(step.fun) > 0.002 else 0.2
    # Switch to 90-digit residuals, shrinking the LP scale by 10^3 each time.
    with TemporaryDirectory() as work:
        candidate = Path(work) / 'candidate.pin'
        best = zapis(candidate, length, squares)
        Path(output).write_bytes(candidate.read_bytes())
        length, squares = frompin(candidate)
        for exponent in range(-12, -65, -3):
            result = slp(length, squares, f(10)**exponent, 2, 70)
            if result is None:
                continue
            length, squares, _ = result
            side = pin(candidate, length, squares, 70)
            if side < best:
                Path(output).write_bytes(candidate.read_bytes())
                best = side
    print(best)

if __name__ == '__main__':
    improve(*sys.argv[1:])
