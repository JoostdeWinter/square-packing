"""Sequential LP for a chosen set of candidate contact normals.
Floating point selects a configuration. The separate integer verifier proves it.
"""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from scipy.spatial import cKDTree


def geom(a, L, mode=0, override=None):
    n = len(a)
    i, j = cKDTree(np.array(a[:, :2], float)).query_pairs(1.75, output_type="ndarray").T
    t = a[:, 2]
    c = np.cos(t)
    s = np.sin(t)
    dx = a[j, 0] - a[i, 0]
    dy = a[j, 1] - a[i, 1]
    ux = np.stack((c[i], -s[i], c[j], -s[j]))
    uy = np.stack((s[i], c[i], s[j], c[j]))
    proj = dx * ux + dy * uy
    k = np.argmax(abs(proj), axis=0)
    z = np.arange(len(i))
    if override:
        for (p, q), ac in override.items():
            k[(i == p) & (j == q)] = ac
    x = ux[k, z] * np.sign(proj[k, z])
    y = uy[k, z] * np.sign(proj[k, z])
    # A directed axis belongs to i or j. h = .5 + .5(|cos| + |sin|)
    q = t[j] - t[i]
    C = np.cos(q)
    S = np.sin(q)
    fs = []
    Cs = []
    Js = []

    def add(f, cols, vals):
        fs.append(f)
        Cs.append(np.stack(np.broadcast_arrays(*cols), axis=1))
        Js.append(np.stack(np.broadcast_arrays(*vals), axis=1))

    k0 = k.copy()
    for sig in [1, -1]:
        k = k0.copy()
        r = -dx * y + dy * x
        if sig == -1:
            r = r0
        else:
            r0 = r
        rel = np.where(S < 0, -1, 1) * sig
        swap = (abs(S) < 1e-8) & (((rel * r > 0) & (k < 2)) | ((rel * r < 0) & (k >= 2)))
        k[swap] = (k[swap] + 2) % 4
        x = ux[k, z] * np.sign(proj[k, z])
        y = uy[k, z] * np.sign(proj[k, z])
        mask = (sig == 1) | (np.minimum(abs(S), abs(C)) < 0.32)
        cs = np.where(abs(C) >= abs(S), np.sign(C), np.sign(C) * sig)
        ss = np.where(abs(S) > abs(C), np.sign(S), np.sign(S) * sig)
        ss[S == 0] = sig
        cs[C == 0] = sig
        gap = dx * x + dy * y - (1 + cs * C + ss * S) * 0.5
        gq = (-cs * S + ss * C) * 0.5
        grot = -dx * y + dy * x
        add(
            gap,
            [3 * i, 3 * i + 1, 3 * i + 2, 3 * j, 3 * j + 1, 3 * j + 2],
            [x, y, -gq - grot * (k < 2), -x, -y, gq - grot * (k >= 2)],
        )
    i = np.arange(n)
    for sg in (1, -1):
        H = 0.5 * (c + s * sg)
        D = 0.5 * (-s + c * sg)
        for d in [0, 1]:
            for k in (0, 1):
                r = 2 * k - 1
                add(
                    k * L - r * a[:, d] - H,
                    [3 * i + d, 3 * i + 2, 3 * n, 3 * n, 3 * n, 3 * n],
                    [r, D, -k, 0, 0, 0],
                )
    return np.concatenate(fs), np.vstack(Cs), np.vstack(Js)


def solve(a, L, R, pen=1e-6, mode=0, freeze=False, override=None):
    f, c, j = geom(a, L, mode, override)
    m = f < 5 * R
    c = c[m]
    j = j[m]
    b = f[m] / R
    A = 3 * len(a) + 1
    M = len(b)
    I = np.repeat(np.arange(M), 6)
    J = c.ravel()
    V = np.array(j.ravel(), float)
    obj = np.zeros(A)
    obj[-1] = 1
    bounds = (-1.0, 1.0)
    if pen:
        h = np.arange(A - 1)
        z = np.ones(A - 1)
        I = np.r_[I, M + h, M + h, M + A - 1 + h, M + A - 1 + h]
        J = np.r_[J, h, A + h, h, A + h]
        V = np.r_[V, z, -z, -z, -z]
        obj = np.r_[obj, pen * z]
        b = np.r_[b, 0 * z, 0 * z]
    if freeze:
        bounds = np.array([(-1.0, 1.0)] * len(obj))
        bounds[np.where(abs(a[:, 2]) < 1e-10)[0] * 3 + 2] = 0
    T = coo_matrix((V, (I, J)), shape=(len(b), len(obj))).tocsr()
    o = linprog(
        obj,
        A_ub=T,
        b_ub=np.array(b, float),
        bounds=bounds,
        method="highs",
        options={
            "threads": 1,
            "dual_feasibility_tolerance": 1e-10,
            "primal_feasibility_tolerance": 1e-10,
        },
    )
    if not o.success:
        return None
    return a + R * o.x[: A - 1].reshape(-1, 3), L + R * o.x[A - 1], o.x[A - 1], o


def unbranched(a, L, mode=0, override=None):
    n = len(a)
    i, j = cKDTree(np.array(a[:, :2], float)).query_pairs(1.75, output_type="ndarray").T
    t = a[:, 2]
    c = np.cos(t)
    s = np.sin(t)
    dx = a[j, 0] - a[i, 0]
    dy = a[j, 1] - a[i, 1]
    ux = np.stack((c[i], -s[i], c[j], -s[j]))
    uy = np.stack((s[i], c[i], s[j], c[j]))
    proj = dx * ux + dy * uy
    k = np.argmax(abs(proj), axis=0)
    z = np.arange(len(i))
    if override:
        for (p, q), ac in override.items():
            k[(i == p) & (j == q)] = ac
    x = ux[k, z] * np.sign(proj[k, z])
    y = uy[k, z] * np.sign(proj[k, z])
    # A directed axis belongs to i or j. h = .5 + .5(|cos| + |sin|)
    q = t[j] - t[i]
    C = np.cos(q)
    S = np.sin(q)
    fs = []
    Cs = []
    Js = []

    def add(f, cols, vals):
        fs.append(f)
        Cs.append(np.stack(np.broadcast_arrays(*cols), axis=1))
        Js.append(np.stack(np.broadcast_arrays(*vals), axis=1))

    for sig in [1, -1]:
        mask = (sig == 1) | (np.minimum(abs(S), abs(C)) < 0.32)
        cs = np.where(abs(C) >= abs(S), np.sign(C), np.sign(C) * sig)
        ss = np.where(abs(S) > abs(C), np.sign(S), np.sign(S) * sig)
        ss[S == 0] = sig
        cs[C == 0] = sig
        gap = dx * x + dy * y - (1 + cs * C + ss * S) * 0.5
        gq = (-cs * S + ss * C) * 0.5
        grot = -dx * y + dy * x
        add(
            gap,
            [3 * i, 3 * i + 1, 3 * i + 2, 3 * j, 3 * j + 1, 3 * j + 2],
            [x, y, -gq - grot * (k < 2), -x, -y, gq - grot * (k >= 2)],
        )
    i = np.arange(n)
    for sg in (1, -1):
        H = 0.5 * (c + s * sg)
        D = 0.5 * (-s + c * sg)
        for d in [0, 1]:
            for k in (0, 1):
                r = 2 * k - 1
                add(
                    k * L - r * a[:, d] - H,
                    [3 * i + d, 3 * i + 2, 3 * n, 3 * n, 3 * n, 3 * n],
                    [r, D, -k, 0, 0, 0],
                )
    return np.concatenate(fs), np.vstack(Cs), np.vstack(Js)


def stats(a):
    t = a[:, 2]
    c = np.cos(t)
    s = np.sin(t)
    r = (abs(c) + abs(s)) * 0.5
    p = (a[:, :2] - r[:, None]).min(axis=0)
    q = (a[:, :2] + r[:, None]).max(axis=0)
    L = max(q - p)
    i, j = cKDTree(a[:, :2]).query_pairs(1.415, output_type="ndarray").T
    dx = a[j, 0] - a[i, 0]
    dy = a[j, 1] - a[i, 1]
    J = np.maximum.reduce(
        [abs(dx * c[k] + dy * s[k]) for k in (i, j)]
        + [abs(dy * c[k] - dx * s[k]) for k in (i, j)]
    )
    Q = t[i] - t[j]
    sh = (1 + abs(np.sin(Q)) + abs(np.cos(Q))) * 0.5
    return L, float(np.max(sh / J)), (p + q - L) * 0.5


def quick(a, L, tol=2e-7, niters=5):
    a = a.astype(np.longdouble)
    a[abs(a[:, 2]) < 2e-12, 2] = 0
    R = tol
    for step in range(niters):
        resp = solve(a, L, R, 0, freeze=True)
        if resp is None:
            R *= 1.6
            continue
        b, H, r, o = resp
        if step == 0 and H >= L - 1e-13 and R >= 1.0e-6:
            R = 1e-8
            continue
        a, L = b, H
        g = unbranched(b, H)[0].min()
        if g > -1.2e-17 and abs(r) < 0.025:
            break
        R = max(20 * abs(g), R * min(0.1, max(0.0002, 2 * abs(r))), 3e-15)
    return a, L


def wide(a, L):
    a[abs(a[:, 2]) < 2e-11, 2] = 0
    l = L
    for s in range(16):
        r0 = 0.0001
        if s == 0:
            R = r0
        resp = solve(a, L, R, 0, freeze=False)
        if resp is None:
            R *= 1.6
            continue
        b, H, r, o = resp
        if s == 0 and H >= L - 1e-13:
            break
        a, L = b, H
        g = unbranched(b, H)[0].min()
        if g > -1.2e-17 and abs(r) < 0.025:
            break
        if abs(r) < 0.001:
            R = max(-g * 10, R * min(0.1, max(0.001, 5 * abs(r))), 3e-15)
        else:
            R = max(-g * 10, R * min(1.6, max(0.3, 10 * abs(r))), 3e-15)
    return a, L


def lp(a, L, R, fixed, override=None):
    f, c, j = geom(a, L, override=override)
    m = f < 6 * R
    f, c, j = f[m], c[m], j[m]
    n = len(a)
    A = coo_matrix(
        (np.array(j.ravel(), float), (np.repeat(np.arange(len(f)), 6), c.ravel())),
        shape=(len(f), 3 * n + 1),
    ).tocsr()
    bounds = np.array([(-1.0, 1.0)] * (3 * n + 1))
    bounds[np.where(abs(a[:, 2]) < 1e-10)[0] * 3 + 2] = 0
    for i, t in fixed.items():
        bounds[i * 3 + 2] = float((t - a[i, 2]) / R)
    o = linprog(
        np.r_[np.zeros(3 * n), 1.0],
        A_ub=A,
        b_ub=np.asarray(f / R, float),
        bounds=bounds,
        method="highs",
        options={
            "threads": 1,
            "dual_feasibility_tolerance": 1e-10,
            "primal_feasibility_tolerance": 1e-10,
        },
    )
    if not o.success:
        return None
    return a + R * o.x[:-1].reshape(-1, 3), L + R * o.x[-1], o.x[-1]


def correct(a, L, R, fixed, it=9, verbose=False):
    for step in range(it):
        res = lp(a, L, R, fixed)
        if res is None:
            R *= 1.8
            if verbose:
                print("fail", step, R, flush=True)
            continue
        a, L, r = res
        g = geom(a, L)[0].min()
        if verbose:
            print("iter", len(a), step, float(R), float(g), float(r), L, flush=True)
        if g > -1.9e-17 and step > 0:
            break
        R = max(20 * abs(g), R * min(0.1, max(0.0001, 2 * abs(r))), 3e-15)
    return a, L


def pack(a, pad="1e-17"):
    U = 10**22
    u = np.longdouble(str(U))
    i, j = cKDTree(a[:, :2].astype(float)).query_pairs(1.43, output_type="ndarray").T
    dx, dy = (a[j, :2] - a[i, :2]).T
    c = np.cos(a[:, 2])
    s = np.sin(a[:, 2])
    p = np.maximum.reduce(
        [abs(dx * c[k] + dy * s[k]) for k in (i, j)]
        + [abs(dy * c[k] - dx * s[k]) for k in (i, j)]
    )
    da = a[i, 2] - a[j, 2]
    scale = ((1 + abs(np.cos(da)) + abs(np.sin(da))) / (2 * p)).max() + np.longdouble(pad)
    rows = []
    for x, y, t in np.column_stack(
        (np.rint(a[:, :2] * scale * u), np.rint(np.tan(a[:, 2] / 2) * u))
    ):
        x, y, t = int(x), int(y), int(t)
        d = U * U + t * t
        r = (U * (abs(U * U - t * t) + abs(2 * U * t)) + 2 * d - 1) // (2 * d)
        rows.append((x, y, t, r))
    X = min(x - r for x, y, t, r in rows)
    Y = min(y - r for x, y, t, r in rows)
    H = max(max(x - X, y - Y) + r for x, y, t, r in rows)
    return len(rows), H, U, [(x - X, y - Y, t) for x, y, t, r in rows]


from decimal import Decimal as D, getcontext
import mpmath as mp

getcontext().prec = 90
mp.mp.dps = 90
B = 10**78


def trig(t):
    q = mp.mpf(t) / B
    return int(mp.nint(mp.cos(q) * B)), int(mp.nint(mp.sin(q) * B))


def finish(a, L, params, large, check):
    # Integer residuals at 78 places, double precision LP steps in a
    # shrinking box. Parameters are pinned angles from a contact solve.
    n = len(a)
    L = int(D(str(L)) * B)
    a = [[int(D(str(q)) * B) for q in r] for r in a]
    fixed = {3 * int(k) + 2: int(D(val) * B) for k, val in params.items()}
    powers = (7, 10) if large else (5, 8)
    pairs = sorted(cKDTree([[x / B, y / B] for x, y, t in a]).query_pairs(1.43))
    u = [trig(t) for x, y, t in a]
    for power in powers + (13, 16, 21, 27, 33, 39, 45, 51, 57, 63):
        if power <= 16:
            u = [trig(t) for x, y, t in a]
        rad = 10 ** (78 - power)
        I = []
        J = []
        V = []
        b = []
        m = n * 3

        def add(g, row):
            if g > 6 * rad * B:
                return
            b.append(g / (2 * rad * B))
            for j, w in row:
                if w:
                    I.append(len(b) - 1)
                    J.append(j)
                    V.append(w)

        for i, (x, y, t) in enumerate(a):
            c, s = u[i]
            k = i * 3
            for h in (1, -1):
                d = (h * c - s) / (2 * B)
                r = c + s * h
                for l, v in ((k, x), (k + 1, y)):
                    if v < B:
                        add(B * (2 * v - r), [(l, -1), (k + 2, d)])
                    if L - v < B:
                        add(B * (2 * (L - v) - r), [(l, 1), (k + 2, d), (m, -1)])
        for i, j in pairs:
            x, y, t = a[i]
            X, Y, ang = a[j]
            dx = X - x
            dy = Y - y
            c, s = u[i]
            C, S = u[j]
            q, z, p = max(
                [(c, s, i), (-s, c, i), (C, S, j), (-S, C, j)],
                key=lambda w: abs(w[0] * dx + w[1] * dy),
            )
            if q * dx + z * dy < 0:
                q, z = -q, -z
            gap = 2 * (q * dx + z * dy) - B * B
            co = c * C + s * S
            si = c * S - s * C
            if gap - abs(co) - abs(si) > 6 * rad * B:
                continue
            pt = (q * dy - z * dx) / (B * B)
            q = q / B
            z = z / B
            for cc, ss in (
                [(1, 1), (1, -1)]
                if co > abs(si)
                else [(1, 1 if si > 0 else -1), (-1, 1 if si > 0 else -1)]
            ):
                dt = (co * ss - si * cc) / (2 * B * B)
                add(
                    gap - cc * co - ss * si,
                    [
                        (3 * i, q),
                        (3 * i + 1, z),
                        (3 * i + 2, -dt - pt * (p == i)),
                        (3 * j, -q),
                        (3 * j + 1, -z),
                        (3 * j + 2, dt - pt * (p == j)),
                    ],
                )
        M = coo_matrix((V, (I, J)), shape=(len(b), m + 1)).tocsr()
        bounds = [(-1.0, 1.0)] * (m + 1)
        for i, (_, _, v) in enumerate(a):
            if v == 0:
                bounds[3 * i + 2] = (0.0, 0.0)
        for k in fixed:
            bounds[k] = ((fixed[k] - a[k // 3][k % 3]) / rad,) * 2
        o = linprog(
            np.r_[np.zeros(m), 1.0],
            A_ub=M,
            b_ub=b,
            bounds=bounds,
            method="highs",
            options={
                "threads": 1,
                "dual_feasibility_tolerance": 1e-10,
                "primal_feasibility_tolerance": 1e-10,
            },
        )
        if not o.success:
            raise RuntimeError(("LP", power, min(b)))
        for i in range(n):
            w = [int(rad * v) for v in o.x[3 * i : 3 * i + 3]]
            for j in range(3):
                a[i][j] += w[j]
            if w[2] and power >= 16:
                h = w[2]
                co = B - h * h // (2 * B) + h**4 // (24 * B**3)
                si = h - h**3 // (6 * B**2) + h**5 // (120 * B**4)
                c, s = u[i]
                u[i] = ((co * c - si * s) // B, (si * c + co * s) // B)
        L += int(rad * o.x[m])
    U = 10**65
    rows = [(x * U // B, y * U // B, s * U // (B + c)) for (x, y, t), (c, s) in zip(a, u)]
    for i in (0, 1, 2, 4, 8, 16, 24, 32, 40, 44):
        d = 10**i
        r = [(x + x * d // U + d, y + y * d // U + d, t) for x, y, t in rows]
        H = L * U // B + (L // B + 4) * d
        try:
            check(n, H, U, r)
            return n, H, U, r
        except ValueError:
            pass
    else:
        raise RuntimeError("round")
