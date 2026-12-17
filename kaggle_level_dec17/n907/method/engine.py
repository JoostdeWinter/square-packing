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

