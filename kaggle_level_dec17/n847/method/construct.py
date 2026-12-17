"""Reproduce the 847-square diagonal strip from a 19-square end of n = 534."""
import ctypes as C
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import clarabel as cl
import numpy as np
from scipy.spatial import cKDTree
import scipy.sparse as sp
import engine
import relaxation as slp

ROOT = Path(__file__).resolve().parent
P, Q = 29, 27
D = 29.591769348430500109425389138787 - P
PROFILE = (7, 3, 7, 7, 3, 4, -3, -3, -7)


def endpoint(mirror=False):
    a = np.loadtxt(ROOT / "end534.tsv", float)
    for k in range(2):
        t = a[:, k] - .5 - .5960431166317
        move = (abs(t - np.rint(t)) < .028) & (abs(a[:, 2]) < .04)
        a[move, k] += D - .59604311663167
    if mirror:
        a = a[:, [1, 0, 2]].copy()
        a[:, :2] = [P + D, Q + D] - a[:, :2]
        a[:, 2] = (-a[:, 2] + .252) % (np.pi/2) - .252
    return a


def stations():
    rows, along = [], [0.]
    h = offset = 0
    for part in PROFILE:
        n = abs(part)
        m = round(n / np.sqrt(2))
        along.extend(h + j*n/m for j in range(1, m + 1))
        for j in range(n):
            c = offset + (int(np.sign(part)) if j and j % 2 == 0 else 0)
            rows.append((h + j, c, 3 if j == 0 else 2))
        h += n
        if n % 2:
            offset += int(np.sign(part))
    rows.append((h, offset, 3))
    assert (h, offset, len(along)) == (44, 2, 32)
    return rows, np.asarray(along)


def tilted(rows, along):
    c = np.array([row[1] for row in rows])
    center = np.r_[0, .25*(c[:-2] + 2*c[1:-1] + c[2:]), c[-1]]
    cross = np.interp(along, np.arange(len(c)), center)
    i = np.arange(len(along))
    lo, hi = np.maximum(0, i - 1), np.minimum(len(i) - 1, i + 1)
    slope = (cross[hi] - cross[lo]) / (along[hi] - along[lo])
    theta = np.pi/4 - .29*np.clip(slope, -.55, .55)
    joints = np.flatnonzero([z[2] == 3 for z in rows])
    widths = np.where(np.isin(along, joints), 4, 3)
    j = np.repeat(i, widths)
    ix = np.arange(len(j)) - np.cumsum(np.r_[0, widths[:-1]])[j] - .5*(widths[j]-1)
    x = (along[j] + 1 + D + cross[j])/2 - ix*np.sin(theta[j])
    y = (along[j] + 1 + D - cross[j])/2 + ix*np.cos(theta[j])
    # Each end fragment already contains one group of four.
    return np.column_stack([x, y, theta[j]])[4:-4] + [3, 2, 0]


def grid(rows):
    a = []
    for h, center, width in rows:
        k = h + 5
        i0 = (k + center + 2 - width)//2
        for i in range(max(k+1-Q, 0), min(P, k+1)):
            if i < i0:
                a.append([i+.5, k-i+.5+D, 0.])
            if i >= i0 + width:
                a.append([i+.5+D, k-i+.5, 0.])
    return np.asarray(a)


def compile_fit(tmp):
    lib = Path(tmp) / "rect.so"
    subprocess.run([os.environ.get("CXX", "g++"), "-std=c++17", "-O3", "-ffast-math",
                    "-march=native", "-shared", "-fPIC", str(ROOT / "rect.cpp"), "-o", str(lib)], check=True)
    fit = C.CDLL(str(lib)).minimize
    fit.argtypes = [C.c_int, C.c_void_p, C.c_void_p, C.c_double, C.c_double,
                    C.c_double, C.c_double, C.c_int, C.c_double]
    fit.restype = C.c_double
    return fit


def initial(fit):
    rows, along = stations()
    w = np.vstack([endpoint(), endpoint(True), tilted(rows, along)])
    g = grid(rows)
    assert len(w) + len(g) == P*Q + 6
    fixed = g[cKDTree(w[:, :2]).query(g[:, :2])[0] < 1.9]
    for eps, steps in [(7.e-5, 200), (1.2e-5, 420), (2.e-6, 920), (1.e-7, 1500), (1.e-9, 2480)]:
        group = np.arange(len(w), dtype=np.int32)
        group[abs(w[:, 2]) < .012] = -1
        mask = np.r_[np.full(len(fixed), -2, dtype=np.int32), group]
        z = np.ascontiguousarray(np.vstack([fixed, w]), float)
        z[:, :2] -= .5*np.array([P+D, Q+D])
        fit(len(z), z.ctypes.data, mask.ctypes.data, P+D, Q+D, eps, 0., steps, 1.e-26)
        z[:, :2] += .5*np.array([P+D, Q+D])
        w = z[len(fixed):]
    x = np.vstack([w, g])
    x[:, 2] = (x[:, 2] + np.pi/4) % (np.pi/2) - np.pi/4
    return x, len(w)


def polish(z, m):
    # Only the strip, its two ends and the high-wall shifts of the grid are free.
    near = cKDTree(z[:m,:2]).query(z[m:,:2])[0] < 2.02
    idx = np.r_[np.arange(m), m + np.flatnonzero(near)]
    a = z[idx].copy()
    offsets = a[m:,:2] - .5 - (P+D)
    high = abs(offsets - np.rint(offsets)) < 1.e-10
    i, j = np.where(high)
    v = np.r_[3*m + 3*i + j, 3*len(a)]
    I = np.r_[np.arange(3*m), v]
    J = np.r_[np.arange(3*m), np.full(len(v), 3*m)]
    mapping = sp.csc_matrix((np.ones(len(I)), (I, J)), shape=(3*len(a)+1, 3*m+1))
    ident = sp.eye(3*m+1, format="csc")
    obj = np.zeros(3*m+1)
    obj[-1] = 1.
    box = np.ones(2*len(obj))
    settings = cl.DefaultSettings()
    settings.verbose = False
    settings.max_threads = 1
    settings.max_iter = 47
    settings.tol_feas = settings.tol_gap_abs = settings.tol_gap_rel = 1.e-10
    L, R, reg = P + D, .012, .002
    prev = None
    for step in range(130):
        f, c, j = engine.geom(a, L)
        # Shift the top-wall inequality to account for the shorter height.
        top = (c[:,3] == 3*len(a)) & (c[:,0] % 3 == 1) & (j[:,0] > 0)
        f[top] += Q - P
        keep = f < 5.*R + 2.e-12
        f, c, j = f[keep], c[keep], j[keep]
        linear = sp.csr_matrix((j.ravel(), (np.repeat(np.arange(len(f)), 6), c.ravel())),
                               shape=(len(f), 3*len(a)+1)) @ mapping
        linear.eliminate_zeros()
        use = np.diff(linear.indptr) > 0
        mat = sp.vstack((linear[use], ident, -ident), format="csc")
        rhs = np.r_[f[use]/R, box]
        sol = cl.DefaultSolver(ident*(reg*R), obj, mat, rhs,
                               [cl.NonnegativeConeT(mat.shape[0])], settings).solve()
        if sol.status not in (cl.SolverStatus.Solved, cl.SolverStatus.AlmostSolved,
                              cl.SolverStatus.InsufficientProgress):
            R *= 1.8
            continue
        x = mapping @ sol.x * R
        b, V = a + x[:-1].reshape(-1, 3), L + x[-1]
        g = slp.geom(b, V-P, P, Q)[0].min()
        if step >= 4 and abs(V-L) < 4.e-11 and g > -1.e-10:
            a, L = b, V
            break
        if prev is not None:
            dv = b - a
            trend = np.sum(dv*prev) / (1.e-22 + np.linalg.norm(prev)*np.linalg.norm(dv))
            if trend < -.4:
                reg = min(.25, reg*1.67)
                R *= .46
            if trend > .67:
                reg = max(1.e-7, reg*.64)
        prev = b - a
        a, L = b, V
        R = max(1.e-8, -4*g, min(.09, R*1.15, max(abs(x))*1.3))
    y = z.copy()
    t = z[:,:2] - .5 - D
    y[:,:2] += (abs(t - t.round()) < 1.e-8)*(L-P-D)
    y[idx] = a
    return y, L


def build(out):
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as tmp:
        z, m = initial(compile_fit(tmp))
    a, L = polish(z, m)
    y = np.array(a, np.longdouble)
    margin = np.longdouble(L-P)
    rows = [[i+.5, j+.5+margin, 0.] for j in range(Q, P) for i in range(P)]
    y = np.vstack([y, rows])
    assert len(y) == 847
    y[:,2] = (y[:,2] + np.pi/4) % (np.pi/2) - np.pi/4
    y[abs(y[:,2]) < 1.e-11, 2] = 0.
    H = np.longdouble(L)
    gap = engine.geom(y, H)[0].min()
    y, H = engine.correct(y, H, max(2.e-8, -5*gap), {})
    n, h, q, rows = engine.pack(y)
    text = f"{n} {h} {q}\n" + "".join(f"{x} {y} {t}\n" for x, y, t in rows)
    path = out / "n-0847.txt"
    path.write_text(text)
    print("Side", h, "/", q)
    print("Matches included witness", text == (ROOT / "n-0847.txt").read_text())


if __name__ == "__main__":
    build(Path(sys.argv[1]) if len(sys.argv)>1 else Path("rebuilt"))
