"""Separating-axis inequalities and sequential LP relaxation for unit squares.
    
The last variable is the common fractional part of the container dimensions.
Problem optimizes only the strip and its immediate neighbors. relax then
admits displacements and rotations of every square in the rectangle.
"""
import os
import warnings
import numpy as np
from scipy.optimize import linprog, OptimizeWarning
from scipy.sparse import coo_matrix
from scipy.spatial import cKDTree

warnings.filterwarnings("ignore", category=OptimizeWarning, message="Unrecognized options.*")

def read(p):
    return (np.loadtxt(p, skiprows=1, dtype=np.longdouble), np.longdouble(open(p).readline().strip()))

def write(p, a, L):
    with open(p, 'w') as f:
        print(L, file=f)
        for q in a:
            print(*q, file=f)

def square_geometry(a, L, mode=0, override=None):
    n = len(a)
    i, j = cKDTree(np.array(a[:, :2], float)).query_pairs(1.75, output_type='ndarray').T
    t = a[:, 2]
    c = np.cos(t)
    s = np.sin(t)
    dx = a[j, 0] - a[i, 0]
    dy = a[j, 1] - a[i, 1]
    ux = np.stack((c[i], -s[i], c[j], -s[j]))
    uy = np.stack((s[i], c[i], s[j], c[j]))
    proj = dx * ux + dy * uy
    k = np.argmax(abs(proj) + mode * np.random.rand(*proj.shape), axis=0)
    z = np.arange(len(i))
    if override:
        for (p, q), ac in override.items():
            k[(i == p) & (j == q)] = ac
    x = ux[k, z] * np.sign(proj[k, z])
    y = uy[k, z] * np.sign(proj[k, z])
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
        swap = (abs(S) < 1e-08) & ((rel * r > 0) & (k < 2) | (rel * r < 0) & (k >= 2))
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
        add(gap, [3 * i, 3 * i + 1, 3 * i + 2, 3 * j, 3 * j + 1, 3 * j + 2], [x, y, -gq - grot * (k < 2), -x, -y, gq - grot * (k >= 2)])
    i = np.arange(n)
    for sg in (1, -1):
        H = 0.5 * (c + s * sg)
        D = 0.5 * (-s + c * sg)
        for d in [0, 1]:
            for k in (0, 1):
                r = 2 * k - 1
                add(k * L - r * a[:, d] - H, [3 * i + d, 3 * i + 2, 3 * n, 3 * n, 3 * n, 3 * n], [r, D, -k, 0, 0, 0])
    return (np.concatenate(fs), np.vstack(Cs), np.vstack(Js))

def geom(a, L, p, q, mode=0, override=None):
    f, c, j = square_geometry(a, q + L, mode=mode, override=override)
    xmax = (c[:, 3] == 3 * len(a)) & (c[:, 0] % 3 == 0) & (j[:, 0] > 0)
    f[xmax] += p - q
    return (f, c, j)

def lp(a, L, p, q, R, freeze=True, mode=0, pen=0, override=None, fix={}):
    n = len(a)
    f, c, j = geom(a, L, p, q, mode=mode, override=override)
    m = f < 5 * R
    c, j, f = (c[m], j[m], f[m])
    M = len(f)
    A = 3 * n + 1
    I = np.repeat(np.arange(M), 6)
    J = c.ravel()
    V = np.array(j.ravel(), float)
    obj = np.zeros(A)
    obj[-1] = 1.0
    rhs = np.array(f / R, float)
    if pen:
        h = np.arange(A - 1)
        z = np.ones(A - 1)
        I = np.r_[I, M + h, M + h, M + A - 1 + h, M + A - 1 + h]
        J = np.r_[J, h, A + h, h, A + h]
        V = np.r_[V, z, -z, -z, -z]
        obj = np.r_[obj, pen * z]
        rhs = np.r_[rhs, 0 * z, 0 * z]
    C = coo_matrix((V, (I, J)), shape=(len(rhs), len(obj))).tocsr()
    bounds = np.array([(-1.0, 1.0)] * len(obj))
    if freeze:
        bounds[np.where(abs(a[:, 2]) < 1e-10)[0] * 3 + 2] = 0
    for i, t in fix.items():
        bounds[i * 3 + 2] = float((t - a[i, 2]) / R)
    o = linprog(obj, A_ub=C, b_ub=rhs, bounds=bounds, method='highs', options={'threads': 1, 'dual_feasibility_tolerance': 1e-10, 'primal_feasibility_tolerance': 1e-10})
    if not o.success:
        return None
    return (a + R * o.x[:A - 1].reshape(-1, 3), L + R * o.x[A - 1], o.x[A - 1], o)

def relax(a, L, p, q, R=0.15, freeze=True, mode=0, pen=0, it=16, verbose=False, stop=1, fix={}):
    start = L
    for i in range(it):
        z = lp(a, L, p, q, R, freeze, mode * R if i < 2 else 0, pen, fix=fix)
        if z is None:
            R *= 1.6
            continue
        b, H, r, o = z
        g = geom(b, H, p, q)[0].min()
        if verbose:
            print('step', i, R, H, g, flush=True)
        if i < 2 and H > stop + 0.003:
            return (b, H, g)
        if i >= 2 and H > stop + 0.0002:
            return (b, H, g)
        a, L = (b, H)
        if i >= 2 and g > -1e-17 and (abs(r) < 0.98):
            return (b, H, g)
        R = max(min(0.17, 8 * abs(g)), R * min(0.3, max(0.0001, 2 * abs(r))), 3e-15)
    return (a, L, geom(a, L, p, q)[0].min())

class Problem:

    def __init__(self, a, p, q, D=None):
        self.p = p
        self.q = q
        self.a = a.copy()
        self.n = len(a)
        diff = a[:, :2] - 0.5
        lo = abs(diff - np.rint(diff)) < 1e-12
        hi = abs(diff - D - np.rint(diff - D)) < 1e-12
        mask = (lo | hi).all(axis=1) & (a[:, 2] == 0)
        active = ~mask
        close = cKDTree(a[active, :2].astype(float)).query(a[:, :2].astype(float))[0] < 1.99
        order = np.r_[np.where(active)[0], np.where(mask & close)[0]]
        self.z = a[order].copy()
        self.d = hi.astype(float)
        self.idx = order
        self.fix = mask
        self.m = int(active.sum())
        self.ng = 3 * self.m
        N = len(order) * 3
        self.i = np.r_[np.minimum(np.arange(N), self.ng), self.ng]
        self.weights = np.r_[np.ones(self.ng), np.column_stack([self.d[order[self.m:]], np.zeros(len(order) - self.m)]).ravel(), 1.0]
        self.L = D
        self.base = D

    def lp(self, R, freeze=True, mode=0, pen=0):
        a = self.z
        L = self.L
        f, c, j = geom(a, L, self.p, self.q, mode=mode)
        m = (f < 5 * R) & (c[:, 0] < self.ng)
        c, j, f = (c[m], j[m], f[m])
        M = len(f)
        A = self.ng + 1
        I = np.repeat(np.arange(M), 6)
        J = self.i[c.ravel()]
        V = np.array(j.ravel() * self.weights[c.ravel()], float)
        obj = np.zeros(A)
        obj[-1] = 1.0
        rhs = np.array(f / R, float)
        if pen:
            h = np.arange(A - 1)
            z = np.ones(A - 1)
            I = np.r_[I, M + h, M + h, M + A - 1 + h, M + A - 1 + h]
            J = np.r_[J, h, A + h, h, A + h]
            V = np.r_[V, z, -z, -z, -z]
            obj = np.r_[obj, pen * z]
            rhs = np.r_[rhs, 0 * z, 0 * z]
        C = coo_matrix((V, (I, J)), shape=(len(rhs), len(obj))).tocsr()
        bounds = np.array([(-1.0, 1.0)] * len(obj))
        if freeze:
            bounds[np.where(abs(a[:self.m, 2]) < 1e-10)[0] * 3 + 2] = 0
        o = linprog(obj, A_ub=C, b_ub=rhs, bounds=bounds, method='highs', options={'threads': 1, 'time_limit': 6.0, 'maxiter': 6000, 'dual_feasibility_tolerance': 1e-10, 'primal_feasibility_tolerance': 1e-10})
        if not o.success:
            return None
        self.z += R * (o.x[self.i[:-1]] * self.weights[:-1]).reshape(-1, 3)
        self.L += R * o.x[A - 1]
        return (o.x[A - 1], o)

    def solve(self, R=0.16, it=10, freeze=True, stop=1, mode=0, pen=0, verbose=False):
        for i in range(it):
            z = self.lp(R, freeze, mode * R if i < 2 else 0, pen)
            if z is None:
                R *= 1.6
                continue
            r, o = z
            g = geom(self.z, self.L, self.p, self.q)[0].min()
            if verbose:
                print('step', i, R, self.L, g, flush=True)
            if i < 2 and self.L > stop + 0.003:
                break
            if i >= 2 and self.L > stop + 0.0002:
                break
            if i >= 2 and g > -1e-17 and (abs(r) < 0.97):
                break
            R = max(min(0.17, 8 * abs(g)), R * min(0.3, max(0.0001, 2 * abs(r))), 3e-15)
        return self.result()

    def result(self):
        b = self.a.copy()
        b[self.fix, :2] += self.d[self.fix] * (self.L - self.base)
        b[self.idx] = self.z
        return (b, self.L, geom(self.z, self.L, self.p, self.q)[0].min())
