"""Sequential linear and quadratic programs on separating axes."""
import numpy as np
from scipy.spatial import cKDTree
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
import scipy.sparse as sp
import clarabel
import warnings
warnings.filterwarnings("ignore",message="Unrecognized options detected")
def geom(a, L, mode=0, override=None):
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
    k = np.argmax(abs(proj), axis=0)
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

def pairs(p, D):
    i, j = cKDTree(p[:, :2]).query_pairs(D, output_type='ndarray').T
    c = np.cos(p[:, 2])
    s = np.sin(p[:, 2])
    a = np.c_[c[i], -s[i], c[j], -s[j]]
    b = np.c_[s[i], c[i], s[j], c[j]]
    x, y = (p[j, :2] - p[i, :2]).T
    o = a * x[:, None] + b * y[:, None]
    sign = np.where(o < 0, -1.0, 1.0)
    a *= sign
    b *= sign
    h = c[j] * c[i] + s[j] * s[i]
    g = s[j] * c[i] - c[j] * s[i]
    return (i, j, a, b, abs(o) - (1 + abs(g) + abs(h))[:, None] * 0.5, h, g)

def system(p, L, r, force={}, bias=None, ignore=None, returnID=False, Nfree=None):
    n = len(p)
    m = n * 3
    T = 4.5 * r + 1e-10
    i, j, a, b, v, C, S = pairs(p, min(1.42 + 3 * r, 2.4))
    W = np.arange(len(i))
    if bias is None:
        k = np.argmax(v, axis=1)
    else:
        d = bias[j, :2] - bias[i, :2]
        dd = p[j, :2] - p[i, :2] + d
        z = v + a * d[:, 0, None] + b * d[:, 1, None] + (a * dd[:, 1, None] - b * dd[:, 0, None]) * np.repeat(np.c_[bias[i, 2], bias[j, 2]], 2, axis=1)
        k = np.argmax(z, axis=1)
    if force:
        for t in range(len(i)):
            u = force.get((i[t], j[t]))
            if u is not None:
                k[t] = u
    g = v[W, k]
    mask = g < T
    if Nfree is not None:
        mask &= i < Nfree
    if ignore:
        for t in np.flatnonzero(mask):
            if (i[t], j[t]) in ignore:
                mask[t] = False
    Q = W[mask]
    H = np.r_[Q, Q[np.abs(C[Q]) < T], Q[np.abs(S[Q]) < T]]
    Z = len(Q)
    Y = Z + np.sum(abs(C[Q]) < T)
    ca = np.where(C[H] >= 0, 1.0, -1.0)
    sa = np.where(S[H] >= 0, 1.0, -1.0)
    ca[Z:Y] *= -1
    sa[Y:] *= -1
    rhs = g[H].copy()
    rhs[Z:Y] += abs(C[H[Z:Y]])
    rhs[Y:] += abs(S[H[Y:]])
    dh = 0.5 * (sa * C[H] - ca * S[H])
    u = k[H]
    ax = a[H, u]
    ay = b[H, u]
    I = i[H]
    J = j[H]
    x, y = (p[J, :2] - p[I, :2]).T
    dv = ax * y - ay * x
    val = np.c_[ax, ay, -dh - dv * (u < 2), -ax, -ay, dh - dv * (u >= 2)].ravel()
    col = np.c_[I * 3, I * 3 + 1, I * 3 + 2, J * 3, J * 3 + 1, J * 3 + 2].ravel()
    row = np.repeat(np.arange(len(H)), 6)
    pc = np.cos(p[:, 2])
    ps = np.sin(p[:, 2])
    c = abs(pc)
    s = abs(ps)
    w = np.c_[p[:, :2], L - p[:, :2]] - 0.5 * (c + s)[:, None]
    ii, jj = np.where(w[:Nfree] < T)
    mp = s[ii] < T
    mp2 = c[ii] < T
    wi = np.r_[ii, ii[mp], ii[mp2]]
    wj = np.r_[jj, jj[mp], jj[mp2]]
    hh = np.r_[w[ii, jj], (w[ii, jj] + s[ii])[mp], (w[ii, jj] + c[ii])[mp2]]
    df = np.where(ps[wi] >= 0, 1.0, -1.0) * pc[wi]
    de = np.where(pc[wi] >= 0, 1.0, -1.0) * ps[wi]
    df[len(ii):len(ii) + sum(mp)] *= -1
    de[len(ii) + sum(mp):] *= -1
    Wv = np.c_[np.sign(wj - 1.5), 0.5 * (df - de), -(wj > 1).astype(float)].ravel()
    Wc = np.c_[wi * 3 + wj % 2, wi * 3 + 2, np.full(len(wi), m)].ravel()
    Wr = np.repeat(len(H) + np.arange(len(wi)), 3)
    A = sp.csc_matrix((np.r_[val, Wv], (np.r_[row, Wr], np.r_[col, Wc])), shape=(len(H) + len(wi), m + 1))
    if returnID:
        return (A, np.r_[rhs, hh], (I, J, u, wi, wj))
    return (A, np.r_[rhs, hh])

def proj(a, L, v=0, free=None):
    n = len(a)
    i = np.arange(3 * n + 1)
    j = i.copy()
    x = a[:, :2] - 0.5
    lo = abs(x - np.round(x)) < 3e-09
    hi = abs(x - L - np.round(x - L)) < 3e-09
    axis = abs(a[:, 2]) < 1e-10
    if v >= 1:
        dist = cKDTree(a[~axis, :2]).query(a[:, :2])[0]
        axis &= dist > 1.82 if v == 1 else dist > 3.1
    if free is not None:
        axis[np.asarray(free, int)] = False
    j[:-1].reshape(n, 3)[np.column_stack([lo, axis]) & axis[:, None]] = -1
    j[:-1].reshape(n, 3)[np.column_stack([hi, np.zeros(n, bool)]) & axis[:, None]] = 3 * n
    valid, pi = np.unique(j, return_inverse=True)
    if valid[0] < 0:
        pi -= 1
        valid = valid[1:]
    m = pi >= 0
    return sp.csc_matrix((np.ones(m.sum()), (i[m], pi[m])), shape=(3 * n + 1, len(valid)))

class Fast:

    def __init__(self, a, L, v=0, free=None):
        self.T = T = proj(a, L, v, free)
        self.m = m = T.shape[1]
        self.eye = sp.eye(m, format='csc')
        self.q = np.zeros(m)
        self.q[-1] = 1.0
        self.s = s = clarabel.DefaultSettings()
        s.verbose = False
        s.max_threads = 1
        s.max_iter = 47
        s.tol_feas = s.tol_gap_abs = s.tol_gap_rel = 8e-10

    def step(self, a, L, r, mu=0.002, extra=None, cost=None, override={}, lp=False):
        B, b = self.data(a, L, r, override)
        q = self.q if cost is None else self.q + self.T.T @ cost
        if extra is not None:
            u, z = extra
            B = sp.vstack([B, sp.csr_matrix(np.atleast_2d(u)) @ self.T], format='csr')
            b = np.r_[b, np.atleast_1d(z) / r]
        if lp:
            ans = linprog(q, A_ub=B, b_ub=b, bounds=(-1.0, 1.0), method='highs', options={'threads': 1, 'dual_feasibility_tolerance': 1e-10, 'primal_feasibility_tolerance': 1e-09})
            if not ans.success:
                return
            x = ans.x
        else:
            M = sp.vstack([B, self.eye, -self.eye], format='csc')
            h = clarabel.DefaultSolver(self.eye * (mu * r), q, M, np.r_[b, np.ones(2 * self.m)], [clarabel.NonnegativeConeT(M.shape[0])], self.s).solve()
            if h.status not in (clarabel.SolverStatus.Solved, clarabel.SolverStatus.AlmostSolved, clarabel.SolverStatus.InsufficientProgress):
                return
            x = h.x
        d = r * (self.T @ x)
        return (a + d[:-1].reshape(-1, 3), L + d[-1], float(max(abs(d))))

class Trust(Fast):

    def __init__(self, a, L, v=0, free=None):
        super().__init__(a, L, v, free)
        self.a = a
        self.L = L

    def converge(self, b, H, r, extra=None, num=13, verbose=False, mu=0.002, early=3e-07):
        prev = 1000000000.0
        inc = 0
        L = self.L
        for k in range(num):
            t = self.step(b, H, r, mu=mu, **extra or {})
            if t is None:
                if k == 0 or r > 0.11:
                    return
                r *= 2
                continue
            c, V, m = t
            g = -geom(c, V)[0].min()
            if verbose:
                print('conv', k, 'dV %.6g gap %.5g err %.5g dx %.4g R %.4g mu %.4g' % (V - H, V - L, g, m, r, mu), flush=True)
            if k >= 1 and abs(V - H) < 3e-12 and (g < 1e-11):
                return (c, V, -g)
            if k >= 3 and V > self.L + early and (V - H > -abs(V - self.L) * 0.18) and (g < (V - L) * 0.2):
                return
            if k >= 4 and V > self.L - 5e-13 and (abs(V - H) < 1e-11) and (g < 2e-10):
                return
            if k >= 1 and g > prev * 0.36 and (g > 5e-11):
                inc += 1
                mu = min(5.0, max(0.004, mu * 3.1))
            else:
                inc = max(0, inc - 1)
            if k >= 3:
                mu = max(0.012, mu)
            if k >= num - 4:
                mu = max(0.069, mu)
            shrink = 0.55 if inc > 0 else 0.31 if k >= num - 4 else 1.32
            r = min(0.17, max(2e-08, g * 4.0, min(r * shrink, m * 1.31)))
            if m < 3e-09 and g < 1e-11:
                return (c, V, -g)
            prev = g
            b, H = (c, V)
        return (c, V, -g)

class Tight(Trust):

    def data(self, a, L, r, override={}):
        A, b = system(a, L, r, **override)
        B = (A @ self.T).tocsr()
        B.data[abs(B.data) < 1e-11] = 0
        B.eliminate_zeros()
        m = (np.diff(B.indptr) > 0) | (b < -1e-10)
        return (B[m], np.maximum(-10000000000.0, b[m] / r))
