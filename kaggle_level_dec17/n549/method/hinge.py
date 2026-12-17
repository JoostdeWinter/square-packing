"""Choose the separating axis on either side of a nearly parallel contact."""
from numerical import geom, proj, pairs, Trust
import numpy as np
from scipy.spatial import cKDTree
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
import scipy.sparse as sp
import clarabel
import warnings
warnings.filterwarnings("ignore",message="Unrecognized options detected")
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
    u = k[H].copy()
    if not force:
        opp = u ^ np.where(abs(C[H]) < abs(S[H]), 3, 2)
        ax0 = 0.5 * (a[H, u] + a[H, opp])
        ay0 = 0.5 * (b[H, u] + b[H, opp])
        dxy = p[j[H], :2] - p[i[H], :2]
        perp = ax0 * dxy[:, 1] - ay0 * dxy[:, 0]
        used = ((ca * sa * perp > 0) != (u >= 2)) & (abs(perp) < 0.999996)
        used &= np.minimum(abs(C[H]), abs(S[H])) < min(0.38, T + 1e-10)
        rhs[used] += (v[H, opp] - v[H, u])[used]
        u[used] = opp[used]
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

class Tight(Trust):

    def data(self, a, L, r, override={}):
        A, b = system(a, L, r, **override)
        B = (A @ self.T).tocsr()
        B.data[abs(B.data) < 1e-11] = 0
        B.eliminate_zeros()
        m = (np.diff(B.indptr) > 0) | (b < -1e-10)
        return (B[m], np.maximum(-10000000000.0, b[m] / r))
