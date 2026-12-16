"""Reconstruct the numerical n=232 candidate from the open SquareMath witness.

Use the supplied exact witness checker for certification. This script uses doubles.
"""
import argparse
from fractions import Fraction
import hashlib
from pathlib import Path

import clarabel
import numpy as np
from scipy.sparse import coo_matrix, eye, vstack
from scipy.spatial import cKDTree
import yaml

DIGEST = "88ab8af6151220a25f6ec813de3854af1d4ac9604f2d2a0578998bfe34351442"


def grid(w, h, x, y):
    return np.array([[x+i+.5, y+j+.5, 0.] for i in range(w) for j in range(h)])


def start(path):
    raw = Path(path).read_bytes()
    if hashlib.sha256(raw).hexdigest() != DIGEST:
        raise ValueError("The input differs from the specified SquareMath witness.")
    witness = yaml.safe_load(raw)["witness"]
    side = float(Fraction(witness["side"]))
    data = np.array([[float(Fraction(t)) for t in (p["center"] + p["basis"])]
                     for p in witness["squares"]])
    x, y, c, sn = data.T
    theta = (np.arctan2(sn, c) + np.pi/4) % (np.pi/2) - np.pi/4
    # Reflect horizontally and classify centers by the old excess side.
    p = np.column_stack([side-x, y, -theta])
    i, j = np.floor(p[:, :2].T - (side-15)/2).astype(int)
    a = p[(i < 10) & (j < 6)]
    b = p[(i >= 10) & (j >= 7)].copy()
    assert len(a) == 64 and len(b) == 43
    # Turn the upper-right block by 180 degrees in its original rectangle.
    b[:, :2] = [side+10, side+7] - b[:, :2]
    # The upper three stay against the top. Lower the six others by .04.
    column = grid(1, 9, 9, side-9)[::-1].copy()
    column[3:, 1] -= .04
    proposal = np.vstack([a, b, grid(5, 1, side-5, 6)[::-1],
                          column, grid(9, 9, 0, side-9), grid(5, 6, side-5, 0)])
    assert proposal.shape == (232, 3)
    return proposal, side


def step(p, side, radius, regularizer):
    # The unknowns are changes in each x, y, angle and the outer side.
    n = len(p)
    size = 3*n+1
    rows, cols, coeff, rhs = [], [], [], []

    def add(bound, *terms):
        m = len(bound)
        if not m:
            return
        i = len(rhs)
        rhs.extend(bound)
        rows.extend(np.tile(np.arange(i, i+m), len(terms)))
        for index, value in terms:
            cols.extend(np.broadcast_to(index, m))
            coeff.extend(np.broadcast_to(value, m))

    angles = p[:, 2]
    cs, sn = np.cos(angles), np.sin(angles)
    sign = np.where(sn < 0, -1., 1.)
    # Walls. At a cusp, allow either sign of the angle.
    for dim in [0, 1]:
        w = p[:, dim]
        for k in (1., -1.):
            distance = w if k > 0 else side-w
            for spin in (1., -1.):
                reach = .5*(cs + sign*spin*sn)
                mask = distance-reach < 2.8*radius
                if spin < 0:
                    mask &= np.abs(sn) < 1.02*radius
                idx = np.flatnonzero(mask)
                add((distance-reach)[idx], (3*idx+dim, -k),
                    (3*idx+2, .5*(-sn+sign*spin*cs)[idx]),
                    (size-1, 0. if k > 0 else -1.))

    # Linearize the strongest separating axis at every nearby pair.
    i, j = cKDTree(p[:, :2]).query_pairs(1.415+2.9*radius, output_type="ndarray").T
    x, y = (p[j, :2]-p[i, :2]).T
    a = np.column_stack([cs[i], -sn[i], cs[j], -sn[j]])
    b = np.column_stack([sn[i], cs[i], sn[j], cs[j]])
    dots = x[:, None]*a + y[:, None]*b
    axis = np.argmax(np.abs(dots), axis=1)
    indices = np.arange(len(axis))
    sgn = np.where(dots[indices, axis] < 0, -1., 1.)
    ex, ey = a[indices, axis]*sgn, b[indices, axis]*sgn
    turn = -ey*x + ex*y
    proj = x*ex + y*ey
    delta = angles[j]-angles[i]
    c, s = np.cos(delta), np.sin(delta)
    for shift in range(3):
        cc = np.where(c < 0, -1., 1.)*(-1 if shift == 1 else 1)
        ss = np.where(s < 0, -1., 1.)*(-1 if shift == 2 else 1)
        slack = proj-.5*(1+cc*c+ss*s)
        mask = slack < 4.2*radius
        if shift == 1:
            mask &= np.abs(c) < 2.05*radius
        if shift == 2:
            mask &= np.abs(s) < 2.05*radius
        derivative = .5*(ss*c-cc*s)
        ii, jj = 3*i[mask], 3*j[mask]
        add(slack[mask], (ii, ex[mask]), (ii+1, ey[mask]),
            (ii+2, -(derivative + (axis < 2)*turn)[mask]),
            (jj, -ex[mask]), (jj+1, -ey[mask]),
            (jj+2, (derivative - (axis >= 2)*turn)[mask]))

    mat = coo_matrix((coeff, (rows, cols)), (len(rhs), size)).tocsc()
    ident = eye(size, format="csc")
    mat = vstack([mat, ident, -ident], format="csc")
    bound = np.r_[np.array(rhs)/radius, np.ones(2*size)]
    q = np.zeros(size)
    q[-1] = 1.
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_threads = 1
    obj = ident*(regularizer*radius)
    result = clarabel.DefaultSolver(obj, q, mat, bound,
             [clarabel.NonnegativeConeT(mat.shape[0])], settings).solve()
    if "Solved" not in str(result.status):
        raise ArithmeticError(str(result.status))
    u = np.asarray(result.x)*radius
    p += u[:-1].reshape(-1, 3)
    p[:, 2] = (p[:, 2]+np.pi/4) % (np.pi/2) - np.pi/4
    return side+u[-1]


def estimate(p):
    # Uniformly dilate center distances enough to compensate for roundoff.
    i, j = np.triu_indices(len(p), k=1)
    x, y = (p[j, :2]-p[i, :2]).T
    t = p[:, 2]
    distance = np.maximum.reduce(
        [np.abs(x*np.cos(t[l]) + y*np.sin(t[l])) for l in (i, j)] +
        [np.abs(y*np.cos(t[l]) - x*np.sin(t[l])) for l in (i, j)])
    delta = t[i]-t[j]
    required = .5*(1+abs(np.sin(delta))+abs(np.cos(delta)))
    scale = max(1., np.max(required/distance)) + 2e-14
    p[:, :2] *= scale
    h = .5*(abs(np.cos(t))+abs(np.sin(t)))[:, None]
    p[:, :2] += 2e-14 - np.min(p[:, :2]-h, axis=0)
    return np.max(p[:, :2]+h) + 2e-14


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", help="Path to the pinned n-232.yaml witness")
    parser.add_argument("output", help="Path for numerical x y angle rows in radians")
    args = parser.parse_args()
    p, side = start(args.source)
    for r in [.075]*16 + [.075*.65**j for j in range(1, 9)]:
        side = step(p, side, r, .1)
    print("Side after 24 steps", format(side, ".15f"), flush=True)
    for r in [.001]*15 + [10.**(-j) for j in range(4, 10) for _ in range(3)]:
        side = step(p, side, r, .001)
    print("Numerical side after expansion", format(estimate(p), ".15f"))
    np.savetxt(args.output, p, fmt="%.17g")
