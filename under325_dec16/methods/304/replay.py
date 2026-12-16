"""Recreate the 17-for-17 exchange and relax the packing."""
import ctypes as ct
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.spatial import cKDTree

from exchange import closure

ROOT = Path(__file__).resolve().parent
SIDE = 17.920944093340243
DONOR_SIDE = 17.901789273153078
DONOR = [182, 70, 93, 17, 66, 89, 273, 67, 185, 281, 69, 290, 83, 289, 271, 299, 296]
REPLACE = [143, 155, 157, 141, 139, 159, 241, 40, 158, 240, 37, 265, 55,
           238, 266, 239, 258]


def halfwidth(x):
    return .5 * (np.abs(np.cos(x[:, 2])) + np.abs(np.sin(x[:, 2])))


def exchange(submission=None):
    x = np.loadtxt(ROOT / 'source304.txt')
    if x.shape != (304, 3) or not np.isfinite(x).all():
        raise ValueError('Expected 304 finite rows of x, y and angle')
    x[:, 2] = (x[:, 2] + np.pi/4) % (np.pi/2) - np.pi/4
    h = halfwidth(x)[:, None]
    mx = (x[:, :2] + h).max(0)
    mn = (x[:, :2] - h).min(0)
    x[:, :2] -= (mx + mn) * .5

    if submission is None:
        y = np.loadtxt(ROOT / 'donor17.txt')
        original_ids = np.array(DONOR)
    else:
        # The full compilation groups the squares by n, starting at n = 1.
        y = np.loadtxt(submission, delimiter=',', skiprows=1+303*302//2,
                       max_rows=303, usecols=(3, 4, 5))
        h = halfwidth(y)[:, None]
        y[:, :2] -= (y[:, :2] - h).min(0)
        if abs((y[:, :2] + h).max() - DONOR_SIDE) >= 1.e-11:
            raise ValueError('The supplied CSV has a different 303-square donor')
        y[:, 2] = (y[:, 2] + np.pi/4) % (np.pi/2) - np.pi/4
        original_ids = np.arange(303)
    if y.shape != (len(original_ids), 3) or not np.isfinite(y).all():
        raise ValueError('Invalid donor rows')

    # A quarter turn of the layout preserves each angle modulo a quarter turn.
    y[:, :2] -= DONOR_SIDE / 2
    y = y[:, [1, 0, 2]].copy()
    y[:, 0] *= -1
    b, r = int(DONOR_SIDE), DONOR_SIDE % 1
    cell = np.floor(y[:, :2] + b/2) - b/2 + .5
    diff = y[:, :2] - cell
    y[:, :2] += np.clip(diff/r, -.5, .5) * (SIDE % 1 - r)
    y[:, 1] += 1.

    valid = np.abs(y[:, :2]).max(1) + halfwidth(y) <= SIDE/2 + .09
    ids = original_ids[valid]
    first = np.flatnonzero(ids == 182).item()
    y = y[valid]
    inserted, removed = closure(x, y, threshold=.09, first=first)
    if ids[inserted].tolist() != DONOR or removed != REPLACE:
        raise ValueError('Could not recover the recorded 17-square exchange')
    print('Donor indices', ids[inserted].tolist())
    print('Recipient indices', removed)
    y = y[inserted]
    x[removed] = y
    return x, y


def build(work, stem):
    library = str(Path(work) / (stem + '.so'))
    subprocess.run([
        'g++', '-std=c++20', '-fPIC', '-shared', '-o', library,
        '-ffast-math', '-O3', '-march=native', str(ROOT / (stem + '.cpp'))
    ], check=True)
    return ct.CDLL(library).opt


def reconstruct(submission=None):
    x, y = exchange(submission)
    with TemporaryDirectory() as work:
        minimize = build(work, 'opt')
        local = build(work, 'local')
        c, p, d = ct.c_int, ct.c_void_p, ct.c_double
        minimize.argtypes = [c, p, d, d, c, d, d, d, p]
        local.argtypes = [c, p, d, d, c, d, d, d, d, c, p]
        info = np.empty(6, dtype=np.float64)

        # Place moving squares first so that local.cpp can fix the rest.
        distances = cKDTree(y[:, :2]).query(x[:, :2])[0]
        order = np.argsort(distances)
        loc = order[distances[order] < 3.5]
        na = int((distances < 1.75).sum())
        part = x[loc].copy()
        print(f'Local fit with {na} mobile and {len(loc)-na} fixed squares')
        local(len(part), part.ctypes.data, SIDE, 0., 125, 5.e-6,
              1.5, 1., 0., na, info.ctypes.data)
        x[loc] = part

        def step(side, pressure, niter, tol):
            minimize(len(x), x.ctypes.data, side, pressure, niter, tol,
                     1.5, 1., info.ctypes.data)
            print(f'p={pressure:g}  L={info[0]:.15f}  largest violation={info[2]:.4g}')
            return info[0]

        target = SIDE - .0003
        step(target, 0., 310, 1.e-6)
        step(target, 0., 1020, 2.e-8)
        step(SIDE - (SIDE - target) * .06, 0., 2300, 5.e-9)
        side, pressure = SIDE, 1.e-5
        for _ in range(3):
            side = step(side, pressure, 2500, pressure * 1.e-4)
            pressure *= .06
        for pressure in (1.e-8, 1.e-9, 1.e-10):
            side = step(side, pressure, 3000, pressure * .0005)
        x[:, :2] += side/2
        return x


if __name__ == '__main__':
    import sys
    dst = Path(sys.argv[1]) if len(sys.argv) > 1 else Path('trial304.txt')
    submission = sys.argv[2] if len(sys.argv) > 2 else None
    np.savetxt(dst, reconstruct(submission), fmt='%.17g')
    print('Wrote the numerical starting point', dst)
