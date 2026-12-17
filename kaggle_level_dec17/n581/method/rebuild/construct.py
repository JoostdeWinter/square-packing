"""Reconstruct the floating-point 581-square seed using only one n=534 end.

Run with Python 3.12 and a C++17 compiler. The first argument, if given,
is the output directory. No network access is needed.
"""
import ctypes as C
import hashlib
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.spatial import cKDTree
from relaxation import Problem, relax, write

ROOT = Path(__file__).resolve().parent
ORIGIN = np.longdouble(".596043116631669919")
D = np.longdouble(".59377488178651707292144384885118582521640615186371")
P, Q = 22, 24
PROFILE = (+7, +3, -7, -7, -3, -7)
REFERENCE = "04a69b0182b3d4ca41666c99c597974bc78df9075d6810332eda6f59ae31cd9c"


def endpoint(mirror):
    cells = np.loadtxt(ROOT / "end534.tsv", dtype=np.longdouble)
    if mirror:
        cells = cells[:, [1, 0, 2]].copy()
        cells[:, 2] *= -1
    for j in range(2):
        t = cells[:, j] - 0.5
        moved = (abs(t - ORIGIN - np.rint(t - ORIGIN)) < 0.028) & (abs(cells[:, 2]) < 0.04)
        cells[moved, j] += D - ORIGIN
    if mirror:
        cells = np.column_stack([P + D - cells[:, 0], Q + D - cells[:, 1], cells[:, 2]])
    return cells


def stations():
    """Use x+y as longitudinal coordinate and x-y as transverse coordinate."""
    rows, along = [], [0]
    h = offset = 0
    for part in PROFILE:
        length, sense = abs(part), int(np.sign(part))
        periods = 5 if length == 7 else 2
        along.extend(h + np.arange(1, periods) * length / periods)
        along.append(h + length)
        for j in range(length):
            center = offset + (sense if j and j % 2 == 0 else 0)
            rows.append((h + j, center, 3 if j == 0 else 2))
        h += length
        offset += sense
    rows.append((h, offset, 3))
    assert (h, offset) == (34, -2)
    return rows, np.asarray(along)


def tilted_rows(rows, along):
    """Put four cells at the junctions and three at other stations."""
    c = np.array([z[1] for z in rows])
    centers = np.r_[0, 0.25 * (c[:-2] + 2 * c[1:-1] + c[2:]), c[-1]]
    ends = np.flatnonzero([z[2] == 3 for z in rows])
    slope = [c[i+2] - c[i] if i < len(c)-1 else c[i] - c[i-2] for i in ends]
    angles = np.pi / 4 - 0.061 * np.interp(along, ends, slope)
    cross = np.interp(along, np.arange(len(c)), centers)
    widths = np.where(np.isin(along, ends), 4, 3)
    index = np.hstack([np.arange(w) - (w-1) * 0.5 for w in widths])
    x = np.repeat((along + cross + 1 + float(D)) / 2, widths)
    y = np.repeat((along - cross + 1 + float(D)) / 2, widths)
    theta = np.repeat(angles, widths)
    strip = np.column_stack([x-index*np.sin(theta), y+index*np.cos(theta), theta])
    # Keep the floating-point order used in the search. The first and last
    # four-square rows already occur in the two ends.
    return (strip + [4.0, 4.0, 0.0])[4:-4] + [-1, -2, 0]


def grid_row(h, center, width):
    i0 = 3 + (h + center + 1 - width) // 2
    diagonal = h + 3 + 2
    cells = []
    for i in range(max(0, diagonal + 1 - Q), min(P, diagonal + 1)):
        j = diagonal - i
        if i < i0:
            cells.append([i + 0.5, j + 0.5 + D, 0])
        if i >= i0 + width:
            cells.append([i + 0.5 + D, j + 0.5, 0])
    a = np.asarray(cells, np.longdouble).reshape(-1, 3)
    near = abs(a[:, 0] - a[:, 1] - 3 + 2 - center) < 5.4
    return a[~near], a[near]


def build_native(tmp):
    lib = Path(tmp) / "rect.so"
    subprocess.run([os.environ.get("CXX", "g++"), "-std=c++17", "-O3", "-march=native",
                    "-shared", "-fPIC", str(ROOT / "rect.cpp"), "-o", str(lib)], check=True)
    fit = C.CDLL(str(lib)).minimize
    fit.argtypes = [C.c_int, C.c_void_p, C.c_void_p, C.c_double, C.c_double,
                    C.c_double, C.c_double, C.c_int, C.c_double]
    fit.restype = C.c_double
    return fit


def initial(fit):
    rows, along = stations()
    strip = tilted_rows(rows, along)
    a = np.vstack([endpoint(False), endpoint(True), strip])
    far, near = zip(*(grid_row(*r) for r in rows))
    g = np.vstack(near)
    touched = cKDTree(a[:, :2]).query(g[:, :2])[0] < 1.87
    fixed = g[touched]
    w = np.ascontiguousarray(np.vstack([fixed, a]), float)
    w[:, 2] %= np.pi/2
    w[w[:, 2] > 1.25, 2] -= np.pi/2
    groups = np.arange(len(w), dtype=np.int32)
    groups[abs(w[:, 2]) < 0.01] = -1
    groups[:len(fixed)] = -2
    size = np.array([P+D, Q+D], float)
    w[:, :2] -= size * 0.5
    fit(len(w), w.ctypes.data, groups.ctypes.data, *size, 1e-5, 0, 1080, 1e-18)
    w[:, :2] += size * 0.5
    w[:, 2] = (w[:, 2] + np.pi/4) % (np.pi/2) - np.pi/4
    cells = np.vstack([*far, g[~touched], fixed, w[len(fixed):]]).astype(np.longdouble)
    assert len(cells) == P*Q + 5
    for j in range(2):
        t = cells[:, j] - 0.5
        low, high = np.rint(t), np.rint(t-D) + D
        snapped = np.where(abs(low-t) < abs(high-t), low, high)
        use = (abs(cells[:, 2]) < 1e-8) & (abs(snapped-t) < 0.045)
        cells[use, j] = snapped[use] + 0.5
    return cells


def build(out):
    out.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory() as tmp:
        a = initial(build_native(tmp))
    a, h, _ = Problem(a, P, Q, D=D).solve(R=.04, it=15, freeze=True, stop=D+.006, pen=1e-6)
    print("Initial rectangle margin", h, flush=True)
    for radius, penalty in [(0.00018, 1e-6), (0.001, 0), (1e-5, 1e-7), (0.004, 0), (2e-5, 0)]:
        b, v, gap = relax(a, h, P, Q, R=radius, pen=penalty, it=12, stop=.595, freeze=False)
        if v + abs(gap) < h + 1e-15:
            a, h = b, v
        print("Rectangle margin", h, flush=True)
    other = [[i + 0.5 + h, j + 0.5, 0] for i in range(P, Q) for j in range(Q)]
    a = np.vstack([a, other])
    assert len(a) == 581
    target = out / "p581-base4.flt"
    write(target, a, 24+h)
    digest = hashlib.sha256(target.read_bytes()).hexdigest()
    print("SHA-256", digest)
    if digest != REFERENCE:
        print("Floating-point output differs from the reference. Check the toolchain.", file=sys.stderr)
    return target


if __name__ == "__main__":
    build(Path(sys.argv[1]) if len(sys.argv) > 1 else Path.cwd())
