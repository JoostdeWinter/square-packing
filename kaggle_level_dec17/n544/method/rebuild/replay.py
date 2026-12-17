#!/usr/bin/env python3
"""Rebuild the n=544 mixed packing through the first LP correction."""
import argparse
import ctypes as C
import hashlib
import io
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import urllib.request
import warnings
import zipfile

sys.dont_write_bytecode = True
os.environ.update(OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', OMP_NUM_THREADS='1')
warnings.filterwarnings("ignore", message="Unrecognized options detected.*")
import numpy as np
from scipy.spatial import cKDTree
import engine
import exact
import qp

HERE = Path(__file__).resolve().parent
TARGET = float("23.79412954529975401923132169163975125717671769602074")
SOURCES = {
    542: ('goodpjw2008/squares-in-squares-union-register-packings', 179,
          '161c6802e5afdf1901fb4a1498ef0a1f30c48e55002115e23504aaf6c8521945',
          '9589cf563c1517a709f4c29d4813d856414aefa37d0b3e9405f449e3954cfe21'),
    544: ('jinusun/squares-in-squares-bank-merge-hopper', 77,
          '921228c8a3ea74c86d841f825ba32abfba4cf471f5caf349a6652302ed0c474c',
          '1687ac939fcab6fbd540adf105b7adf7dfc3be838aea9e54eb4004efdb65cc86'),
}


def digest(data, expected, label):
    actual = hashlib.sha256(data).hexdigest()
    if actual != expected:
        raise ValueError(f'{label} has unexpected SHA-256 {actual}')
    print(f'{label} matches SHA-256 {actual}', flush=True)


def source_bytes(path, n):
    slug, version, expected, _ = SOURCES[n]
    if path:
        raw = path.read_bytes()
    else:
        url = ("https://www.kaggle.com/api/v1/datasets/download/"
               f"{slug}/submission.csv?datasetVersionNumber={version}")
        with urllib.request.urlopen(url, timeout=120) as response:
            raw = response.read()
    if raw.startswith(b"PK"):
        with zipfile.ZipFile(io.BytesIO(raw)) as archive:
            entry, = [v for v in archive.infolist()
                      if v.filename.split("/")[-1] == "submission.csv"]
            if entry.file_size > 60_000_000:
                raise ValueError('Unexpected source size')
            raw = archive.read(entry)
    digest(raw, expected, f'Public CSV for {n}')
    return raw


def encoded(z):
    n, h, d, rows = z
    return (f"{n} {h} {d}\n" + "".join(f"{x} {y} {t}\n" for x, y, t in rows)).encode("ascii")


def checked(z, n, expected, label):
    if z[0] != n:
        raise ValueError(f"{label} square count differs from {n}")
    exact.check(*z)
    digest = hashlib.sha256(encoded(z)).hexdigest()
    if digest != expected:
        raise ValueError(f"{n} {label} is feasible but its SHA-256 differs. Obtained {digest}")
    return z


def unpack(z):
    _, h, d, rows = z
    a = np.array(rows, np.longdouble) / np.longdouble(d)
    a[:, 2] = 2 * np.arctan(a[:, 2])
    return a, np.longdouble(h) / np.longdouble(d)


def from_public(raw, n):
    # The source angle is measured in radians. A quarter turn preserves a square.
    rows = re.findall(rb"^\d+," + str(n).encode("ascii") + rb",[^\r\n]+", raw, re.MULTILINE)
    if [int(row.split(b",")[2]) for row in rows] != list(range(n)):
        raise ValueError(f"Unexpected public row order for {n}")
    a = np.loadtxt(rows, delimiter=",", usecols=(3, 4, 5))
    a[:, 2] = (a[:, 2] + np.pi/4) % (np.pi/2) - np.pi/4
    length, _, offset = engine.stats(a)
    a[:, :2] -= offset
    # Match the intermediate text export used in the original numerical run.
    stream = io.StringIO()
    np.savetxt(stream, a)
    stream.seek(0)
    a = np.loadtxt(stream, dtype=np.longdouble)
    length = np.longdouble(repr(float(length)))
    a, length = (engine.wide if n == 542 else engine.quick)(a, length)
    return engine.pack(a, "7e-18")


def place(z):
    # Orient each L with its corner at the lower left.
    a, L = unpack(z)
    choices = []
    for mx, my in [(1, 1), (-1, 1), (1, -1), (-1, -1)]:
        b = [(x if mx > 0 else L-x, y if my > 0 else L-y, t*mx*my)
             for x, y, t in a]
        cost = sum((x if t > 0 else y) for x, y, t in b if abs(t) > .2)
        choices.append((cost, b))
    b = np.asarray(min(choices)[1], float)
    L = float(L)
    b[:, :2] += (b[:, :2] - .5) * ((TARGET-L)/(L-1))
    return b


def members(a, b, mix):
    # Cross-donor overlaps create edges of a weighted bipartite graph.
    # A lower-left preference makes some positions from donor 542 attractive.
    k = len(a)
    p = np.vstack((a, b))
    t = p[:, 2]
    c, s = np.cos(t), np.sin(t)
    i, j = cKDTree(p[:, :2]).query_pairs(1.415, output_type='ndarray').T
    dx, dy = p[j, 0]-p[i, 0], p[j, 1]-p[i, 1]
    q = np.maximum.reduce([abs(c[r]*dx+s[r]*dy) for r in (i, j)]
                          + [abs(c[r]*dy-s[r]*dx) for r in (i, j)])
    g = .5*(1.+abs(np.cos(t[i]-t[j]))+abs(np.sin(t[i]-t[j])))-q
    keep = g > 1.e-10
    i, j, g = i[keep].astype(np.int32), j[keep].astype(np.int32), g[keep]**2
    r = .5*(abs(c)+abs(s))
    wall = np.maximum(0., r[:, None]-np.minimum(p[:, :2], TARGET-p[:, :2]))
    w = np.sum(wall*wall, axis=1)
    cross = (i < k) & (j >= k)
    ii, jj, ww = i[cross], j[cross], g[cross]
    cost = w+.5*np.bincount(np.r_[i[~cross], j[~cross]],
                            np.tile(g[~cross], 2), minlength=len(p))
    x, y = p[:, :2].T
    sign = np.where(np.arange(len(p)) < k, 1., -1.)
    shape = -sign*np.tanh((x+y-TARGET*.6)/1.5)
    reward = np.ascontiguousarray(.011105449535494813**2 * (1.+.13*shape) - cost)
    mask = np.empty(len(p), dtype=np.int8)
    count = mix(len(p), k, reward.ctypes.data, len(ii), ii.ctypes.data,
                jj.ctypes.data, ww.ctypes.data, mask.ctypes.data)
    if count not in (544, 545):
        raise ValueError(f'Unexpected number selected {count}')
    # The search allowed one extra cell and then removed the most overlapped.
    take = mask.astype(bool)
    if count == 545:
        weights = np.tile(g*(take[i] & take[j]), 2)
        penalty = np.bincount(np.r_[i, j], weights, minlength=len(p)) + w
        take[np.argmax(np.where(take, penalty, -1.))] = False
    ix = np.flatnonzero(take)
    digest(ix.astype('<i8').tobytes(),
           '479c9cef46030707d157d27ccc6af74196fbc4e4e949e91422f194fcf5d41cde',
           'Selected indices')
    print(f'Cut size {count}. Kept {sum(ix<k)} cells from n=542 and '
          f'{sum(ix>=k)} from n=544.', flush=True)
    return p[ix], ix


def fit(a, minimize):
    # L-BFGS continuation for the sum of squared overlaps.
    p = np.copy(a)
    p[:, :2] -= TARGET/2
    g = np.full(len(a), -1, np.int32)

    def step(it, epsilon):
        return minimize(len(p), p.ctypes.data, g.ctypes.data,
                        TARGET, epsilon, 0., it, 0.)

    step(75, 0.)
    active = abs(a[:, 2]) > .085
    g[active] = np.flatnonzero(active)
    step(215, .0002)
    g[:] = np.arange(len(a))
    step(355, .00005)
    step(655, .000005)
    step(320, .000001)
    p[:, :2] += TARGET/2
    return p


def compile_methods(tmp):
    for stem in ['cut', 'rapid']:
        subprocess.run(['g++', '-O3', '-march=native', '-shared', '-fPIC',
                        '-std=c++17', stem+'.cpp', '-o', str(tmp/(stem+'.so'))],
                       cwd=HERE, check=True)
    mix = C.CDLL(str(tmp/'cut.so')).mixpack
    minimize = C.CDLL(str(tmp/'rapid.so')).minimize
    i, v, d = C.c_int, C.c_void_p, C.c_double
    mix.argtypes = [i, i, v, i, v, v, v, v]
    mix.restype = i
    minimize.argtypes = [i, v, v, d, d, d, i, d]
    minimize.restype = d
    return mix, minimize


def floating(a, length):
    return (str(length)+'\n' + ''.join(' '.join(map(str,row))+'\n'
                                      for row in a)).encode('ascii')


def run(union, bank, save):
    poses = []
    for n, path in [(542, union), (544, bank)]:
        raw = source_bytes(path, n)
        z = from_public(raw, n)
        checked(z, n, SOURCES[n][3], 'initial witness')
        print(f'Initial witness for {n} verified.', flush=True)
        poses.append(place(z))
    with tempfile.TemporaryDirectory() as folder:
        mix, minimize = compile_methods(Path(folder))
        a, indices = members(*poses, mix)
        digest(a.tobytes(),
               '1804b78f303d917720926c2c95303256e3c1e85b541f3352b8a25a2c6800857c',
               'Assembled coordinates')
        p = fit(a, minimize)
        digest(p.tobytes(),
               'ad078dbdd0ad8674aa21ef52dd6f0fd66847f580d14e1e4b8b06212a17e2584a',
               'Fitted coordinates')
    # Contact QP followed by an extended-precision linear correction.
    b, H, _ = qp.opt(p, TARGET, r=.028, reg=.007, steps=18, early=TARGET+.002)
    digest(floating(b,H),
           'b3b6d3075097276ef2879ba2310f86fa222192649553eb387782a291489005bb',
           'QP coordinates')
    b, H = engine.correct(np.asarray(b, np.longdouble), np.longdouble(H),
                          .002, {}, it=10)
    out = floating(b,H)
    digest(out,
           '676e6e1afbdebd5f67b29dcf8ccd828f7391079f3fc10adde4925b66eac5905d',
           'Intermediate coordinates')
    z = engine.pack(b)
    checked(z, 544,
            'b87212e0345dfd11a8b8c52fabfa6fbbf2e191a0b7a65e10d5ce42642e39cc3b',
            'intermediate rational witness')
    print(f'Intermediate n=544 witness verified. Side {z[1]}/{z[2]}.', flush=True)
    if save:
        save.mkdir(exist_ok=False, parents=True)
        (save/'mix-mix0-544-0.fine').write_bytes(out)
        (save/'intermediate-544.txt').write_bytes(encoded(z))
        (save/'selected.csv').write_text('n,square_id\n' + ''.join(
            f'542,{i}\n' if i < 542 else f'544,{i-542}\n' for i in indices))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--union', type=Path, help='Union Register v179 CSV or ZIP')
    ap.add_argument('--bank', type=Path, help='Bank Merge + Hopper v77 CSV or ZIP')
    ap.add_argument('--fetch', action='store_true', help='download both pinned CSVs')
    ap.add_argument('--save', type=Path, help='create a new output directory')
    args = ap.parse_args()
    if args.fetch and (args.union or args.bank):
        ap.error('Choose either --fetch or the two local files.')
    if not args.fetch and not (args.union and args.bank):
        ap.error('Provide both --union and --bank or choose --fetch.')
    if np.finfo(np.longdouble).nmant != 63:
        ap.error('The numerical replay requires x87 extended-precision long double.')
    run(args.union, args.bank, args.save)
