"""Reconstruct the centrally symmetric 812-square intermediate for n=902.

Usage: python3 replay902.py best_current.csv output
All components of the numerical search used by this replay are in this file.
"""
import argparse
import hashlib
from io import StringIO
import os
from pathlib import Path
import warnings

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import clarabel as cl
import numpy as np
from scipy.optimize import linprog, OptimizeWarning
from scipy.sparse import coo_matrix, eye, vstack
from scipy.spatial import cKDTree

warnings.filterwarnings("ignore", category=OptimizeWarning, message="Unrecognized options.*")

P, Q, HALF = 27, 30, 406

# Digests serve only to identify the exact input and check the numerical output.
INPUT_ROWS = "d1af09b7a20f32ef170ffc7adfc726e8db441107700cc936348ad4fec7df365e"
EXPECTED = {
    "normalized902.flt": "07e35a7f5835667c92e4a6f72903d9a2f9b5c366150c5c4af977c59a2431c6f4",
    "polished902.flt": "afdcd44a2f09e974b0addde8216b050c72549fc01e07f99cae90c388c011dd4c",
    "crop902-1002.rect": "4ed2db412ab846ffebcc5b35186fdec94edf4fada4553569e55d86731ea155a1",
    "s902-1-0.08.rect": "3ac62388af5f9e3be71c76d776ef68f807b67c9c8b814081014595546b8ca006",
    "switch902-5.rect": "aae26b9bf29823fb9440131a2b8cba1d6d0754b638a35fe89246ec93fa990c2c",
}


def checkpoint(args, name, a, h, source_text=None):
    """Match the decimal serialization and readback used between search stages."""
    if source_text is None:
        source_text = str(h) + "\n" + "".join(" ".join(map(str, row))+"\n" for row in a)
    raw = source_text.encode("ascii")
    digest = hashlib.sha256(raw).hexdigest()
    matched = digest == EXPECTED[name]
    print(name, h, digest, "OK" if matched else "DIFFERS", flush=True)
    if args.checkpoints or name == "switch902-5.rect":
        (args.output/name).write_bytes(raw)
    if args.strict and not matched:
        raise ValueError("Numerical checkpoint differs. Check dependencies and CPU precision.")
    return np.loadtxt(StringIO(source_text), skiprows=1, dtype=np.longdouble), np.longdouble(str(h))


def contacts(a, L, p=0, q=0, override=None):
    """Gaps, variable indices and negative derivatives in a (p+L) by (q+L) box."""
    width_delta = p - q
    L = L + q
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
        swap = (abs(S) < 1e-8) & (
            ((rel * r > 0) & (k < 2)) | ((rel * r < 0) & (k >= 2))
        )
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
    f, c, j = np.concatenate(fs), np.vstack(Cs), np.vstack(Js)
    right_wall = (c[:, 3] == 3*n) & (c[:, 0] % 3 == 0) & (j[:, 0] > 0)
    f[right_wall] += width_delta
    return f, c, j


def polish_public(a, length):
    """Five small LP steps at most, keeping angles near zero fixed."""
    a[abs(a[:, 2]) < 2e-12, 2] = 0
    R = 2e-7
    for _ in range(5):
        f, c, j = contacts(a, length)
        keep = f < 5 * R
        nrow, nvar = int(keep.sum()), 3 * len(a) + 1
        M = coo_matrix((np.array(j[keep].ravel(), float),
                        (np.repeat(np.arange(nrow), 6), c[keep].ravel())),
                       shape=(nrow, nvar)).tocsr()
        cost = np.zeros(nvar)
        cost[-1] = 1.
        bounds = np.array([(-1., 1.)] * nvar)
        bounds[np.where(abs(a[:, 2]) < 1e-10)[0] * 3 + 2] = 0
        res = linprog(cost, A_ub=M, b_ub=np.array(f[keep]/R, float),
                      bounds=bounds, method="highs",
                      options={"threads": 1, "dual_feasibility_tolerance": 1e-10,
                               "primal_feasibility_tolerance": 1e-10})
        if not res.success:
            R *= 1.6
            continue
        rate = res.x[-1]
        a = a + R * res.x[:-1].reshape(-1, 3)
        length += R * rate
        gap = contacts(a, length)[0].min()
        if gap > -1.2e-17 and abs(rate) < .025:
            break
        R = max(20 * abs(gap), R * min(.1, max(.0002, 2 * abs(rate))), 3e-15)
    return a, length


def extract(args):
    # Keep raw records in order. Other puzzle sizes never influence the calculation.
    with args.csv.open(encoding="utf-8-sig") as source:
        records = [line.rstrip("\r\n") + "\n" for line in source
                   if line.partition(",")[2].partition(",")[0] == "902"]
    text = "".join(records)
    if len(records) != 902 or hashlib.sha256(text.encode("utf-8")).hexdigest() != INPUT_ROWS:
        raise ValueError("Expected the 902 starter-kit records in their original order (see README.md)")
    a = np.loadtxt(StringIO(text), delimiter=",", usecols=(3, 4, 5))
    a[:, 2] = (a[:, 2] + np.pi/4) % (np.pi/2) - np.pi/4
    c, s = np.cos(a[:, 2]), np.sin(a[:, 2])
    radii = ((abs(c) + abs(s)) * .5)[:, None]
    lower = (a[:, :2] - radii).min(axis=0)
    upper = (a[:, :2] + radii).max(axis=0)
    length = max(upper - lower)
    a[:, :2] -= (lower + upper - length) * .5
    tmp = StringIO()
    np.savetxt(tmp, a, header=repr(float(length)), comments="")
    a, length = checkpoint(args, "normalized902.flt", a, length, tmp.getvalue())
    a, length = polish_public(a, length)
    return checkpoint(args, "polished902.flt", a, length)


def half_rectangle(args, a, length):
    """Rotate the donor by a quarter turn. Replace one end by the other."""
    d = length - Q
    a = np.column_stack([length-a[:, 1], a[:, 0], a[:, 2]])
    axial = {}
    for i, (x, y, t) in enumerate(a):
        if abs(t) <= .2:
            axial[int(np.floor(x-d/2)), int(np.floor(y-d/2))] = i
    tilted = np.where(abs(a[:, 2]) > .15)[0]
    v = a[tilted, 1]*np.cos(.38) - a[tilted, 0]*np.sin(.38)
    order = np.argsort(v)
    breaks = np.where(np.diff(v[order]) > .44)[0] + 1
    rows = np.split(tilted[order], breaks)
    upper, lower = {}, {}
    for (x, y), i in axial.items():
        if 0 <= x < P and 0 <= y < Q:
            if y >= 15:
                upper[P-1-x, Q-1-y] = i
            else:
                lower[x, y] = i
    # Preserve the order of the upper grid, replacing a two-row section at the seam.
    selected = []
    for (x, y), i in upper.items():
        if x < 13 and y >= 13 and (x, y) in lower:
            selected.append((lower[x, y], 0, "seam"))
        else:
            selected.append((i, 1, "grid"))
    selected += [(int(i), 1, "tilted") for i in np.concatenate(rows[15:])]
    if len(selected) != HALF:
        raise ValueError("Unexpected number of squares in the half rectangle")
    points = []
    for i, turn, _ in selected:
        r = a[i].copy()
        if turn:
            r[:2] = [P+d, Q+d] - r[:2]
        points.append(r)
    if args.checkpoints:
        lines = ["half_index,source_index,half_turn,role\n"]
        lines.extend(f"{j},{i},{turn},{role}\n" for j, (i, turn, role) in enumerate(selected))
        (args.output/"source-index.csv").write_text("".join(lines))
    print("tilted row lengths", list(map(len, rows)), flush=True)
    print("grid / seam / tilted", [sum(k == role for _, _, k in selected)
                                  for role in ("grid", "seam", "tilted")], flush=True)
    return np.array(points, np.longdouble), d


def quadratic_step(C, cost, rhs, R):
    """Penalize displacement slightly while minimizing a linearized change in d."""
    n = C.shape[1]
    I = eye(n, format="csc")
    M = vstack([C, I, -I], format="csc")
    y = np.r_[rhs, np.ones(2*n)]
    t = cl.DefaultSettings()
    t.verbose = False
    t.max_threads = 1
    t.max_iter = 45
    t.tol_feas = t.tol_gap_abs = t.tol_gap_rel = 1e-10
    problem = cl.DefaultSolver(I * float(.000006*R), cost, M, y,
                               [cl.NonnegativeConeT(len(y))], t)
    sol = problem.solve()
    if sol.status not in (cl.SolverStatus.Solved, cl.SolverStatus.AlmostSolved,
                          cl.SolverStatus.InsufficientProgress):
        return None
    return np.array(sol.x)


class HalfTurn:
    """Variables for one half of the box plus one common margin.

    Mode 3 shares rotation corrections for equal angles. Mode 1 gives each
    tilted square its own angle. Both hold axial angles fixed. Mode 0
    also permits the axial squares to turn.
    """
    def __init__(self, points, d, mode):
        self.a, self.d = points[:HALF].copy(), d
        i = np.arange(3*HALF).reshape(-1, 3)
        axial = abs(self.a[:, 2]) < 1e-12
        if mode & 1:
            i[axial, 2] = -1
        if mode & 2:
            _, ix = np.unique(np.round(self.a[~axial, 2], 9), return_inverse=True)
            i[~axial, 2] = 3*HALF + ix
        mask = i >= 0
        m, ix = np.unique(i[mask], return_inverse=True)
        self.n = len(m)
        j = np.full(i.shape, self.n, int)
        j[mask] = ix
        self.keys = np.r_[j.ravel(), j.ravel(), self.n]
        self.scale = np.r_[mask.astype(float).ravel(), (mask*[-1., -1., 1.]).ravel(), 1.]
        self.shift = np.r_[np.zeros(3*HALF), np.tile([1., 1., 0.], HALF), 0.]

    def full(self):
        reflected = self.a.copy()
        reflected[:, :2] = [P+self.d, Q+self.d] - self.a[:, :2]
        return np.vstack([self.a, reflected])

    def solve(self, R, steps, early=1., epsilon=1e-14, override=None):
        n = self.n
        for it in range(steps):
            f, c, j = contacts(self.full(), self.d, P, Q, override if it == 0 else None)
            active = (c[:, 0] < 3*HALF) & (f < 4*R)
            f, c, j = f[active], c[active], np.asarray(j[active], float)
            rows = np.arange(len(f))
            cols = self.keys[c.ravel()]
            values = self.scale[c.ravel()] * j.ravel()
            delta = (j * self.shift[c]).sum(axis=1)
            C = coo_matrix((np.r_[values, delta],
                            (np.r_[np.repeat(rows, 6), rows],
                             np.r_[cols, np.full(len(f), n)])),
                           shape=(len(f), n+1)).tocsr()
            C.eliminate_zeros()
            cost = np.zeros(n+1)
            cost[-1] = 1.
            z = quadratic_step(C, cost, np.array(f/R, float), R)
            if z is None:
                R *= 1.45
                if R > .275:
                    break
                continue
            self.a += (R * z[self.keys[:3*HALF]] * self.scale[:3*HALF]).reshape(-1, 3)
            self.d += R * z[-1]
            gap = contacts(self.full(), self.d, P, Q)[0].min()
            if self.d > early or (gap > -epsilon and abs(z[-1]) < .97):
                break
            R = max(R*min(.35, max(.0005, 2*abs(z[-1]))), min(.105, abs(gap)*7.), epsilon/3)
        b = self.full()
        return b, self.d, contacts(b, self.d, P, Q)[0].min()


def descent(a, d, R, steps, early):
    model = HalfTurn(a, d, 1)
    for k in range(steps):
        b, h, gap = model.solve(R, 1)
        old, d = d, h
        if h > early or (h > old+R*.08 and k and gap < -1e-6) or (gap > -1e-14 and h >= old-1e-15):
            break
        if h >= old-R*1e-7 or k > steps*.6:
            R = max(R*.17, 1.8*abs(gap))
        else:
            R = max(R*.85, 3.5*abs(gap))
        if R < 1e-10:
            break
    if h < early and gap > -.00025:
        b, h, gap = model.solve(max(3*abs(gap), 5e-8), 12, epsilon=1e-16)
    return b, h, gap


def reconstruct(args):
    args.output.mkdir(parents=True, exist_ok=True)
    public, length = extract(args)
    half, d = half_rectangle(args, public, length)
    model = HalfTurn(half, d, 3)
    initial_gap = contacts(model.full(), d, P, Q)[0].min()
    b, h, gap = model.solve(max(.002, -1.36*float(initial_gap)), 6, early=d+.002)
    for mode in (1, 0):
        model = HalfTurn(b, h, mode)
        b, h, gap = model.solve(max(.0005, 2.2*abs(gap)), 8)
    b, h = checkpoint(args, "crop902-1002.rect", b, h)
    b, h, gap = descent(b, h, .08, 12, .5142)
    b, h = checkpoint(args, "s902-1-0.08.rect", b, h)

    # For the first update, impose the separating axis of tile 338 in place
    # of that of tile 344. Its opposite contact follows by symmetry.
    model = HalfTurn(b, h, 1)
    b, h, gap = model.solve(.00045, 1, override={(338, 344): 0})
    b, h, gap = descent(b, h, max(3*abs(gap), .0001), 6, .514081)
    checkpoint(args, "switch902-5.rect", b, h)
    print("minimum numerical gap", gap, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path, help="best_current.csv or Boxed In submission.csv")
    parser.add_argument("output", type=Path, help="output directory")
    parser.add_argument("--checkpoints", action="store_true",
                        help="also save four earlier stages and the source index mapping")
    parser.add_argument("--strict", action="store_true",
                        help="stop on a checkpoint digest mismatch")
    reconstruct(parser.parse_args())
