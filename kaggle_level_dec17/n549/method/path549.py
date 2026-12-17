"""Contact changes and small trust-region refinements used for 549."""
from decimal import Decimal as D
import numerical as collar
import hinge
import engine
import integer as exact
import numpy as np
from scipy.spatial import cKDTree
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
import scipy.sparse as sp
import clarabel
import warnings
warnings.filterwarnings("ignore",message="Unrecognized options detected")
import io

def readblock(n, idx, block):
    arr = np.loadtxt(io.BytesIO(block), delimiter=',', dtype=np.longdouble, usecols=range(idx + 1, idx + 5), ndmin=2)
    if not np.all(arr[:, 0] == np.arange(n)):
        arr = arr[arr[:, 0].argsort()]
        if not np.all(arr[:, 0] == np.arange(n)):
            raise ValueError('bad ids')
    return arr[:, 1:]

def measure(a):
    t = a[:, 2]
    c = np.cos(t)
    s = np.sin(t)
    h = (abs(c) + abs(s)) * 0.5
    p = a[:, :2]
    f = np.longdouble(1)
    if len(a) > 1:
        i, j = cKDTree(p).query_pairs(1.43, output_type='ndarray').T
        if len(i):
            dx, dy = (p[j] - p[i]).T
            proj = np.maximum.reduce([abs(c[k] * dx + s[k] * dy) for k in (i, j)] + [abs(c[k] * dy - s[k] * dx) for k in (i, j)])
            q = a[j, 2] - a[i, 2]
            f = np.max((1 + abs(np.sin(q)) + abs(np.cos(q))) / (2 * proj))
            if f * 1.43 <= np.sqrt(2):
                f = np.longdouble(1)

    def span(f):
        b = p * f
        lo = (b - h[:, None]).min(axis=0)
        return (max((b + h[:, None]).max(axis=0) - lo), lo)
    L, u = span(f)
    b = a.copy()
    b[:, :2] = p * f - u
    m = abs(b[:, 2]) > np.pi / 4 + 1e-14
    pi = np.arccos(np.longdouble(-1))
    b[m, 2] = (b[m, 2] + pi / 4) % (pi / 2) - pi / 4
    return (span(1)[0], L, b)

def check(a, L, th=1e-11):
    a = np.array(a, np.longdouble)
    a[abs(a[:, 2]) < th, 2] = 0
    L = np.longdouble(L)
    g = engine.geom(a, L)[0].min()
    if g < -0.0002:
        return
    a, L = engine.correct(a, L, max(1e-08, -10 * g), {})
    z = engine.pack(a)
    exact.check(*z)
    return (a, L, z, D(z[1]) / D(z[2]))

def reseat(a, L, z, v=0, debug=False):
    ids = []
    b = a.copy()
    tree = cKDTree(a[:, :2])
    free = set()
    for score, i, t, g, dx, dy, dt in z:
        ids.append(i)
        b[i, :2] += [dx, dy]
        b[i, 2] += dt
        free.update(tree.query_ball_point(b[i, :2], 1.61 if v % 4 not in (2, 3) else 2.45))
    gap0 = -min(collar.geom(b, L)[0])
    if gap0 > 0.166:
        return
    mode = v % 4
    reg = [3.1e-05, 0.00062, 1e-05, 0.0012][mode]
    m = collar.Tight(a, L, v=0, free=sorted(free))
    R = max([0.008, 0.052, 0.025, 0.077][mode], 2.35 * gap0)
    if mode in (1, 2):
        rows = []
        val = []
        for i in ids:
            row = np.zeros(3 * len(a) + 1)
            row[i * 3 + 2] = 1.0
            rows.extend([row, -row])
            val.extend([8e-06, 8e-06])
        extra = dict(extra=(np.array(rows), np.array(val)))
    else:
        extra = {}
    t = m.step(b, L, R, mu=reg, **extra)
    if t is None:
        return
    c, V, d = t
    if V - L > max(1e-05, gap0 * 0.01):
        t = m.step(b, L, min(0.21, R * 2.7), mu=reg, override=dict(bias=c - b), **extra)
        if t and t[1] < V:
            c, V, d = t
    g = -min(collar.geom(c, V)[0])
    if debug:
        print('step0', ids, 'err', gap0, V - L, g, d, flush=True)
    if V - L > max(2e-06, d * d * 0.43, g * 0.41):
        return
    if mode in (1, 2) and V - L > max(5e-07, d * d * 0.25, g * 0.15):
        return
    if V > L - 1e-13 and g < 1e-11 and (d < 1e-07):
        return
    r = min(0.119, max(2.5e-05, g * 3.1, d * 1.35))
    t = m.converge(c, V, r, mu=max(reg, 0.00016), num=14, early=2e-06, verbose=debug)
    if not t:
        return
    c, V, g = t
    if V > L - 4e-12 or g < -2e-05:
        return
    if g < -2e-10:
        t = m.converge(c, V, max(4e-06, -6 * g), mu=0.014, num=13, early=3e-07)
        if not t:
            return
        c, V, g = t
    if V < L - 4e-12 and g > -1e-06:
        return (c, V)

def polish(a, L, v=0, m=0, debug=False):
    conf = [(0.00035, 3e-05), (0.004, 0.0002), (0.015, 0.001), (0.00022, 0.0003), (0.003, 1e-06), (0.012, 3e-05), (0.024, 1e-05), (0.052, 0.0001), (0.006, 3e-05)]
    r, mu = conf[m % len(conf)]
    q = collar.Tight(a, L, v=v)
    q.s.tol_gap_abs = q.s.tol_gap_rel = q.s.tol_feas = 2e-11
    q.s.max_iter = 69
    z = q.converge(a, L, r, num=21, mu=mu, early=1e-05, verbose=debug)
    if z and z[1] < L - 1e-13:
        return z

def release(a, L, Z, m=0, debug=False):
    free = set()
    force = {}
    r = 0.0009
    for gap, i, j, k, *z in Z:
        free.update([i, j])
        force[i, j] = k
        r = max(r, gap)
    if m in [0, 2, 4, 5]:
        o = np.array(sorted(free))
        dist = cKDTree(a[o, :2]).query(a[:, :2])[0]
        free.update(np.flatnonzero(dist < (1.67 if m in [0, 2] else 2.64)))
    if m in [1, 3]:
        free = set()
    q = hinge.Tight(a, L, v=0, free=sorted(free))
    r = min(0.242, max(0.004, r * [1.76, 2.1, 2.5, 2.56, 2.7, 1.56][m]))
    mu = [0.00028, 5.7e-05, 3.2e-05, 0.00012, 3.9e-06, 0.0015][m]
    ov = dict(force=force)
    if m in [2, 3, 4]:
        t = q.step(a, L, r, mu=mu * 3, override=dict(ignore=force))
        if not t:
            return
        c, V, d = t
        if debug:
            print('release', V - L, d, flush=True)
        ov['bias'] = c - a
    b, H = (a, L)
    for k in range([2, 1, 1, 3, 2, 1][m]):
        z = q.step(b, H, r, mu=mu, override=ov)
        if not z:
            return
        c, V, d = z
        err = -collar.geom(c, V)[0].min()
        if debug:
            print('hold', k, V - L, d, err, flush=True)
        if k == 0 and m in [0, 1, 5] and (V - L > max(1e-06, err * 0.17)):
            t = q.step(b, H, min(0.255, r * 2.15), mu=mu, override=dict(force=force, bias=c - b))
            if t and t[1] < V:
                c, V, d = t
                err = -collar.geom(c, V)[0].min()
                if debug:
                    print('hold2', V - L, d, err, flush=True)
        if V - L > max(1e-06, d * d * 0.12, err * 0.41):
            return
        if err < 1e-12 and V - L > -1e-12 and (d < 1e-06):
            return
        r = min(0.17, max(2e-05, err * 2.6, d * 1.41))
        b, H = (c, V)
        ov = dict(force=force)
    z = q.converge(b, H, r, mu=max(mu, 0.0001), num=14, early=1e-06, verbose=debug)
    if not z:
        return
    c, V, g = z
    if V - L > -1e-12 or g < -2e-05:
        return
    if g < -2e-10:
        z = q.converge(c, V, max(4e-06, -6 * g), mu=0.014, num=13, early=3e-07)
        if not z:
            return
        c, V, g = z
    if V < L - 1e-12 and g > -1e-06:
        return (c, V)

def l1(a, L, r, mu=1e-11, v=0, debug=False):
    q = hinge.Tight(a, L, v=v)
    B, b = q.data(a, L, r)
    M = sp.bmat([[B, None], [q.eye, -q.eye], [-q.eye, -q.eye]], format='csr')
    cost = np.r_[q.q * 10000.0, np.ones(q.m) * (10000.0 * mu)]
    z = linprog(cost, A_ub=M, b_ub=np.r_[b, np.zeros(q.m * 2)], bounds=(-1.0, 1.0), method='highs', options={'threads': 1, 'dual_feasibility_tolerance': 1e-10, 'primal_feasibility_tolerance': 1e-10})
    if not z.success:
        if debug:
            print('fail', z.message, flush=True)
        return
    d = r * (q.T @ z.x[:q.m])
    x = d[:-1].reshape(-1, 3)
    if debug:
        p = z.upper.marginals[:q.m] + z.lower.marginals[:q.m]
        act = np.flatnonzero(abs(q.T @ p) > 1e-05)
        print('lp', format(d[-1], '.4g'), max(abs(d)), np.linalg.norm(x[:, 2]), 'act', [(int(i // 3), int(i % 3)) for i in act[:8]], flush=True)
    return (a + x, L + d[-1])

def careful(a, L, v=0, r=0.009, k=14, debug=False):
    b, H = (a.copy(), L)
    for j in range(k):
        t = l1(b, H, r, mu=[5.7e-11, 1e-12, 9e-15][v % 3], v=v // 3, debug=debug)
        if not t:
            break
        c, V = t
        g = -hinge.geom(c, V)[0].min()
        if debug:
            print('step', j, 'gain', H - V, L - V, 'err', g, flush=True)
        if V >= H - 6e-13 and g < 1e-12:
            break
        if g > 4e-05 and j < 6:
            r *= 0.34
            continue
        b, H = (c, V)
        if g > 1e-06:
            r = min(r, 0.023)
        else:
            r = min(0.094, r * 1.35)
    if H < L - 1e-12:
        return (b, H)

def relax(a, L, mode=0, debug=False):
    z = [[0.009523835988590967, 76, 295, 2]]
    r = release(a, L, z, mode, debug)
    if r is None:
        return
    h = check(*r)
    if not h:
        return
    c, V = h[:2]
    c = np.asarray(c, float)
    c[abs(c[:, 2]) < 2e-10, 2] = 0
    if debug:
        print('after', float(V) - 23.889507234607083, flush=True)
    x = careful(c, float(V), 0, r=0.014, k=18, debug=debug)
    return x if x else (c, V)

def kick(a, L, i, j, d, mode=0, debug=False):
    ids = cKDTree(a[:, :2]).query_ball_point(a[i, :2], 2.42)
    q = hinge.Tight(a, L, v=mode % 2, free=ids)
    q.s.tol_gap_abs = q.s.tol_gap_rel = q.s.tol_feas = 3e-12
    q.s.max_iter = 101
    row = np.zeros(3 * len(a) + 1)
    row[i * 3 + j] = -np.sign(d)
    r = max(0.001, abs(d) * 1.75)
    mu = [1.1e-07, 1.2e-07, 9e-06, 1e-09][mode % 4]
    h = q.step(a, L, r, mu=mu, extra=(row, [-abs(d)]))
    if not h:
        return
    b, H, g = h
    if debug:
        print('step0', i, j, d, H - L, g, hinge.geom(b, H)[0].min(), b[i] - a[i], flush=True)
    if H - L > max(1e-06, g * g * 0.15):
        return
    if mode >= 2:
        for k in range(3):
            ext = (row, [float(row[3 * i + j] * (a[i, j] + d - b[i, j]))])
            h = q.step(b, H, r, mu=mu, extra=ext)
            if not h:
                return
            b, H, g = h
            if debug:
                print('hold', k, H - L, g, hinge.geom(b, H)[0].min(), b[i] - a[i], flush=True)
            if H - L > max(1e-06, g * g * 0.15):
                return
    h = q.converge(b, H, r, num=18, mu=3.2e-07, early=1e-06, verbose=debug)
    if h and h[1] < L - 1e-13 and (h[2] > -2e-08):
        return h
