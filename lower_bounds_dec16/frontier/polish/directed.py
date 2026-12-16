"""Pay only the net loss after the last half unit of a crossing."""
from pathlib import Path
from itertools import accumulate
from fractions import Fraction as Q
from functools import lru_cache
import math, sys
ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent/'wedge'))
import phase as ph
if not __debug__:
    raise SystemExit('Use Python with assertions enabled.')

P = 128
M = 16
D = 10**10
R = 24
Q0 = 64


def band(lo, hi):
    """Indices of cells meeting the interior of a distance interval."""
    assert hi > lo and hi > 0
    return math.floor(max(0, lo)*M), math.ceil(hi*M)


def profiles(c):
    C = Q(c, 1024)
    A = math.isqrt(int(P**2*(1-C*C)))
    J = math.ceil(Q(max(ph.classes(c).values())*P, 1024))
    assert 1 <= c <= 128 and Q(A, P) >= Q(1, 2) and Q(J, P) < Q(1, 5)
    assert P%M == 0 and Q(J, P)+Q(4, 5) < 1 and Q(A, P)**2+C*C <= 1
    assert 2*(J+P//2)**2 < P**2 and 2*(A+2*J) < 5*P
    classes = []
    for i in range(R):
        r, s = Q(i, R), Q(i+1, R)
        hi = Q(math.isqrt(10**12*R*R//(R*R+i*i))+1, 10**6)
        assert hi*hi*(1+r*r) >= 1
        tau = (1-r)*hi/2 + C/2
        assert tau < 1
        for j in range(Q0):
            x, y = Q(j, Q0), min(Q(j+1, Q0), tau)
            if x >= y:
                continue
            a, b = (1+r*r)*x, (1+s*s)*y
            gains = []
            for t in range(P//2):
                gains.append(band(a+r*t/P-C, b+s*(t+1)/P))
            losses = []
            for t in range(J):
                if Q(t, P) >= s*y:
                    break
                X = band(t/(s*P)-C, min(y, (t+1)/(P*r) if r else y))
                Y = band(a-s*(t+1)/P-C, b-r*t/P)
                losses.append((X,Y))
            classes.append((gains, losses))
    return A, J, classes


def shifts(losses, gains, A, orient):
    """For each height band, its sign, row vector and offset from window start."""
    for t, value in enumerate(losses):
        yield 1, value, A+t if orient > 0 else -1-t
    for t, value in enumerate(gains):
        yield -1, value, A-1-t if orient > 0 else t


def cost(W, c, s, plain=False):
    A, J, classes = profiles(c)
    n = len(W)*P//M+J
    need = [0]*n
    # At most P terms per window. The 48-bit lanes remain independent.
    guard = 1 << 47
    bias = sum(guard << (48*i) for i in range(n))
    assert P*2*max(map(max, W)) < guard

    def encode(vec):
        assert min(vec) >= 0 and len(vec) == len(W)
        if plain:
            return [x for x in vec for _ in range(P//M)]
        return int.from_bytes(b''.join(v.to_bytes(6,'little')*(P//M) for v in vec),'little')

    def update(terms):
        if plain:
            candidate = [0]*n
            for sign, values, t in terms:
                for i in range(max(0, -t), min(n, len(values)-t)):
                    candidate[i] += sign*values[i+t]
            for i, v in enumerate(candidate):
                need[i] = max(need[i], v)
        else:
            x = bias
            for sign, values, t in terms:
                x += sign*(values >> (48*t) if t >= 0 else values << (-48*t))
            data = memoryview(x.to_bytes(n*6,'little'))
            for i in range(n):
                v = int.from_bytes(data[6*i:6*i+6], 'little')-guard
                if v > need[i]:
                    need[i] = v

    for sign in (+1, -1):
        start = s if sign == 1 else s-1
        U = [[line[(start+sign*i)%M] for i in range(2*M)] for line in W]

        @lru_cache(None)
        def gain(v):
            lo, hi = v
            assert 0 <= lo < hi <= 2*M
            return encode([max(line)-max(line[lo:hi]) for line in U])

        @lru_cache(None)
        def loss(v):
            (x,X), (y,Y) = v
            assert 0 <= x < X <= 2*M and 0 <= y < Y <= 2*M
            return encode([max([0]+[line[j]-line[i] for i in range(x,X)
                                     for j in range(max(y,i+1),Y)]) for line in U])
        for gains, losses in classes:
            gs = [gain(v) for v in gains]
            ls = [loss(v) for v in losses]
            if not any(ls):
                continue
            for orient in (+1,-1):
                update(shifts(ls, gs, A, orient))
    h = [0]*n
    mass = 0
    for i, u in enumerate(need):
        if i:
            mass -= h[i-1]
        if mass < u:
            h[min(n-1, i+A-1)] += u-mass
            mass = u
    g = list(accumulate(h, initial=0))
    assert min(h) >= 0 and all(g[min(n,i+A)]-g[i] >= u for i,u in enumerate(need))
    return Q(sum(h), P*D)
