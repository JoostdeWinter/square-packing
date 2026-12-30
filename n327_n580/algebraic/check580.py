"""Exact square packing at side 24 + f. Requires only Python 3.9 or newer."""
import json
from pathlib import Path
from itertools import combinations

# Coefficients in increasing powers. The first polynomial defines z.
POLY = (1, -3, 1, -1, -1, 3, -9, 1)
SIDE = (-1481, 965, 1220, 468, 2302, 2024, 523, 41)


def need(test, message):
    if not test:
        raise ValueError(message)


def homogeneous(poly, a, d):
    k = len(poly) - 1
    return sum(c * a**i * d**(k-i) for i, c in enumerate(poly))


def setup(lo, scale):
    global powers, unit, error_scale
    need(type(scale) is int and type(lo) is int and 0 < lo < lo+1 < scale,
         "Invalid isolating interval")
    need(homogeneous(POLY, lo, scale)*homogeneous(POLY, lo+1, scale) < 0,
         "The polynomial must change sign in the interval")
    powers = tuple(lo**i * scale**(6-i) for i in range(7))
    unit = scale**6
    error_scale = scale**5


class Number:
    """A polynomial in z, divided by a positive integer."""
    def __init__(self, den, *coeff):
        need(type(den) is int and den > 0 and len(coeff) <= 7
             and all(type(v) is int for v in coeff), "Invalid coefficients")
        self.d = den
        self.a = coeff

    def __neg__(self):
        return Number(self.d, *(-v for v in self.a))

    def __add__(self, other):
        a, b = self.a, other.a
        c = [0]*max(len(a), len(b))
        for i, t in enumerate(a):
            c[i] += t*other.d
        for i, t in enumerate(b):
            c[i] += t*self.d
        return Number(self.d*other.d, *c)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        c = [0]*13
        for i, x in enumerate(self.a):
            if x:
                for j, y in enumerate(other.a):
                    c[i+j] += x*y
        for k in range(12, 6, -1):
            t = c[k]
            if t:
                for i, v in enumerate(POLY):
                    c[k-7+i] -= t*v
        while c and not c[-1]:
            c.pop()
        return Number(self.d*other.d, *c)

    def bounds(self):
        # Taylor bound using |p'| <= sum(i*|a_i|) on [0,1].
        mid = sum(a*b for a, b in zip(self.a, powers))
        err = error_scale * sum(i*abs(a) for i, a in enumerate(self.a))
        return mid-err, mid+err, unit*self.d

    def sign(self):
        if not any(self.a):
            return 0
        low, high, _ = self.bounds()
        if low > 0:
            return 1
        if high < 0:
            return -1
        raise ArithmeticError("Unresolved polynomial sign")

    def __abs__(self):
        return -self if self.sign() < 0 else self

    def enclosing(self):
        # Round outwards to integer multiples of 1/1000 for quick rejection.
        low, high, den = self.bounds()
        return 1000*low//den, -((-1000*high)//den)


ONE, TWO, HALF = Number(1, 1), Number(1, 2), Number(2, 1)


def orientation(t):
    if t == 'z':
        # Reduced expressions for cos and sin at half-angle tangent z.
        c = Number(4, 3, 3, -8, -2, 9, -1)
        s = Number(4, 0, 7, 3, -8, -2, 9, -1)
        z = Number(1, 0, 1)
        need(((ONE+z*z)*c - (ONE-z*z)).sign() == 0, "Cosine identity")
        need(((ONE+z*z)*s - TWO*z).sign() == 0, "Sine identity")
    else:
        need(type(t) is list and len(t) in (1, 2) and
             all(type(x) is int for x in t) and t[0] > 0, "Invalid angle")
        d = t[0]
        a = t[1] if len(t) == 2 else 0
        c = Number(d*d+a*a, d*d-a*a)
        s = Number(d*d+a*a, 2*d*a)
    need((c*c+s*s-ONE).sign() == 0, "Edges must be unit vectors")
    return c, s


def check(data):
    setup(data['root_lo'], data['scale'])
    h = Number(*data['H'])
    f = h - Number(1, 24)
    need(f.sign() > 0, "The fractional part must be positive")
    result = Number(1, 0)
    for a in reversed(SIDE):
        result = result*f + Number(1, a)
    need(result.sign() == 0, "The side fails its defining equation")
    # The positive root is unique by strict monotonicity.
    bracket = 580898765874067852130955298112618899922910697755223246185829
    den = 10**60
    need(homogeneous(SIDE, bracket, den) < 0 < homogeneous(SIDE, bracket+1, den),
         "The claimed root bracket is wrong")
    need(len(data['squares']) == 580, "Wrong square count")
    rows = []
    for i, (x, y, t) in enumerate(data['squares'], 1):
        x, y = Number(*x), Number(*y)
        c, s = orientation(t)
        radius = (abs(c)+abs(s))*HALF
        box = []
        for v in (x, y):
            low, high = v-radius, v+radius
            need(low.sign() >= 0 and (h-high).sign() >= 0, f"Wall at {i}")
            box.extend((low.enclosing()[0], high.enclosing()[1]))
        rows.append((i, box, x, y, c, s))

    pairs = far = 0
    for A, B in combinations(rows, 2):
        i, a, x, y, c, s = A
        j, b, u, v, p, q = B
        pairs += 1
        if a[1] <= b[0] or b[1] <= a[0] or a[3] <= b[2] or b[3] <= a[2]:
            far += 1
            continue
        dx, dy = x-u, y-v
        rhs = ONE + abs(c*p+s*q) + abs(s*p-c*q)
        for cx, cy in ((c,s), (-s,c), (p,q), (-q,p)):
            if (TWO*abs(dx*cx+dy*cy)-rhs).sign() >= 0:
                break
        else:
            raise ValueError(f"Overlap at {i}, {j}")
    need(pairs == 167910, "Pair count mismatch")
    print(f"PASS 580 unit squares in side 24 + f, all {pairs} pairs")
    print(f"{far} by outward boxes and {pairs-far} by exact projections")
    print(f"0.{bracket} < f < 0.{bracket+1}")


if __name__ == '__main__':
    check(json.loads(Path(__file__).with_name('packing580.json').read_text()))
