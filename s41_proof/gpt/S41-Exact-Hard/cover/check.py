"""Sharp 45-mark covering radius for one unit square inside a board of side 6.9267."""
from collections import Counter
from fractions import Fraction
from pathlib import Path

# Physical lengths are represented in units of 1/20000.
SCALE = 20000
HALF_BOARD, HALF_UNIT, RADIUS = 69267, 10000, 9886


def read_marks(path):
    def scaled(s):
        x = Fraction(s)*SCALE
        if x.denominator != 1:
            raise ValueError('off-grid input')
        return x.numerator
    pts = [tuple(map(scaled, line.split())) for line in path.read_text().splitlines()]
    if len(pts) != 45 or len(set(pts)) != 45 or set(pts) != {(-x,-y) for x,y in pts}:
        raise ValueError('expected 45 distinct centrally symmetric marks')
    if set(pts) != {(x,-y) for x,y in pts}:
        raise ValueError('missing reflection symmetry')
    return pts


def angle(p,q):
    # cos(theta),sin(theta) at tan(theta/2)=p/q, with common denominator D.
    return q*q-p*p, 2*p*q, q*q+p*p


def extent(p,q):
    # An unrounded upper bound on the magnitude of either board coordinate.
    c,s,d = angle(p,q)
    return HALF_BOARD*d-HALF_UNIT*(c+s), d


def ceildiv(x,y):
    return -((-x)//y)


def slab(points,a,q,radius):
    # The entire parameter range [a/q,(a+1)/q] in a single fixed frame.
    C,S,D = angle(2*a+1,2*q)
    n,m = extent(a,q)
    b,d = extent(a+1,q)
    if n*d < b*m:
        n,m = b,d
    # In (u,v)=(Cx+Sy,Cy-Sx) coordinates the possible centres obey
    # |Cu-Sv|, |Su+Cv| <= L and |u|,|v| <= X.
    L = ceildiv(D*D*n,m)
    X = ceildiv((C+S)*n,m)
    # The physical square can turn at most q/(q^2+a^2) from the midpoint.
    h = q*q+a*a
    r = (radius*D*h)//(h+q)
    marks = sorted((C*y-S*x,C*x+S*y) for x,y in points)
    # Central symmetry reduces the sweep to nonnegative u.
    cuts = {0,X}
    for v,u in marks:
        if 0 < u-r < X:
            cuts.add(u-r)
        if 0 < u+r < X:
            cuts.add(u+r)
    cuts = sorted(cuts)
    for left,right in zip(cuts,cuts[1:]):
        low = max(-X,(C*left-L)//S,(-L-S*right)//C)
        high = min(X,ceildiv(C*right+L,S),ceildiv(L-S*left,C))
        if high < low:
            continue
        # The closed intervals are sorted by bottom. Each mark used here
        # covers the full width of this strip at every angle in the slab.
        for v,u in marks:
            if u-r <= left and right <= u+r:
                if v+r < low:
                    continue
                if v-r > low:
                    return 0
                low = v+r
                if low >= high:
                    break
        else:
            return 0
    return len(cuts)-1


def sweep(points,stack,radius):
    length = sum(Fraction(1,q) for a,q in stack)
    accepted = Counter()
    strips = 0
    while stack:
        a,q = stack.pop()
        count = slab(points,a,q,radius)
        if count:
            accepted[q] += 1
            strips += count
        elif q >= 2**24:
            raise ValueError(f'unproved parameter slab [{a}/{q},{a+1}/{q}]')
        else:
            stack.extend([(2*a+1,2*q),(2*a,2*q)])
    if sum(Fraction(n,q) for q,n in accepted.items()) != length:
        raise ValueError('incomplete parameter range')
    return accepted,strips


def near_axis(points):
    # For 0 <= t=tan(theta/2) <= 1/32, use s <= 1/16 and c >= 511/512.
    A = HALF_BOARD-HALF_UNIT
    edges = [-A,-42636,-25581,-8529,8529,25581,42636,A]
    for low,high in zip(edges,edges[1:]):
        row = sorted((x,y) for x,y in points if low <= y <= high)
        if low >= high or not row:
            raise ValueError('bad row')
        E = max(max(y-low,high-y) for x,y in row)
        # Second own-axis coordinate follows from |u| <= radius.
        if 512*E + 32*RADIUS > 511*RADIUS:
            raise ValueError('row too tall')
        # Horizontal overlap after projection.
        for (x,y),(xx,yy) in zip(row,row[1:]):
            if 16*abs(xx-x)+abs(yy-y) > 32*RADIUS:
                raise ValueError('projected row gap')
        # Leftmost and rightmost projections reach the board walls.
        if max(A+row[0][0],A-row[-1][0]) > RADIUS:
            raise ValueError('wall gap at zero angle')
        if 512*32*E > 511*31*HALF_UNIT:
            raise ValueError('wall correction too large')


def proof(points):
    if not 0 < RADIUS < HALF_UNIT:
        raise ValueError('mark radius must be strictly inside the square')
    # Reflection and quarter-turn periodicity reduce theta to [0,pi/4].
    # Therefore the half-angle parameter is less than 1/2.
    near_axis(points)
    counts,strips = sweep(points,[(1,q) for q in (4,8,16,32)],RADIUS)
    # A witness attaining the upper bound with an axis-aligned unit square.
    y0 = -51174
    nearest = min(max(abs(x),abs(y-y0)) for x,y in points)
    if abs(y0)+HALF_UNIT > HALF_BOARD or nearest != RADIUS:
        raise ValueError('invalid sharpness witness')
    return counts,strips


if __name__ == '__main__':
    points = read_marks(Path(__file__).with_name('m41.txt'))
    accepted,strips = proof(points)
    print('PASS. Seven horizontal bands cover 0 <= t <= 1/32.')
    for q in sorted(accepted):
        print(f'width 1/{q}: {accepted[q]} intervals')
    print(f'PASS. {sum(accepted.values())} angle intervals and {strips} strips cover 1/32 <= t <= 1/2.')
    print('PASS. The exact covering radius is 0.4943. The centre (0,-2.5587) attains it.')
