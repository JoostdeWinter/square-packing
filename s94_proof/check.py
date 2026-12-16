"""One exact finite certificate check for s(94) = 10. Standard Python 3.10+."""
import argparse
from bisect import bisect_left, bisect_right
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import lru_cache
from math import isqrt
from pathlib import Path
import os

G, D = 10**9, 2**24                  # Position and slope denominators
H, E = G // 2, G // 10
K = (-20, -7, -2, 0, 2, 7, 20)
NORMALS = [(20, z) for z in K[:-1]] + [(-z, 20) for z in K[:-1]]
DATA = Path(__file__).resolve().parent / 'certificates'


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def rows(folder, name):
    return [list(map(int, row.split())) for row in
            (folder / name).read_text(encoding='ascii').splitlines()]


# Sections 1–2. Generate each image separately, even at a symmetry axis.
def images():
    for swap in (False, True):
        for rx in (False, True):
            for ry in (False, True):
                yield swap, rx, ry


def selectors(records):
    for w, *q in records:
        table = dict(zip(NORMALS, q))
        table.update({(-x, -y): -v for (x, y), v in zip(NORMALS, q)})
        for swap, rx, ry in images():
            out = []
            for x, y in NORMALS:
                offset = 10*G * (rx*x + ry*y) // 20
                i, j = (-x if rx else x), (-y if ry else y)
                out.append(offset + table[(j, i) if swap else (i, j)])
            yield w, out


# Section 3. Farthest corner distances in twentieths, separately for both axes.
def point_credit(points, i, j):
    total = 0
    for x, y, w in points:
        for swap, rx, ry in images():
            u, v = (y, x) if swap else (x, y)
            u, v = (200-u if rx else u), (200-v if ry else v)
            dx, dy = 1+abs(u-2*i-1), 1+abs(v-2*j-1)
            if dx*dx + dy*dy <= 100:
                total += w
    return total


# Section 5. Express a row as layers of nonnegative constant densities.
def layers(row, left=0, right=100, base=0):
    if left < right:
        low = min(row[left:right])
        at = row.index(low, left, right)
        if low > base:
            yield left*E, right*E, 10*(low-base)
        yield from layers(row, left, at, low)
        yield from layers(row, at+1, right, low)


# Sections 1 and 5. Check the three budgets and the side and slope declarations.
def read_data(folder):
    statement, domain, angles = (folder/'claim.txt').read_text(encoding='ascii').splitlines()
    require(statement == 's(94) = 10', 'claim must be equality at side 10')
    require(Fraction(domain) == 10, 'coverage side must reach exactly 10')
    ticks = [Fraction(t)*D for t in angles.split()]
    require(len(ticks) == 6 and all(t.denominator == 1 for t in ticks)
            and ticks[0] == 0 and ticks[1] == D//16 and ticks[-1] == D
            and all(a < b for a, b in zip(ticks, ticks[1:])), 'slope partition is incomplete')
    lines = rows(folder, 'lines.txt')
    require(len(lines) == 101 and all(len(r) == 100 and min(r) >= 0 for r in lines),
            'line table dimensions or sign')
    require(lines == lines[::-1] and all(r == r[::-1] for r in lines), 'line reflection mismatch')
    count, *records = rows(folder, 'selectors.txt')
    require(count == [len(records)] and all(len(r) == 13 and r[0] >= 0 for r in records),
            'selector count, width or weight')
    (n, threshold), *points = rows(folder, 'points.txt')
    require(n == len(points) and threshold > 0 and all(0 <= i <= j <= 100 and w >= 0
            for i, j, w in points), 'point data or threshold')
    cost = 2*sum(map(sum, lines)) + 8*sum(w for w, *_ in records) + 8*sum(w for i,j,w in points)
    require(cost < 94*threshold, 'charge budget is not strictly below 94 thresholds')
    return lines, records, points, threshold, cost, list(map(int, ticks))


# Section 5. Exact floor of G times the norm at slope t/D.
@lru_cache(32768)
def root(t):
    return isqrt(G*G*(D*D+t*t)) // D


@lru_cache(16384)
def radii(a, b):
    # Lemma 3. Fixed knot radii in units of 1/(20G) for all slopes in the interval.
    result = []
    for z in K[:-1]:
        radius = min(G*G*(20*D+z*t+abs(z*D-20*t)) // (2*D*(root(t)+1)) for t in (a,b))
        if 20*a <= z*D <= 20*b:
            radius = min(radius, 20*(root(a)//2))
        result.append(radius)
    return result


# A prefix bit set contains exactly the first k entries sorted at a knot.
# Intersecting 12 ranges selects copies that pass every fixed-direction test.
def index_selectors(records):
    # Lemma 3. A copy outside this window fails at least one axial test.
    global copies, indexes
    copies = [(w,q) for w,q in selectors(records) if -G <= q[3] <= 6*G and -G <= q[9] <= 6*G]
    indexes = []
    for j in range(12):
        pairs = sorted((20*q[j], i) for i, (w,q) in enumerate(copies))
        prefix = [0]
        for value, i in pairs:
            prefix.append(prefix[-1] | (1 << i))
        indexes.append(([value for value,i in pairs], prefix))


@lru_cache(32768)
def weights(t):
    k = next(i for i in range(6) if K[i+1]*D >= 20*t)
    return k, K[k+1]*D - 20*t, 20*t - K[k]*D


# Lemmas 2 and 3. Count each passing image once on this leaf.
def fees(a, b, x0, x1, y0, y1):
    fixed = radii(a,b)
    mask = (1 << len(copies)) - 1
    for j in (3,9,0,6,5,11,1,7,2,8,4,10):
        u, v = NORMALS[j]
        r = fixed[j % 6]
        lo = u*(x1 if u >= 0 else x0) + v*(y1 if v >= 0 else y0) - r
        hi = u*(x0 if u >= 0 else x1) + v*(y0 if v >= 0 else y1) + r
        if lo > hi:
            return 0
        values, prefix = indexes[j]
        mask &= prefix[bisect_right(values,hi)] ^ prefix[bisect_left(values,lo)]
        if not mask:
            return 0
    # z=t at both ends. Intervening knots already use this common lower radius.
    rails = []
    r = root(a)//2
    for t in (a,b):
        k, p, q = weights(t)
        d = K[k+1]-K[k]
        rails.append((k,p,q, ((x1-r)*D+t*y1)*d, ((x0+r)*D+t*y0)*d,
                      ((y1-r)*D-t*x0)*d, ((y0+r)*D-t*x1)*d))
    total = 0
    while mask:
        i = mask.bit_length()-1
        mask ^= 1 << i
        w, z = copies[i]
        for k,p,q,l,h,u,v in rails:
            if not l <= z[k]*p + z[k+1]*q <= h:
                break
            if not u <= z[k+6]*p + (-z[0] if k == 5 else z[k+7])*q <= v:
                break
        else:
            total += w
    return total


# Sections 3–4. A rail (q,z) means G times a center coordinate equals q+zt/D.
@lru_cache(32768)
def parameters(a,b):
    # Lemma 4. Lower wall, upper reach and lower wall slope, scaled by G.
    s = root(a)
    span = G*G*(D+a)//(2*D*(s+1))
    upper = -(-G*G*(D+b)//(2*D*root(b)))
    S = root(b)+1
    cut = G*G*(G+S+(-G*b//D))//(2*S*(G+S))
    return span, upper, cut


@lru_cache(131072)
def right(a,b,y,z):
    # Section 4. Endpoint coefficients for the two cuts, both rounded down.
    # y is the base of the normal coordinate minus the line height, scaled by G.
    loss = -(-max(0,z+G//4)*(b-a)**2 // (4*D*D))
    c = H-y
    contact = a+b if a else 2*b  # twice the positive tangent point, scaled by D
    values = []
    for t in (a,b):
        s = root(t)
        first = s//2 + ((y*D+z*t)*t)//(D*D) - loss
        if c >= 0:
            recip = 4*c*D*(contact-t)//(contact*contact)
        else:
            recip = c*D//t
        second = -z + recip + G*G*t//(2*D*(G+s+1))
        values.append(min(first, second))
    return values


def endpoints(band,a,b):
    low, high = band
    return (low[0]+low[1]*a//D, high[0]+high[1]*a//D,
            low[0]+low[1]*b//D, high[0]+high[1]*b//D)


def extent(band,a,b):
    (l,m),(h,n) = band
    return l+min(m*a,m*b)//D, h-min(-n*a,-n*b)//D


# Section 4. Vertex order is (slope, y, x), x varying fastest.
def scan(a,b,X,Y,vertical,sums,mixed):
    # X measures distance along a charged line, Y across it. Each has two rails.
    full = 0
    x = endpoints(X,a,b)
    hi = tuple(q-(-m*t//D) for t in (a,b) for q,m in X)
    lo_y, hi_y = extent(Y,a,b)
    reach = parameters(a,b)[1]
    (q,m),(p,n) = Y
    for h in range(max(0,(lo_y-reach+E-1)//E), min(100,(hi_y+reach)//E)+1):
        if not segments[h]:
            continue
        d, e = q-h*E, p-h*E
        if not a and (abs(d)>H or abs(e)>H):
            continue
        A,B = right(a,b,d,m), right(a,b,e,n)
        C,F = right(a,b,-d,-m), right(a,b,-e,-n)
        if vertical:
            A,B,C,F = C,F,A,B
        u = (x[0]+A[0],x[1]+A[0],x[0]+B[0],x[1]+B[0],
             x[2]+A[1],x[3]+A[1],x[2]+B[1],x[3]+B[1])
        v = (hi[0]-C[0],hi[1]-C[0],hi[0]-F[0],hi[1]-F[0],
             hi[2]-C[1],hi[3]-C[1],hi[2]-F[1],hi[3]-F[1])
        if vertical:
            # Restore global (slope, y, x) order before adding any vectors.
            u = (u[0],u[2],u[1],u[3],u[4],u[6],u[5],u[7])
            v = (v[0],v[2],v[1],v[3],v[4],v[6],v[5],v[7])
        top, bottom = max(u), min(v)
        inside_left, inside_right = max(v), min(u)
        for l,r,w in segments[h]:
            if l >= top:
                break
            if r <= bottom:
                continue
            # A fully covered layer contributes its length to all eight entries.
            if inside_left <= l and r <= inside_right:
                full += (r-l)*w
                continue
            terms = [((s if s<r else r)-(t if t>l else l))*w for s,t in zip(u,v)]
            if min(terms) >= 0:
                for i in range(8):
                    sums[i] += terms[i]
            elif max(terms) > 0:
                mixed.append(terms)
    for i in range(8):
        sums[i] += full


# Lemmas 5 and 6. Choose whole vectors, never clamp an entry on its own.
def line_bound(a,b,X,Y,target):
    sums, mixed = [0]*8, []
    scan(a,b,X,Y,False,sums,mixed)
    scan(a,b,Y,X,True,sums,mixed)
    value = min(sums)
    while value < target and mixed:
        weak = sums.index(value)
        best = value
        choice = None
        for index,v in enumerate(mixed):
            if v[weak] > 0:
                trial = sums[weak] + v[weak]
                for i in range(8):
                    amount = sums[i] + v[i]
                    if amount <= best:
                        break
                    if amount < trial:
                        trial = amount
                else:
                    best, choice = trial, index
        if choice is None:
            break
        v = mixed[choice]
        mixed[choice] = mixed[-1]
        mixed.pop()
        sums = [x+y for x,y in zip(sums,v)]
        value = best
    return value


# Lemma 4. Reconstruct each region from its root and the shared cuts.
def clip(band,a,b):
    (q,z),(p,w) = band
    span, _, cut = parameters(a,b)
    if b <= D//16:
        if q == H:
            z = max(z, cut)
        if p == q and z > w:
            return None
    else:
        q = max(span,q)
        if q > p:
            return None
    require(all((p-q)*D+(w-z)*t >= 0 for t in (a,b)), 'inverted rails')
    return (q,z),(p,w)


def halve(band):
    (q,z),(p,w) = band
    slope = (z+w)//2 if z+w>=0 else -((-z-w)//2)
    mid = ((q+p)//2, slope)
    return (band[0],mid),(mid,band[1])


def bands(i,small):
    q = i*E
    bounds = [(q,0),(q,H),(q+E,-H),(q+E,0)] if small else [(q,0),(q+E,0)]
    return list(zip(bounds,bounds[1:]))


def verify_root(i,j,k,tree):
    a0,b0 = ticks[k:k+2]
    need = threshold - point_credit(points,i,j)
    pos = 0
    # Section 5. Every node has two children, a geometric exclusion or a proof.
    def visit(a,b,x,y,depth):
        nonlocal pos
        require(depth <= 52 and pos < len(tree), 'incomplete or overdeep tree')
        op = tree[pos]
        pos += 1
        x,y = clip(x,a,b),clip(y,a,b)
        if not x or not y:
            require(op == '-', 'wrong empty-region marker')
            return
        if op == 'T':
            t = (a+b)//2
            require(a<t<b, 'slope split too small')
            visit(a,t,x,y,depth+1)
            visit(t,b,x,y,depth+1)
        elif op == 'X':
            for half in halve(x):
                visit(a,b,half,y,depth+1)
        elif op == 'Y':
            for half in halve(y):
                visit(a,b,x,half,depth+1)
        else:
            require(op == '.', 'missing coverage or invalid node')
            value = line_bound(a,b,x,y,need*G)//G
            if value < need:
                value += fees(a,b,*extent(x,a,b),*extent(y,a,b))
            if value < need:
                raise ValueError(f'leaf {pos} has {value}, needs {need} after points (shortfall {need-value})')
    for x in bands(i,k==0):
        for y in bands(j,k==0):
            visit(a0,b0,x,y,0)
    require(pos==len(tree), 'extra tree nodes')


# Sections 2 and 5. Per-worker tables are read-only during the traversal.
def init(data):
    global segments, points, threshold, ticks
    lines, records, points, threshold, cost, ticks = data
    segments = [sorted(layers(r),key=lambda seg:seg[0]) for r in lines]
    index_selectors(records)


def work(job):
    try:
        verify_root(*job)
    except ValueError as exc:
        raise ValueError(f'root {job[:3]}: {exc}') from exc
    return 1


# Section 5. Compare against an independently enumerated list, including its order.
def jobs(folder):
    text = (folder/'cover.txt').read_text(encoding='ascii').splitlines()
    expected = [(i,j,k) for i in range(5,50) for j in range(5,50) for k in range(5)]
    require(len(text)==len(expected),'missing or extra center/slope root')
    result = []
    for key,line in zip(expected,text):
        i,j,k,tree = line.split()
        require((int(i),int(j),int(k))==key, f'expected center/slope root {key}')
        result.append((*key,tree))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',nargs='?',type=Path,default=DATA)
    parser.add_argument('--jobs',type=int,default=min(os.cpu_count() or 1,8))
    args = parser.parse_args()
    require(1<=args.jobs<=32, 'use 1 to 32 workers')
    data = read_data(args.folder)
    todo = jobs(args.folder)
    if args.jobs == 1:
        init(data)
        count = sum(map(work,todo))
    else:
        with ProcessPoolExecutor(args.jobs,initializer=init,initargs=(data,)) as pool:
            count = sum(pool.map(work,todo,chunksize=8))
    print(f'PASS s(94) = 10 | {count} roots | margin {94*data[3]-data[4]}')


if __name__ == '__main__':
    try:
        main()
    except Exception as error:
        print('FAIL',str(error) or type(error).__name__)
        raise SystemExit(1)
