"""Exact geometric inequalities and an exhaustive symmetry check, in millionths."""
from itertools import combinations
from math import comb

U = 1_000_000
L = 5_849_000
H = L//2
A = ((0, 952739), (941624, 933251), (1924502, 911432))
B = ((499999, 1818762), (1452390, 1792969), (2392013, 1795400))
C = ((0, 2684786), (999998, 2684786), (1924502, 2674506))

def demand(ok, reason):
    if not ok:
        raise ValueError(reason)

def row(half):
    return [(-x, y) for x, y in half[::-1] if x] + list(half)

def marks():
    rows = [row(R) for R in (A, B, C)]
    return [(x, sign*(y-H)) for sign in [1, -1]
            for r in (rows if sign == 1 else rows[::-1]) for x, y in r]

def squared(p, q):
    return sum((x-y)**2 for x, y in zip(p, q))

def wall_test(d, y, z, depth=16):
    # The quartic in the paper. For t in [a/b,(a+1)/b], put
    # t = (a+(a+1)u)/(b(1+u)). Each returned leaf has five strictly
    # positive coefficients after clearing the denominator.
    coef = (U-y, 2*(U-d), 2*y-4*z, 2*(U+d), -U-y)
    def split(a, b):
        p = [sum(coef[k]*b**(4-k)*comb(k, j)*a**(k-j)*(a+1)**j*comb(4-k, i-j)
                 for k in range(5) for j in range(max(0, i+k-4), min(k, i)+1))
             for i in range(5)]
        if min(p) > 0:
            return [(a, b, min(p))]
        demand(b < 2**depth, "wall polynomial is not certified positive")
        return split(2*a, 2*b) + split(2*a+1, 2*b)
    return split(0, 1)

def check_geometry():
    demand(2*H == L and len(set(marks())) == len(marks()) == 32, "mark count")
    r, s, t = map(row, (A, B, C))
    demand([len(r),len(s),len(t)] == [5,6,5], "row lengths")
    demand(max(y for x,y in r)<min(y for x,y in s) and
           max(y for x,y in s)<min(y for x,y in t) and
           max(y for x,y in t)<H, "row order")
    def area(p, q, v):
        return (q[0]-p[0])*(v[1]-p[1])-(q[1]-p[1])*(v[0]-p[0])
    # The two fans between each staggered row pair.
    triangles = []
    for short, sign in ((r,1),(t,-1)):
        demand(all(s[i][0]<short[i][0]<s[i+1][0] for i in range(5)), "interlacing")
        for j in range(5):
            tri = (s[j], short[j], s[j+1])
            demand(sign*area(*tri)>0, "folded triangle")
            triangles.append(tri)
        for j in range(4):
            tri = (short[j], short[j+1], s[j+1])
            demand(sign*area(*tri)>0, "folded triangle")
            triangles.append(tri)
    edges = [squared(p,q) for tri in triangles for p,q in combinations(tri,2)]
    demand(max(edges) < U**2, "staggered row edge")
    # Outer trapezoids in the center band. Either diagonal may be used.
    dx = C[2][0]-C[1][0]
    dy = L-C[1][1]-C[2][1]
    demand(0 < dy < dx < U and (dx+dy)**2 < 2*U**2, "diagonal")
    demand(0 < L-2*C[2][1] < U, "outer vertical side")
    # Horizontal and vertical walls, with coordinates parallel and
    # perpendicular to the wall respectively. Reflection reverses y,z.
    walls = [(A[i+1][0]-A[i][0], A[i][1], A[i+1][1]) for i in (0,1)]
    end = [(y,H-x) for x,y in (A[2],B[2],C[2])]
    end.append((L-C[2][1], H-C[2][0]))
    walls += [(q[0]-p[0],p[1],q[1]) for p,q in zip(end,end[1:])]
    leaves = []
    for d, y, z in walls:
        demand(0 < min(d,y,z) and max(d,y,z)<U and d*d+(y-z)**2<U*U,
               "wall endpoints")
        leaves.append(wall_test(d,y,z))
    # A missed tile has 0.43 < |x| < 0.57 and |y| < 0.10.
    demand(C[0][1] == C[1][1] and 100000 < H-C[0][1] < 250000 and
           0<C[1][0]<U, "inner rectangles")
    demand(43**2+25**2<50**2 and 47**2+15**2<50**2, "disk bounds")
    demand((53+15)**2<2*50**2 and 2*(57+10)**2<100**2, "crossed rectangles")
    return max(edges), (dx+dy)**2, leaves

def census():
    p = marks()
    perms = [tuple(p.index((a*x,b*y)) for x,y in p)
             for a in (1,-1) for b in (1,-1)]
    demand(len(set(perms))==4 and all(sorted(v)==list(range(32)) for v in perms),
           "symmetry")
    triples = set(combinations(range(32),3))
    unvisited = set(triples)
    reps = []
    for t in sorted(triples):
        if t in unvisited:
            reps.append(t)
            for v in perms:
                unvisited.discard(tuple(sorted(v[j] for j in t)))
    demand(not unvisited and len(triples)==4960 and len(reps)==1255, "census")
    return reps

def check_expansion(verified):
    # Independently expand the *verified* triples using the row lengths,
    # without using the coordinate lookup permutations in census().
    lengths = [5,6,5,5,6,5]
    start = [sum(lengths[:i]) for i in range(len(lengths))]
    across = [s+m-1-j for s,m in zip(start,lengths) for j in range(m)]
    up = [start[5-r]+j for r,m in enumerate(lengths) for j in range(m)]
    hit = set()
    for t in verified:
        for v in (t, tuple(up[i] for i in t)):
            hit.add(tuple(sorted(v)))
            hit.add(tuple(sorted(across[i] for i in v)))
    demand(hit==set(combinations(range(32),3)), "uncovered triples")

if __name__ == "__main__":
    edge, diag, evidence = check_geometry()
    print("Maximum squared edge",edge,"<",U**2)
    print("Diagonal test",diag,"<",2*U**2)
    for i, cert in enumerate(evidence, 1):
        print("Wall",i,"leaves",len(cert),"largest denominator",max(b for a,b,w in cert),
              "least integer coefficient",min(w for a,b,w in cert))
    reps = census()
    check_expansion(reps)
    print("PASS 32 marks, 1255 representatives, 4960 triples")
