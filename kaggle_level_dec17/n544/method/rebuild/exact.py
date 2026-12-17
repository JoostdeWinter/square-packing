"""Integer checks for the compact rational witness format."""

def check(n, H, D, squares):
    if n < 1 or H <= 0 or D <= 0 or len(squares) != n:
        raise ValueError('bad header or count')
    cells = {}
    for i, (x, y, t) in enumerate(squares, 1):
        # The two unit axes are (a,b)/d and (-b,a)/d.
        a, b, d = D*D - t*t, 2*D*t, D*D + t*t
        if a*a + b*b != d*d:
            raise ValueError('invalid orientation')
        if 2*d*min(x, y, H-x, H-y) < D*(abs(a)+abs(b)):
            raise ValueError(f'wall violation at square {i}')
        # A square is contained in the closed disk of radius sqrt(2)/2.
        # Cell indices differing by at least 2 give separation > 2.
        u, v = x//(2*D), y//(2*D)
        for U in range(u-1, u+2):
            for V in range(v-1, v+2):
                for j, X, Y, A, B, e in cells.get((U, V), ()):
                    dx, dy = x-X, y-Y
                    if dx*dx + dy*dy >= 2*D*D:
                        continue
                    # Test the four edge normals, clearing all denominators.
                    p = max(e*abs(a*dx+b*dy), e*abs(a*dy-b*dx),
                            d*abs(A*dx+B*dy), d*abs(A*dy-B*dx))
                    width = D*(d*e + abs(a*A+b*B) + abs(a*B-b*A))
                    if 2*p < width:
                        raise ValueError(f'interior overlap at {i} and {j}')
        cells.setdefault((u, v), []).append((i,x,y,a,b,d))

def read(path):
    with open(path) as f:
        n, H, D = map(int, next(f).split())
        rows = [tuple(map(int, row.split())) for row in f]
    return n, H, D, rows

def controls():
    check(2, 4, 2, [(1,1,0),(3,1,0)])
    check(1, 14, 10, [(7,7,5)])
    for data in [(2,4,2,[(1,1,0),(1,1,0)]),
                 (2,25,10,[(7,7,5),(18,7,0)]),
                 (1,14,10,[(6,7,5)]), (2,14,10,[(7,7,5)])]:
        try:
            check(*data)
        except ValueError:
            continue
        raise RuntimeError('negative control was accepted')

