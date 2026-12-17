"""Exact separating-axis checks, with spatial pruning."""
def check(n, H, D, squares):
    if n < 1 or H <= 0 or D <= 0 or (len(squares) != n):
        raise ValueError('bad header or count')
    cells = {}
    for i, (x, y, t) in enumerate(squares, 1):
        a, b, d = (D * D - t * t, 2 * D * t, D * D + t * t)
        if a * a + b * b != d * d:
            raise ValueError('invalid orientation')
        if 2 * d * min(x, y, H - x, H - y) < D * (abs(a) + abs(b)):
            raise ValueError(f'wall violation at square {i}')
        u, v = (x // (2 * D), y // (2 * D))
        for U in range(u - 1, u + 2):
            for V in range(v - 1, v + 2):
                for j, X, Y, A, B, e in cells.get((U, V), ()):
                    dx, dy = (x - X, y - Y)
                    if dx * dx + dy * dy >= 2 * D * D:
                        continue
                    p = max(e * abs(a * dx + b * dy), e * abs(a * dy - b * dx), d * abs(A * dx + B * dy), d * abs(A * dy - B * dx))
                    width = D * (d * e + abs(a * A + b * B) + abs(a * B - b * A))
                    if 2 * p < width:
                        raise ValueError(f'interior overlap at {i} and {j}')
        cells.setdefault((u, v), []).append((i, x, y, a, b, d))

def read(path):
    with open(path) as f:
        n, H, D = map(int, next(f).split())
        rows = [tuple(map(int, row.split())) for row in f]
    return (n, H, D, rows)
