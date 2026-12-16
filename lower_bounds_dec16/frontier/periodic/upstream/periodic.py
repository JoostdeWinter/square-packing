"""Local checks for the two unrestricted half-integer rectangle constructions."""
from fractions import Fraction as F
from math import floor
import subprocess

from geometry import DATA, G, compile_checker, replay

D = 10**10
# cells/unit: corner width and last nontrivial wall depth (in cells),
# corner supplement (units 1/D), exact area saving and lower threshold
FIELDS = {
    8: (42, 41, 7000000, F(52518716919, D), F(21, 4)),
    16: (116, 113, 5600000, F(3680214120139, 640000000000), F(23, 4)),
}


def envelope(C, W, bonus):
    """Bound the tangential integral used when increasing side by 1/(84L)."""
    # The first 23 cells span 23/16 > sqrt(2), with at most two supplements.
    def maxima(a):
        return [max(col)+2*bonus for col in zip(*a[:23])]

    corner, period = maxima(C), maxima(W)
    assert period == period[::-1]
    bound = 0
    for repeats in (2, 3):
        strip = corner + period * repeats + corner[::-1]
        bound = max(bound, max(sum(strip[i:i+23]) for i in range(len(strip)-22)))
    assert F(bound, 16*D) == F(649050539567, 32000000000) < F(203, 10)
    print("PASS wall envelope", F(bound, 16*D), flush=True)


def grid(C, W, mesh, supplement):
    """Unfold one corner with its supplement, or three wall periods without any."""
    n = len(C)
    side = n + 3*mesh//2

    def entry(i, j):
        if not supplement:
            return W[i][j % mesh] if i < n else D
        if max(i, j) < n:
            value = C[i][j]
        elif min(i, j) < n:
            value = W[min(i, j)][(max(i, j)-n) % mesh]
        else:
            value = D
        return value + supplement

    width = side if supplement else 3*mesh
    a = [[entry(i, j) for j in range(width)] for i in range(side)]
    rows = []
    # On the finer mesh coalesce adjacent equal cells, then clear each
    # emitted rectangle to ensure no part of the field is counted twice.
    limit = 8 if mesh == 16 else 1
    for i in range(side):
        for j in range(width):
            v = a[i][j]
            if v == 0:
                continue
            J = j+1
            while J < width and J-j < limit and a[i][J] == v:
                J += 1
            I = i+1
            while I < side and I-i < limit and all(a[I][k] == v for k in range(j, J)):
                I += 1
            for u in range(i, I):
                for k in range(j, J):
                    assert a[u][k] == v
                    a[u][k] = 0
            rect = tuple(F(t, mesh) for t in (i, j, I, J))
            rows.append((rect, F(v*(I-i)*(J-j), mesh*mesh*D)))
    assert not any(map(any, a))
    return rows


def verify(work, binary, workers, mesh):
    n, last, bonus, saving, target = FIELDS[mesh]
    source = DATA / f"field{mesh}.txt"
    table = [list(map(int, line.split())) for line in source.read_text().splitlines()]
    C, W = table[:n], table[n:]
    assert len(table) == 2*n
    assert all(len(row) == n for row in C) and all(len(row) == mesh for row in W)
    assert all(0 <= v < 100*D for row in table for v in row)
    assert all(C[i][j] == C[j][i] for i in range(n) for j in range(n))
    assert all(row == row[::-1] for row in W)
    assert min(map(min, W[last:])) >= D
    T, R = F(n, mesh), F(n, mesh) + F(3, 2)
    threshold = 12 if mesh == 8 else 16
    assert threshold + F(1, 2) - 2*T == 2
    assert sum(map(sum, W)) == mesh**2 * D * T
    cost = F(sum(map(sum, C)), mesh**2 * D)
    assert 4*(T*T - cost - R*R*F(bonus, D)) == saving > target
    print("PASS", mesh, "symmetry, strip mass and saving", saving, flush=True)
    if mesh == 16:
        assert max(map(max, table)) + 4*bonus < 78*D
        envelope(C, W, bonus)

    wall = compile_checker(work, "wall", f"-DMESH={mesh}")
    result = subprocess.run([wall, source, "10000"], check=True, stdout=subprocess.PIPE, text=True)
    lines = result.stdout.splitlines()
    assert len(lines) == n+1 and lines[-1] == "Failed 0 rows"
    assert all(s.split()[:2] == [str(i), "1"] for i, s in enumerate(lines[:-1]))
    print("PASS low wall", n, "levels", sum(int(s.split()[2]) for s in lines[:-1]),
          "boxes", flush=True)

    def corner_box(span, p, q):
        # T + sqrt(2)/2 < T + 3/4. Check the full final field in every bin.
        high = int(G*(T+F(3, 4)))
        return floor(span), floor(span), high, high

    def wall_box(span, p, q):
        # Bound the half-width from above at the other endpoint of the bin.
        if (q+p)**2 >= 2*q*q:
            high = 708*G//1000
            assert 2*high**2 >= G**2
        else:
            high = 1+G*(q*q+2*p*q-p*p)//(2*(q*q+p*p))
        return floor(span), G, G*last//mesh+high, 2*G

    replay(work, binary, workers, "corner", grid(C, W, mesh, bonus), corner_box, lambda _: 6)
    replay(work, binary, workers, "wall", grid(C, W, mesh, 0), wall_box, lambda _: 6, wall=True)
