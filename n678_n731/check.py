"""Exhaustive exact verification of the square packings using only Python 3.9+."""
from fractions import Fraction as F
from math import lcm
from pathlib import Path
import sys


SIDES = {731: "27.523850947699", 678: "26.523859950518"}


def check(n):
    path = Path(__file__).with_name(f"n{n}.cert")
    rows = [r.split() for r in Path(path).read_text(encoding="ascii").splitlines()
            if r.strip() and not r.lstrip().startswith("#")]
    count, bound = rows.pop(0)
    side = F(bound)
    if int(count) != n or len(rows) != n or side != F(SIDES[n]):
        raise ValueError("Invalid count or side")
    coords = [tuple(map(F, row)) for row in rows]
    D = lcm(side.denominator, *(v.denominator for row in coords for v in row))
    L = int(side * D)
    squares = []
    tests = 0
    for i, row in enumerate(coords, 1):
        x, y, t = (int(v * D) for v in row)
        # The two unit axes are (a,b)/h and (-b,a)/h.
        a, b, h = D*D - t*t, 2*D*t, D*D + t*t
        if a*a + b*b != h*h:
            raise ValueError(f"Invalid rotation at {i}")
        # Half of the horizontal and vertical span equals (|a|+|b|)/(2h).
        if 2*h*min(x, y, L-x, L-y) < D*(abs(a) + abs(b)):
            raise ValueError(f"Outside the box at {i}")
        for j, (u, v, c, e, g) in enumerate(squares, 1):
            dx, dy = x-u, y-v
            # Multiply all projections and half-width sums by 2*D*h*g.
            proj_i = g * max(abs(dx*a + dy*b), abs(dy*a - dx*b))
            proj_j = h * max(abs(dx*c + dy*e), abs(dy*c - dx*e))
            needed = D * (h*g + abs(a*c + b*e) + abs(a*e - b*c))
            if 2 * max(proj_i, proj_j) < needed:
                raise ValueError(f"Interior overlap between {j} and {i}")
            tests += 1
        squares.append((x, y, a, b, h))
    if tests != n*(n-1)//2:
        raise ValueError("Incomplete pair count")
    print(f"PASS  {n} unit squares inside, {tests:,} pairs separated")
    print(f"Exact side = {side} = {SIDES[n]}")
    if n == 731:
        if side >= F("27.5251"):
            raise ValueError("Threshold missed")
        print(f"27.5251 minus side = {F('27.5251') - side}")


if __name__ == "__main__":
    for count in (sys.argv[1:] or SIDES):
        check(int(count))
