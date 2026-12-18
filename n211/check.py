"""Exact proof of the improved bound on s(211). Python 3, no dependencies."""
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from time import process_time

OLD = Fraction(7496774813149710519467765230441, 500000000000000000000000000000)
PUBLISHED_HERE = Fraction("14.9932696843936748")


def check(path):
    header, *body = path.read_text().splitlines()
    n, L, D = map(int, header.split())
    if not (n == len(body) == 211 and D > 0):
        raise ValueError("Invalid header or missing squares")
    if not 0 < Fraction(L, D) <= PUBLISHED_HERE < OLD:
        raise ValueError("The side does not prove the stated improvement")

    cells = []
    for i, line in enumerate(body, 1):
        x, y, t = map(int, line.split())
        # Center (x/D,y/D). The two unit vectors are (a,b)/q and (-b,a)/q.
        a, b, q = D*D - t*t, 2*D*t, D*D + t*t
        if a*a + b*b != q*q:
            raise ValueError(f"Bad basis for square {i}")
        # In either coordinate the half-width is (|a|+|b|)/(2q).
        if 2*q*min(x, y, L-x, L-y) < D*(abs(a) + abs(b)):
            raise ValueError(f"Square {i} crosses a wall")
        cells.append((i, x, y, a, b, q))

    count = 0
    for first, second in combinations(cells, 2):
        i, x, y, a, b, q = first
        j, X, Y, A, B, Q = second
        u, v = X-x, Y-y
        # The four absolute projections of the center displacement, times D*q*Q.
        distance = max(Q*abs(u*a + v*b), Q*abs(v*a - u*b),
                       q*abs(u*A + v*B), q*abs(v*A - u*B))
        # Twice the sum of the half-widths in any such direction, same scale.
        required = D*(q*Q + abs(a*A + b*B) + abs(a*B - b*A))
        if 2*distance < required:
            raise ValueError(f"Squares {i} and {j} overlap")
        count += 1
    if count != 22155:
        raise ValueError("Incomplete enumeration")
    return Fraction(L, D), count


if __name__ == "__main__":
    start = process_time()
    side, count = check(Path(__file__).with_name("n211.pin"))
    print(f"PASS. All 211 squares contained. All {count} pairs separated.")
    print("Exact upper bound:", side)
    print("s(211) <= 14.9932696843936748 < 14.9935496262994211")
    print(f"CPU seconds: {process_time() - start:.4f}")
