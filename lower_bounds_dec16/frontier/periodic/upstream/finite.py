"""Unrestricted finite measures and the separate survey arithmetic."""
from collections import defaultdict
import csv
from fractions import Fraction as F
from math import ceil, floor

from geometry import DATA, G, replay

# n: (side excluded, maximum number of angular trisections)
CASES = {
    37: ("6.5", 5),
    42: ("6.8729", 8),
    50: ("7.4375", 7),
    51: ("7.5", 3),
    65: ("8.366602", 6),
    66: ("8.445", 6),
    67: ("8.5", 7),
    74: ("8.8882", 7),
    83: ("9.383", 6),
    84: ("9.45", 6),
    85: ("9.5", 6),
    93: ("9.9", 6),
    104: ("10.45", 6),
    105: ("10.5", 7),
    127: ("11.5", 6),
}


def measure(n):
    with (DATA / "finite" / f"{n}.txt").open() as source:
        count, frame, total = source.readline().split()
        S, mass = F(frame), F(total)
        assert int(count) == n and 6 <= S < 12 and 0 < mass < n
        weights = defaultdict(F)
        for line in source:
            x, y, X, Y, m = map(F, line.split())
            assert 0 <= x < X <= S and 0 <= y < Y <= S and m > 0
            # Distribute the orbit mass over all eight images with multiplicity.
            for a, b, A, B in ((x, y, X, Y), (y, x, Y, X)):
                for left, right in ((a, A), (S-A, S-a)):
                    for bottom, top in ((b, B), (S-B, S-b)):
                        weights[left, bottom, right, top] += m/8
    assert sum(weights.values()) == mass
    return S, weights.items()


def verify(work, binary, workers, n):
    S, rows = measure(n)
    side, max_depth = CASES[n]
    L = F(side)

    def box(span, p, q):
        # The board of side L is centered in the coordinate frame of side S.
        low, high = floor((S-L)*G/2 + span), ceil(S*G/2)
        return low, low, high, high

    def depth(j):
        if n == 50 and j > 0:
            return 6 if j < 9 else 5
        return max_depth

    replay(work, binary, workers, f"n={n} L={side}", rows, box, depth)


def inputs():
    """Cross-check the finite reduction and return the lines consumed by Lean."""
    bounds = {n: F(side) for n, (side, _) in CASES.items()}
    with (DATA / "survey.csv").open() as source:
        for row in csv.DictReader(source):
            n = int(row["n"])
            assert n not in bounds and row["credit"] and row["case_url"]
            bounds[n] = F(row["lower"])
    expected = {n for k in range(6, 10) for n in range(k*k+1, (k+1)**2-4)}
    assert set(bounds) == expected | {104, 105, 127}
    assert len(bounds) == 47 and len(CASES) == 15
    for k in range(6, 10):
        end = (k+1)**2-5
        assert bounds[end] == k+1
        for n in range(k*k+1, end):
            assert bounds[n] > 0 and bounds[n]**2-n-5 > F(1, 40000)
    for k in range(6, 12):
        n = k*k+k-5
        assert n in CASES and bounds[n] == k+F(1, 2)
        assert bounds[n]**2-(n-1) == F(25, 4)
    lines = []
    for n, side in sorted(bounds.items()):
        scaled = side*10**8
        assert scaled.denominator == 1
        lines.append(f"{n} {scaled} {int(n in CASES)}\n")
    return "".join(lines)
