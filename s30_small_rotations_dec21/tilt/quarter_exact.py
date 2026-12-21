#!/usr/bin/env python3
"""Independent finite check of the coefficient 1/4 for thirty squares.

Run "python3 quarter_exact.py" with Python 3.9 or later. No input files.
Assume the geometric chain and displacement inequalities for 0 < T <= 1/12
and g = T^2/8. This program checks their finite implications for all choices
of vacancy permutation and separating axes, including unrealizable choices.

Q[cell, sign] bounds |slope| / T conditional on the global sign.
C[cell, axis] bounds (|displacement| + F(slope)/2) / T.
A bounds the integral for a chain divided by T^2.
All three use thousandths. Q and C are rounded upwards to integers. A is
an exact Fraction obtained by integrating the upper envelope of affine lines.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import ceil

GRID = tuple(product(range(6), repeat=2))
THRESHOLD = 250                        # 1000 * 2g / T^2
MAX_ROUNDS = 8


@lru_cache(None)
def integral(lines):
    """Integrate max(0, C - 998*n*x) over x in [0,1], with individual caps.

    A line (C,n,h) is available only up to x = h/1000. Split at all caps
    and pairwise line intersections, including intersections with zero.
    The upper envelope is affine on each resulting open interval, so its
    integral there equals interval length times its value at the midpoint.
    """
    if not lines:
        return F(0)
    candidates = [(c, -998*n, F(h, 1000)) for c, n, h in lines]
    candidates.append((0, 0, F(1)))
    knots = {F(0)} | {h for _, _, h in candidates}
    for (u, m, a), (v, n, b) in combinations(candidates, 2):
        if m != n:
            x = F(v-u, m-n)
            if 0 < x < min(a, b):
                knots.add(x)
    points = sorted(knots)
    area = F(0)
    for left, right in zip(points, points[1:]):
        x = (left+right)/2
        area += (right-left)*max(c + m*x for c, m, h in candidates if x < h)
    return area


def geometry(word):
    """Enumerate all unordered opposing pairs and both chains at each pair."""
    moves = {}
    for x, y in GRID:
        if word[y] != x:
            moves[x, y] = (1 if word[y] > x else -1,
                           1 if word.index(x) > y else -1)

    coords = []
    for p, direction in moves.items():
        for axis in (0, 1):
            wall = 5 if direction[axis] > 0 else 0
            k = abs(p[axis]-wall)
            neighbour = list(p)
            neighbour[axis] += direction[axis]
            nxt = tuple(neighbour)
            coords.append((k, p, axis, nxt if nxt in moves else None))
    # In this order an occupied neighbour towards the vacancy has already
    # been processed, since it is one rank nearer the wall in that direction.
    coords.sort(key=lambda row: row[0])

    def chain(a, b, axis):
        cross = 1-axis
        # The two displacement signs both reverse at the join.
        sign = moves[a][0]*moves[a][1] * (1 if axis == 0 else -1)
        arms = []
        for end in (a, b):
            rate = 464 if 1 <= end[cross] <= 4 else 385
            pos = list(end)
            step = moves[end][axis]
            cells = []
            # Store each arm from its joining tile out towards the wall.
            while 0 <= pos[axis] < 6:
                q = tuple(pos)
                if q not in moves or moves[q][axis] != step:
                    raise ValueError(f"invalid chain at {q}")
                adverse = moves[q][cross] != moves[end][cross]
                cells.append((q, adverse))
                pos[axis] -= step
            arms.append((rate, tuple(cells)))
        if len({q for _, cells in arms for q, _ in cells}) != 6:
            raise ValueError("chain length")
        return axis, sign, tuple(arms)

    pairs = []
    for a, b in combinations(moves, 2):
        if all(a[j]+moves[a][j] == b[j] and b[j]+moves[b][j] == a[j]
               for j in (0, 1)):
            pairs.append((chain(a, b, 0), chain(a, b, 1)))
    if not pairs or len(coords) != 60:
        raise ValueError(f"invalid grid {word}")
    return coords, pairs


def propagate(coords, Q, C):
    """Apply the colour and consecutive-cell bounds, in thousandths."""
    for k, p, axis, nxt in coords:
        q = max(Q[p, 1], Q[p, -1])
        # Round 0.516*q + max(0, (q^2-500000)/48000) upwards once.
        cost = 1032*(k-1) + 39 + (48*516*q + max(0, q*q-500000) + 47999)//48000
        if nxt is not None:
            cost = min(cost, C[nxt, axis] + (391*q+999)//1000)
        C[p, axis] = min(C.get((p, axis), cost), cost)


def shapes(chain, Q, C):
    axis, sign, arms = chain
    # The common positive separating slope belongs to one of the join tiles.
    endpoint = max(Q[cells[0][0], sign] for _, cells in arms)
    both = []
    for _, cells in arms:
        cap = endpoint
        lines = []
        for n, (p, adverse) in enumerate(cells):
            if adverse and cap:
                lines.append((C[p, 1-axis], n, cap))
            # All tiles strictly closer to the join must reach the level.
            cap = min(cap, Q[p, sign])
        both.append(tuple(lines))
    return both


def tighten(chain, lines, A, Q, C):
    """Transfer full and truncated chain bounds back to individual tiles."""
    axis, sign, arms = chain
    for side, (rate, cells) in enumerate(arms):
        opposite = 1-side
        other = integral(lines[opposite])
        # A one-tile arm always crosses at its favourable joining tile.
        if len(cells) == 1:
            p = cells[0][0]
            maximum = max((C[v, 1-axis] for v, bad in arms[opposite][1] if bad),
                          default=0)
            C[p, 1-axis] = min(C[p, 1-axis], maximum + 42)

        wrong = ceil((A-THRESHOLD)*1000/(12*rate))
        for i, (p, _) in enumerate(cells):
            Q[p, -sign] = min(Q[p, -sign], wrong)
            # Omit only the tiles farther from the join on this arm.
            partial = other + integral(tuple(row for row in lines[side] if row[1] <= i))
            initial = F(max(500*Q[p, sign], (500-rate)*Q[p, -sign]), 1000)
            bound = ceil(initial + max(F(0), partial-125)/12)
            C[p, axis] = min(C[p, axis], bound)


def close(coords, chosen):
    Q = {(p, sign): 1000 for _, p, axis, _ in coords if axis == 0 for sign in (-1, 1)}
    C = {(p, axis): 840 for axis, _, arms in chosen
         for _, cells in arms for p, _ in cells}
    for iteration in range(1, MAX_ROUNDS+1):
        propagate(coords, Q, C)
        pending = []
        for chain in chosen:
            lines = shapes(chain, Q, C)
            A = integral(lines[0]) + integral(lines[1])
            if A <= THRESHOLD:
                return iteration
            pending.append((chain, lines, A))
        for chain, lines, A in pending:
            tighten(chain, lines, A, Q, C)
    return None


def main():
    histogram, rounds = Counter(), Counter()
    for word in permutations(range(6)):
        coords, pairs = geometry(word)
        histogram[len(pairs)] += 1
        for chosen in product(*pairs):
            result = close(coords, chosen)
            if result is None:
                raise ValueError(("unresolved choice", word, tuple(c[0] for c in chosen)))
            rounds[result] += 1
    counts = (sum(histogram.values()), sum(k*n for k, n in histogram.items()),
              sum(rounds.values()))
    if counts != (720, 4000, 40384) or counts[2] != sum(n*(2**k) for k, n in histogram.items()):
        raise ValueError(("coverage", counts))
    print("PASS permutations=%d pairs=%d assignments=%d" % counts)
    print("Opposing pairs per word", dict(sorted(histogram.items())))
    print("First closing round", dict(sorted(rounds.items())))


if __name__ == "__main__":
    main()
