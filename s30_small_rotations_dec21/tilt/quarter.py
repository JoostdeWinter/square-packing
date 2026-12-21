#!/usr/bin/env python3
"""Check the finite step of Tilt.md, for maximum absolute slope <= 1/12.

All bounds in the code are upper bounds in thousandths. No external inputs.
Use Python 3.9+ with grid.py beside this file.
"""
from collections import Counter
from functools import lru_cache
from itertools import permutations, product
from grid import chains, check

G = 250     # 2g / T^2 = 1/4
N = 8       # trapezoids per interval of fixed eligibility
STEPS = 6   # any case still open after this many rounds is an error


def up(a, b):
    return -((-a) // b)


@lru_cache(None)
def integral(lines):
    """Integral of a nonnegative maximum, rounded up to thousandths.

    (cost, distance, cutoff) represents cost/1000 - 0.998*distance*x
    while 0 <= x <= cutoff/1000. Use the appropriate limit on each side.
    """
    value = 0
    start = 0
    for end in sorted({cap for _, _, cap in lines}):
        width = end - start
        active = [(c, n) for c, n, cap in lines if cap >= end]
        for j in range(N+1):
            t = start*N + width*j
            peak = max(c*1000*N - 998*n*t for c, n in active)
            weight = 1 if j in (0, N) else 2
            value += weight * width * max(0, peak)
        start = end
    return up(value, 2*N*N*10**6)


@lru_cache(None)
def by_distance(word):
    """For each directed offset, visit the cell ahead before the cell itself."""
    rows = []
    for axis in (0, 1):
        for k in range(1, 6):
            for j in range(6):
                vacancy = word[j] if axis == 0 else word.index(j)
                for sign in (-1, 1):
                    i = k if sign < 0 else 5-k
                    if sign * (vacancy-i) <= 0:
                        continue
                    cell = (i, j) if axis == 0 else (j, i)
                    ahead = (i+sign, j) if axis == 0 else (j, i+sign)
                    rows.append((cell, axis, k, None if i+sign == vacancy else ahead))
    check(len(set((c, a) for c, a, _, _ in rows)) == len(rows) == 60, "grid")
    return rows


def prescore(word, costs, slope, marked):
    for cell, axis, k, ahead in by_distance(word):
        q = max(slope[cell, 1], slope[cell, -1])
        cap = up(516*q, 1000) + 1032*(k-1) + 39
        cap += max(0, up(q*q - 2000*G, 48000))
        key = cell, axis
        if key in marked:
            cap = min(cap, 840)
        if ahead is not None:
            cap = min(cap, costs[ahead, axis] + up(391*q, 1000))
        costs[key] = min(costs.get(key, cap), cap)


def lines_for(arms, adverse, axis, sign, costs, slope):
    # The separator at the join uses a normal of either endpoint.
    outer = max(slope[arm[0], sign] for arm in arms)
    both = []
    for arm in arms:
        cap = outer
        lines = []
        # Here the joining tile comes first. Previously visited tiles
        # are strictly intermediate for the current crossing tile.
        for n, cell in enumerate(arm):
            if cell in adverse and cap > 0:
                lines.append((costs[cell, 1-axis], n, cap))
            cap = min(cap, slope[cell, sign])
        both.append(tuple(lines))
    return both


def classify(word, selected):
    if any(not c[2] for c in selected):
        return 1
    marked = frozenset().union(*(c[1] for c in selected))
    slope = {(cell, s): 1000 for cell, _, _, _ in by_distance(word) for s in (-1, 1)}
    costs = {}
    choices = []
    for m, _, needs, sign, cells, axis in selected:
        arms = cells[:m][::-1], cells[m:]
        adverse = {cell for _, (cell, _), _ in needs}
        choices.append((axis, sign, arms, adverse))

    for step in range(1, STEPS+1):
        prescore(word, costs, slope, marked)
        saved = []
        for axis, sign, arms, adverse in choices:
            lines = lines_for(arms, adverse, axis, sign, costs, slope)
            full = sum(integral(part) for part in lines)
            if full <= G:
                return step
            saved.append((axis, sign, arms, adverse, lines, full))
        for axis, sign, arms, adverse, lines, full in saved:
            for j, arm in enumerate(arms):
                if len(arm) == 1:
                    top = max((costs[v, 1-axis] for v in adverse), default=0)
                    key = arm[0], 1-axis
                    costs[key] = min(costs[key], top+42)
                transverse = arm[0][1-axis]
                rate = 464 if 1 <= transverse <= 4 else 385
                for d, cell in enumerate(arm):
                    wrong = cell, -sign
                    slope[wrong] = min(slope[wrong], up(1000*(full-G), 12*rate))
                    # Artificial wall at this tile, with all earlier tiles
                    # on its own part deleted. The other part stays intact.
                    truncated = tuple(line for line in lines[j] if line[1] <= d)
                    partial = integral(truncated) + integral(lines[1-j])
                    amount = max(500*slope[cell, sign], (500-rate)*slope[wrong])
                    bound = up(amount, 1000) + max(0, up(2*partial-G, 24))
                    key = cell, axis
                    costs[key] = min(costs[key], bound)
    raise ArithmeticError(("assignment still open", word, selected))


def main():
    by_round = Counter()
    histogram = Counter()
    for word in permutations(range(6)):
        pairs = chains(word)
        histogram[len(pairs)] += 1
        for selected in product(*pairs):
            by_round[classify(word, selected)] += 1
    n = sum(histogram.values())
    p = sum(k*v for k, v in histogram.items())
    a = sum(2**k*v for k, v in histogram.items())
    check((n, p, a, sum(by_round.values())) == (720, 4000, 40384, 40384), "coverage")
    print("PASS permutations", n, "opposing pairs", p, "assignments", a)
    print("Exclusions by round", sorted(by_round.items()))


if __name__ == "__main__":
    main()
