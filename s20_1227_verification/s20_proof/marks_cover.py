"""Exact covering check for the scaled Bentz marks on a specified board.

All data and calculations use rational numbers.  This establishes a necessary
condition on each tile separately; it does not exclude joint packings.
"""
import argparse
from fractions import Fraction as Q
import json


def pattern(side):
    # The five rows in Bentz's Figure 3, expressed in units of board side / 50.
    return [(x * side / 50, y * side / 50)
            for y in (9, 17, 25, 33, 41)
            for x in (range(5, 50, 10) if y in (17, 33) else range(10, 50, 10))]


def trig(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def vertical_section(polygon, u):
    """Y-extrema of the vertical slice through a convex polygon."""
    hits = []
    for (x0, y0), (x1, y1) in zip(polygon, polygon[1:] + polygon[:1]):
        if not min(x0, x1) <= u <= max(x0, x1):
            continue
        if x1 == x0:
            hits.extend([y0, y1])
        else:
            hits.append(y0 + (y1-y0)*(u-x0)/(x1-x0))
    return min(hits), max(hits)


def slab_covered(side, marks, core, t_lo, t_hi):
    c, s = trig((t_lo + t_hi) / 2)
    # |theta(t)-theta(mid)| <= 2|t-mid| <= t_hi-t_lo. Each
    # row of the relative rotation has l1 norm <= 1 + |theta-theta_mid|.
    # Thus a closed local box of this half-width stays in the true core.
    r = core / (2 * (1 + t_hi-t_lo))
    center_margin = min(sum(trig(t)) for t in (t_lo, t_hi)) / 2
    # cos(theta)+sin(theta) is concave throughout the angle range.
    a, b = center_margin, side-center_margin
    if a >= b:
        raise ValueError("This routine requires a two-dimensional center domain")
    def rotate(x, y):
        return c*x+s*y, -s*x+c*y
    polygon = [rotate(x, y) for x, y in ((a,a),(b,a),(b,b),(a,b))]
    points = [rotate(x, y) for x, y in marks]
    minimum = min(x for x, y in polygon)
    maximum = max(x for x, y in polygon)
    cuts = {x for x, y in polygon}
    for x, y in points:
        cuts.update(v for v in (x-r,x+r) if minimum < v < maximum)
    cuts = sorted(cuts)
    limits = [vertical_section(polygon, x) for x in cuts]
    for i, (x0, x1) in enumerate(zip(cuts, cuts[1:])):
        lower = min(limits[i][0], limits[i+1][0])
        upper = max(limits[i][1], limits[i+1][1])
        # Every box selected below covers the entire CLOSED x-slab.
        intervals = sorted((y-r, y+r) for x, y in points if x-r <= x0 and x1 <= x+r)
        reached = lower
        for low, high in intervals:
            if low > reached:
                break
            reached = max(reached, high)
            if reached >= upper:
                break
        if reached < upper:
            return False
    return True


def verify(side, core):
    if not (1 < side < 5 and 0 < core < 1):
        raise ValueError("Choose 1 < side < 5 and 0 < core < 1")
    points = pattern(side)
    if len(set(points)) != 22 or set(points) != {(side-x,y) for x,y in points}:
        raise ValueError("The mark count and reflection symmetry are required")
    # Reduce to 0..pi/4 by square rotations and horizontal board reflection.
    # 5/12 > sqrt(2)-1 = tan(pi/8).
    stack = [(Q(0), Q(5,12), 0)]
    accepted = []
    while stack:
        lo, hi, depth = stack.pop()
        if slab_covered(side, points, core, lo, hi):
            accepted.append((lo, hi))
        elif depth == 30:
            raise RuntimeError(f"Undecided angle interval {lo}..{hi}")
        else:
            mid = (lo+hi)/2
            stack.extend([(mid,hi,depth+1),(lo,mid,depth+1)])
    return {"board_side": str(side), "tile_core_side": str(core),
            "red_marks": 22, "blue_marks": 22, "blue_proof": "quarter turn of the red cover",
            "half_tangent_intervals": [[str(lo),str(hi)] for lo,hi in accepted]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--side", type=Q, default=Q("4.99985"))
    parser.add_argument("--core", type=Q, default=Q("0.99999"))
    opts = parser.parse_args()
    print(json.dumps(verify(opts.side, opts.core), indent=2))
