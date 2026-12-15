#!/usr/bin/env python3
"""Build a 636-square packing by combining two rectangular blocks and two grids."""
from pathlib import Path
from fractions import Fraction
import argparse
import hashlib

HERE = Path(__file__).resolve().parent
DONOR = HERE / "source" / "n-0539.txt"
DONOR_SHA = "8db0fb808f66df9660e41b3208fde47c047b857948deea9ecd3a0fada57b315c"


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def read(path):
    with path.open(encoding="ascii") as f:
        n, side, scale = map(int, next(f).split())
        rows = [tuple(map(int, row.split())) for row in f]
    require(n == len(rows) and side > 0 and scale > 0, "bad header")
    return side, scale, rows


def verify(width, height, D, rows):
    """Check all four wall clearances and all unordered pairs exactly."""
    prev = []
    for i, (x, y, t) in enumerate(rows, 1):
        a, b, d = D*D - t*t, 2*D*t, D*D + t*t
        require(a*a+b*b == d*d, "invalid basis")
        require(2*d*min(x, y, width-x, height-y) >= D*(abs(a)+abs(b)),
                f"wall at square {i}")
        for j, X, Y, A, B, e in prev:
            # At least one edge normal must separate the two interiors.
            dx, dy = X-x, Y-y
            p = max(e*abs(a*dx+b*dy), e*abs(a*dy-b*dx),
                    d*abs(A*dx+B*dy), d*abs(A*dy-B*dx))
            width_sum = D*(d*e + abs(a*A+b*B) + abs(a*B-b*A))
            require(2*p >= width_sum, f"overlap of squares {j} and {i}")
        prev.append((i, x, y, a, b, d))


def small_block(D):
    # Rational version of the 22-square corner seen in the public n=493 layout.
    # Centres are in hundredths. The two tilted squares have tan(angle/2)=0.414.
    require(D % 1000 == 0, "denominator must be divisible by 1000")
    centres = [(50, 50), (322, 150), (422, 150), (522, 150),
               (50, 222), (222, 222), (350, 250), (522, 250)]
    centres += [(x, 50) for x in (222, 322, 422, 522)]
    centres += [(x, 322) for x in (50, 150, 250)]
    centres += [(x, 422) for x in (50, 150, 250, 350, 522)]
    rows = [(x*D//100, y*D//100, 0) for x, y in centres]
    rows += [(x*D//100, y*D//100, 414*D//1000) for x, y in ((136, 136), (436, 336))]
    require(len(rows) == 22, "small block count")
    verify(572*D//100, 472*D//100, D, rows)
    return rows


def build():
    require(hashlib.sha256(DONOR.read_bytes()).hexdigest() == DONOR_SHA, "wrong donor")
    S, D, source = read(DONOR)
    require(len(source) == 539 and 2372*D <= 100*S < 2400*D, "wrong source size")
    verify(S, S, D, source)
    # The donor's lower-left 408 squares form a (19+delta) by (21+delta) block.
    block = []
    for x, y, t in source:
        a, b, d = D*D - t*t, 2*D*t, D*D + t*t
        if 2*d*min(S-4*D-x, S-2*D-y) >= D*(abs(a)+abs(b)):
            block.append((x, y, t))
    require(len(block) == 408, "large block count")
    verify(S-4*D, S-2*D, D, block)
    L = S + 2*D
    rows = [(x, y+21*D, t) for x, y, t in small_block(D)]
    rows += [(x+6*D, y, t) for x, y, t in block]
    rows += [(i*D+D//2, j*D+D//2, 0) for i in range(6) for j in range(21)]
    rows += [(L-i*D-D//2, L-j*D-D//2, 0) for i in range(20) for j in range(4)]
    require(len(rows) == 636, "full count")
    verify(L, L, D, rows)
    # The published side was 13+9*sqrt(2). Square positive quantities exactly.
    require(13*D < L and (L-13*D)**2 < 162*D*D, "no improvement over Gobel")
    return L, D, rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", nargs="?", type=Path, help="new compact witness file")
    path = parser.parse_args().output
    L, D, rows = build()
    if path:
        with path.open("x", encoding="ascii") as f:
            print(len(rows), L, D, file=f)
            for row in rows:
                print(*row, file=f)
    else:
        require((L, D, rows) == read(HERE / "witnesses" / "n-0636.txt"), "file differs")
    print(f"PASS  {len(rows)} squares, {len(rows)*(len(rows)-1)//2} pairs, side {Fraction(L,D)}")
