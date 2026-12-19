"""Cross-check the center-basis witness through exact corner projections."""
import json
import sys
from fractions import Fraction as F
from pathlib import Path

here = Path(__file__).resolve().parent


def read_squares(n):
    root = json.loads((here / f"n{n}.yaml").read_text(encoding="ascii"))
    w = root["witness"]
    if (w["n"], w["square_size"], w["representation"]) != (n, "1", "center-basis"):
        raise ValueError("Wrong witness type")
    side = F(w["side"])
    targets = {731: F(27523850947699, 10**12), 678: F(26523859950518, 10**12)}
    if side != targets[n]:
        raise ValueError("Side differs from stated bound")
    lines = [r.split() for r in (here / f"n{n}.cert").read_text(encoding="ascii").splitlines()
             if r.strip() and not r.startswith("#")]
    if lines.pop(0) != [str(n), str(side)] or len(lines) != n or len(w["squares"]) != n:
        raise ValueError("Witness and certificate headers or counts disagree")
    for idx, (entry, row) in enumerate(zip(w["squares"], lines), 1):
        x, y = map(F, entry["center"])
        a, b = map(F, entry["basis"])
        u, v, t = map(F, row)
        if entry["id"] != idx or a*a + b*b != 1 or (x,y) != (u,v):
            raise ValueError(f"Bad basis, index or center at {idx}")
        if (a, b) != ((1-t*t)/(1+t*t), 2*t/(1+t*t)):
            raise ValueError(f"Different orientation at {idx}")
        corners = [(x + (i*a - j*b)/2, y + (i*b + j*a)/2)
                   for i in (-1, 1) for j in (-1, 1)]
        if any(z < 0 or z > side for point in corners for z in point):
            raise ValueError(f"Vertex outside container at {idx}")
        yield x, y, idx, [(a,b),(-b,a)], corners


def separated(A, B):
    for a, b in A[3] + B[3]:
        first = [x*a + y*b for x, y in A[4]]
        second = [x*a + y*b for x, y in B[4]]
        if max(first) <= min(second) or max(second) <= min(first):
            return True
    return False


def check(n):
    tiles = sorted(read_squares(n), key=lambda tile: tile[0])
    close = 0
    for i, A in enumerate(tiles):
        for B in tiles[i+1:]:
            dx = B[0] - A[0]
            if dx*dx >= 2:
                break
            dy = B[1] - A[1]
            if dx*dx + dy*dy >= 2:
                continue  # Disjoint interiors of the two circumscribed disks.
            close += 1
            if not separated(A, B):
                raise ValueError(f"Overlap between {A[2]} and {B[2]}")
    print(f"PASS  n={n}, encodings agree, {4*n:,} vertices inside, {close:,} close pairs separated")


if __name__ == "__main__":
    for count in (sys.argv[1:] or [731, 678]):
        check(int(count))
