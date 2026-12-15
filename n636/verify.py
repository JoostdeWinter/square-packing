#!/usr/bin/env python3
"""Check exact compact and corner witnesses against the classical Göbel bound.

Run with Python 3.9 or later. Uses only the standard library. No network calls.
"""
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys
import time

ROOT = Path(__file__).resolve().parent
COUNTS = (636,)


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def compact(path):
    with path.open(encoding="ascii") as f:
        n, H, D = map(int, next(f).split())
        rows = [tuple(map(int, row.split())) for row in f]
    return n, H, D, rows


def candidate(n, H, D, rows, witness=None):
    """Integer proof. Account for all unordered pairs, with a disk shortcut."""
    require(n > 0 and H > 0 and D > 0 and len(rows) == n, "bad header or count")
    if witness is not None:
        w = witness["witness"]
        require(witness["softschema"]["contract"] == "packing.squares:Witness/v2", "schema")
        require(w["n"] == n and w["side"] == str(Q(H, D)), "wrong n or side")
        require(w["representation"] == "corners" and w["scalar"]["kind"] == "rational"
                and w["square_size"] == "1" and len(w["squares"]) == n, "wrong witness data")
        require(w["certificate"]["exact_side"] == w["side"], "certificate side")
        require(w["coordinates"] == {"origin": "lower-left", "axes": "x-right-y-up",
                                    "angle_unit": "not-applicable"}, "coordinate frame")
    prev = []
    far = near = 0
    twice_D2 = 2 * D * D
    for i, (x, y, t) in enumerate(rows, 1):
        a, b, d = D*D - t*t, 2*D*t, D*D + t*t
        # The unit axes are (a,b)/d and (-b,a)/d.
        require(a*a + b*b == d*d, "invalid basis")
        require(2*d*min(x, y, H-x, H-y) >= D*(abs(a)+abs(b)), f"wall at square {i}")
        if witness is not None:
            pts = []
            for j, k in ((-1,-1), (1,-1), (1,1), (-1,1)):
                X = Q(2*d*x + D*(j*a - k*b), 2*D*d)
                Y = Q(2*d*y + D*(j*b + k*a), 2*D*d)
                pts.append([str(X), str(Y)])
            require(w["squares"][i-1] == {"id": i, "corners": pts}, f"corner mismatch {i}")
        for j, X, Y, A, B, e in prev:
            dx, dy = x-X, y-Y
            # A unit square fits in a disk of radius sqrt(2)/2.
            if dx*dx + dy*dy >= twice_D2:
                far += 1
                continue
            near += 1
            # Largest centre projection on an edge normal, multiplied by D*d*e.
            p = max(e*abs(a*dx+b*dy), e*abs(a*dy-b*dx),
                    d*abs(A*dx+B*dy), d*abs(A*dy-B*dx))
            width = D*(d*e + abs(a*A+b*B) + abs(a*B-b*A))
            require(2*p >= width, f"overlap of squares {j} and {i}")
        prev.append((i, x, y, a, b, d))
    require(far+near == n*(n-1)//2, "pair accounting")
    return Q(H, D), far, near


def controls():
    candidate(2, 4, 2, [(1,1,0), (3,1,0)])     # edge contact is allowed
    candidate(1, 14, 10, [(7,7,5)])            # exact rotated wall contact
    for bad in [(2,4,2,[(1,1,0), (1,1,0)]),   # duplicate
                (2,25,10,[(7,7,5), (18,7,0)]), # rotated overlap
                (1,14,10,[(6,7,5)]),            # wall violation
                (2,14,10,[(7,7,5)])]:           # wrong count
        try:
            candidate(*bad)
        except ValueError:
            continue
        raise RuntimeError("negative control accepted")



def main():
    start = time.perf_counter()
    controls()
    from build_636 import build
    H, D, squares = build()
    path = ROOT / "witnesses" / "n-0636.txt"
    require(compact(path) == (636, H, D, squares), "reconstruction differs")
    native = path.with_suffix(".yaml")
    witness = json.loads(native.read_text(encoding="utf-8"))
    value, far, near = candidate(636, H, D, squares, witness)
    require(13*D < H and (H - 13*D)**2 < 162*D**2, "fails comparison with 13+9sqrt(2)")
    require(value == Q("25.7274226034282102219264"), "unexpected side")
    offer = json.loads((ROOT / "receipts" / "offer-n0636.json").read_text(encoding="utf-8"))
    require(sha(native) == offer["candidate_sha256"] and sha(path) == offer["compact_sha256"],
            "witness hashes differ from project replay")
    print(f"PASS  rebuilt 636 squares  {near+far} pairs  {time.perf_counter()-start:.3f} s")
    print(f"PASS  {value} < 13 + 9*sqrt(2)")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        sys.exit(f"FAIL  {type(exc).__name__}: {exc}")
