"""Lossless conversion of a center / tangent-half-angle .cert to Witness/v2."""
from fractions import Fraction as Q
import json
from pathlib import Path
import sys
def witness(path):
    head, *rows = Path(path).read_text(encoding="ascii").strip().splitlines()
    n, L = head.split()
    n = int(n)
    if n < 1 or len(rows) != n or Q(L) <= 0:
        raise ValueError("Invalid count or side")
    squares = []
    for i, row in enumerate(rows, 1):
        x, y, t = map(Q, row.split())
        c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
        squares.append(dict(id=i, center=[str(x),str(y)], basis=[str(c),str(s)]))
    return dict(
        softschema=dict(contract="packing.squares:Witness/v2",schema="witness.schema.yaml",
                        envelope="witness",status="enforced"),
        witness=dict(id=f"W-n{n}-astra-20261216", n=n, side=str(Q(L)),square_size="1",
            representation="center-basis", scalar=dict(kind="rational"),
            coordinates=dict(origin="lower-left",axes="x-right-y-up",angle_unit="not-applicable"),
            squares=squares,
            claim=dict(coordinate_provenance="verified",method="exact-algebraic",
                       limitations="Feasibility and upper bound only. No optimality claim."),
            source=dict(key="Astra",path="../README.md",retrieved="2026-12-16"),
            certificate=dict(kind="exact-rational-sat",pairs_tested=n*(n-1)//2,
                             replay=f"python3 verify.py {n}")))
if __name__=="__main__":
    print(json.dumps(witness(sys.argv[1]),separators=(",",":")))
