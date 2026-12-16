"""Convert certificates/*.pin to Squares Project Witness/v2 files (center-basis, exact rationals).
A .pin row x y t gives center (x/D, y/D) and edge direction ((D^2 - t^2)/(D^2 + t^2), 2Dt/(D^2 + t^2))."""
import json, sys
from fractions import Fraction as F
from pathlib import Path
def fr(q): return f"{q.numerator}/{q.denominator}" if q.denominator != 1 else str(q.numerator)
here = Path(__file__).parent
for p in sorted((here / 'certificates').glob('*.pin')):
    lines = p.read_text().split('\n')
    n, L, D = map(int, lines[0].split())
    sq = []
    for k, line in enumerate(l for l in lines[1:] if l.strip()):
        x, y, t = map(int, line.split())
        q = D * D + t * t
        sq.append({"id": k + 1, "center": [fr(F(x, D)), fr(F(y, D))], "basis": [fr(F(D * D - t * t, q)), fr(F(2 * D * t, q))]})
    w = {"softschema": {"contract": "packing.squares:Witness/v2", "envelope": "witness", "status": "enforced"},
         "witness": {"id": f"W-n{n}-pinwheel-20261216", "n": n, "side": fr(F(L, D)), "square_size": "1",
                     "representation": "center-basis", "scalar": {"kind": "rational"},
                     "coordinates": {"origin": "lower-left", "axes": "x-right-y-up", "angle_unit": "not-applicable"},
                     "squares": sq}}
    (here / 'witnesses' / f'n{n:04d}.yaml').write_text(json.dumps(w, separators=(',', ':')) + '\n')
    print('wrote', n)
