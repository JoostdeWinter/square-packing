"""Generate the accompanying rational certificate from the algebraic one."""
import json
from decimal import Decimal as D, getcontext
from pathlib import Path
getcontext().prec = 128
base = Path(__file__).parent
packing = json.loads((base / "packing580.json").read_text())
z = (D(packing["root_lo"]) + D(".5")) / packing["scale"]
den = 10**88
scale = 1 + D("1e-63")
def value(a):
    if a == "z":
        return z
    out = D(0)
    for c in a[1:][::-1]:
        out = out*z + c
    return out / a[0]
def center(a):
    return round(scale * den * value(a))
with (base / "p580.pin").open("w") as stream:
    print(580, center(packing["H"]), den, file=stream)
    for x, y, t in packing["squares"]:
        print(center(x), center(y), round(value(t)*den), file=stream)
print(scale*value(packing["H"]))
