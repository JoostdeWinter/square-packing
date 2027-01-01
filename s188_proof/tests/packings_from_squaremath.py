"""Writes packings.json for the test packings.py of s58_proof, with known packings from a copy of SquareMath.

git clone --depth 1 https://github.com/jlevy/squares
python3 packings_from_squaremath.py squares 177 178 180 181 182 183        (needs PyYAML)

Then put packings.json next to a copy of ../../s58_proof/tests/packings.py and run that copy with data188.txt.
"""
import gzip
import json
import math
import os
import sys
from fractions import Fraction

import yaml

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)
loader = getattr(yaml, "CSafeLoader", yaml.SafeLoader)
number = lambda v: float(Fraction(str(v)))
packings = {}
for n in map(int, sys.argv[2:]):
    name = os.path.join(sys.argv[1], "packing/atlas/known-best/regularized", f"n-{n}-regularized.yaml.gz")
    witness = yaml.load(gzip.open(name, "rt"), Loader=loader)["witness"]
    packings[str(n)] = [[*map(number, s["center"]), math.atan2(number(s["basis"][1]), number(s["basis"][0]))] for s in witness["squares"]]
    print(n, len(packings[str(n)]), number(witness["side"]))
json.dump({"source": "SquareMath, packing/atlas/known-best/regularized", "packings": packings}, open("packings.json", "w"))
