"""Recompute and compare the six first-contact bounds using exact arithmetic.

Requires Python 3.10+ with its standard library. Paths default to the archive
layout. Use --json to print exact rational numbers and witness translations.
"""

import argparse
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import lcm
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
CASES = (127, 232, 271, 304, 306, 308)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_exact(path, expected_hash):
    data = path.read_bytes()
    actual = sha256(data).hexdigest()
    require(actual == expected_hash, f"SHA-256 mismatch for {path.name}")
    return data.decode("utf-8").splitlines()


def read_prior(lines, n):
    """Extract geometry from the six fixed-format, hash-checked YAML files."""
    require(len(lines) > 18 + 7*n, "short YAML")
    side = lines[8].removeprefix("  side: ")
    header = f"""softschema:
  contract: packing.squares:Witness/v2
  schema: ../witness.schema.yaml
  envelope: witness
  status: enforced
witness:
  id: W-known-best-n{n}
  n: {n}
  side: {side}
  square_size: '1'
  representation: center-basis
  scalar:
    kind: rational
  coordinates:
    origin: lower-left
    axes: x-right-y-up
    angle_unit: not-applicable
  squares:"""
    require(lines[:18] == header.splitlines(), "unexpected YAML header")
    require(lines[18 + 7*n] == "  claim:", "unexpected end of square list")

    def scalar(line):
        match = re.fullmatch(r"    - (?:'(-?\d+)'|(-?\d+/\d+))", line)
        require(match, "unexpected YAML rational")
        return Q(match[1] or match[2])

    squares = []
    for i in range(n):
        start = 18 + 7*i
        ident, center, x, y, basis, a, b = lines[start:start+7]
        require((ident, center, basis) == (f"  - id: {i+1}", "    center:", "    basis:"),
                f"unexpected YAML geometry at square {i+1}")
        squares.append(tuple(map(scalar, (x, y, a, b))))
    return Q(side), squares


def read_new(lines, n):
    count, side = lines[0].split()
    require(int(count) == n and len(lines) == n+1, "certificate count mismatch")
    squares = []
    for line in lines[1:]:
        x, y, t = map(Q, line.split())
        d = 1 + t*t
        squares.append((x, y, (1 - t*t)/d, 2*t/d))
    return Q(side), squares


def integers(x, y):
    """Write a rational vector as (a/d, b/d)."""
    d = lcm(x.denominator, y.denominator)
    return x.numerator*(d//x.denominator), y.numerator*(d//y.denominator), d


def prepare(squares, side):
    rows = []
    for i, (x, y, a, b) in enumerate(squares, 1):
        require(a*a+b*b == 1, f"non-unit basis at square {i}")
        require(2*min(x, y, side-x, side-y) >= abs(a)+abs(b),
                f"square {i} outside the enclosure")
        rows.append((*integers(x, y), *integers(a, b), x//1, y//1))
    return rows


def check_pairs(rows, contract):
    """Check every pair. For a prior witness also maximize its contact ratio."""
    # Centers are (x/p, y/p) and (u/q, v/q). Unit vectors are (a/A, b/A)
    # and (c/B, d/B). Keep the maximum as a numerator and denominator.
    num, den = (0, 1) if contract else (1, 1)
    pair = None
    tested = 0
    for i, (x, y, p, a, b, A, ix, iy) in enumerate(rows):
        for j in range(i):
            u, v, q, c, d, B, jx, jy = rows[j]
            tested += 1
            # A gap of 3 in floored coordinates implies distance > 2.
            # Even at scale 3/4 the circumdisks are then disjoint.
            if 4*num >= 3*den and (abs(ix-jx) >= 3 or abs(iy-jy) >= 3):
                continue
            dx, dy = x*q - u*p, y*q - v*p
            left = max(abs(dx*a + dy*b), abs(dy*a - dx*b))*B
            right = max(abs(dx*c + dy*d), abs(dy*c - dx*d))*A
            # The threshold T and largest projection M share denominator
            # 2*p*q*A*B. Their quotient is the pair's first-contact scale.
            T = (A*B + abs(a*c + b*d) + abs(a*d - b*c))*p*q
            M = 2*max(left, right)
            require(M >= T, f"overlap at squares {j+1} and {i+1}")
            if contract and T*den > num*M:
                num, den, pair = T, M, [j+1, i+1]
    require(tested == len(rows)*(len(rows)-1)//2, "pair count mismatch")
    if contract:
        require(pair and 0 < num <= den, "invalid contact ratio")
    return Q(num, den), pair, tested


def enclosure(squares, ratio):
    """Scale centers only, then translate the bounding rectangle to (0, 0)."""
    radii = [(abs(a)+abs(b))/2 for _, _, a, b in squares]
    spans, offsets = [], []
    for axis in (0, 1):
        centers = [s[axis]*ratio for s in squares]
        low = min(z-r for z, r in zip(centers, radii))
        high = max(z+r for z, r in zip(centers, radii))
        spans.append(high-low)
        offsets.append(-low)
    return max(spans), offsets


def compare(n, prior_lines, cert_lines, expected):
    old, prior = read_prior(prior_lines, n)
    ratio, pair, tested = check_pairs(prepare(prior, old), contract=True)
    first, offsets = enclosure(prior, ratio)
    side, candidate = read_new(cert_lines, n)
    _, _, checked = check_pairs(prepare(candidate, side), contract=False)
    require(tested == checked and 0 < side < first <= old, "strict improvement failed")
    result = dict(old=str(old), ratio=str(ratio), pair=pair, first=str(first), side=str(side))
    for key, value in result.items():
        require(value == expected[key], f"reference mismatch for {key}")
    result.update(translation=list(map(str, offsets)), gain=str(first-side),
                  pairs_per_witness=tested)
    return result


def decimal(value):
    x = Q(value)
    with localcontext() as context:
        context.prec = 32
        return str(Decimal(x.numerator)/Decimal(x.denominator))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certificates", type=Path, default=HERE.parent/"certificates",
                        help="directory with the six .cert files")
    parser.add_argument("--json", action="store_true", help="print exact results as JSON")
    args = parser.parse_args()
    reference = json.loads((HERE/"reference.json").read_text(encoding="utf-8"))
    results = {}
    for n in CASES:
        expected = reference["cases"][str(n)]
        prior = read_exact(HERE/f"n{n}.yaml", expected["yaml_sha256"])
        cert = read_exact(args.certificates/f"{n}.cert", expected["cert_sha256"])
        r = compare(n, prior, cert, expected)
        results[n] = r
        if not args.json:
            print(f"{n} PASS  pair {r['pair']}  scale {decimal(r['ratio'])}")
            print(f"  registered     {decimal(r['old'])}")
            print(f"  first contact  {decimal(r['first'])}")
            print(f"  certificate    {decimal(r['side'])}")
            print(f"  gain           {decimal(r['gain'])}", flush=True)
    if args.json:
        print(json.dumps(results, indent=2))


if __name__ == "__main__":
    try:
        main()
    except (ArithmeticError, IndexError, KeyError, OSError, ValueError) as error:
        print(f"FAIL  {error}", file=sys.stderr)
        sys.exit(1)
