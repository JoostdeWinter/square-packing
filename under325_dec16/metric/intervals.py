"""Certify both CSVs as decimal text using integer intervals and no tolerance.

Run python3 metric/intervals.py from the archive root. Uses only the standard
library. Angles are in radians. All comparisons precede decimal formatting.
"""

import argparse
import csv
from fractions import Fraction as Q
from functools import cache
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
CASES = (127, 232, 271, 304, 306, 308)
S = 10**96                    # coordinates and interval endpoints in units 1/S
PLACES = 10**15


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def fixed(text):
    require(re.fullmatch(r"-?[0-9]+(?:\.[0-9]{1,96})?", text), "invalid decimal")
    return int(Q(text)*S)     # denominator divides S exactly


def series(a, k):
    """Enclose cos(a/S) for k=0 or sin(a/S) for k=1, with 0 <= a/S <= 2."""
    require(0 <= a <= 2*S and k in (0, 1), "Taylor argument out of range")
    lo = hi = tlo = thi = S if k == 0 else a
    negative = True
    while True:
        # Magnitudes of adjacent terms have ratio (a/S)^2 / ((k+1)(k+2)).
        # Integer floor and ceiling propagate both bounds outwards.
        k += 2
        den = S*S*(k-1)*k
        tlo = tlo*a*a // den
        thi = -((-thi*a*a) // den)
        if thi <= 1:
            # The omitted tail alternates, starting at degree k >= 2.
            # Later term ratios are <= 4/((k+1)(k+2)) < 1.
            return (lo-thi, hi) if negative else (lo, hi+thi)
        if negative:
            lo, hi = lo-thi, hi-tlo
        else:
            lo, hi = lo+tlo, hi+thi
        negative = not negative


@cache
def trig(angle):
    c = series(abs(angle), 0)
    s = series(abs(angle), 1)
    if angle < 0:
        s = (-s[1], -s[0])
    return c, s


def radius2(angle):
    """Upper bound on |cos(angle)| + |sin(angle)|, in units of 1/S."""
    (a, b), (c, d) = trig(angle)
    return max(-a, b) + max(-c, d)


def projection(x, y, angle):
    """Lower bound on the largest absolute projection on this square's axes.

    The center difference and trig bounds each have denominator S, so the
    returned numerator has denominator S squared.
    """
    (a, b), (c, d) = trig(angle)
    # For [lo, hi], max(0, lo, -hi) bounds the absolute value from below.
    def lower(u, v):
        lo = min(u*a, u*b) + min(v*c, v*d)
        hi = max(u*a, u*b) + max(v*c, v*d)
        return max(0, lo, -hi)
    return max(lower(x, y), lower(y, -x))


def geometry(rows):
    """Verify all pairs and return a rational upper bound on the square side."""
    for _, _, angle in rows:
        require(abs(angle) <= S, "expected angles between -1 and 1 radian")
    widths = [radius2(a) for x, y, a in rows]
    for i, (x, y, a) in enumerate(rows):
        for j in range(i):
            u, v, b = rows[j]
            dx, dy = x-u, y-v
            if 2*max(abs(dx), abs(dy)) >= widths[i]+widths[j]:
                continue      # separated along a coordinate axis
            # On each of the four square axes the sum of projected half-widths
            # equals (1 + |cos(a-b)| + |sin(a-b)|) / 2.
            distance = max(projection(dx, dy, a), projection(dx, dy, b))
            threshold = S*(S+radius2(a-b))
            require(2*distance >= threshold, f"unproved separation of squares {j}, {i}")

    # Extrema are taken independently. Negative coordinates and translations
    # work because the box size is its upper edge minus its lower edge.
    def span2(axis):
        upper = max(2*r[axis]+w for r, w in zip(rows, widths))
        lower = min(2*r[axis]-w for r, w in zip(rows, widths))
        return upper-lower
    return Q(max(span2(0), span2(1)), 2*S)


def ceiling(side):
    return -((-side.numerator * PLACES) // side.denominator)


def compare(bound, record, exact_export):
    old = Q(record["previous_fraction"])
    first = Q(record["prior_first_contact_fraction"])
    new = Q(record["new_fraction"])
    printed = Q(record["upper_bound_rounded_up_15dp"])
    require(printed == Q(ceiling(new), PLACES), "inconsistent record ceiling")
    up = ceiling(bound)
    require(Q(up, PLACES) < first <= old, "no strict improvement over the prior")
    if exact_export:
        require(Q(up, PLACES) <= printed, "export exceeds the certificate ceiling")
    return f"{up//PLACES}.{up%PLACES:015d}"


def read_export(path):
    groups = {n: [] for n in CASES}
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.reader(f)
        require(next(reader, None) == ["id", "n", "square_id", "x", "y", "angle"],
                "unexpected CSV columns")
        for key, count, square_id, x, y, angle in reader:
            n, i = int(count), int(square_id)
            require(n in groups and i == len(groups[n]) and int(key) == n*(n-1)//2+i,
                    f"unexpected square ID in row {reader.line_num}")
            groups[n].append((fixed(x), fixed(y), fixed(angle)))
    require(all(len(rows) == n for n, rows in groups.items()), "wrong square count")
    return groups


def verify(folder):
    with (folder.parent/"records.csv").open(encoding="utf-8", newline="") as f:
        records = list(csv.DictReader(f))
    require(sorted(int(r["n"]) for r in records) == list(CASES), "wrong records")
    records = {int(r["n"]): r for r in records}
    print("file,n,pairs,side_upper_15dp")
    for name in ("exact-decimals.csv", "float-safe.csv"):
        for n, rows in read_export(folder/name).items():
            try:
                result = compare(geometry(rows), records[n], name == "exact-decimals.csv")
            except ValueError as error:
                raise ValueError(f"{name}, n={n}, {error}") from error
            print(f"{name},{n},{n*(n-1)//2},{result}")


def self_test():
    """Check exact contacts, translations and deliberately invalid inputs."""
    def reject(test, reason):
        try:
            test()
        except ValueError as error:
            require(reason in str(error), f"unexpected error {error}")
        else:
            raise ValueError(f"failed negative test {reason}")

    require(geometry([(-6*S, -6*S, 0), (-5*S, -6*S, 0)]) == 2, "translation test")
    # Their axis-aligned boxes overlap, yet the rotated squares are disjoint.
    require(geometry([(0, 0, -S//2), (6*S//5, 0, -S//2)]) < 3, "tilt test")
    # A displacement of 1 - 10^(-75) must be rejected.
    reject(lambda: geometry([(0, 0, 0), (S-10**21, 0, 0)]), "unproved separation")
    reject(lambda: geometry([(0, 0, S//2), (S, 0, S//2)]), "unproved separation")
    reject(lambda: geometry([(0, 0, S+1)]), "expected angles")
    reject(lambda: fixed("0."+"1"*97), "invalid decimal")
    record = dict(previous_fraction="4", prior_first_contact_fraction="3",
                  new_fraction="2", upper_bound_rounded_up_15dp="2")
    reject(lambda: compare(Q(3), record, False), "no strict improvement")
    reject(lambda: compare(Q(21, 10), record, True), "exceeds the certificate")
    print("Self-tests passed.", file=sys.stderr)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, default=HERE,
                        help="metric directory containing both CSVs")
    parser.add_argument("--self-test", action="store_true", help="also run negative tests")
    args = parser.parse_args()
    try:
        if args.self_test:
            self_test()
        verify(args.directory.resolve())
    except (ArithmeticError, KeyError, OSError, ValueError, csv.Error) as error:
        sys.exit(f"FAIL  {error}")
