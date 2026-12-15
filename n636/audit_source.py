#!/usr/bin/env python3
"""Compare the release of n=539 coordinates against the refined rational donor."""
import csv
import hashlib
import math
from pathlib import Path
import sys
from build_636 import DONOR, read, require

EXPECTED = "161c6802e5afdf1901fb4a1498ef0a1f30c48e55002115e23504aaf6c8521945"


def compare(path):
    require(hashlib.sha256(path.read_bytes()).hexdigest() == EXPECTED, "different submission.csv")
    S, D, donor = read(DONOR)
    with path.open(encoding="utf-8-sig", newline="") as stream:
        source = [(int(r["square_id"]), float(r["x"]), float(r["y"]), float(r["angle"]))
                  for r in csv.DictReader(stream) if int(r["n"]) == 539]
    require(len(source) == len(donor) == 539, "different donor length")
    # Translate bounding box to the origin and ignore whole quarter turns.
    def radius(t):
        return (abs(math.cos(t)) + abs(math.sin(t))) / 2
    x0 = min(x-radius(t) for i, x, y, t in source)
    y0 = min(y-radius(t) for i, x, y, t in source)
    largest_coordinate_change = largest_angle_change = 0.0
    for j, ((i, x, y, angle), (X, Y, T)) in enumerate(zip(source, donor)):
        require(i == j, "different square order")
        largest_coordinate_change = max(largest_coordinate_change, abs(x-x0-X/D), abs(y-y0-Y/D))
        change = math.remainder(angle - 2*math.atan(T/D), math.pi/2)
        largest_angle_change = max(largest_angle_change, abs(change))
    require(max(largest_coordinate_change, largest_angle_change) < 2.01e-7, "donor drift")
    print("Match to the source file by SHA-256 and row order")
    print(f"Largest change in either centre coordinate  {largest_coordinate_change:.8g}")
    print(f"Largest angle change modulo a quarter turn  {largest_angle_change:.8g} radians")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python3 audit_source.py path/to/submission.csv")
    compare(Path(sys.argv[1]))
