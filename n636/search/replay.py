#!/usr/bin/env python3
"""Replay selected optimization steps from the pinned public bank. Never overwrites inputs."""

import argparse
import io
import json
from pathlib import Path
import sys
import time
import warnings

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
sys.dont_write_bytecode = True
from bank import read_csv, extract
from verify import candidate
import engine as e
from engine import np

warnings.filterwarnings("ignore", message="Unrecognized options detected.*")


def begin(raw, n):
    a = np.loadtxt(extract(raw, n), delimiter=",", usecols=(3, 4, 5))
    a[:, 2] = (a[:, 2] + np.pi / 4) % (np.pi / 2) - np.pi / 4
    L, _, offset = e.stats(a)
    a[:, :2] -= offset
    # Match the saved 18-place decimal intermediate used during exploration.
    data = io.StringIO()
    np.savetxt(data, a)
    data.seek(0)
    a = np.loadtxt(data, dtype=np.longdouble)
    L = np.longdouble(repr(float(L)))
    a, L = e.quick(a, L)
    return e.pack(a, "7e-18")


def encoded(z):
    n, H, D, rows = z
    return (f"{n} {H} {D}\n" + "".join(f"{x} {y} {t}\n" for x, y, t in rows)).encode("ascii")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", help="local submission.csv v179 or zip. Default uses Kaggle")
    args = parser.parse_args()
    raw = read_csv(args.csv)
    first = begin(raw, 539)
    value, _, _ = candidate(*first)
    if encoded(first) != (ROOT / "source" / "n-0539.txt").read_bytes():
        sys.exit("Different reconstructed donor, check the numerical environment")
    print("PASS  byte-for-byte reconstruction of n-0539.txt")
