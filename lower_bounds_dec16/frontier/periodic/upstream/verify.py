"""Verify square-packing measures using exact rational and integer checks."""
import argparse
from pathlib import Path
import sys
import tempfile

sys.dont_write_bytecode = True
if not __debug__:
    raise SystemExit("Run without -O or PYTHONOPTIMIZE. The checks require assertions.")

import finite
from geometry import ROOT, compile_checker
import periodic


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("part", nargs="?", default="all",
                        choices=("all", "finite", "half", "rectangles", "inputs"))
    parser.add_argument("--workers", type=int, default=2, help="parallel angular jobs (default 2)")
    parser.add_argument("--n", type=int, choices=sorted(finite.CASES), nargs="+",
                        help="run a subset of the finite checks with 'finite'")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    if args.n and args.part != "finite":
        parser.error("--n requires the 'finite' command")

    lines = finite.inputs()
    if args.part == "inputs":
        sys.stdout.write(lines)
        return
    assert lines == (ROOT / "inputs.txt").read_text(), "finite inputs changed"
    print("PASS input arithmetic (15 local targets, 32 cited lower bounds)", flush=True)

    with tempfile.TemporaryDirectory() as d:
        work = Path(d)
        binary = compile_checker(work, "coverage")
        if args.part in ("finite", "all"):
            for n in args.n or finite.CASES:
                finite.verify(work, binary, args.workers, n)
        if args.part in ("half", "all"):
            periodic.verify(work, binary, args.workers, 8)
        if args.part in ("rectangles", "all"):
            periodic.verify(work, binary, args.workers, 16)


if __name__ == "__main__":
    main()
