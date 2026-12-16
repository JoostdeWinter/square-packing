#!/usr/bin/env python3
"""Replay one or more numerical refinements and compare the resulting certificate bytes."""

import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
CASES = (127, 232, 271, 304, 306, 308)
CURVE = {127, 306}
FLATTEN = {232, 271, 304}
RADS = "5 6 8 10 13 16 19 22 25 28 31 34 37 40 43 46 49 52 55 58 61 64 67 70"


def replay(n, work, dest):
    seed = ROOT / "seeds" / f"{n}.txt"
    env = os.environ.copy()
    env.pop("PYTHONPATH", None)
    for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        env[var] = "1"
    env.update(RADS=RADS, PYTHONHASHSEED="0", PYTHONDONTWRITEBYTECODE="1")
    work.mkdir()
    (work / "data").mkdir()
    shutil.copyfile(ROOT / "data" / "base.csv", work / "data" / "base.csv")
    stage = work / "best"
    stage.mkdir()
    with (dest / f"{n}.log").open("w", encoding="utf-8") as log:
        def run(script, *args):
            print(f"n={n}  {script}", flush=True)
            print(f"\n--- {script} ---", file=log, flush=True)
            subprocess.run(
                [sys.executable, "-B", str(ROOT / "engine" / script), *map(str, args)],
                env=env, cwd=work, stdout=log, stderr=subprocess.STDOUT, check=True,
            )

        if n in CURVE:
            run("curve.py", seed, "best")
        else:
            run("polish.py", seed)
        if n in FLATTEN:
            source = work / "proofs"
            stage.rename(source)
            run("flatten.py", n)
            stage = source / f"flat{n}"
    for suffix in ("cert", "txt"):
        name = f"{n}.{suffix}"
        # Keep the original LF serialization even when a host writes CRLF.
        (dest / name).write_bytes((stage / name).read_bytes().replace(b"\r\n", b"\n"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("counts", metavar="N", type=int, nargs="*",
                        help="one or more of 127 232 271 304 306 308, default all six")
    parser.add_argument("--output", "--out", type=Path, metavar="NEW_DIR",
                        help="keep results and logs in a new directory")
    parser.add_argument("--reference-dir", type=Path, metavar="DIR",
                        default=ROOT.parent / "certificates",
                        help="reference certificate directory, default ../certificates beside this folder")
    args = parser.parse_args()
    counts = list(dict.fromkeys(args.counts or CASES))
    for n in counts:
        if n not in CASES:
            parser.error(f"unsupported count {n}. Choose from {CASES}")
        ref = args.reference_dir / f"{n}.cert"
        if not ref.is_file():
            parser.error(f"missing reference {ref}. Use --reference-dir DIR to locate the certificates")
    if args.output is not None:
        try:
            args.output.mkdir(parents=True, exist_ok=False)
        except OSError as exc:
            parser.error(f"choose a new, writable output directory. {exc}")

    failures = []
    with tempfile.TemporaryDirectory(prefix="square-replay-") as tmp:
        scratch = Path(tmp)
        dest = args.output.resolve() if args.output is not None else scratch
        for n in counts:
            try:
                replay(n, scratch / str(n), dest)
                result = (dest / f"{n}.cert").read_bytes()
                digest = hashlib.sha256(result).hexdigest()
                if result != (args.reference_dir / f"{n}.cert").read_bytes():
                    print(f"n={n}  DIFFERENT  sha256={digest}", flush=True)
                    failures.append(n)
                else:
                    print(f"n={n}  MATCH  sha256={digest}", flush=True)
            except (OSError, subprocess.CalledProcessError) as exc:
                failures.append(n)
                print(f"n={n}  ERROR  {exc}", file=sys.stderr)
                path = dest / f"{n}.log"
                if path.is_file():
                    print(path.read_text(errors="replace")[-1600:], file=sys.stderr)
    if args.output is not None:
        print(f"Results saved in {args.output.resolve()}")
    if failures:
        print("Unmatched counts", *failures, file=sys.stderr)
        return 1
    what = "1 certificate" if len(counts) == 1 else f"All {len(counts)} certificates"
    print(f"{what} matched byte for byte.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
