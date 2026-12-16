"""Reproduce the local decimal precision check for puzzle 373."""
import argparse
import csv
from pathlib import Path
from metric_check import export, load_code, test

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("metric", type=Path, help="Local Kaggle metric 362888901 (.ipynb or .py)")
    args = parser.parse_args()
    mod = load_code(args.metric)
    n, text = export(ROOT / "exact/n373.pin")
    with (ROOT / "benchmarks.csv").open() as fp:
        reference, = csv.DictReader(fp)
    with (ROOT / "Kaggle/result.csv").open() as fp:
        expected, = csv.DictReader(fp)
    if n != 373 or text != (ROOT / "Kaggle/n373.csv").read_text():
        raise ValueError("CSV differs from the deterministic export of the exact coordinates")
    score, side, status = test(mod, n, text, "decimal")
    if status != "ok" or side != expected["reported_side"] or score != float(expected["score"]):
        raise ValueError((n, status, side, score))
    print("PASS", n, status, "score", score)
    print("Measured  ", side)
    print("Reference ", reference["kaggle_full"], reference["kaggle_team"])
    print("Match at 50 places", side == reference["kaggle_full"])


if __name__ == "__main__":
    main()
