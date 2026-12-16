"""Check the finite base cases and uniform argument for every integer k >= 7."""
import argparse
import csv
import os
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

if not __debug__:
    raise SystemExit('Enable Python assertions.')
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def cpu():
    t = os.times()
    return t.user + t.system + t.children_user + t.children_system


def run(script, *flags):
    subprocess.run([sys.executable, '-B', script, *flags], cwd=script.parent, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay', action='store_true', help='replay all required coverage checks')
    parser.add_argument('--stock', action='store_true', help='use the stock area checker on replay')
    parser.add_argument('--workers', type=int, default=1, help='workers for the ten small cases')
    parser.add_argument('--finite-only', action='store_true', help='check only k=7 through 16')
    args = parser.parse_args()
    if args.workers < 1 or (args.stock and not args.replay):
        parser.error('Use at least one worker. The --stock option requires --replay.')
    start = cpu()
    cases = {k*k+k-5: k for k in range(7, 17)}
    with (ROOT/'best.csv').open(newline='') as f:
        rows = [r for r in csv.DictReader(f) if int(r['n']) in cases]
    assert sorted(int(r['n']) for r in rows) == sorted(cases)
    flags = ['--workers', str(args.workers), '--case', *map(str, cases)]
    if args.replay:
        flags += ['--replay', 'best', '--whole']
        if args.stock:
            flags += ['--stock']
    run(ROOT/'verify.py', *flags)
    for row in rows:
        n = int(row['n'])
        k = cases[n]
        threshold = k + Q(1, 2) + Q(1, 3*k+77)
        side = Q(row['side'])
        assert row['relation'] in ('>', '>=', '=') and side > threshold
        print('PASS', 'k', k, 'n', n, row['side'], '>', threshold, row['proof'], flush=True)
    print('PASS finite extension k=7..16, CPU seconds', round(cpu()-start, 2), flush=True)
    if not args.finite_only:
        assert (HERE/'endpoints.csv').is_file()
        run(HERE/'inequalities.py')
        if args.replay:
            run(HERE/'checked.py', *(['--stock'] if args.stock else []))
    label = 'k=7..16' if args.finite_only else 'all integers k>=7'
    mode = 'arithmetic and geometry' if args.replay else 'arithmetic only, coverage not replayed'
    print('PASS', label, mode, 'CPU seconds', round(cpu()-start, 2), flush=True)


if __name__ == '__main__':
    main()
