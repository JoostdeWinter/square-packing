"""Check s(k²+k+r) > k+1/2 + (3r+17)/(6k+154) for k >= 7 and -5 <= r <= k/5."""
import argparse
import csv
from fractions import Fraction as Q
from uniform import HERE, ROOT, cpu, run

if not __debug__:
    raise SystemExit('Enable Python assertions.')

CAP = Q(9, 1024)
LIMIT = Q(21, 200)


def displacement(k, r):
    return Q(3*r + 17, 6*k + 154)


def mesh_constants():
    """Recover the exact slack and coefficient from the checked k=17 endpoint."""
    table = HERE / 'endpoints.csv'
    assert table.is_file()
    run(HERE / 'inequalities.py')
    with table.open(newline='') as f:
        row, = (x for x in csv.DictReader(f) if int(x['n']) == 301)
    assert int(row['k']) == 17 and int(row['j']) == 0
    assert Q(int(row['cap']), 1024) == CAP
    coefficient = Q(row['constant'])
    d = Q(row['side']) - 17 - Q(1, 2)
    slack = 301 + d*(34 + coefficient + d) - Q(row['mass'])
    assert slack > Q(2, 3)
    assert coefficient + LIMIT < Q(154, 3)
    return slack, coefficient


def finite_inputs(slack, coefficient):
    # At k >= 28 the inequality 3k+85 <= LIMIT*(30k+770)
    # bounds d for all r <= k/5. The seam budget also suffices.
    assert 3*28 + 85 <= LIMIT*(30*28 + 770) and 3 <= 30*LIMIT
    assert 0 < LIMIT <= min(Q(1, 8), (28-16)*CAP)
    finite = {}
    covered = 0
    for k in range(7, 28):
        for r in range(-5, k//5 + 1):
            n = k*k + k + r
            d = displacement(k, r)
            if k >= 17 and d <= (k-16)*CAP:
                assert 0 < d <= LIMIT
                mass = k*k + k - 5 - slack + d*(2*k + coefficient + d)
                assert mass < n
                covered += 1
            else:
                assert n not in finite
                finite[n] = k, r
    assert covered == 56 and len(finite) == 133
    print('PASS mesh argument for', covered, 'smaller pairs and all k>=28', flush=True)
    return finite


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay', action='store_true', help='replay all required coverage checks')
    parser.add_argument('--stock', action='store_true', help='use the stock area checker on replay')
    parser.add_argument('--workers', type=int, default=1, help='workers for the finite cases')
    args = parser.parse_args()
    if args.workers < 1 or (args.stock and not args.replay):
        parser.error('Use at least one worker. The --stock option requires --replay.')
    start = cpu()
    finite = finite_inputs(*mesh_constants())
    with (ROOT/'best.csv').open(newline='') as f:
        rows = [row for row in csv.DictReader(f) if int(row['n']) in finite]
    assert sorted(int(row['n']) for row in rows) == sorted(finite)
    flags = ['--workers', str(args.workers), '--case', *map(str, finite)]
    if args.replay:
        flags += ['--replay', 'best', '--whole']
        if args.stock:
            flags += ['--stock']
    run(ROOT/'verify.py', *flags)
    margins = []
    for row in rows:
        n = int(row['n'])
        k, r = finite[n]
        target = k + Q(1, 2) + displacement(k, r)
        margin = Q(row['side']) - target
        assert row['relation'] in ('>', '>=', '=')
        assert margin > 0 or (margin == 0 and row['relation'] == '>'), (k, r, n)
        margins.append((margin, n))
    least, n = min(margins)
    print('PASS finite cases', len(rows), 'least endpoint margin', least, 'at n', n, flush=True)
    if args.replay:
        run(HERE / 'checked.py', *(['--stock'] if args.stock else []))
    mode = 'arithmetic and geometry' if args.replay else 'arithmetic only, coverage not replayed'
    print('PASS all integers k>=7, -5<=r<=k/5', mode, 'CPU seconds', round(cpu()-start, 2))


if __name__ == '__main__':
    main()
