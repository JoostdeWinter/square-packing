"""Complete local verification for the strict and polish mesh-16 fields."""
from pathlib import Path
from fractions import Fraction as Q
import sys
import subprocess
import tempfile

if not __debug__:
    raise SystemExit('Enable assertions.')
if len(sys.argv) != 3 or sys.argv[1] not in ('strict', 'polish'):
    raise SystemExit('Usage: mesh.py {strict,polish} PATH_TO_ACCELERATED_CHECKER')

# This runs in its own process. Reuse the original field reader, corrections,
# density constructor, complete angle generator, domain callbacks and low wall.
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'frontier' / sys.argv[1]))
import checked as c
from geometry import angle_tree, write_grid, G, M
old = c.old


def corner_box(span, p, q):
    # For a tile meeting both inward bands its center is no further
    # than T + the half extent from either wall. The other cases are
    # covered by the wall and constant-center arguments.
    if (p + q)**2 >= 2*q*q:
        hi = (707107*G + 999999) // 1000000
        assert 2*hi**2 >= G**2
    else:
        hi = 1 + G*(q*q + 2*p*q - p*p) // (2*(q*q + p*p))
    high = G * old.H // old.M + hi
    assert high <= 8*G
    return int(span), int(span), high, high


def scaled_corner():
    C, W = c.arrays()
    beta = Q(c.B, old.D)
    assert 0 < beta < 1 and (old.H, old.M) == (116, 16)
    # A true tile inside the two walls with both center coordinates at
    # most 8 lies in [0,8.75]^2. Its area is 1, so the uniform supplement
    # contributes exactly beta. Test (field + patch)/(1-beta) instead.
    rows = []
    area = Q(0)
    for rect, mass in old.grid(C, W, 16, c.B):
        l, d, r, t = rect
        cell = (r - l) * (t - d)
        area += cell
        bare = mass - beta * cell
        assert bare >= 0
        if bare:
            rows.append((rect, bare / (1 - beta)))
    assert area == Q(35, 4)**2
    rows.append((c.PATCH, c.TIP / (1 - beta)))
    return rows


def replay(work, exe, rows, box, label, first, depth):
    grid, tree, batch = (work / key for key in ('grid', 'tree', 'batch'))
    write_grid(grid, rows)
    stats = []
    for start in range(first, 84, 16):
        group = range(start, min(start + 16, 84))
        with batch.open('w') as stream:
            print(len(group), file=stream)
            for j in group:
                angle_tree(j, depth(j), box, tree)
                stream.write(tree.read_text())
        output = subprocess.run([exe, '--batch', grid, batch, 'full'],
                                check=True, stdout=subprocess.PIPE, text=True)
        lines = output.stdout.splitlines()
        assert len(lines) == len(group)
        for i, line in enumerate(lines):
            status, index, n, leaves, clips, level, least, splits = line.split()
            assert status == 'PASS' and int(index) == i
            assert int(n) >= int(leaves) > 0 and int(least) >= M
            stats.append((group[i], int(n), int(leaves), int(least), int(splits)))
        print(label, 'completed through bin', group[-1], flush=True)
    js, nodes, leaves, least, changes = zip(*stats)
    assert list(js) == list(range(first, 84))
    print('PASS', label, 'roots', len(nodes), 'nodes', sum(nodes),
          'leaves', sum(leaves), 'least', min(least), 'angular splits', sum(changes), flush=True)


def main():
    exe = Path(sys.argv[2]).resolve()
    assert (2 * 83 + 1 + 400)**2 >= 2 * 400**2
    assert (G, M) == (2**30, 2**48)
    t0 = old.cpu()
    with tempfile.TemporaryDirectory() as d:
        work = Path(d)
        replay(work, exe, scaled_corner(), corner_box, 'corner', 0,
               lambda j: 8 if j == 0 else 7 if j == 1 else 6)
        print('Corner', old.UNIT, round(old.cpu() - t0, 3), flush=True)
        C, W = old.read()
        old.low(work)
        # Low wall covers 0 <= tan(theta/2) <= 1/100.
        assert Q(2*2-1, 400) <= Q(1, 100)
        replay(work, exe, old.grid(C, W, 16, 0), old.wall_box, 'wall', 2, lambda _: 6)
        old.gridverify.verify(old.SUPPLEMENT, work, exe, 1, 5)
    print('PASS', sys.argv[1], old.UNIT, 'seconds', round(old.cpu() - t0, 3))


if __name__ == '__main__':
    main()
