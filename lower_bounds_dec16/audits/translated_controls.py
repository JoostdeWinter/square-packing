"""Recheck repeated roots and deliberately damage individual translated patches."""
import argparse
import hashlib
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

if not __debug__:
    raise SystemExit('Enable assertions.')
sys.dont_write_bytecode = True


def inputs(root):
    import verify as v
    from micro import blocks, fullgrid

    G = v.geo.G
    for n, name in ((963, 'b11'), (963, 'b00'), (402, 'full'),
                    (485, 'b01'), (297, 'full'), (301, 'full')):
        if n == 297:
            _, L, _, rows = v.verify_high.validate(n, 'grid')
        else:
            [path] = list((root/'micro/grids').glob('G%d_*.txt' % n))
            if n >= 485:
                _, L, _, parts = blocks.load(path)
                rows = parts[name]
            else:
                reader = fullgrid if n >= 325 else v.gridverify
                _, L, _, rows = reader.load(path)

        def box(low, p, q):
            lo = math.floor(low)
            hi = math.ceil(G * L / 2)
            if name == 'full':
                return lo, lo, hi, hi
            x, y = name[1:]
            return (lo if x == '0' else G, lo if y == '0' else G,
                    8*G if x == '0' else hi-7*G, 8*G if y == '0' else hi-7*G)

        yield n, name, rows, box


def controls(root, tmp, sanitize):
    sys.path.insert(0, str(root))
    import verify as v

    source = root/'accelerated/check.cpp'
    for filename in ('check.cpp', 'group.h', 'spatial.h'):
        print(filename, hashlib.sha256((source.parent/filename).read_bytes()).hexdigest())
    flags = ['-fsanitize=undefined', '-fno-sanitize-recover=all'] if sanitize else []
    if os.name=='nt':
        from setup_check import prepare
        prepare()
        if flags:
            flags.append('-fsanitize-trap=undefined')
    exe = tmp/'check'
    subprocess.run([os.environ.get('CXX', 'c++'), '-std=c++17', '-O3',
                    '-ffp-contract=off', *flags, source, '-o', exe], check=True)

    grid, trees = tmp/'grid', tmp/'trees'
    cmd = [exe, '--batch', grid, trees, 'full']
    total = damaged = 0
    for n, name, rows, box in inputs(root):
        stream = ['3\n']
        for j in (22, 55, 22):
            v.geo.angle_tree(j, 5, box, tmp/'angle')
            stream.append((tmp/'angle').read_text())
        trees.write_text(''.join(stream))
        v.geo.write_grid(grid, rows)
        result = subprocess.run(cmd, capture_output=True, text=True, check=True)
        assert not result.stderr, result.stderr
        replies = [line.split() for line in result.stdout.splitlines()]
        assert len(replies) == 3
        assert replies[0][2:] == replies[2][2:]
        for i, reply in enumerate(replies):
            status, index, nodes, leaves, clips, depth, least, splits = reply
            assert status == 'PASS' and int(index) == i
            assert int(nodes) >= int(leaves) >= 1 and int(least) >= v.geo.M
            total += 1
        print('PASS', n, name, 'roots 22, 55, 22', flush=True)

        # Remove every rectangle that meets a two-by-two box. A tile centered
        # on its midpoint is wholly inside the hole at every angle.
        for i, j in ((4, 4), (1, 3)):
            def keep(rect):
                x, y, X, Y = rect
                return X < i-1 or Y < j-1 or x > i+1 or y > j+1
            rest = [(rect, mass) for rect, mass in rows if keep(rect)]
            assert 0 < len(rest) < len(rows)
            v.geo.write_grid(grid, rest)
            result = subprocess.run(cmd, capture_output=True, text=True)
            assert result.returncode == 1 and not result.stdout
            assert 'Retrying a full root' in result.stderr and 'unresolved angle' in result.stderr
            assert 'runtime error:' not in result.stderr
            print('REJECT', n, name, 'hole centered at', (i, j), flush=True)
            damaged += 1
    assert (total, damaged) == (18, 12)
    print('PASS', total, 'complete roots and', damaged, 'rejected grids. UBSan', sanitize)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument('--sanitize', action='store_true')
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        controls(args.root.resolve(), Path(work), args.sanitize)
