"""Complete spatial and angular replay of a finite certificate.

The optional depth hints affect only the amount of work. Every coverage test
starts at bin zero and requires an independently returned PASS for each bin.
"""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from math import ceil, floor
from pathlib import Path
import os
import subprocess
import sys
import tempfile
import time

import extension
import gridverify
import geometry as geo

if not __debug__:
    raise SystemExit('Run Python without -O.')
ROOT = Path(__file__).resolve().parent


def build(work, *, reference=False, sanitize=False, native=False, hull=False):
    target = work / ('reference' if reference else 'hull' if hull else 'checker')
    source = ROOT / ('upstream/coverage.cpp' if reference else 'hull.cpp' if hull else 'quick.cpp')
    args = [os.environ.get('CXX', 'c++'), '-std=c++17', '-O3']
    if sanitize:
        args += ['-fsanitize=undefined', '-fno-sanitize-recover=all']
    if native:
        args += ['-march=native']
    subprocess.run([*args, source, '-o', target], check=True)
    return target


def directions(binary, workers, rows, regions, hints=None, *, reference=False):
    """A region is a pair (name, centre-box function) for all 84 roots."""
    # The upper endpoint of root 83 reaches the fold, sqrt(2)-1.
    assert (2*83 + 1 + 400)**2 >= 2*400**2
    assert workers >= 1 and regions
    results = []
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        grid = work / 'grid'
        geo.write_grid(grid, rows)
        for name, box in regions:
            def job(j):
                path = work / f'{name}_{j}'
                depth = (hints or {}).get((name,j), 5)
                assert 1 <= depth <= 8
                for d in range(depth, 9):
                    geo.angle_tree(j, d, box, path)
                    cmd = [binary, grid, path, '30000000']
                    if name in ('x','y') and not reference:
                        cmd.append('strip')
                    r = subprocess.run(cmd, capture_output=True, text=True)
                    v = r.stdout.split()
                    if r.returncode == 0 and len(v) == 7 and v[0] == 'PASS':
                        nodes, leaves, clips, level, lower, splits = map(int, v[1:])
                        assert nodes >= leaves > 0 and lower >= geo.M
                        return name, j, d, nodes, leaves, lower
                    if r.returncode != 1 or not v or v[0] != 'UNDECIDED' or d == 8:
                        raise RuntimeError((name, j, d, r.stdout, r.stderr))
                raise RuntimeError('No proof')
            with ThreadPoolExecutor(workers) as pool:
                rows_out = list(pool.map(job, range(84)))
            assert [x[:2] for x in rows_out] == [(name, j) for j in range(84)]
            results.extend(rows_out)
    assert len(results) == 84*len(regions)
    return results


def verify(binary, workers, n, side, *, witness=None, strips=False, hints=None,
           reference=False):
    side = F(side)
    if witness is not None:
        assert not strips
        count, target, total, rows = gridverify.load(witness)
        assert n == count and side == target
        def box(low, p, q):
            high = ceil(geo.G*side/2)
            return floor(low), floor(low), high, high
        regions = [('full', box)]
    else:
        frame, old, total, rows = extension.measure(n)
        assert old < side
        regions = [(edge, extension.domain(frame, old, side, edge))
                   for edge in (('x','y') if strips else ('full',))]
    assert 0 < total < n
    receipt = directions(binary, workers, rows, regions, hints, reference=reference)
    print('PASS', n, 'side', side, 'new strips' if strips else 'whole board',
          'bins', len(receipt), 'nodes', sum(x[3] for x in receipt),
          'least', min(x[5] for x in receipt), flush=True)
    return receipt
