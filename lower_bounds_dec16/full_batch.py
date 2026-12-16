"""Batch complete angle trees on an immutable grid, including periodic boards.

Loaded by verify.py only when the selected checker supports --batch full.
Uses exactly the existing region callbacks, density rounding and direction
triples. No value returned by an unsuccessful batch is accepted.
"""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from functools import lru_cache
from math import ceil, floor
from pathlib import Path
import subprocess
import tempfile

import cert
import geometry as geo
import replay

if not __debug__:
    raise SystemExit("Enable assertions.")
assert (2*83 + 1 + 400)**2 >= 2*400**2
assert (geo.G, geo.AQ, geo.M) == (2**30, 10**7, 2**48)
_single = replay.directions
_period = cert.prove


def template(j, depth):
    """Board-independent part of ref/upstream/geometry.py, angle_tree."""
    assert 0 <= j < 84 and 1 <= depth <= 8
    bins = [(j, 200, 0)]
    rows = []
    for a, b, d in bins:
        first = len(bins)
        if d < depth:
            for r in (3*a-1, 3*a, 3*a+1):
                if r >= 0 and (2*r-1+6*b)**2 < 2*(6*b)**2:
                    bins.append((r, 3*b, d+1))
            assert len(bins) > first
        p, q = max(0, 2*a-1), 2*b
        span = Fraction(geo.G*(q*q+2*p*q-p*p), 2*(q*q+p*p))
        assert b*b+a*a <= 10**13
        rows.append((f'{b*b-a*a} {2*a*b} {b*b+a*a} {geo.G//2} 0 ',
                     span, 2*a+1, q, f' {(geo.AQ+b-1)//b} {first} {len(bins)-first}\n'))
    return tuple(rows)


# Do not retain hundreds of deep trees in each worker.
_shallow = lru_cache(maxsize=168)(template)
_deep = lru_cache(maxsize=4)(template)


def expand(j, depth, box):
    rows = (_shallow if depth <= 5 else _deep)(j, depth)
    lines = [str(len(rows))+'\n']
    for head, span, p, q, tail in rows:
        x, y, X, Y = box(span, p, q)
        assert 0 <= x <= X and 0 <= y <= Y
        lines.append(f'{head}{x} {y} {X} {Y}{tail}')
    return ''.join(lines)


def directions(binary, workers, rows, regions, hints=None, *, reference=False):
    if reference or any(name in ('x', 'y') for name, box in regions):
        return _single(binary, workers, rows, regions, hints, reference=reference)
    assert workers >= 1 and regions
    out = []
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        grid = work / 'grid'
        geo.write_grid(grid, rows)
        for name, box in regions:
            def group(indices):
                path = work / str(indices[0])
                depths = {j: (hints or {}).get((name, j), 5) for j in indices}
                while True:
                    with path.open('w') as stream:
                        print(len(indices), file=stream)
                        for j in indices:
                            stream.write(expand(j, depths[j], box))
                    result = subprocess.run([binary, '--batch', grid, path, 'full'],
                                            capture_output=True, text=True)
                    lines = result.stdout.splitlines()
                    if result.returncode == 0:
                        break
                    # A failed run can tell us which depth to increase.
                    # Discard ALL its answers, then retry the entire group.
                    if result.returncode == 1 and len(lines) < len(indices):
                        j = indices[len(lines)]
                        if depths[j] < 8:
                            depths[j] += 1
                            continue
                    raise RuntimeError((name, indices, depths, result.stdout, result.stderr))
                assert len(lines) == len(indices)
                checked = []
                for i, (j, line) in enumerate(zip(indices, lines)):
                    status, ix, n, leaves, clips, level, least, splits = line.split()
                    assert status == 'PASS' and int(ix) == i
                    n, leaves, least = int(n), int(leaves), int(least)
                    assert n >= leaves > 0 and least >= geo.M
                    checked.append((name, j, depths[j], n, leaves, least))
                return checked

            parts = min(workers, 84)
            groups = [range(i, 84, parts) for i in range(parts)]
            if parts == 1:
                result = group(groups[0])
            else:
                with ThreadPoolExecutor(parts) as pool:
                    result = sorted(row for block in pool.map(group, groups) for row in block)
            assert [r[:2] for r in result] == [(name, j) for j in range(84)]
            out.extend(result)
    return out


def prove(path, binary, workers=1, hints=None, verbose=False, cap=30000000,
          selected=None, unmerged=False):
    """Periodic instance of the same full-board check as large/cert.py."""
    if verbose or cap != 30000000 or selected is not None or unmerged:
        return _period(path, binary, workers, hints, verbose, cap, selected, unmerged)
    w = cert.Witness(path)
    hi = ceil(geo.G*w.L/2)

    def box(low, p, q):
        return floor(low), floor(low), hi, hi

    depths = {('full', j): (hints or {}).get(j, 4) for j in range(84)}
    got = directions(binary, workers, w.rows(), [('full', box)], depths)
    return dict(sha256=w.sha, k0=w.k0, alpha=str(w.alpha), mass0=str(w.mass0),
                c1=str(w.c1), c2=str(w.c2), trim=w.trim, bins=[list(r[1:]) for r in got])


def install():
    replay.directions = directions
    cert.prove = prove
