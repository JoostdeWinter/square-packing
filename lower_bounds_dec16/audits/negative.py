"""Extra diagnostics for the area engine. No pose certificate depends on them."""
import argparse
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

if not __debug__:
    raise SystemExit("Enable Python assertions.")
sys.dont_write_bytecode = True


def integer(q):
    assert q.denominator == 1
    return q.numerator


def windows(root, work, geo):
    """Compare every larger-grid checker input with an unfolded integer mesh."""
    from micro import blocks, fullgrid
    paths = []
    for p in (root / 'micro/grids').glob('*.txt'):
        n = int(p.read_text().split()[0])
        if n >= 325:
            paths.append((n, p))
    assert paths
    examples = {}
    cases = sets = cells = 0
    peak_mass = peak_x = Q(0)
    for n, path in sorted(paths):
        (m, length, size, scale, denom), cuts, weights = (
            list(map(int, line.split())) for line in path.read_text().splitlines())
        assert m == n
        # Fill a small symmetric matrix in file order and reflect both indices.
        half = (size+1)//2
        mat = [[0]*half for _ in range(half)]
        data = iter(weights)
        for i in range(half):
            for j in range(i+1):
                mat[i][j] = mat[j][i] = next(data)
        assert next(data, None) is None
        ix = list(range(half)) + list(reversed(range(size-half)))
        scale2 = scale * scale * denom
        total = 0
        active = []
        for i, a in enumerate(ix):
            for j, b in enumerate(ix):
                w = mat[a][b]
                if not w:
                    continue
                x, X = cuts[i:i+2]
                y, Y = cuts[j:j+2]
                total += w * (X-x) * (Y-y)
                active.append((x, y, X, Y, w))
        if n < 485:
            reader = fullgrid.load
            count, L, mass, rows = reader(path)
            parts = {'full': rows}
            regions = {'full': (0, 0, 12, 12)}
        else:
            reader = blocks.load
            count, L, mass, parts = reader(path)
            regions = {'b00': (0,0,9,9), 'b01': (0,7,9,17),
                       'b10': (7,0,17,9), 'b11': (7,7,17,17)}
        assert count == n and L == Q(length, scale)
        assert mass == Q(total, scale2) < n
        assert set(parts) == set(regions)
        for key, rows in parts.items():
            left, bottom, right, top = (z*scale for z in regions[key])
            expected = {}
            for x, y, X, Y, w in active:
                if key == 'full' and 4*max(x,y) > 2*length+3*scale:
                    continue
                x, y = max(x,left), max(y,bottom)
                X, Y = min(X,right), min(Y,top)
                if x >= X or y >= Y:
                    continue
                box = (x-left, y-bottom, X-left, Y-bottom)
                assert box not in expected
                expected[box] = (X-x)*(Y-y)*w
            local = sum(expected.values())
            assert 0 < local < 400*scale2
            for box, value in rows:
                lattice = tuple(integer(q*scale) for q in box)
                assert expected.pop(lattice) == integer(value*scale2)
                peak_x = max(peak_x, *box)
            assert not expected
            peak_mass = max(peak_mass, Q(local, scale2))
            # Includes the reference writer's strict upper coordinate limit.
            geo.write_grid(work/'local', rows)
            sets += 1
            cells += len(rows)
        cases += 1
        examples[reader] = path
    assert len(examples) == 2
    print('PASS larger grids', cases, 'local inputs', sets, 'rectangle entries', cells)
    print('Maximum local mass', peak_mass, 'maximum local coordinate', peak_x)
    for reader, case in examples.items():
        lines = case.read_text().splitlines()
        for row, col, replacement in [(1,1,'1'), (2,0,'-1'), (2,0,'1'+'0'*50)]:
            corrupted = lines.copy()
            values = corrupted[row].split()
            assert values[col] != replacement
            values[col] = replacement
            corrupted[row] = ' '.join(values)
            trial = work / 'bad.txt'
            trial.write_text('\n'.join(corrupted)+'\n')
            try:
                reader(trial)
            except AssertionError:
                continue
            raise RuntimeError(f'Accepted modified grid from {case.name}')
    print('PASS both large-grid readers reject broken symmetry, negative weights and excess mass')


def compare(root, work, geo, sanitize):
    """Cross tree boundaries with a single grid. Require a failure after a pass."""
    compilers = [root / name for name in ('ref/quick.cpp','smallhigh/batch.cpp',
                                           'smallhigh/speedup/batch_split.cpp')]
    exes = []
    for source in compilers:
        exe = work / source.stem
        opts = ['-fsanitize=undefined', '-fno-sanitize-recover=all'] if sanitize else []
        subprocess.run([os.environ.get('CXX','c++'), '-std=c++17', '-O2',
                        *opts, source, '-o', exe], check=True)
        exes.append(exe)

    grid, tree, stream = (work/name for name in ('grid', 'tree', 'stream'))

    def angle(j, radius=0, depth=3):
        c = 2*geo.G
        box = (c-radius,c-radius,c+radius,c+radius)
        geo.angle_tree(j, depth, lambda *args: box, tree)
        return tree.read_text()

    def test(trees, fail_last=False):
        controls = []
        for k, data in enumerate(trees):
            tree.write_text(data)
            fail = fail_last and k == len(trees)-1
            outputs = []
            for exe in exes:
                r = subprocess.run([exe,grid,tree,'30000000'], capture_output=True,text=True)
                assert r.returncode == int(fail), (exe, k, r.stderr)
                label, *parts = r.stdout.split()
                assert label == ('UNDECIDED' if fail else 'PASS')
                assert len(parts) == 6
                if not fail:
                    assert int(parts[1]) > 0 and int(parts[4]) >= geo.M
                outputs.append(tuple(parts))
            assert len(set(outputs)) == 1
            if not fail:
                controls.append(('PASS', str(k), *outputs[0]))
        stream.write_text(str(len(trees))+'\n'+''.join(trees))
        for exe in exes[1:]:
            r = subprocess.run([exe,'--batch',grid,stream,'full'],capture_output=True,text=True)
            assert r.returncode == int(fail_last), (exe, r.stderr)
            assert [tuple(line.split()) for line in r.stdout.splitlines()] == controls
        return controls

    # Unit support at density 9/8 covers the centred axis pose with slack.
    # At pi/4 the mass is (9/8)(2 sqrt(2)-2) < 1.
    geo.write_grid(grid, [((Q(3,2),Q(3,2),Q(5,2),Q(5,2)), Q(9,8))])
    test([angle(0), angle(0,depth=2), angle(83)], fail_last=True)
    print('PASS no credit carried from an axis root to the final deficient diagonal root')
    # The inner polygon at the original angular radius is too small, so
    # the positive control also exercises angle changes and spatial recursion.
    cells = []
    for i in range(2,6):
        for j in range(2,6):
            cells.append(((Q(i,2), Q(j,2), Q(i+1,2), Q(j+1,2)), Q(257,1024)))
    geo.write_grid(grid, cells)
    out = test([angle(j, geo.G//20, depth) for j, depth in
                ((0,3),(40,4),(83,3),(40,4),(0,3))])
    assert out[0][2:] == out[-1][2:] and out[1][2:] == out[3][2:]
    assert sum(int(x[-1]) for x in out) > 0
    print('PASS all six traversal statistics agree on',len(out),'roots,',
          sum(int(x[2]) for x in out),'nodes and',sum(int(x[-1]) for x in out),'angular splits')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument('--sanitize', action='store_true', help='enable C++ undefined-behavior checks')
    parser.add_argument('--windows-only', action='store_true', help='skip the three C++ compilations')
    args = parser.parse_args()
    root = args.root.resolve()
    sys.path[:0] = [str(root), str(root/'ref'), str(root/'ref/upstream')]
    import geometry as geo
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        windows(root, work, geo)
        if not args.windows_only:
            compare(root, work, geo, args.sanitize)


if __name__ == '__main__':
    main()
