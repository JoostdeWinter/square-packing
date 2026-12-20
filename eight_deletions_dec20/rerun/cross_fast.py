"""check316.py --cross with the 24 parts started largest first.
Same compiler flags, inputs and assertions as check316.py.
Usage from the folder: python3 -B rerun/cross_fast.py --jobs 2
"""
import importlib.util, subprocess, sys, tempfile, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

pkg = Path(__file__).resolve().parent.parent
jobs = int(sys.argv[sys.argv.index('--jobs') + 1]) if '--jobs' in sys.argv else 2
spec = importlib.util.spec_from_file_location('check316', pkg / 'check316.py')
c = importlib.util.module_from_spec(spec)
spec.loader.exec_module(c)
assert __debug__

rounded = c.check()
k = 24
# Node counts per part from receipts/cross.log, used only to choose the order.
nodes_receipt = {int(l.split()[1]): int(l.split()[3]) for l in (pkg / 'receipts/cross.log').read_text().splitlines() if l.startswith('CROSS')}
order = sorted(range(k), key=lambda i: -nodes_receipt[i])
flags = ['-std=c++17', '-O3', '-march=native', '-UNDEBUG',
         '-DREPEAT_GRID=1', '-DBOARD=18', '-DTILES=316', '-DRESOLUTION=10', '-DSHORTEN=25000000']
t0 = time.time()
with tempfile.TemporaryDirectory() as tmp:
    exe = Path(tmp) / 'cross'
    combined = Path(tmp) / 'thresholds'
    combined.write_text(str(c.T) + '\n' + (c.DATA / 'fine').read_text('ascii'))
    subprocess.run(['g++', *flags, c.DATA / 'cross.cpp', '-o', exe], check=True)

    def run(i):
        s = time.time()
        q = subprocess.run([exe, c.DATA / 'lines.txt', combined, str(i), str(k)], stdout=subprocess.PIPE, text=True, check=True)
        a = q.stdout.split()
        assert a[:2] == ['CROSS', str(i)] and len(a) == 9
        roots, nodes, leaves, empty, depth, cost, delta = map(int, a[2:])
        assert nodes + roots == 2 * (leaves + empty) and depth <= 69 and roots > 0
        assert cost == rounded and delta == 316 * c.T - cost
        print(q.stdout.strip(), f'{time.time() - s:.1f} s', flush=True)
        return i, roots, nodes, depth

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        rows = sorted(pool.map(run, order))
roots = sum(u[1] for u in rows)
expected = 6 * 93 * 93
for j in (1, 8, 16, 24):
    expected += sum(3 if 320 * (b - a) > j * c.G else 1 for a, b in zip(c.B, c.B[1:])) ** 2
assert roots == expected
print('PASS cross roots', roots, 'nodes', sum(u[2] for u in rows), 'max depth', max(u[3] for u in rows), flush=True)
print('PASS s(316) > 17.975')
print(f'TIME cross {time.time() - t0:.0f} s wall')
