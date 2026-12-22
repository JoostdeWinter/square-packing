#!/usr/bin/env python3
"""Test the main search programs on real packings.

Makes random strict packings of 22 to 29 unit squares in the open board of side
six, confirms them in integer arithmetic, and follows the branches of the search
that contain each packing. No rule may remove a true center. Each of the eleven
settings used in the proof runs in its own process.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess as sp
import sys
import tempfile

HERE = Path(__file__).resolve().parent
PROOF = HERE.parents[1] / 'proof'
# The group-width rule (mode bit 8388608) needs thirty squares and is off here.
SETTINGS = [('ordinary', 56, 3989)] + \
    [('ordinary', 64, m) for m in (454405, 978693, 61189, 12037, 28421, 1044229)] + \
    [('extra', 64, m) for m in (4124421, 2027269)] + \
    [('views', 64, 26210053 - 8388608), ('views', 64, 26144517 - 8388608)]
# The four-view search reads its candidate classes from the file `order`. The test
# supplies its own: the other three views of the packing and unrelated classes.
EDITS = [(' ifstream f("order");\n', ' if(idx>=0){\n ifstream f("order");\n'),
         ('throw runtime_error("order length");\n', 'throw runtime_error("order length");\n'
          ' }else{built.clear();cache.clear();memset(neighbor,0,sizeof(neighbor));memset(valid,0,sizeof(valid));}\n')]
FLAG = {'ordinary': [], 'extra': ['-DEXTRA'], 'views': ['-DVIEWS']}

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument('--jobs', type=int, default=2)
ap.add_argument('--seconds', type=float, default=40, help='time per setting')
ap.add_argument('--packings', type=int, default=300)
ap.add_argument('--seed', type=int, default=1)
a = ap.parse_args()

with tempfile.TemporaryDirectory() as t, ThreadPoolExecutor(a.jobs) as pool:
    t = Path(t)
    sp.run(['g++', '-O3', '-std=c++17', str(HERE / 'packings.cc'), '-o', str(t / 'packings')], check=True)
    parts = list(pool.map(lambda s: sp.run([str(t / 'packings'), str(s), str(-(-a.packings // a.jobs)),
                          str(PROOF / 'check29.txt')], check=True, capture_output=True, text=True).stdout,
                          range(a.seed, a.seed + a.jobs)))
    (t / 'all.txt').write_text(''.join(parts))
    sp.run([sys.executable, '-I', str(HERE / 'exact.py'), str(t / 'all.txt')], check=True)

    src = t / 'src'
    src.mkdir()
    for f in [*PROOF.glob('*.h'), *PROOF.glob('*.cc')]:
        shutil.copy(f, src)
    text = (src / 'sight.h').read_text()
    for old, new in EDITS:
        assert text.count(old) == 1
        text = text.replace(old, new)
    (src / 'sight.h').write_text(text)

    def build(key):
        kind, bins = key
        exe = t / f'{kind}{bins}'
        sp.run(['g++', '-std=c++17', '-O3', '-march=native', f'-DBINS={bins}', *FLAG[kind], '-I', str(src),
                str(HERE / 'search_test.cc'), '-o', str(exe)], check=True)
        return key, exe
    exe = dict(pool.map(build, sorted({(k, b) for k, b, _ in SETTINGS})))

    def test(s):
        with open(t / 'all.txt') as f:
            p = sp.run([str(exe[s[:2]]), str(a.seconds), str(s[2])], stdin=f, cwd=PROOF, capture_output=True, text=True)
        return s, p.returncode, (p.stdout + p.stderr).strip()
    bad = 0
    for s, code, text in pool.map(test, SETTINGS):
        bad += code != 0 or not text.startswith('OK packings')
        print(f'{s[0]} {s[1]} intervals, mode {s[2]}: {text}', flush=True)
print('SEARCH TEST FAILED' if bad else 'SEARCH TEST PASS')
sys.exit(bool(bad))
