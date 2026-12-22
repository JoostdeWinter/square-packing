#!/usr/bin/env python3
"""Check the inventory, try three examples or replay all 2,751 searches."""
import argparse
import csv
import functools
import hashlib
import os
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import shutil
import subprocess as sp
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parent
PROOF = ROOT / 'proof'
FAST = ROOT / 'fast'
sys.dont_write_bytecode = True
sys.path[:0] = [str(PROOF), str(FAST)]
from controls import controls
import route
import verify as v
from verify import need

SAMPLE = (2700, 1, 2597)


def audit():
    # The outer manifest covers the distribution. The original independently
    # checks its inner manifest, pins the initial table and enumerates masks.
    names = set()
    for line in (ROOT / 'SHA256SUMS').read_text().splitlines():
        digest, name = line.split('  ', 1)
        p = ROOT / name
        need(name not in names and p.resolve().is_relative_to(ROOT), 'invalid path')
        need(hashlib.sha256(p.read_bytes()).hexdigest() == digest, 'changed file ' + name)
        names.add(name)
    need({'run.py', 'fast/controls.py', 'fast/route.h', 'fast/route.py',
          'fast/routes.csv', 'proof/SHA256SUMS'} <= names, 'incomplete manifest')
    v.integrity()
    v.masks = functools.lru_cache(maxsize=1)(v.masks)
    direct, refs, views, original, _ = v.combined()
    need(set(SAMPLE) <= v.advanced.keys(), 'wrong sample cases')
    need(all(r['bins'] == '64' and not int(r['mode']) & 8388608
             for r in v.advanced.values()), 'unexpected ranked direct case')
    # A second enumerator works from the geometric coordinates of the marks.
    sp.run([sys.executable, '-IB', 'review.py'], check=True)
    codes, trials = {}, {}
    with open(FAST / 'routes.csv', newline='') as f:
        for record in csv.DictReader(f):
            i = int(record['index'])
            need(i in views and i not in codes, 'invalid selector index')
            codes[i] = bytes.fromhex(record['selectors'])
            trials[i] = int(record['trial_visits'])
            mask = int(views[i]['mask'], 16)
            need(all(k < 66 and (mask >> (k // 2)) & 1 for k in codes[i]),
                 f'invalid selector for {i}')
            need(len(codes[i]) <= int(original[i]['splits']) and trials[i] >= 0,
                 f'invalid trial counts for {i}')
    need(views.keys() == codes.keys(), 'incomplete selector table')
    # Regrouping changes work sharing, not the mathematical class order.
    batches, seen = [], set()
    for path in sorted(Path('second').glob('*.out')):
        ids = []
        for line in path.read_text().splitlines():
            z = line.split()
            i = int(z[1])
            need(i in views and i not in seen, 'invalid batch coverage')
            ids.append(i)
            seen.add(i)
            task = views[i] = dict(views[i], limit='30000')
            need(all(task[k] == views[ids[0]][k] for k in v.ARGS[1:]), 'mixed batch')
            row = v.checked(z, task)
            for k in v.COMPARE:
                if k not in ('sources', 'limit'):
                    need(row[k] == original[i][k], f'changed tree {i} at {k}')
            # The only omitted source visits were speculative trial moves.
            row['sources'] = str(int(row['sources']) - trials[i])
            need(int(row['sources']) >= 0, 'too many trial visits')
            refs[i] = row
        need(ids, 'empty batch')
        batches.append(ids)
    need(len(batches) == 11 and seen == views.keys(), 'incomplete batch cover')
    need(sum(int(r['nodes']) for r in refs.values()) == 1360510 and
         sum(int(r['terminals']) for r in refs.values()) == 5470722, 'wrong totals')
    print(f'Checked {sum(map(len, codes.values())):,} split choices for 164 classes.', flush=True)
    return {**direct, **views}, refs, codes, batches


def build_views(tmp):
    source = tmp / 'walk.cc'
    source.write_text(route.generate(Path('sight.cc').read_text()))
    exe = tmp / 'walk'
    sp.run(['g++', '-DBINS=64', '-march=native', '-std=c++17', '-O3',
            '-I', str(PROOF), '-I', str(FAST), str(source), '-o', str(exe)], check=True)
    return exe


def replay(tasks, refs, codes, batches, jobs, sample, tmp):
    print('Checking initial geometry and compiling the sample solver.' if sample else
          'Rebuilding the solvers and running the controls and auxiliary proofs.', flush=True)
    exe = controls(tmp, jobs, sample=sample)
    if sample:
        work = [[i] for i in SAMPLE]
    else:
        exe['views'] = build_views(tmp)
        work = [[i] for i in tasks if i not in codes] + batches
    print('Starting scheduled searches.', flush=True)

    def one_batch(ids):
        i = ids[0]
        if i not in codes:
            b = int(tasks[i]['bins'])
            solver = exe['extra'] if i in v.advanced else exe[b]
            # Same command and checks as verify.run. Keep per-case diagnostics
            # off the progress display, but report them if a worker fails.
            cmd = [solver] + [str(int(tasks[i][k])) for k in v.ARGS]
            p = sp.run(cmd, text=True, capture_output=True)
            need(p.returncode == 0, f'case {i} exited {p.returncode}. {p.stderr} {p.stdout}')
            result = {i: v.checked(p.stdout.split(), tasks[i])}
        else:
            args = [exe['views']] + [tasks[i][key] for key in v.ARGS]
            selectors = ''.join(f"{j} {len(codes[j])} " + ' '.join(map(str, codes[j])) + '\n'
                                for j in ids)
            lines = sp.check_output(args + list(map(str, ids[1:])),
                                    text=True, input=selectors).splitlines()
            need(len(lines) == len(ids), f'incomplete batch starting at {i}')
            result = {j: v.checked(line.split(), tasks[j]) for j, line in zip(ids, lines)}
        for j, row in result.items():
            for k in v.COMPARE:
                need(row[k] == refs[j][k], f'class {j} differs at {k}')
        return result

    # Start costly batches early so that many workers can stay busy at the end.
    work.sort(key=lambda ids: -sum(float(refs[i]['cpu']) for i in ids))
    target = sum(map(len, work))
    results = {}
    t0 = last = time.monotonic()
    report = 100
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        futures = {pool.submit(one_batch, ids): ids for ids in work}
        try:
            for future in as_completed(futures):
                part = future.result()
                need(not results.keys() & part.keys(), 'duplicate result')
                results.update(part)
                now = time.monotonic()
                if sample or now - last >= 60 or len(results) >= report or len(results) == target:
                    last = now
                    report = 100 * (1 + len(results) // 100)
                    print(f'{len(results):,}/{target:,} classes checked in {now-t0:.1f} s'
                          + (f'   case {next(iter(part))}' if sample else ''), flush=True)
        except BaseException:
            for f in futures:
                f.cancel()
            raise
    need(results.keys() == (set(SAMPLE) if sample else tasks.keys()), 'missing result')
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=['audit', 'sample', 'full'], nargs='?', default='audit')
    cores = len(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else os.cpu_count()
    parser.add_argument('--jobs', type=int, default=min(cores or 1, 8),
                        help='parallel workers, default up to eight')
    parser.add_argument('--out', type=Path, help='write fresh geometry rows to a new CSV')
    a = parser.parse_args()
    need(a.jobs >= 1, 'jobs must be positive')
    need(__debug__, 'run without -O')
    need(sys.version_info >= (3, 10), 'Python 3.10 or later is required')
    if a.out:
        a.out = a.out.absolute()
        need(not a.out.exists() and a.out.parent.is_dir(), 'use a new CSV path')
        need(a.mode != 'audit', 'the inventory produces no new geometry rows')
    os.chdir(PROOF)
    started = time.monotonic()
    tasks, refs, codes, batches = audit()
    if a.mode == 'audit':
        print(f'AUDIT PASS in {time.monotonic()-started:.2f} s. Inventory only. No geometry rerun.')
        return
    need(shutil.which('g++'), 'use a Linux environment with GNU C++17 for geometry')
    sample = a.mode == 'sample'
    with tempfile.TemporaryDirectory() as d:
        rows = replay(tasks, refs, codes, batches, a.jobs, sample, Path(d).resolve())
    need(v.summary(rows) == 6, 'nonzero margin')
    if a.out:
        with a.out.open('x', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=v.COLUMNS)
            writer.writeheader()
            writer.writerows(rows[i] for i in sorted(rows))
    total = sum(float(r['cpu']) for r in rows.values())
    views = sum(float(rows[i]['cpu']) for i in codes if i in rows)
    print(f'Search CPU {total:.1f} s, including {views:.1f} s in conditional searches.')
    print(f'Elapsed {time.monotonic()-started:.1f} s with up to {a.jobs} workers.')
    if sample:
        print('SAMPLE PASS. Three direct cases only. No global bound from a subset.')
    else:
        need(len(rows) == 2751, 'wrong number of classes')
        print('FULL PASS. All prerequisites and 2,751 zero-margin searches reproduced.')


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        sys.exit(f'CHECK FAILED. {exc}')

