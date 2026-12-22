"""Rebuild the direct solvers and run the prerequisite checks from proof/."""
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from pathlib import Path
import subprocess as sp
import sys
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'proof'))
import checkrank
import verify as v


def controls(tmp: Path, jobs: int, sample=False):
    """Return fresh executables only after every requested check succeeds.

    The caller handles the inventory, the conditional executable and the trees.
    In sample mode only check the cover and table, then return the extra solver.
    """
    v.need(__debug__, 'run Python without -O')
    v.need(Path.cwd() == v.ROOT, 'controls must run in proof/')
    v.need(jobs > 0, 'jobs must be positive')
    options = SimpleNamespace(cxx='g++', portable=False, scalar=False, ubsan=False)
    python = [sys.executable, '-IB']
    targets = {'extra': tmp / 'extra'}
    # No extra.csv row in this package uses the ranked direct executable.
    with open('extra.csv', newline='') as f:
        for row in csv.DictReader(f):
            v.need(row['bins'] == '64' and not (int(row['mode']) & 8388608),
                   'unexpected mesh or rank flag in extra.csv')

    def build_and_test(name, source, bins=64, data=None):
        executable = tmp / name
        v.build(executable, source, bins, options)
        if source == 'direct.cc':
            return  # The scheduled classes exercise this executable.
        if source == 'driver.cc':
            negative = sp.run([executable, '258', '6', '13', '0', '3989', '65',
                               '5500', '0'], stdout=sp.PIPE)
            v.need(negative.returncode == 1 and negative.stdout.startswith(b'INCOMPLETE '),
                   f'{name} failed to stop on a zero node budget')
        if data is None:
            sp.run([executable], check=True)
        else:
            sp.run([executable, 'controls'], input=data, check=True)
            sp.run([executable, 'audit'], check=True)

    def slopes():
        sp.run(python + ['check_ninth.py'], cwd='slope', check=True)
        script = ('import sys,runpy;sys.path.insert(0,".");'
                  'runpy.run_path("ninth.py",run_name="__main__")')
        sp.run(python + ['-c', script], cwd='slope', check=True)

    # All subprocesses read immutable proof inputs and have distinct build paths.
    # Overlap independent checks while bounding the number of active compilers.
    with ThreadPoolExecutor(max_workers=min(jobs, 4)) as pool:
        tasks = {}

        def submit(label, function, *args, **kwargs):
            tasks[pool.submit(function, *args, **kwargs)] = label

        submit('cover', sp.run, python + ['cover.py'], check=True)
        submit('initial polygons', sp.run, python + ['initial.py', 'data/initial-64'], check=True)
        submit('extra solver', build_and_test, 'extra', 'direct.cc')
        if not sample:
            submit('moving ranks', checkrank.rank_proof, tmp)
            submit('slope 1/9', slopes)
            known = sp.check_output(python + ['known.py'])
            for bins in (56, 64):
                name = f'ordinary{bins}'
                targets[bins] = tmp / name
                submit(name, build_and_test, name, 'driver.cc', bins, known)
            submit('profile', build_and_test, 'profile-control', 'profile_control.cc', 64, known)
            submit('extra controls', build_and_test, 'extra-controls', 'ranked-control.cc',
                   64, Path('profile_control.in').read_bytes())
            for name, source in [('edges', 'edges.cc'), ('mandatory', 'mandatory.cc'),
                                 ('rotation-control', 'views_test.cc'), ('rank-control', 'rank_control.cc')]:
                submit(name, build_and_test, name, source)

        for future in as_completed(tasks):
            try:
                future.result()
            except Exception as exc:
                for other in tasks:
                    other.cancel()
                raise RuntimeError(f'Prerequisite failed ({tasks[future]}). {exc}') from exc

    return targets
