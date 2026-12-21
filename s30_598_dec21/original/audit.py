#!/usr/bin/env python3
"""Additional stress tests, separate from the proof. Run from the extracted folder."""
import csv, os, runpy, subprocess, tempfile
from pathlib import Path
from types import SimpleNamespace

def expect_failure(f, *args):
    try:
        f(*args)
    except ValueError:
        return
    raise RuntimeError("a negative control was accepted")

def main():
    os.chdir(Path(__file__).resolve().parent)
    launch = runpy.run_path('verify.py')
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        schedule = launch['read']('schedule.csv', True)
        with open('schedule-counts.csv', newline='') as f:
            rec = next(csv.DictReader(f))
        keys = launch['FIELDS']
        result = [rec[k] for k in keys]
        row = schedule[0]
        validate = launch['validate']
        validate(result, row, 0)
        changed = {'mask':'0','mirror':'99','gap':'0','failed':'1','stalled':'1',
                   'splits':str(1+int(rec['splits'])), 'sweep':str(1+int(rec['sweep']))}
        for col, value in changed.items():
            copy = result.copy()
            copy[keys.index(col)] = value
            expect_failure(validate, copy, row, 0)
        expect_failure(validate, result, row, 1)
        expect_failure(validate, result[:-1], row, 0)
        name = root/'bad.csv'
        for bad in (schedule[:-1], schedule[:-1]+[schedule[0]]):
            with name.open('w', newline='') as f:
                w = csv.DictWriter(f, fieldnames=list(schedule[0]))
                w.writeheader()
                w.writerows(bad)
            expect_failure(launch['read'], name, True)
        print('PASS 11 negative controls for the schedule and result parser',flush=True)
        for mesh in (56,64):
            args = SimpleNamespace(cxx='g++',plain=False,portable=False,ubsan=False)
            launch['build'](root/'audit',mesh,'audit.cc',args)
            subprocess.run([str(root/'audit')],check=True)
if __name__ == '__main__':
    main()
