"""Reconstruct negative certificates in a private folder, then check the CLI or a specific root."""
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
CASES = json.loads((ROOT/'tests/cases.json').read_text(encoding='ascii'))


def damage(path, number, before, after):
    rows = path.read_text(encoding='ascii').splitlines()
    i = number-1
    if before == 'MIRRORS':
        # The test file numbers both rows and columns from one.
        column, old, new = after
        j = column-1
        for r in (i, 100-i):
            fields = rows[r].split()
            for c in (j, 99-j):
                if int(fields[c]) != old:
                    raise ValueError('Unexpected mirrored weight')
                fields[c] = str(new)
            rows[r] = ' '.join(fields)
    elif before == 'DROP_SELECTOR':
        if int(rows[i].split()[0]) != after:
            raise ValueError('Unexpected selector weight')
        del rows[i]
        rows[0] = str(len(rows)-1)
    elif before == 'DELETE':
        del rows[i]
    elif before == 'LAST':
        rows[i] = rows[i][:-1]
    elif before == 'TREE':
        rows[i] = rows[i].rsplit(' ', 1)[0] + ' ' + after
    else:
        if before not in rows[i]:
            raise ValueError(f'Cannot construct test at {path.name} line {number}')
        rows[i] = rows[i].replace(before, after, 1)
    path.write_text('\n'.join(rows)+'\n', encoding='ascii')


def verify_target(folder, key):
    # Run the same input checks and root worker as the CLI. One failing root
    # disproves coverage. Earlier, unrelated roots need not be replayed.
    import check
    check.init(check.read_data(folder))
    jobs = check.jobs(folder)
    job = next(item for item in jobs if item[:3] == tuple(key))
    check.work(job)


def main():
    sys.path.insert(0, str(ROOT))
    failed = 0
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)/'negative example'
        shutil.copytree(ROOT/'certificates',folder)
        for label, name, number, old, new, reason, *target in CASES:
            path = folder/name
            if target:
                # The same root must first pass with the original charges.
                verify_target(folder, target[0])
            damage(path, number, old, new)
            if target:
                actual = 'root accepted'
                try:
                    verify_target(folder, target[0])
                except ValueError as exc:
                    actual = str(exc)
                if actual == reason:
                    print(f'REJECTED  {label}  |  {actual}')
                else:
                    print(f'TEST FAILED  {label}  |  expected {reason}  |  got {actual}')
                    failed += 1
                shutil.copyfile(ROOT/'certificates'/name, path)
                continue
            p = subprocess.run([sys.executable,'-B',ROOT/'check.py',folder,'--jobs','1'],
                               capture_output=True,text=True)
            out = p.stdout.strip()
            if (p.returncode == 1 and out.startswith('FAIL ') and reason in out
                    and not p.stderr and len(out.splitlines()) == 1):
                print(f'REJECTED  {label}  |  {out[5:]}')
            else:
                print(f'TEST FAILED  {label}  |  expected rejection for {reason}')
                print(f'Exit {p.returncode}, stdout {out!r}, stderr {p.stderr!r}')
                failed += 1
            shutil.copyfile(ROOT/'certificates'/name, path)
    if failed:
        print(f'FAIL {failed} of {len(CASES)} rejection tests')
        return 1
    print(f'PASS {len(CASES)} rejection tests')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
