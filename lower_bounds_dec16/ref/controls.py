#!/usr/bin/env python3
"""Small positive and negative checks for the arithmetic and geometric drivers."""
import argparse
from fractions import Fraction as Q
from pathlib import Path
import subprocess
import sys
import tempfile

if not __debug__:
    raise SystemExit('Run Python without -O.')
sys.dont_write_bytecode = True
import verify
import auditlog
import gridverify
import replay
import geometry


def expect_rejection(label, test):
    try:
        test()
    except AssertionError:
        print('PASS rejected', label)
        return
    raise RuntimeError('Unexpected acceptance of ' + label)


def arithmetic(work):
    tag = 'G130_11.615'
    row = next(r for r in verify.rows('catalog.csv') if r['certificate'] == tag)
    lines = (verify.ROOT / row['witness']).read_text().splitlines()
    case = work / 'trial.txt'
    def check(new_lines):
        case.write_text('\n'.join(new_lines)+'\n')
        return gridverify.load(case, mass_only=True)
    n, side, total, _ = check(lines)
    assert (n, side, total) == (130, Q('11.615'), Q(10399999991681647, 80000000000000))
    print('PASS exact reference mass')
    broken = lines.copy()
    values = broken[2].split()
    values[0] = '-1'
    broken[2] = ' '.join(values)
    expect_rejection('negative density', lambda: check(broken))
    broken = lines.copy()
    coords = broken[1].split()
    coords[1] = str(int(coords[1])+1)
    broken[1] = ' '.join(coords)
    expect_rejection('asymmetric grid', lambda: check(broken))
    broken = lines.copy()
    params = broken[0].split()
    params[-1] = '1'
    broken[0] = ' '.join(params)
    expect_rejection('excess mass', lambda: check(broken))

    # Check the proof index on a private copy of a detailed log.
    digest = verify.hashlib.sha256((verify.ROOT / 'quick.cpp').read_bytes()).hexdigest()
    text = (verify.ROOT / row['whole_log']).read_text()
    def read():
        return auditlog.check_record(row, case, digest, True)
    case.write_text(text)
    assert read() == 84
    case.write_text('\n'.join(line for line in text.splitlines()
                              if not line.startswith(('full 0 ', 'bin 0 '))))
    expect_rejection('missing angle bin', read)
    case.write_text(text.replace('least ', 'least 0 ', 1))
    expect_rejection('insufficient recorded coverage', read)
    assert verify.infer(112, 111, Q('10.815511')) == Q('10.815511')
    assert verify.infer(110, 111, Q('10.815511')) is None
    assert verify.infer(126, 173, Q('13.351')) == Q('11.351')
    assert verify.infer(124, 173, Q('13.351')) is None
    print('PASS deletion and border conditions')


def geometry_controls(work):
    binary = replay.build(work, sanitize=True)
    grid, angles = work / 'grid', work / 'angle'
    # Only the centred pose at angle zero is needed for this control.
    mid = geometry.G // 2
    geometry.angle_tree(0, 1, lambda *args: (mid, mid, mid, mid), angles)
    for mass in (Q(2), Q(1,2)):
        geometry.write_grid(grid, [((Q(0),Q(0),Q(1),Q(1)), mass)])
        check = subprocess.run([binary,grid,angles,'1000'], text=True, capture_output=True)
        words = check.stdout.split()
        if mass == 2:
            assert check.returncode == 0 and words[0] == 'PASS' and int(words[5]) >= geometry.M
        else:
            assert check.returncode == 1 and words[0] == 'UNDECIDED'
    print('PASS positive and negative single-tile tests under the sanitizer')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--geometry', action='store_true', help='also compile the sanitized checker')
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        arithmetic(Path(directory))
        if args.geometry:
            geometry_controls(Path(directory))
