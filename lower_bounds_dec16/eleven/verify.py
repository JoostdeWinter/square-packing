"""One exact optimum from an integer line measure. Run with Python 3.10+ and C++17."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
G = 10**9
FILE = ROOT / 'lines.txt'
if not __debug__:
    raise SystemExit('Run with assertions enabled')


def arithmetic():
    weights = [list(map(int, row.split())) for row in FILE.read_text().splitlines()]
    assert len(weights) == 111 and all(len(row) == 110 for row in weights)
    assert weights == weights[::-1] and all(row == row[::-1] for row in weights)
    assert 0 <= min(map(min, weights)) and max(map(max, weights)) <= G
    total = 2 * sum(map(sum, weights))
    assert total == 114999519768 < 115*G
    # Tenth-cell j along the normal. Along the tangent, evaluate at c/10.
    charge = {(j,c): sum(sum(weights[r][c-5:c+5]) for r in range(j-4,j+6))
              for j in range(5,55) for c in range(5,56)}
    least = min(charge[j,x] + charge[i,y]
                for i in range(5,55) for j in range(5,55)
                for x in (i,i+1) for y in (j,j+1))
    assert least >= G
    print('SHA256',hashlib.sha256(FILE.read_bytes()).hexdigest())
    print('115 line mass',total,'margin',115*G-total,'axis min',least,flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--quick', action='store_true', help='arithmetic and axis check only')
    parser.add_argument('--sanitize', action='store_true')
    args = parser.parse_args()
    arithmetic()
    if args.quick:
        return
    with tempfile.TemporaryDirectory() as d:
        binary = Path(d)/'check'
        flags = ['-std=c++17','-O3']
        if args.sanitize:
            flags += ['-fsanitize=undefined','-fno-sanitize-recover=all']
        subprocess.run([os.environ.get('CXX','c++'), *flags, ROOT/'check.cpp','-o',binary],check=True)
        subprocess.run([binary,FILE],check=True)
    print('PASS s(115) = 11')


if __name__ == '__main__':
    main()
