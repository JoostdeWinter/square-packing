"""Damaged certificates must be refused. Usage: python3 -B tests/damage.py"""
import subprocess, sys, tempfile
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import verify

name = next(r['witness'] for r in verify.rows() if int(r['m']))
text = (ROOT/'witnesses'/f'{name}.txt').read_text().splitlines()
head = list(map(int, text[0].split()))
cells = (head[3]+1)//2


def change(i, j, factor):
    """multiply one density in one table row"""
    out = list(text)
    row = list(map(int, out[i].split()))
    row[j] = int(row[j]*factor)
    out[i] = ' '.join(map(str, row))
    return out


def heaviest(rows):
    return max(((int(x), i, j) for i in rows for j, x in enumerate(text[i].split())))[1:]


with tempfile.TemporaryDirectory() as tmp:
    exe, f = Path(tmp)/'check', Path(tmp)/'w.txt'
    subprocess.run(['g++', '-O3', '-std=c++17', '-pthread', '-Wno-psabi', str(ROOT/'src/check.cpp'), '-o', str(exe)], check=True)
    cases = {
        'one cell 3% lighter': change(*heaviest(range(3, 3+cells)), .97),
        'one line segment 3% lighter': change(*heaviest(range(3+cells, len(text))), .97),
        'threshold raised by 0.1%': [' '.join(map(str, head[:2] + [head[2]*1001//1000] + head[3:]))] + text[1:],
    }
    for case, lines in cases.items():
        f.write_text('\n'.join(lines) + '\n')
        p = subprocess.run([str(exe), str(f)], capture_output=True, text=True)
        assert p.returncode and 'PASS' not in p.stdout, case
        print('refused by the program:', case)
    # one cell at distance c from the corner becomes heavier, and the cell one further along the wall does not
    w = verify.read(text)
    j = w['K'].index(w['c'])
    i = max(range(j), key=lambda i: w['A'][i][j])
    w = verify.read(change(3+i, j-i, 1.01))
    try:
        verify.repeats(w)
    except AssertionError:
        print('refused by verify.py: a pattern that does not repeat')
    else:
        raise SystemExit('accepted a pattern that does not repeat')
print('ALL REFUSED')
