"""Count axis and diagonal directions in the earlier and proposed layouts exactly."""
from fractions import Fraction as Q
import hashlib
from pathlib import Path
import sys
sys.dont_write_bytecode = True
from build_636 import read, require

HERE = Path(__file__).resolve().parent
DIGEST = '40468f5bdb4245c04efe5057bace69f8d92f9b3943dd74423c332522f3bfe383'


def previous():
    raw = (HERE / 'references' / 'n-0636.yaml').read_bytes()
    require(hashlib.sha256(raw).hexdigest() == DIGEST, 'original witness differs')
    lines = raw.decode('utf-8').splitlines()
    start = lines.index('  squares:') + 1
    counts = [0,0,0]
    for i in range(636):
        pos = start + 18*i
        require(lines[pos] == f'  - id: {i+1}' and lines[pos+1] == '    corners:', 'old format')
        # Read the first edge, each coordinate in the basis (1, sqrt(2)).
        a = [Q(t.split()[-1].strip("'")) for t in lines[pos+2:pos+10]]
        dx = (a[4]-a[0], a[5]-a[1])
        dy = (a[6]-a[2], a[7]-a[3])
        require(dx != (0,0) or dy != (0,0), 'degenerate edge')
        kind = (0 if (0,0) in (dx,dy) else
                1 if dx in (dy, (-dy[0],-dy[1])) else 2)
        counts[kind] += 1
    return counts


def current():
    _, D, rows = read(HERE / 'witnesses' / 'n-0636.txt')
    counts = [0,0,0]
    for x, y, t in rows:
        a, b = D*D - t*t, 2*D*t
        kind = 0 if 0 in (a,b) else 1 if abs(a)==abs(b) else 2
        counts[kind] += 1
    return counts


if __name__ == '__main__':
    old, new = previous(), current()
    require(old == [312,324,0] and new == [410,0,226], 'direction counts changed')
    print('PASS  [axis aligned, diagonal, other]')
    print('Earlier packing', old)
    print('Proposed packing', new)
