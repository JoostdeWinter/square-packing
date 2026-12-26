"""Optional test of PROOF.md, Section 2. Builds a larger board from a witness and checks it directly.
Usage: python3 -B tests/larger_board.py [witness] [m]        for example 16.56 4"""
import subprocess, sys, tempfile
from fractions import Fraction as Q
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import verify
G = verify.G

name = sys.argv[1] if len(sys.argv) > 1 else next(r['witness'] for r in verify.rows() if int(r['m']))
m = int(sys.argv[2]) if len(sys.argv) > 2 else 4
w = verify.read((ROOT/'witnesses'/f'{name}.txt').read_text().splitlines())
K, Y, A, B, c, N = (w[x] for x in ('K', 'Y', 'A', 'B', 'c', 'N'))
a = K.index(c)
period = list(range(a, K.index(c+G)))
cells = list(range(a)) + m*period + list(range(a, len(K)-1))
knots = [0]
for i in cells:
    knots.append(knots[-1] + K[i+1]-K[i])
lines = [(y, i) for i, y in enumerate(Y) if y < c]
lines += [(y+j*G, i) for j in range(m) for i, y in enumerate(Y) if c <= y < c+G]
lines += [(y+m*G, i) for i, y in enumerate(Y) if y >= c]
k, h = len(cells), len(lines)
assert all(p+q == N+m*G for p, q in zip(knots, knots[::-1])) and all(p[0]+q[0] == N+m*G for p, q in zip(lines, lines[::-1]))
half = cells[:(k+1)//2]
text = [f"{G} {N+m*G} {w['T']} {k} {h}", ' '.join(map(str, knots)), ' '.join(str(y) for y, _ in lines)]
text += [' '.join(str(A[p][q]) for q in half[i:]) for i, p in enumerate(half)]
text += [' '.join(str(B[i][q]) for q in half) for _, i in lines[:(h+1)//2]]
C, S, P = verify.totals(w)
print(f'side {float(Q(N, G)+m):.4f}, total weight by the formula {float(C+2*m*S+m*m*P):.6f}', flush=True)
with tempfile.TemporaryDirectory() as tmp:
    exe, f = Path(tmp)/'check', Path(tmp)/'w.txt'
    subprocess.run(['g++', '-O3', '-std=c++17', '-pthread', '-Wno-psabi', str(ROOT/'src/check.cpp'), '-o', str(exe)], check=True)
    f.write_text('\n'.join(text)+'\n')
    subprocess.run([str(exe), str(f)], check=True)
