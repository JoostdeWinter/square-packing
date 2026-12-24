"""Second check of the seven lower bounds, written separately from the programs in ../strip.
Needs Python 3.10 or later and gcc. Usage: python3 -B second_check/run.py [--tiles 20000] [--seed 1]"""
import argparse, ast, hashlib, subprocess, sys, tempfile
from fractions import Fraction as F
from pathlib import Path

base = Path(__file__).resolve().parents[1]
table = base / 'certificates/cover_c8.txt'
D = 2 ** 32
sigma = F(4950281786640, 618475290624)
R0 = F(3646939895, 1073741824)
rho = F(82, 100)
earlier = {775: '27.928206996', 832: '28.9340142', 891: '29.9385699', 951: '30.918025906', 952: '30.9424512', 1014: '31.918333', 1015: '31.945913'}


def read_table():
    """cell[a, b][x][y] is the area weight and line[a, b][y] the weight of the line x = a beside row b."""
    raw = table.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == '53ee92fa5f79652052f2798d2f90ecc67f8d60701cf9f74be3d6655220ee8ff7'
    w = raw.decode().split()
    assert w[:4] == ['COVER', '12', '12', str(D)]
    pos, cell, line = 4, {}, {}
    for a in range(13):
        for b in range(a + 1):
            assert w[pos:pos + 3] == ['B', str(a), str(b)]
            v = list(map(int, w[pos + 3:pos + 171]))
            pos += 171
            assert min(v) >= 0
            block = [v[12 * x:12 * x + 12] for x in range(12)]
            cell[a, b], cell[b, a] = block, [list(r) for r in zip(*block)]
            line[a, b], line[b, a] = v[144:156], v[156:168]
    assert pos == len(w)
    return cell, line


def board_weight(k, cell, line):
    kind = [min(i, k - 1 - i, 12) for i in range(k)]
    area = sum(sum(map(sum, cell[a, b])) for a in kind for b in kind)
    lines = sum(sum(line[min(x, k - x, 12), b]) for x in range(1, k) for b in kind)
    return F(area, 144 * D) + F(2 * lines, 12 * D)


def criterion(k, j, w, d, beta, e, I):
    """Conditions (1), the margin in (2) and the side k - eM."""
    b = e * beta
    lam = 1 - b - e
    W = k - 24 - 2 * rho - w
    T = W + beta * (k - 24 - 4 * d)
    M = W + beta * k
    S = k - 24 + 2 * R0
    G = k - 24 - 2 * rho + F(105, 100) + 2 * d
    ok = 0 < d <= F(3, 4) and e > 0 and lam >= F(95, 100) and 2 * (d * lam) ** 2 > 1 and 1 <= w <= F(k - 24) / 2 - rho and w * beta * lam > F(108, 10000)
    eps = 3 * e / (16 * w * w * lam) + e * (1 + beta) / (4 * w * lam)
    E = 2 * I / (lam - e) * (W - e * (W - w / 3) + 1 / (4 * w * lam) + G * eps)
    return ok, sigma + 2 * e * (T * S - E) - (e * T) ** 2 - 8 - j, k - e * M


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--tiles', type=int, default=20000)
    p.add_argument('--seed', type=int, default=1)
    opt = p.parse_args()
    cell, line = read_table()
    for k in range(28, 33):
        assert k * k - board_weight(k, cell, line) == sigma
    print('Weight of the whole board: k^2 - %.9f for k = 28 to 32, as in the note.' % float(sigma))
    assert all(x == D for r in cell[12, 12] for x in r) and not any(line[12, 12])
    m = [min(cell[12, b][x][y] for x in range(12)) for b in range(12) for y in range(12)]
    l = [min(line[b, 12]) for b in range(12)]
    assert l[0] == 0 and F(sum(m), 12 * D) + F(sum(l), D) == R0
    print('Weight of the strip along a wall: %.9f per unit length, as in the note.' % float(R0))
    text = (base / 'strip/turn.py').read_text()
    text = text[text.index('prices=[') + 7:]
    cost = ast.literal_eval(text[:text.index(']') + 1])
    assert len(cost) == 208
    near = [[cost[j] for j in range(max(8, i - 12), min(204, i + 13))] for i in range(216)]
    I = F(sum(max(r) for r in near if r), 16000)
    assert I == F(1867, 4000)
    rows = [r.split() for r in (base / 'strip/cases.tsv').read_text().splitlines()[1:] if r.strip()]
    for r in rows:
        k, j, side = int(r[0]), int(r[1]), F(r[6])
        n = k * k - 8 - j
        ok, margin, reached = criterion(k, j, *map(F, r[2:6]), I)
        assert ok and margin > 0 and reached > side > F(earlier[n])
        print('s(%d) > %s, margin %.6f, gain %.6f' % (n, r[6], float(margin), float(side - F(earlier[n]))))
    count = 0
    for k0, A, r, w, beta, cap in ((30, F(1910, 100), 6, F(2), F(57, 10000), 20), (32, F(1869, 100), 5, F(3), F(38, 10000), 19)):
        for k in range(k0, 400):
            for j in range(1, (k - cap) // r + 1):
                e = F(j) / (2 * (k - A) * (k - 24 - 2 * rho - w + beta * k))
                ok, margin, reached = criterion(k, j, w, F(74, 100), beta, e, I)
                assert ok and margin > 0 and reached == k - F(j) / (2 * (k - A))
                count += 1
    print('General bounds: %d pairs (k, j) with k < 400 pass in exact fractions.' % count, flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / 'strip.txt').write_text(' '.join(repr(x / D) for x in m + l) + '\n' + ' '.join(map(str, cost)) + '\n')
        (tmp / 'cases.txt').write_text(''.join(' '.join(r[:6]) + '\n' for r in rows))
        for name, args in (('turning', []), ('tiles', [str(tmp / 'cases.txt'), str(opt.tiles), str(opt.seed)])):
            subprocess.run(['gcc', '-O2', '-std=gnu11', str(base / 'second_check' / (name + '.c')), '-o', str(tmp / name), '-lm'], check=True)
            if subprocess.run([str(tmp / name), str(tmp / 'strip.txt')] + args).returncode:
                sys.exit('FAILED in ' + name)
    print('PASS')


if __name__ == '__main__':
    main()
