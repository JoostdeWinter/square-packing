"""Verify the directional charges on each shortened board with Python 3.10+ and C++17."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
G = 10**9
# Each record specifies a reference side and a shortening in units of 1/G.
CASES = {75: (9, 13000000), 114: (11, 49900000)}
KNOTS = (-20, -7, -2, 0, 2, 7)
NORMALS = [(20,z) for z in KNOTS] + [(-z,20) for z in KNOTS]
if not __debug__:
    raise SystemExit('Use Python with assertions enabled.')


def rows(path):
    print(path.name, 'SHA256', hashlib.sha256(path.read_bytes()).hexdigest(), flush=True)
    return [list(map(int, line.split())) for line in path.read_text().splitlines()]


def image(selector, trans, sx, sy, N):
    """Projection after transposition and the two optional reflections."""
    table = dict(zip(NORMALS,selector))
    table.update({(-a,-b):-v for (a,b),v in zip(NORMALS,selector)})
    values = []
    for a,b in NORMALS:
        translation = N//20*(sx*a+sy*b)
        if sx:
            a = -a
        if sy:
            b = -b
        if trans:
            a,b = b,a
        values.append(translation+table[a,b])
    return tuple(values)


def account(count):
    side,shortening = CASES[count]
    assert G//128 <= shortening <= G//12 and shortening%40==0
    N = side*G-shortening
    print('Squares',count,'lower bound',f'{N//G}.{N%G:09d}',flush=True)
    S = 10*side
    x = [i*(G//10)-shortening*(0 if 2*i<S else 1 if 2*i==S else 2)//2
         for i in range(S+1)]
    assert x[0]==0 and x[-1]==N and all(a+b==N for a,b in zip(x,x[::-1]))
    widths = [b-a for a,b in zip(x,x[1:])]
    assert min(widths)>0
    cuts = {G//2,N//2}
    cuts.update(u+d for u in x for d in (-G//2,G//2) if G//2<=u+d<=N//2)
    divisor = 128 if shortening>=G//64 else 256
    assert all(divisor*(b-a)>=G for a,b in zip(sorted(cuts), sorted(cuts)[1:]))
    roots = 7*(len(cuts)-1)**2
    folder = ROOT/str(count)
    lines = rows(folder/'lines.txt')
    assert len(lines)==S+1 and lines==lines[::-1]
    assert all(len(v)==S and v==v[::-1] and 0<=min(v)<=max(v)<=G for v in lines)
    L = 2*sum((a*10*w+G-1)//G for row in lines for a,w in zip(row,widths))
    size,*selectors = rows(folder/'selectors.txt')
    assert size == [len(selectors)] and len(selectors)<=15000
    for w,*q in selectors:
        assert 0<=w<=G and len(q)==12 and max(map(abs,q))<=22*G
        for a in (0,1):
            for b in (0,1):
                for c in (0,1):
                    r = image(q,a,b,c,N)
                    assert max(map(abs,r))<=22*G
                    assert image(r,a,c if a else b,b if a else c,N)==tuple(q)
    Q = 8*sum(row[0] for row in selectors)
    heading,*points = rows(folder/'points.txt')
    n,T = heading
    assert n==len(points)<=10000 and 9*G//10<=T<=11*G//10
    assert all(0<=x<=y<=N//2 and 0<=w<=G for x,y,w in points)
    P = 8*sum(row[2] for row in points)
    margin = count*T-L-Q-P
    print('Line cost bound',L,'selector cost',Q,'point cost',P,'total',L+Q+P,flush=True)
    print('Threshold',T,'strict margin',margin,flush=True)
    assert margin>0
    return L,Q,P,T,margin,roots


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('count',nargs='?',type=int,choices=CASES)
    p.add_argument('--quick', action='store_true', help='check charge accounting only')
    p.add_argument('--sanitize', action='store_true', help='add undefined-behavior sanitizer')
    a = p.parse_args()
    for count in ([a.count] if a.count else CASES):
        L,Q,P,T,m,roots = account(count)
        if a.quick:
            print('PASS accounting only. A full replay is needed for pose coverage.')
            continue
        with tempfile.TemporaryDirectory() as work:
            binary = Path(work)/'check'
            side,shortening = CASES[count]
            folder = ROOT/str(count)
            cmd = [os.environ.get('CXX','c++'),'-std=c++17','-O3',
                   f'-DBOARD={side}',f'-DSHORTEN={shortening}',f'-DTILES={count}']
            if a.sanitize:
                cmd.extend(['-D_GLIBCXX_ASSERTIONS','-fsanitize=undefined','-fno-sanitize-recover=all'])
            subprocess.run([*cmd,ROOT/'cover.cpp','-o',binary],check=True)
            r = subprocess.run([binary,folder/'lines.txt',folder/'selectors.txt',folder/'points.txt'],
                               text=True,stdout=subprocess.PIPE,check=True)
            line,result = r.stdout.splitlines()
            assert line==f'Lines {L} selectors {Q} points {P} threshold {T}'
            assert result.startswith(f'PASS {count} margin {m} roots {roots} nodes ')
            print(result,flush=True)


if __name__=='__main__':
    main()
