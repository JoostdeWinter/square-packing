"""Check the 94-square directional certificate with Python 3.10+ and C++17."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
G = 10**9
N = 10*G
KNOTS = (-20, -7, -2, 0, 2, 7)
NORMALS = [(20,z) for z in KNOTS] + [(-z,20) for z in KNOTS]
if not __debug__:
    raise SystemExit('Use Python with assertions enabled.')


def rows(filename):
    p = ROOT/filename
    digest = hashlib.sha256(p.read_bytes()).hexdigest()
    print(filename, 'SHA256', digest, flush=True)
    return [list(map(int, line.split())) for line in p.read_text().splitlines()]


def image(selector, trans, sx, sy):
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


def account():
    lines = rows("lines.txt")
    assert len(lines)==101 and lines==lines[::-1]
    assert all(len(v)==100 and v==v[::-1] and 0<=min(v)<=max(v)<=G for v in lines)
    L = 2*sum(map(sum,lines))
    size,*selectors = rows("selectors.txt")
    assert size == [len(selectors)] and len(selectors)<=15000
    for w,*q in selectors:
        assert 0<=w<=G and len(q)==12 and max(map(abs,q))<=22*G
        for a in (0,1):
            for b in (0,1):
                for c in (0,1):
                    r = image(q,a,b,c)
                    assert max(map(abs,r))<=22*G
                    # Apply the inverse isometry.
                    assert image(r,a,c if a else b,b if a else c)==tuple(q)
    S = 8*sum(row[0] for row in selectors)
    heading,*points = rows("points.txt")
    n,T = heading
    assert n==len(points)<=10000 and 9*G//10<=T<=11*G//10
    assert all(0<=x<=y<=100 and 0<=w<=G for x,y,w in points)
    P = 8*sum(row[2] for row in points)
    margin = 94*T-L-S-P
    print('Line mass',L,'selector mass',S,'point mass',P,'total',L+S+P,flush=True)
    print('Threshold',T,'strict margin',margin,flush=True)
    assert margin>0
    return L,S,P,T,margin


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--quick', action='store_true', help='check charge accounting only')
    p.add_argument('--sanitize', action='store_true', help='add undefined-behavior sanitizer')
    a = p.parse_args()
    L,S,P,T,m = account()
    if a.quick:
        print('PASS accounting only. A full replay is needed for pose coverage.')
        return
    with tempfile.TemporaryDirectory() as work:
        binary = Path(work)/'check94'
        cmd = [os.environ.get('CXX','c++'),'-std=c++17','-O3']
        if a.sanitize:
            cmd.extend(['-D_GLIBCXX_ASSERTIONS','-fsanitize=undefined','-fno-sanitize-recover=all'])
        subprocess.run([*cmd,ROOT/'cover.cpp','-o',binary],check=True)
        r = subprocess.run([binary,ROOT/'lines.txt',ROOT/'selectors.txt',ROOT/'points.txt'],
                           text=True,stdout=subprocess.PIPE,check=True)
        line,result = r.stdout.splitlines()
        assert line==f'Lines {L} selectors {S} points {P} threshold {T}'
        assert result.startswith(f'PASS 94 margin {m} roots 10125 nodes ')
        print(result,flush=True)


if __name__=='__main__':
    main()
