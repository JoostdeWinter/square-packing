"""Exact accounting and replay for the charge certificates. No solver required."""
import hashlib
import subprocess
from fractions import Fraction
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PARTS = ('lines.txt', 'selectors.txt', 'points.txt')


def require(ok, message):
    if not ok:
        raise ValueError(message)


def paths(n):
    return [ROOT / 'charges' / str(n) / name for name in PARTS]


def check_data(row):
    """Use arbitrary-precision integers. Compute cost before any C++ is run."""
    n = int(row['n'])
    k, r = int(row['board']), int(row['resolution'])
    g = 10**9 if r <= 10 else 997920000
    require(8 <= k <= 18 and 8 <= r <= 20 and r % 2 == g % r == 0, 'scale')
    cut = int(row['shorten'])
    require(0 <= cut <= g//12 and cut % 40 == 0, 'shortening')
    side = k * g - cut
    require(Fraction(side,g) == Fraction(row['side']), 'side')
    m = k * r
    x = [i*(g//r) - (0 if i < m//2 else cut//2 if i == m//2 else cut)
         for i in range(m+1)]
    dx = [b-a for a,b in zip(x,x[1:])]
    require(min(dx)>0 and x[0]==0 and x[-1]==side and dx==dx[::-1], 'cuts')
    parts = [p.read_bytes() for p in paths(n)]
    for name, blob in zip(PARTS,parts):
        key = name.split('.')[0] + '_sha256'
        require(hashlib.sha256(blob).hexdigest()==row[key], 'digest '+name)
    lines, selectors, points = [
        [list(map(int, line.split())) for line in part.splitlines()] for part in parts]
    require(len(lines)==m+1 and lines==lines[::-1], 'line rows')
    a = 0
    for v in lines:
        require(len(v)==m and v==v[::-1] and 0<=min(v)<=max(v)<=g, 'line columns')
        a += 2*sum((w*r*d + g-1)//g for w,d in zip(v,dx))
    require(selectors[0]==[len(selectors)-1] and len(selectors)<=15001, 'selectors')
    b = 0
    for w,*z in selectors[1:]:
        require(0<=w<=g and len(z)==12 and max(map(abs,z))<=40*g, 'selector')
        b += 8*w
    p,t = points[0]
    require(0<=p<=10000 and p+1==len(points) and 9*g<=10*t<=11*g, 'point header')
    c = 0
    for u,v,w in points[1:]:
        require(0<=u<=v<=side//2 and 0<=w<=g, 'point')
        c += 8*w
    margin = n*t-a-b-c
    require(margin>0, 'no surplus')
    for key, value in zip(('scale','line_cost','selector_cost','point_cost','threshold','margin'),
                          (g,a,b,c,t,margin)):
        require(int(row[key])==value, key)
    cuts = {g//2, side//2}
    for y in x:
        for j in (y-g//2, y+g//2):
            if g//2 <= j <= side//2:
                cuts.add(j)
    return (a,b,c,t,margin,len(cuts)-1)


def build(row, exe, compiler, sanitizer=False, cross=False):
    source = 'replay.cpp' if cross else 'charges.cpp'
    args = [compiler,'-std=c++17','-O3', '-DBOARD='+row['board'], '-DTILES='+row['n'],
            '-DRESOLUTION='+row['resolution'], '-DSHORTEN='+row['shorten']]
    if sanitizer:
        args += ['-fsanitize=undefined', '-fno-sanitize-recover=all']
    subprocess.run(args + [str(ROOT/'src'/source), '-o', str(exe)],check=True)


def run(row, exe, jobs=1, cross=False):
    n = int(row['n'])
    a,b,c,t,margin,width = check_data(row)
    cross_width = 32 if int(row["resolution"]) <= 12 else 24 if int(row["resolution"]) < 20 else 16
    data = paths(n)
    if cross:
        require(b==c==int(row['shorten'])==0 and n==int(row['board'])**2-7,
                'cross only supports the line-only integer boards')
        data = [data[0], data[2]]
    def worker(i):
        proc = subprocess.run([str(exe),*map(str,data),str(i),str(jobs)],
                              capture_output=True,text=True)
        require(proc.returncode==0, 'cover failed '+proc.stderr[-500:])
        result = proc.stdout.splitlines()
        if cross:
            tag, *x = result[0].split()
            j, roots, visits, leaves, empty, depth, cost, diff = map(int,x)
            require(len(result)==1 and tag=='PASS' and j==i and cost==a and diff==margin,
                    'cross accounting')
            require(roots==cross_width*len(range(i,width**2,jobs)) and 0<=depth<=54 and
                    2*(leaves+empty)==roots+visits, 'cross coverage')
            return roots,visits,depth
        require(len(result)==2 and result[0]==f'Lines {a} selectors {b} points {c} threshold {t}',
                'charge accounting')
        prefix = f'PASS {n} part {i} of {jobs} margin {margin} roots '
        require(result[1].startswith(prefix), 'partition identity')
        s = result[1][len(prefix):].split()
        require(s[1::2]==['nodes','depth','CPU'], 'log format')
        roots,visits,depth=map(int,s[:5:2])
        require(roots==len(range(i,7*width**2,jobs)) and 0<=depth<=51, 'coverage')
        return roots,visits,depth

    require(1<=jobs<=64, 'partitions')
    with ThreadPoolExecutor(jobs) as pool:
        parts = list(pool.map(worker, range(jobs)))
    roots,visits,depth = zip(*parts)
    require(sum(roots)==(cross_width if cross else 7)*width**2, 'missing partition')
    return dict(roots=sum(roots),nodes=sum(visits),depth=max(depth),margin=margin)
