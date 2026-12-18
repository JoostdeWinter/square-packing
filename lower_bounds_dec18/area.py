"""Exact area proof inputs for unit square packing. Python 3.10+ standard library."""
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from math import ceil, floor
from pathlib import Path
import gzip
import json
import subprocess

G = 2**30
M = 2**48
SCALE = 10**7
ROOT = Path(__file__).resolve().parent


def require(ok, message):
    if not ok:
        raise ValueError(message)


def grid(data):
    """Expand a symmetric tensor product and integrate over the whole board."""
    header, edges, values = data.splitlines()
    n, V, N, S, D = map(int, header.split())
    z = list(map(int, edges.split()))
    c = list(map(int, values.split()))
    require(1 <= n < 325 and 0 < V < 18*S and S > 0 and D > 0, 'bad grid header')
    require(0 < N <= 400 and len(z) == N+1 and z[0] == 0 and z[-1] == V, 'invalid endpoints')
    require(all(a < b for a,b in zip(z,z[1:])), 'unordered cuts')
    require(all(a+b == V for a,b in zip(z,reversed(z))), 'asymmetric cuts')
    h = (N+1)//2
    require(len(c) == h*(h+1)//2 and min(c) >= 0, 'invalid densities')
    total, rows = 0, []
    # Each coordinate interval has a reflected partner, possibly itself.
    index = [min(i,N-1-i) for i in range(N)]
    q = [Q(t,S) for t in z]
    for i,a in enumerate(index):
        for j,b in enumerate(index):
            p,r = min(a,b),max(a,b)
            density = c[p+r*(r+1)//2]
            if not density:
                continue
            mass = density*(z[i+1]-z[i])*(z[j+1]-z[j])
            total += mass
            # Retain all cells reachable from the lower left quadrant.
            if 4*max(z[i],z[j]) <= 2*V+3*S:
                rows.append(((q[i],q[j],q[i+1],q[j+1]),Q(mass,S*S*D)))
    return n,Q(V,S),Q(total,S*S*D),rows


def rectangles(data):
    """A seed mass is distributed equally over eight images with multiplicity."""
    a = json.loads(gzip.decompress(data))
    n,F = a['n'],Q(a['L'])
    require(type(n) is int and 1 <= n < 325 and 1 < F <= 18 and not a['points'], 'bad frame')
    total = Q()
    rects = defaultdict(Q)
    for r in a['rectangles']:
        x,y,X,Y = map(Q,r['rectangle'])
        mass = Q(r['mass'])
        require(0 <= x < X <= F and 0 <= y < Y <= F and mass > 0, 'bad rectangle')
        total += mass
        for p,q,P,R in [(x,y,X,Y),(y,x,Y,X)]:
            for i,k in ((p,P),(F-P,F-p)):
                for j,l in ((q,R),(F-R,F-q)):
                    rects[i,j,k,l] += mass/8
    require(sum(rects.values()) == total, 'orbit total')
    rows = [(r,m) for r,m in rects.items() if 4*max(r[:2]) <= 2*F+3]
    return n,F,total,rows


def geometry(rows):
    """Inner cells and density are rounded down in area and value. Outer cells enclose."""
    lines = [str(len(rows))]
    for (x,y,X,Y),mass in rows:
        inside = ceil(x*G),ceil(y*G),floor(X*G),floor(Y*G)
        outside = floor(x*G),floor(y*G),ceil(X*G),ceil(Y*G)
        density = floor((2**32)*mass/((X-x)*(Y-y)))
        require(0 <= min(outside) and max(outside) < 12*G, 'cell outside range')
        require(inside[0] < inside[2] and inside[1] < inside[3], 'empty inner cell')
        require(0 < density < 2**63 and 0 < mass < 4, 'cell weight')
        a,b,c,d = outside
        require(2*(c-a)*(d-b)*density < 2**126, 'area product')
        lines.append(' '.join(map(str, (*inside,*outside,density,floor(mass*M)))))
    return '\n'.join(lines)+'\n'


def prepare(row, path=None):
    kind = row['kind']
    require(kind in ('grid','rectangles'), 'unknown area input')
    if path is None:
        suffix = '.txt' if kind == 'grid' else '.json.gz'
        path = ROOT/'witnesses'/(row['id']+suffix)
    data = path.read_bytes()
    require(sha256(data).hexdigest() == row['sha256'], 'wrong witness digest')
    n,F,total,rows = (grid if kind == 'grid' else rectangles)(data)
    L = Q(row['side'])
    require(0 < total < n and total == Q(row['mass']), 'mass is not below the budget')
    require(n == int(row['n']) and F == Q(row['frame']), 'wrong count or frame')
    require(2 <= L <= F <= 18 and F-L <= Q(1,2), 'unsupported concentric shift')
    require(kind != 'grid' or F == L, 'unexpected grid shift')
    levels = row['depths']
    require(len(levels) == 84 and set(levels) <= set('12345678'), 'depth schedule')
    # In frame coordinates the least possible center is h(angle)+(F-L)/2.
    shift = floor(G*SCALE*(F-L)/2)
    top = ceil(G*F/2)
    return f'{shift} {top} {levels}\n'+geometry(rows)


def run(binary, inputs):
    p = subprocess.run([str(binary)], input=inputs, text=True, capture_output=True)
    require(p.returncode == 0, f'geometry did not pass ({p.returncode}) '+p.stderr[-600:])
    lines = p.stdout.splitlines()
    require(len(lines) == 85 and lines[-1]=='PASS 84', 'incomplete coverage')
    proof = []
    for j,line in enumerate(lines[:-1]):
        k,nodes,leaves,least,splits,depth = map(int,line.split())
        require(k == j and nodes >= leaves > 0 and least >= M, 'bad root result')
        proof.append((k,nodes,leaves,least,splits,depth))
    return proof
