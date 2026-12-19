"""Exact area proof inputs for unit square packing. Python 3.10+ standard library."""
from fractions import Fraction as Q
from math import ceil, floor

G = 2**30
M = 2**48


def require(ok, message):
    if not ok:
        raise ValueError(message)


def grid(data):
    """Expand a symmetric tensor product and integrate over the whole board."""
    header, edges, values = data.splitlines()
    n, V, N, S, D = map(int, header.split())
    z = list(map(int, edges.split()))
    c = list(map(int, values.split()))
    require(1 <= n <= 1024 and 0 < V < 33*S and S > 0 and D > 0, 'bad grid header')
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


def geometry(rows):
    """Inner cells and density are rounded down in area and value. Outer cells enclose."""
    lines = [str(len(rows))]
    for (x,y,X,Y),mass in rows:
        inside = ceil(x*G),ceil(y*G),floor(X*G),floor(Y*G)
        outside = floor(x*G),floor(y*G),ceil(X*G),ceil(Y*G)
        density = floor((2**32)*mass/((X-x)*(Y-y)))
        require(0 <= min(outside) and max(outside) < 19*G, 'cell outside range')
        require(inside[0] < inside[2] and inside[1] < inside[3], 'empty inner cell')
        require(0 < density < 2**63 and 0 < mass < 4, 'cell weight')
        a,b,c,d = outside
        require(2*(c-a)*(d-b)*density < 2**126, 'area product')
        lines.append(' '.join(map(str, (*inside,*outside,density,floor(mass*M)))))
    return '\n'.join(lines)+'\n'
