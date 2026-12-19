"""Exact integer implementation of area.geometry(area.grid(data)[3]).

All grid coordinates have denominator S, all densities denominator D.
Nothing depends on floating point. See selftest.py for the equivalence test.
"""
from fractions import Fraction
from area import G, M, require


def prepare(data):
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
    # The triangular array lists each orbit once. Reflections merge the two
    # widths, with a single central strip when N is odd. Transpose if i != j.
    widths = [z[i+1]-z[i] for i in range(N)]
    combined = [widths[i]*(1 if i==N-1-i else 2) for i in range(h)]
    den = D*S*S
    total = sum(c[j*(j+1)//2+i]*combined[i]*combined[j]*(1 if i==j else 2)
                for j in range(h) for i in range(j+1))

    down = [(x*G)//S for x in z]
    up = [(x*G+S-1)//S for x in z]
    ids = [(i,min(i,N-1-i)) for i in range(N) if 4*z[i] <= 2*V+3*S]
    lines = []
    for i, a in ids:
        for j, b in ids:
            p, q = (a,b) if a<=b else (b,a)
            value = c[q*(q+1)//2+p]
            if not value:
                continue
            mass = value*widths[i]*widths[j]
            density = (value << 32)//D
            x, y, X, Y = up[i], up[j], down[i+1], down[j+1]
            u, v, U, V1 = down[i], down[j], up[i+1], up[j+1]
            require(0 <= min(u,v) and max(U,V1)<19*G, 'cell outside range')
            require(x < X and y < Y, 'empty inner cell')
            require(0 < density < 2**63 and 0 < mass < 4*den, 'cell weight')
            require(2*(U-u)*(V1-v)*density < 2**126, 'area product')
            lines.append(f'{x} {y} {X} {Y} {u} {v} {U} {V1} {density} {mass*M//den}')
    body = str(len(lines)) + '\n' + '\n'.join(lines) + '\n'
    return n, Fraction(V,S), Fraction(total,den), body

