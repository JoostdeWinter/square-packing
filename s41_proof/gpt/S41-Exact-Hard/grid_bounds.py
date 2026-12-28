"""Verify exact constants used in AUDIT.md for this grid."""
from fractions import Fraction
from pathlib import Path

Q, K, M = 4096, 192, 4
data = (Path(__file__).parent / 'grid_192_48.h').read_text()
cuts = [int(x) for x in data.split('={')[1].split('}')[0].split(',')]
if len(cuts) != K + 1 or cuts[0] or cuts[-1] != Q:
    raise ValueError('grid dimensions')
if not all(0 < b-a <= 33 for a,b in zip(cuts,cuts[1:])):
    raise ValueError('cut order or step')

# The next quarter restarts the integer direction scale at Q^2.
rays = [(Q*Q-c*c, 2*Q*c) for c in cuts[:-1]] + [(0,Q*Q)]

def det(u,v):
    return u[0]*v[1]-u[1]*v[0]

for q in range(0,K,M):
    lo,hi = rays[q],rays[q+M]
    coefficients = [(Fraction(det(r,hi),det(lo,hi)), Fraction(det(lo,r),det(lo,hi)))
                    for r in rays[q:q+M+1]]
    for i,(a,b) in enumerate(coefficients):
        if not (a >= 0 and b >= 0 and Fraction(99,100) <= a+b <= Fraction(7,4)):
            raise ValueError(('interpolation',q,i))
        for c,d in coefficients[i+1:]:
            delta = a*d-b*c
            if not (delta >= Fraction(23,100) and max(a+c,b+d) <= Fraction(99,10)*delta):
                raise ValueError(('extrapolation',q,i))
print('PASS. Rational interpolation and extrapolation bounds for 48 coarse intervals.')
