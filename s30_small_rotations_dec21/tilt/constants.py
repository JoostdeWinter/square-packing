#!/usr/bin/env python3
"""Check the numerical inequalities in Tilt.md with rational arithmetic.

The endpoint tests below use the monotonicity arguments in the proof.
All decimal literals passed to Fraction are strings, so no binary
floating-point numbers enter the comparisons.
"""
from fractions import Fraction as Q


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


T = Q(1, 12)
G = Q(1, 8)  # g/T^2
D = Q('1.032')  # upper bound on d(t)/t
W = Q('.477')   # lower bound on w(t)/t

# Section 1. For h = sqrt(1+t^2), use 1 <= h <= 1+T^2/2.
h = 1 + T*T/2
check(1/(h*(1+h)) > 2*T, "lower chord deficit")
check(2/(1+T*T) > Q('1.98'), "cubic coefficient of d")
check((1+T)/4 < Q('.271'), "quadratic coefficient of w")
check(Q('.5')-2*Q('1.48')*T > 0, "upper polynomial for d(t)/t increases")
check(1+T/2-Q('1.48')*T*T < D, "d(t) <= 1.032t")
check(Q('.5')-Q('.271')*T > W, "w(t) >= 0.477t")
check(1-T > T/2, "positive derivative of d(t)/2-w(t) for t>0")
check(D*T <= Q('.086') and (4*D-W)*T < Q('.305'), "track bounds")
check(5*D*T <= Q('.43') < 1-D*T, "common overlap within a group")

# Sections 2 and 3. Coordinate bounds and separation.
check(2*Q('.43')**2 < 1, "at most one centre per cell")
check(1/(4+T*T) > Q('.249'), "coefficient in the width estimate")
check(1-Q('.751')*T-T*T/2 > Q('.93'), "width estimate")
check(Q('.43')+Q('1.43')*T < 1, "no transverse separation on a row")
check(1-6*D*T > T, "forward signs, including diagonals")
check(Q('.465')-Q('.43') == Q('.035') > T/4, "offset bound (2)")
check(Q('1.305')-Q('.465') == Q('.84'), "marked-coordinate bound (4)")

# Section 4. Lost slope variation and the credit in (5).
check((1-2*T-T*T)/(1+T*T)**2 > Q('.815'), "width saving")
check(1/(1+h) > Q('.499'), "quadratic coefficient in (6)")
credit = 2*Q('.499')
check(credit == Q('.998'), "level credit")


check(2*G == Q(1,4), "target drop")
check(5*D-2*W == Q('4.206') and (5*D-2*W)*T < Q('.351'), "interior width")
check(Q('.815')-Q('.351') == Q('.464'), "interior variation saving")
check(Q('.815')-Q('.43') == Q('.385'), "all-rank variation saving")
check(D/2 == Q('.516') and D/2-W == Q('.039'), "colour path")
check((5*D-W)*T < Q('.391'), "next tile")
check(Q('.391')-Q('.465')+T/2<0,"changing the separating slope")
check(T/2<Q('.042'),"one-tile part")
print("PASS rational bounds")
