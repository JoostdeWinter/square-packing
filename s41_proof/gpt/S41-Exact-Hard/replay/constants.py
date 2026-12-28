"""Small rational checks for the interval tree verifier."""
from fractions import Fraction as Q
from math import factorial
def atan(t):
    s=sum((-1)**i*t**(2*i+1)/(2*i+1) for i in range(20))
    return s,s+t**41/41
a,b=atan(Q(1,5))
c,d=atan(Q(1,239))
if not (Q(1.5707963267948965)<8*a-2*d<8*b-2*c<Q(1.5707963267948968)):
    raise ValueError('pi/2')
if not (Q(.415)**41/41<Q(1e-16) and Q(.8)**21/factorial(21)<Q(1e-20)):
    raise ValueError('remainder')
print('PASS quarter turn and Taylor remainders')
