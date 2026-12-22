"""Rational endpoint checks for the numerical estimates in ProofNinth.md."""
from fractions import Fraction as F

def check(ok):
    if not ok:
        raise ArithmeticError('failed rational comparison')

t=F(1,9)
h=1+t*t/2   # upper bound on sqrt(1+t*t)
half=F(1,2)
w=F('.469')
cap=F('.525')
inner=F('.473')
start=F('.467')

# Section 1. The cubic price and the three span bounds.
check(half-(1+t)*t/4>w)
check(2/(1+t*t)-half>F('1.475'))
check(half-2*F('1.475')*t>0)
check(t/2-F('1.475')*t*t<F('.05'))
d=t+t*t/2-F('1.475')*t**3
check(d==F(3361,29160)<F('.1153'))
check(5*d-w*t<cap and 5*d-2*w*t<inner and F('4.5')*d-w*t<start)
check(5*d<F('.577') and 2*F('.577')**2<1 and F('.577')+F('1.577')*t<1)
check(2*(1-t)/(2+t*t)+t/(4+t*t)>F('.910'))
check(half+t/4<F('.528') and 1/(1+h)>F('.498'))
check(1>F('.993')**2*(1+t*t))
# Section 2. Per-unit saving and endpoints.
saving=((1-t)/h+(1-2*t-t*t)/(1+t*t))/(2*(1+t*t))
check(saving>F('.809'))
check(F('.809')-cap==F('.284')>F('.525')*t)
check(t*t/4<F('.004'))
check(half-inner-F('.004')==F('.023'))
check(w>F('.023')+t/4)
check(half-start-(F('.525')-F('.249'))*t>F('.002'))
check(start+(F('.525')-w)*t+t*t/4<F('.477'))
# Sections 3 and 4. Diagonals, virtual wall and transport.
check(1-6*d>F('2.050')*t)
check((half+2*F('.529'))*t<F('.174'))
check(2*t*F('.528')<F('.12'))
check(F('.993')-cap-F('.528')*t>F('.40')>t+F('.12'))
check(half>t*cap+(t+t*t/2)/2+F('.12')*t)
check(t/4<F('.028') and F('.01')>F('.028')*t)
# Sections 5 and 6. Potential and charges.
check((1-t)/(2*h**3)>F('.43'))
check(F(5,6)-F('.43')<F('.455'))
check((1-t)/(2*h)>F('.44'))
check(2*w-F('.528')*t>F(5,6))
check((half-F('.455'))+(half-w)==F('.076'))
check(half-F('.455')+F(1,6)<F('.212'))
check(F('.498')-t/2>F('.442'))
check(F('.993')-half>F('.49'))
check(F('.809')-t/2>F('.753')>cap)
check(F('.753')-cap==F('.228') and F('.753')<F(5,6))
print('PASS rational estimates for slope 1/9')
