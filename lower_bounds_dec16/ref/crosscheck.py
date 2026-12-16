"""Re-integrate the six periodic constructions directly on the common refinement.
This does not call check.py, form mass polynomials, or recheck angular coverage.
"""
from pathlib import Path
from fractions import Fraction
from decimal import Decimal,getcontext
getcontext().prec=60
import csv
if not __debug__: raise SystemExit('Run with assertions enabled')
base=Path(__file__).parent
H=10**8
U=10**10
# n, side in units of 10^-8, left breakpoint index, right breakpoint index
jobs=[
 (151,1250018927,16,28), (177,1350002244,16,28),
 (205,1450002168,48,60), (235,1550002131,56,68),
 (267,1650359784,81,104), (301,1750336782,81,104)]
for n,length,lo,hi in jobs:
    m,h,beta=(8,42,7000000) if n<267 else (16,116,5600000)
    width=H//m
    old=length//H*H+H//2
    delta=length-old
    N=old//width
    A=lo*width+delta
    B=hi*width
    assert 0<delta<=A<B<=old and (B-A)**2>2*H*H
    nums=[list(map(int,l.split())) for l in (base/'upstream'/'data'/f'field{m}.txt').read_text().splitlines()]
    # Build the whole density by placing the four corners, four periodic walls
    # and the unit center separately, then taking the union of supplement cells.
    a=[[1*U for _ in range(N)] for _ in range(N)]
    supplement=set()
    for X in (list(range(N)),list(reversed(range(N)))):
        for Y in (list(range(N)),list(reversed(range(N)))):
            for i in range(h):
                for j in range(h):
                    a[X[i]][Y[j]]=nums[i][j]
            for i in range(N):
                if i>h and (i-h)**2>2*m*m: break
                for j in range(N):
                    if j>h and (j-h)**2>2*m*m:break
                    if i+j>2*h and (i+j-2*h)**2>5*m*m:break
                    supplement.add((X[i],Y[j]))
    for i in range(h):
        for j in range(h,N-h):
            v=nums[h+i][(j-h)%m]
            a[i][j]=a[N-1-i][j]=a[j][i]=a[j][N-1-i]=v
    for i,j in supplement: a[i][j]+=beta
    coords=sorted({i*width+d for i in range(N+1) for d in (0,delta)})
    pieces=[]
    for l,r in zip(coords,coords[1:]):
        z=l+r
        choices=[]
        if z<2*B:choices.append(z//(2*width))
        if z>2*A:choices.append((z-2*delta)//(2*width))
        assert choices and 0<=min(choices)<=max(choices)<N
        pieces.append((r-l,choices))
    assert sum(w for w,_ in pieces)==length
    mass=sum(wx*wy*max(a[i][j] for i in I for j in J) for wx,I in pieces for wy,J in pieces)
    assert mass<n*H**2*U
    val=Decimal(mass)/Decimal(H**2*U)
    print(f'PASS {n} direct partition mass {val}')
    with (base/'bounds.csv').open() as f:
        row=next(row for row in csv.DictReader(f) if int(row['n'])==n)
        assert Fraction(row['side'])==Fraction(length,H)
