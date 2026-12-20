"""Reproduce the candidate grids using rational arithmetic. No geometric claims here."""
from pathlib import Path
from fractions import Fraction as Q
from math import ceil
import csv
from area import grid,require

ROOT = Path(__file__).resolve().parent

def stretch(raw, target, reserve, bonus, flank):
    head, knots, values = raw.splitlines()
    n,V,N,S,D = map(int,head.split())
    z = list(map(int,knots.split()))
    f = list(map(int,values.split()))
    d = V % S
    new_side = Q(target)*S
    require(new_side.denominator==1 and new_side>V,'invalid target')
    u = int(new_side)%S
    require(0<d<u<S,'target crosses a unit')
    def edge(t):
        k,v = divmod(t,S)
        if v<=d:
            return k*S+round(Q(v*u,d))
        return (k+1)*S-round(Q((S-v)*(S-u),S-d))
    grid_edges = [edge(t) for t in z]
    def width(t,i):
        return t[i+1]-t[i]
    new_values=[]
    for j in range((N+1)//2):
        for i in range(j+1):
            area = width(grid_edges,j)*width(grid_edges,i)
            old_numerator = width(z,j)*width(z,i)*f[len(new_values)]
            v = int((n-Q(reserve))/n * Q(old_numerator,area))
            if i==j==13:
                v += ceil(Q(bonus)*D*S*S/area)
            if (i,j)==(4,13):
                v += ceil(Q(flank)*D*S*S/area)
            new_values.append(v)
    return (f'{n} {grid_edges[-1]} {N} {S} {D}\n'
        +' '.join(map(str,grid_edges))+'\n'
        +' '.join(map(str,new_values))+'\n')

def check(row):
    n=int(row['n'])
    source=(ROOT/f'seed/{n}.txt').read_text('ascii')
    m,L,_,_=grid(source)
    require(n==m and L==Q(row['public']),'seed record')
    rebuilt=stretch(source,row['side'],row['reserve'],row['bonus'],row['flank'])
    require(rebuilt==(ROOT/f'data/{n}.txt').read_text('ascii'),'different field')
if __name__=='__main__':
    with (ROOT/'bounds.csv').open() as f:
        for r in csv.DictReader(f):
            check(r)
            print('PASS rebuilt',r['n'])
