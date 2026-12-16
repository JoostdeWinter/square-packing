"""Cache board-independent integer data of the reference angle trees."""
from functools import lru_cache
from math import ceil, floor
from fractions import Fraction as F
G=2**30
AQ=10**7
@lru_cache(maxsize=256)
def template(j,k):
    assert 0<=j<84 and 1<=k<=8
    bins=[(j,200,0)]
    rows=[]
    for a,b,d in bins:
        first=len(bins)
        if d<k:
            for r in (3*a-1,3*a,3*a+1):
                if r>=0 and (2*r-1+6*b)**2<2*(6*b)**2:
                    bins.append((r,3*b,d+1))
            assert len(bins)>first
        q=2*b; p=max(0,2*a-1)
        low=G*(q*q+2*p*q-p*p),2*(q*q+p*p)
        p=2*a+1
        high=ceil(F(707107*G,10**6)) if (q+p)**2>=2*q*q else ceil(F(G*(q*q+2*p*q-p*p),2*(q*q+p*p)))
        assert b*b+a*a<=10**13
        rows.append((f'{b*b-a*a} {2*a*b} {b*b+a*a} {G//2} 0 ',*low,high,
                     f' {(AQ+b-1)//b} {first} {len(bins)-first}\n'))
    return rows

def write_tree(j,k,frame,delta,e,path):
    assert e in ('x','y') and delta>0
    shift=G*delta/2
    sn,sd=shift.numerator,shift.denominator
    mid=ceil(G*frame/2)
    rows=template(j,k)
    out=[str(len(rows))+'\n']
    for start,num,den,hi,end in rows:
        low=(num*sd-sn*den)//(den*sd)
        lim=min(mid,hi)
        x,y=(lim,mid) if e=='x' else (mid,lim)
        assert 0<=low<=lim
        out.append(f'{start}{low} {low} {x} {y}{end}')
    path.write_text(''.join(out))
