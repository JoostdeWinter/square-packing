"""Independent exact check of the upright limit for finite 1/24 measures.
No third-party packages. This check alone does not cover nonzero angles.
"""
from pathlib import Path
from fractions import Fraction
from itertools import accumulate
import sys
def verify(path,require=True):
    data=Path(path).read_bytes().split()
    if data[0]!=b'FINITE':raise ValueError('not a finite measure')
    K,q,d=map(int,data[1:4])
    if not (2<=K<=41 and q==24 and d==2**32):raise ValueError('header')
    size=q*K
    h=size//2
    raw=list(map(int,data[4:]))
    if len(raw)!=h*(h+K//2) or min(raw)<0 or max(raw)>16*d:raise ValueError('entries')
    table=[raw[i:i+h] for i in range(0,len(raw),h)]
    if not all(table[i][j]==table[j][i] for i in range(h) for j in range(i)):raise ValueError('symmetry')
    def both(row):
        return [0]+list(accumulate(row+row[::-1]))
    area=[both(row) for row in table[:h]]
    area+=area[::-1]
    line={i:both(table[h+min(i,K-i)-1]) for i in range(1,K)}
    total=sum(x[-1] for x in area)+2*q*sum(x[-1] for x in line.values())
    def span(p,j):
        return p[j+q]-p[j]
    def sweep(xsplit):
        # Split locations are independent on the two pairs of opposite edges.
        out=[]
        for i in range(size-q+1):
            m=i//q
            if i%q or i==0 or i==size-q:
                p=line[min(K-1,m+1)]
                out.append([span(p,j) for j in range(size-q+1)])
            else:
                lo,hi=line[m],line[m+1]
                if not xsplit:lo,hi=hi,lo
                diff=[y-x for x,y in zip(lo,hi)]
                out.append([lo[j+q]-hi[j]+min(diff[j:j+q+1]) for j in range(size-q+1)])
        return out
    vert,horiz=sweep(True),sweep(False)
    sums=[sum(p[j] for p in area[:q]) for j in range(size+1)]
    least=(total,None,None)
    for i in range(size-q+1):
        for j in range(size-q+1):
            val=span(sums,j)+q*(vert[i][j]+horiz[j][i])
            if val<least[0]:least=val,i,j
        if i<size-q:
            sums=[s+y-x for s,x,y in zip(sums,area[i],area[i+q])]
    unit=d*q*q
    print('Total mass',Fraction(total,unit))
    print('Minimum limiting weight',Fraction(least[0],unit),'at mesh indices',least[1],least[2])
    print('Excess numerator',least[0]-unit,'over',unit,'after checking',(size-q+1)**2,'pairs')
    if require:
        if least[0]<unit:raise ValueError('insufficient bound at zero tilt')
        print('PASS for the upright limit only.')
    return Fraction(total,unit),Fraction(least[0],unit)
if __name__=='__main__':
    verify(sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name('side27.txt'))
