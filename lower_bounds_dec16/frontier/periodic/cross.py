"""Direct partition integration using integer coordinates, no polynomial expansion."""
import csv,sys
from fractions import Fraction as Q
from pathlib import Path
from audit import ROOT,read,board,shape,supplement,fits
if not __debug__:raise SystemExit('Enable assertions')
P=10**12
h=P//16
def run(row,C,W):
    k=int(row['k'])
    nested=row["supplement"]=="G70"
    f=board(k,C,W,nested)
    N=len(f)
    L=N*h
    d=int(Q(row['side'])*P)-L
    assert 0<d<h
    if row['cap']:
        a,b=shape(N,Q(row['cap']))
    else:
        a,b=[int(row['a'])]*N,[int(row['b'])]*N
    left=[h*x+d for x in a]
    right=[h*y for y in b]
    for i in range(N):
        for j in range(N):
            t=h*max(abs(i-j)-1,0)
            if t*t<=2*P*P:
                gap=right[i]-left[j]
                assert gap>=0 and gap*gap+t*t>=2*P*P
    cuts=sorted({h*i+t for i in range(N+1) for t in (0,d)})
    cells=list(zip(cuts,cuts[1:]))
    # For a fixed transverse index, all source cells eligible on a subinterval.
    def options(index,x):
        if x<left[index]:return (x//h,)
        if x>=right[index]:return ((x-d)//h,)
        return (x//h,(x-d)//h)
    total=0
    for x,X in cells:
        col=min(x//h,N-1)
        vals=[max(line[v] for v in options(i,x)) for i,line in enumerate(f)]
        total+=(X-x)*sum((Y-y)*max(vals[u] for u in options(col,y)) for y,Y in cells)
    mass=Q(total,P*P*10**10)
    if nested:
        assert fits(Q(d,P))
        mass+=supplement()
    assert mass==Q(row['mass'])<int(row['n'])
    print('PASS direct integral n =',row['n'],flush=True)
if __name__=='__main__':
    C,W=read()
    records={int(r['n']):r for r in csv.DictReader((ROOT/'endpoints.csv').open())}
    for n in (list(map(int,sys.argv[1:])) or [337,341,375,597,987,991]):
        run(records[n],C,W)
