"""Finite exact-integer audit for infinitesimal rotations of a finite table.

At an interior integer vertical coordinate the limiting vertical chord
can split between the two adjacent lines. The horizontal split has the
opposite direction. For a fixed corner of the 1/12 grid the possible
switches occur at 1/12 increments. A wall can contribute only the inside
line. Nonintegral grid locations use the unique crossed integer line.
A finite test of these limits does not verify general tilted squares.
"""
from pathlib import Path
from itertools import accumulate
import sys
S=2**32
q=12
U=144*S

def read_certificate(file):
    words=Path(file).read_text().split()
    if words[0]!='FINITE' or int(words[2])!=q or int(words[3])!=S:raise ValueError('bad header')
    K=int(words[1]);H=6*K
    z=list(map(int,words[4:]))
    if len(z)!=H*(H+K//2) or min(z)<0 or max(z)>8*S:raise ValueError('bad length or weight')
    a=[z[i*H:i*H+H] for i in range(H)]
    if not all(a[i][j]==a[j][i] for i in range(H) for j in range(i)):raise ValueError('bad symmetry')
    lines=[[0]*H]+[z[i*H:i*H+H] for i in range(H,H+K//2)]
    mass=4*sum(map(sum,a))+4*q*sum((1 if j*2==K else 2)*sum(row) for j,row in enumerate(lines))
    return K,a,lines,mass

def limits(file):
    K,a,lines,mass=read_certificate(file)
    H=K*6
    def fold(x):return min(x,2*H-1-x)
    def line(i):return lines[min(i,K-i)]
    def ch(p,r,left):
        i=p//q
        def length(j):
            return list(accumulate((line(j)[fold(t)] for t in range(r,r+q)),initial=0))
        v=length(i+1)
        if p%q or i==0:return (v[-1],i+1,i+1,0)
        u=length(i)
        l,h=i,i+1
        if not left:u,v,l,h=v,u,h,l
        cost,cut=min((u[b]+v[-1]-v[b],b) for b in range(q+1))
        return (cost,l,h,cut)
    grid=range(H-5)
    prefix=[list(accumulate((a[fold(x)][fold(y)] for y in range(H+6)),initial=0)) for x in range(H+6)]
    for p in grid:
        for r in range(p+1):
            area=sum(prefix[x][r+q]-prefix[x][r] for x in range(p,p+q))
            for sign in (1,-1):
                # Positive tilt. Lower vertical portion on the right
                # line, left horizontal portion on the lower line.
                v=ch(p,r,sign<0);h=ch(r,p,sign>0)
                yield (area+q*(v[0]+h[0])-U,p,r,sign,*v[1:],*h[1:])

def audit(file):
    K,a,l,m=read_certificate(file)
    vals=list(limits(file))
    print(file,'mass',m,'/',U,'=',round(m/U,12),'slack to K^2-8',round((K*K-8)-m/U,12))
    print(len(vals),'tests;',sum(t[0]<0 for t in vals),'negative; minimum',min(vals)[0],'/',U,'=',round(min(vals)[0]/U,12))
    for row in sorted(vals)[:6]:print(' ',row)
    return min(vals)[0]

if __name__=='__main__':
    for fn in sys.argv[1:]:audit(fn)
