"""Reproduce the failures of a discarded trial by exact arithmetic.
This is also a small, independent positive spot check of the replacements.
All coordinates here are rational. No compiled code or floats enter a test.
"""
from fractions import Fraction as F
from pathlib import Path
from limit import read_certificate,S
from math import floor,ceil

R=Path(__file__).resolve().parent
def check(ok,why):
    if not ok: raise ValueError(why)
def clip(poly,direction,threshold,sign):
    """Intersection with one closed coordinate half-plane."""
    if not poly:return []
    out=[]
    prev=poly[-1]
    a=sign*(prev[direction]-threshold)
    for curr in poly:
        b=sign*(curr[direction]-threshold)
        if a*b<0:
            s=a/(a-b)
            out.append(tuple(x+(y-x)*s for x,y in zip(prev,curr)))
        if b>=0:out.append(curr)
        a=b;prev=curr
    return out

def area(poly):
    if not poly:return F(0)
    return abs(sum(a[0]*b[1]-a[1]*b[0] for a,b in zip(poly,poly[1:]+poly[:1])))/2

def chord(poly,direction,line):
    pts=[]
    for p,r in zip(poly,poly[1:]+poly[:1]):
        a,b=p[direction],r[direction]
        if a==line:pts.append(p[1-direction])
        if min(a,b)<line<max(a,b):
            pts.append(p[1-direction]+(r[1-direction]-p[1-direction])*(line-a)/(b-a))
    return (min(pts),max(pts)) if pts else (F(0),F(0))

def at(table,xyz):
    k,den,lin,total=table
    x,y,u=map(F,xyz)
    c=(1-u*u)/(1+u*u);s=2*u/(1+u*u)
    check(c*c+s*s==1 and 0<s<c,'invalid angle')
    P=[(x,y+c),(x+s,y),(x+s+c,y+s),(x+c,y+c+s)]
    check(min(x,y)>0 and max(x,y)+s+c<k and area(P)==1,'invalid position')
    def fold(j):return min(j,12*k-1-j)
    cells=F(0);ar=F(0);lines=F(0)
    for i in range(floor(x*12),ceil((x+c+s)*12)):
        strip=clip(clip(P,0,F(i,12),1),0,F(i+1,12),-1)
        if not strip:continue
        for j in range(floor(min(v[1] for v in strip)*12),ceil(max(v[1] for v in strip)*12)):
            z=area(clip(clip(strip,1,F(j,12),1),1,F(j+1,12),-1))
            cells+=z*den[fold(i)][fold(j)]
            ar+=z
    check(ar==1,'partition lost area')
    for axis in (0,1):
        for h in range(1,k):
            a,b=chord(P,axis,h)
            for j in range(floor(a*12),ceil(b*12)):
                length=min(b,F(j+1,12))-max(a,F(j,12))
                lines+=length*lin[min(h,k-h)][fold(j)]
    return (cells+lines)/S-1

poses={
 23:[('0.0000001','5.9999985','0.000001')],
 22:[('3.75730118','0.525369924','0.323334349'),
     ('3.75611832','0.816793925','0.154554925'),
     ('4.39812637','2.94722476','0.072155971'),
     ('1.99148321','6','0.054907664')]}
def audit(k,cert=None):
    old=read_certificate(R/'trials'/f'side{k}-before.txt')
    new=read_certificate(cert or R/'certificates'/f'cover_k{k}.txt')
    check(k==old[0]==new[0],'wrong K')
    for xyz in poses[k]:
        f=at(old,xyz)
        g=at(new,xyz)
        print(f'k={k}, x,y,tan(angle/2)={xyz}, trial {float(f):+.10g}, replacement {float(g):+.10g}')
        check(f<0<g,'expected strict change of sign')
if __name__=='__main__':
    audit(22)
    print('PASS. Exact comparisons for four individual positions only.')
