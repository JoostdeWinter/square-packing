"""Exact check of the packing in n295_exact.json. All numbers are a + b*sqrt(2) with rational a, b.
Every square has side 1 and angle 0 or 45 degrees. No floating point is used."""
import json,sys
from fractions import Fraction as F
class Q:
    __slots__=('a','b')
    def __init__(s,a,b=0):s.a=F(a);s.b=F(b)
    def __add__(s,o):return Q(s.a+o.a,s.b+o.b)
    def __sub__(s,o):return Q(s.a-o.a,s.b-o.b)
    def __neg__(s):return Q(-s.a,-s.b)
    def sign(s):
        a,b=s.a,s.b
        if a>=0 and b>=0:return int(a>0 or b>0)
        if a<=0 and b<=0:return -1
        d=a*a-2*b*b
        return (1 if d>0 else -1 if d<0 else 0)*(1 if a>0 else -1)
    def __abs__(s):return s if s.sign()>=0 else -s
def ge(x,y):return (x-y).sign()>=0
def main(path='n295_exact.json'):
    d=json.load(open(path));L=Q(*d['side']);S=[(Q(*s['x']),Q(*s['y']),s['angle_deg']) for s in d['squares']]
    assert len(S)==d['n']==295 and all(t in(0,45) for *_,t in S)
    half={0:Q(F(1,2)),45:Q(0,F(1,2))}            # half width of a square along x and y
    for x,y,t in S:
        for c in(x,y):assert ge(c,half[t]) and ge(L-half[t],c),'outside the box'
    one,r2,mix,mixd=Q(1),Q(0,1),Q(F(1,2),F(1,2)),Q(1,F(1,2))
    pairs=touch=0
    for i in range(len(S)):
        for j in range(i):
            dx=S[i][0]-S[j][0];dy=S[i][1]-S[j][1];a,b=S[i][2],S[j][2];pairs+=1
            if a==b==0:c=[(abs(dx),one),(abs(dy),one)]
            elif a==b:c=[(abs(dx+dy),r2),(abs(dy-dx),r2)]          # distance along the sides, times sqrt(2)
            else:c=[(abs(dx),mix),(abs(dy),mix),(abs(dx+dy),mixd),(abs(dy-dx),mixd)]
            assert any(ge(u,v) for u,v in c),('overlap',i,j)
            touch+=not any((u-v).sign()>0 for u,v in c)
    print('VERIFIED: 295 unit squares in a square of side 17/2 + 13/2*sqrt(2) =',float(L.a)+float(L.b)*2**.5)
    print(pairs,'pairs checked,',touch,'touching;',sum(t==0 for *_,t in S),'straight and',sum(t==45 for *_,t in S),'at 45 degrees')
main(*sys.argv[1:])
