"""Diagnostic tests of the strip estimate, independent of the exact C replay.
A second rational calculation differentiates a clipped triangle's area.
"""
from check import *
from turn import interval,bound,DEN,line_upper
import random

def above_prime(v,s,c):
    if v<0:return -above_prime(-v,s,c)
    if 2*v<=c-s:return -v*s/(c*c)
    if 2*v>=c+s:return F(0)
    z=(c+s)/2-v
    return z*(c-s)/(2*s*c)-z*z*(c*c-s*s)/(2*s*s*c*c)

def exact_turn(p,Y,m):
    s=2*p/(1+p*p);c=(1-p*p)/(1+p*p)
    v=F(0)
    for i in range(max(0,int(12*Y)-10),min(144,int(12*Y)+10)+1):
        a,b=(m[i-1] if i>0 else 0),(m[i] if i<144 else D)
        v+=(b-a)*above_prime(F(i,12)-Y,s,c)
    return -s*(c-s)*v/D

def lines(p,Y,bands):
    s=2*p/(1+p*p); c=(1-p*p)/(1+p*p)
    val=F(0)
    for i,weight in enumerate(bands):
        if not weight:continue
        v=abs(i-Y)
        if 2*v>c+s:continue
        if 2*v<c-s:
            deriv=s/(c*c)
        else:
            h=(c+s)/2-v
            deriv=(c-s)/(2*s*c)-h*(c*c-s*s)/(s*s*c*c)
        val+=weight*deriv
    return -s*(c-s)*val/D

def controls(m,bands,R,I):
    z=random.Random(2362114)
    jumps=[(i*(S//12),y-x) for i,(x,y) in enumerate(zip([0]+m,m+[D])) if x!=y]
    cnt=0;worst=F(0);witness=None
    for _ in range(650):
        p=z.randrange(1,S*4142//10000)
        y=z.randrange(S//2,S*51//4)
        if interval(p,p)[7]>2*y:continue
        rel=[(a,b) for a,b in jumps if abs(a-y)<=S*3//4]
        low=-bound(y,y,interval(p,p),[(a,-b) for a,b in rel])
        high=bound(y,y,interval(p,p),rel)
        val=exact_turn(F(p,S),F(y,S),m)
        need(F(low,D*DEN)<=val<=F(high,D*DEN),'triangle derivative disagrees')
        add=lines(F(p,S),F(y,S),bands)
        ls=[(i*S,w) for i,w in enumerate(bands) if w]
        cap=line_upper(y,y,interval(p,p),ls)
        need(add<=F(cap,D*DEN),'chord derivative disagrees')
        val+=add
        need(val<=F(prices[y//step],1000),'price error')
        if val>worst:worst=val;witness=(p,y)
        cnt+=1
    need(cnt>550 and worst>F(1,100),'insufficient test poses')
    print(cnt,'exact area and line derivative comparisons passed.')
    # The upper bound must fail with a below-witness price.
    p,y=witness
    used=prices[:]
    used[y//step]=int(1000*worst)
    need(F(used[y//step],1000)<worst,'expected a strict underestimate')
    print('REJECTED by combined derivative, understated bin',y//step,'at p,Y =',p,y,'over',S)
    def reject(expected,fn):
        try:fn()
        except ValueError as ex:
            need(expected==str(ex),'different rejection '+str(ex))
            print('REJECTED',ex)
        else:raise ValueError('accepted '+expected)
    k,j,w,d,b,e,l,_=next(cases())
    reject('ramp width',lambda:margin(k,j,2*w,d,b,e,l,R,I))
    reject('radius',lambda:margin(k,j,w,F('.71'),b,e,l,R,I))
    reject('projection guard',lambda:margin(k,j,w,d,b*F('.99'),e,l,R,I))
    reject('mass shortfall',lambda:margin(k,j,w,d,b,e*F('.999'),l,R,I))
    reject('claimed endpoint',lambda:margin(k,j,w,d,b,e,l+F('.001'),R,I))
    print('PASS for all six negative controls.')
if __name__=='__main__':controls(*common())
