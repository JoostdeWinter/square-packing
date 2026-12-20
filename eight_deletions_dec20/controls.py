"""Numerical diagnostics only. None of these samples enter the proof."""
import math as m
from bisect import bisect_right
from random import Random
from itertools import product
from contraction import cases

r=Random(186316)
def ramp(k,w,beta,e):
    a=10.72
    def h(x):
        return max(0,min(1,(x-a)/w,(k-a-x)/w))
    def I(x):
        # Integrated extra shrink, using symmetry on the right half.
        if x>k/2:return k-2*a-w-I(k-x)
        y=max(0,x-a)
        if y<w:return y*y/(2*w)
        return y-w/2
    def F(x):
        return (1-beta*e)*x-e*I(x)
    ys=[(0,0),(a,F(a)),(a+w,F(a+w))]
    def inverse(u):
        if u>F(k)*.5:return k-inverse(F(k)-u)
        b=1-beta*e
        if u<=ys[1][1]:return u/b
        if u>=ys[2][1]:return a+w+(u-ys[2][1])/(b-e)
        d=u-ys[1][1]
        return a+2*d/(b+m.sqrt(b*b-2*e*d/w))
    return h,I,F,inverse

def chord(theta,v):
    # Explicit intersection with four halfspaces, independent of the midpoint formula.
    s,c=m.sin(theta),m.cos(theta)
    if abs(s)<1e-14:return (-.5,.5) if abs(v)<=.5 else (0.,0.)
    lo=max((-.5-v*s)/c,(v*c-.5)/s)
    hi=min((.5-v*s)/c,(v*c+.5)/s)
    if lo>=hi:return 0.,0.
    return lo,hi

def go():
    maxproj=0
    count,shorter,atwall=0,0,0
    for k,d,w,beta,L,_ in cases+[(32,10,4,.010,32-1/12,None)]:
        w,beta,L=map(float,(w,beta,L))
        e=(k-L)/(k-21.44-w+beta*k)
        h,I,F,inv=ramp(k,w,beta,e)
        def xvalue():
            z=r.choice([r.uniform(.72,k/2),10.72+r.uniform(-.72,.72),
                 10.72+w+r.uniform(-.72,.72),10.72+r.random()*w,k/2])
            return r.choice([z,k-z])
        for i in range(12000):
            x=xvalue()
            y=xvalue() if i%2 else r.uniform(.72,10.69)
            H=max(h(x),h(y))
            th=r.choice([r.random()*m.pi/4,0.,m.pi/4,1e-5,0.2738,r.random()/10])
            c,s=m.cos(th),m.sin(th)
            p=th+m.atan(e*s*(c-s)*H)
            C,S=m.cos(p),m.sin(p)
            sx=r.choice([-1,1])
            for a,b in product([-.5,.5],repeat=2):
                for v in [(a,b),(a,r.random()-.5)]:
                    dx=F(x+c*v[0]-s*v[1])-F(x)
                    dy=sx*(F(y+sx*(s*v[0]+c*v[1]))-F(y))
                    val=2*max(abs(dx*C+dy*S),abs(dy*C-dx*S))
                    assert val<1,(k,i,val)
                    maxproj=max(maxproj,val)
                    count+=1
            if y>10.7 or th<1e-7:continue
            v=r.choice([r.uniform(-1,1)*(s+c)/2,(c-s)/2,-(c-s)/2])
            q1,q2=chord(th,v)
            t1,t2=chord(p,v)
            width=q2-q1
            loss=width-(t2-t1)
            assert loss<=.5*e*H*width+1e-9,(loss,H,width)
            if loss>1e-9:
                shorter+=1
                assert abs(q1+q2)<=.500000001
            if y+sx*v>10 or width<1e-8:continue
            dv=sx*(F(y+sx*v)-F(y))
            u1,u2=chord(p,dv)
            l,z=inv(F(x)+u1),inv(F(x)+u2)
            assert abs(F(l)-F(x)-u1)<1e-10
            assert l<=x+q1+1e-8 and z>=x+q2-1e-8
            extra=e*(I(z)-I(l))
            assert (z-l)-width+1e-8>=beta*e*(z-l)+extra-max(0,width-u2+u1)
            if h(x)==0 and extra>1e-12:
                common=lambda a,b:max(0,min(b,k-10.72)-max(a,10.72))
                assert common(l,z)-common(x+q1,x+q2)+1e-8>=extra
                atwall+=1
    print('PASS numerical controls. Projected points',count,'max doubled projection',round(maxproj,10))
    print('Shortened chords',shorter,'inactive centers reaching active strip',atwall)
    assert shorter>500 and atwall>100
    print('The exact bounds do not use these samples.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Turn on assertions')
    go()
