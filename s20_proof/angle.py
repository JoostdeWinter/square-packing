"""Verify auxiliary rack covers on side five and generate strict finite-board racks."""
import argparse
from fractions import Fraction as Q
import hashlib
from pathlib import Path
import json
from math import lcm
from marks_endpoint import moving_cover

ROOT=Path(__file__).parent
SCALE=10**6
BOARD=5*SCALE


def axes(t):
    m,n=t.numerator,t.denominator
    return n*n-m*m,2*m*n,n*n+m*m


def slab(points,lo,hi,board_millionths=BOARD,core_millionths=SCALE):
    """Integer version of the fixed-frame covering test in marks_cover.py."""
    c,s,d=axes((lo+hi)/2)
    amin=min(Q(SCALE*(u+v),2*w) for u,v,w in (axes(lo),axes(hi)))
    radius=Q(core_millionths,2)/(1+hi-lo)
    # Products below use common units of d*den. All mark coordinates are
    # already integer millionths of a unit on the five-unit board.
    den=lcm(amin.denominator,radius.denominator)
    a=int(amin*den); b=board_millionths*den-a
    poly=[(c*x+s*y,c*y-s*x) for x,y in ((a,a),(b,a),(b,b),(a,b))]
    r=int(radius*den)*d
    sites=[(den*(c*x+s*y),den*(c*y-s*x)) for x,y in points]
    xs={x for x,y in poly}
    left,right=min(xs),max(xs)
    xs=sorted(xs|{a for x,y in sites for a in (x-r,x+r) if left<a<right})
    ranges=[]
    for u in xs:
        lows=[]; highs=[]
        for (x,y),(X,Y) in zip(poly,poly[1:]+poly[:1]):
            if X<x: x,y,X,Y=X,Y,x,y
            if x<=u<=X:
                if x==X:
                    lows.append(min(y,Y));highs.append(max(y,Y))
                else:
                    n=(u-x)*(Y-y)
                    lows.append(y+n//(X-x));highs.append(y-((-n)//(X-x)))
        ranges.append((min(lows),max(highs)))
    for i,(l,h) in enumerate(zip(xs,xs[1:])):
        bottom=min(ranges[i][0],ranges[i+1][0])
        top=max(ranges[i][1],ranges[i+1][1])
        for low,high in sorted((y-r,y+r) for x,y in sites if x-r<=l and h<=x+r):
            if low>bottom:break
            bottom=max(bottom,high)
            if bottom>=top:break
        if bottom<top:return False
    return True


def orbit(points):
    out=set()
    for swap in range(2):
        ps=[(y,x) for x,y in points] if swap else points
        for rx in range(2):
            for ry in range(2):
                out.add(tuple(sorted((BOARD-x if rx else x,BOARD-y if ry else y) for x,y in ps)))
    return sorted(out)


def verify_half(points):
    a=Q(1,32)
    while a>=Q(1,1024):
        try:
            moving_cover(a,[(Q(x,100000),Q(y,100000)) for x,y in points])
            break
        except ValueError:
            a/=2
    else:
        return None
    todo=[(a,Q(5,12),0)]
    accepted=0
    while todo:
        lo,hi,d=todo.pop()
        if slab(points,lo,hi):accepted+=1
        elif d==26:return None
        else:
            mid=(lo+hi)/2
            todo.extend(((lo,mid,d+1),(mid,hi,d+1)))
    return {'polynomial_end':str(a),'fixed_frame_intervals':accepted}


