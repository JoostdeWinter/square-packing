"""Verify the closed Bentz mark cover on the full board of side five.

The small-angle test uses exact polynomial inequalities on the moving marking
rectangles and the center domain.  Elsewhere a fixed-frame angle-box test is
sufficient.  The tile and board may touch.  This covers every one-tile pose.
"""
from functools import lru_cache
from fractions import Fraction as Q
import json
from math import comb
from marks_cover import pattern, slab_covered


def add(p,q):
    return tuple((p[i] if i<len(p) else 0)+(q[i] if i<len(q) else 0)
                 for i in range(max(len(p),len(q))))


def scale(a,p):
    return tuple(a*x for x in p)


def sub(p,q):
    return add(p,scale(-1,q))


def mul(p,q):
    r = [0]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            r[i+j] += x*y
    return tuple(r)


def moving_cover(a, marks_in_tenths=None):
    """Prove the cover for 0 <= t <= a by a parametric rectangle arrangement."""
    c,s,d = (1,0,-1), (0,2,0), (1,0,1)
    mid = a/2

    @lru_cache(None)
    def key(p):
        return sum(x*mid**i for i,x in enumerate(p))

    @lru_cache(None)
    def nonnegative(p):
        # t=a*w/(1+w). The coefficients of (1+w)^m p(t) suffice for w>=0.
        m = len(p)-1
        return all(sum(p[i]*a**i*comb(m-i,k-i) for i in range(k+1))>=0
                   for k in range(m+1))

    def leq(p,q):
        return nonnegative(sub(q,p))

    # All lengths below are in tenths of a unit. Local (u,v) coordinates of
    # a rectangle bound have common positive denominator d = 1+t^2.
    r = scale(5,d)
    boxes=[]
    for x,y in (pattern(Q(50)) if marks_in_tenths is None else marks_in_tenths):
        u = add(scale(x,c),scale(y,s))
        v = sub(scale(y,c),scale(x,s))
        boxes.append((sub(u,r),add(u,r),sub(v,r),add(v,r)))
    pad = scale(100,d)
    def ordered(edges):
        edges = sorted(set([scale(-1,pad),pad,*edges]),key=key)
        if not all(leq(x,y) for x,y in zip(edges,edges[1:])):
            raise ValueError("Angle range crosses a mark-edge order change")
        return edges
    us = ordered([z for b in boxes for z in b[:2]])
    vs = ordered([z for b in boxes for z in b[2:]])
    # Feasible center ranges along four axes. All terms below are numerators
    # over d^2 (including rotated u/v ranges of the feasible-center board).
    lo = scale(5,add(c,s))
    hi = sub(scale(50,d),lo)
    lo2,hi2 = mul(d,lo),mul(d,hi)
    umin,umax = mul(add(c,s),lo),mul(add(c,s),hi)
    vmin,vmax = sub(mul(c,lo),mul(s,hi)),sub(mul(c,hi),mul(s,lo))
    nchecked=0
    for u,U in zip(us,us[1:]):
        if leq(mul(d,U),umin) or leq(umax,mul(d,u)):
            continue
        for v,V in zip(vs,vs[1:]):
            if any(key(l)<=key(u) and key(U)<=key(h) and key(b)<=key(v) and key(V)<=key(t)
                   for l,h,b,t in boxes):
                continue
            nchecked+=1
            if leq(mul(d,V),vmin) or leq(vmax,mul(d,v)):
                continue
            xmin,xmax = sub(mul(c,u),mul(s,V)),sub(mul(c,U),mul(s,v))
            ymin,ymax = add(mul(s,u),mul(c,v)),add(mul(s,U),mul(c,V))
            if not any((leq(xmax,lo2),leq(hi2,xmin),leq(ymax,lo2),leq(hi2,ymin))):
                raise ValueError("An arrangement cell may meet the board")
    return nchecked


def main():
    a = Q(1,32)
    while True:
        try:
            checks = moving_cover(a)
            break
        except ValueError:
            a /= 2
            if a < Q(1,1024):
                raise
    end = Q(5,12)
    todo, accepted = [(a,end,0)], []
    marks = pattern(Q(5))
    while todo:
        lo,hi,depth = todo.pop()
        if slab_covered(Q(5),marks,Q(1),lo,hi):
            accepted.append([str(lo),str(hi)])
        elif depth >= 30:
            raise RuntimeError(f"Unresolved angle interval {lo}..{hi}")
        else:
            mid=(lo+hi)/2
            todo.extend([(mid,hi,depth+1),(lo,mid,depth+1)])
    print(json.dumps({"board":"5","closed_tile_core":"1",
                      "polynomial_half_tangent_interval":["0",str(a)],
                      "uncovered_grid_cells_separated":checks,
                      "fixed_frame_half_tangent_intervals":accepted},indent=2))


if __name__=="__main__":
    main()
