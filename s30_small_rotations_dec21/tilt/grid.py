#!/usr/bin/env python3
"""Check all vacancy permutations and their choices of diagonal separator axis.
The coordinates of a location are (column,row), numbered from 0 through 5.
Axis 0 selects a chain running from left to right, axis 1 from bottom to top.
"""

def check(ok,details):
    if not ok: raise ArithmeticError(details)

def chains(p):
    def occupied(c):
        return p[c[1]]!=c[0]
    def direction(c,axis):
        check(occupied(c),'vacant cell')
        return (1 if c[0]<p[c[1]] else -1) if axis==0 else (1 if c[1]<p.index(c[0]) else -1)
    def make(c,d,a):
        if c[a]>d[a]:c,d=d,c
        r=1-a
        m=c[a]+1
        check(d[a]==m and abs(c[r]-d[r])==1,(c,d,a))
        cells=[]
        for k in range(6):
            tile=list(c if k<m else d)
            tile[a]=k
            tile=tuple(tile)
            check(direction(tile,a)==(1 if k<m else -1),('chain',p,c,d,tile,a))
            cells.append(tile)
        # Each cell is either favourable, or needs a rank bound or a
        # marked-coordinate bound. Count steps to the wall in its direction.
        needs=[]
        for k,tile in enumerate(cells):
            toward=(d[r]-c[r])*(1 if k<m else -1)
            sign=direction(tile,r)
            if sign!=toward:
                dist=5-tile[r] if sign>0 else tile[r]
                check(dist>=1 and k not in (m-1,m),('direction',p,c,d,k))
                needs.append((k,(tile,r),dist))
        turn=(d[r]-c[r])*(1-2*a)
        return m,frozenset((tile,a) for tile in cells),needs,turn,tuple(cells),a
    pairs=[]
    for x in range(5):
        for y in range(6):
            c=x,y
            if not occupied(c) or direction(c,0)<0:continue
            d=x+1,y+direction(c,1)
            if not occupied(d) or direction(d,0)>0 or direction(d,1)==direction(c,1):continue
            pairs.append((make(c,d,0),make(c,d,1)))
    check(bool(pairs),('no pair',p))
    return pairs

