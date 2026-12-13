"""Exact point-cover test by subtraction of moving rectangles, using integers only."""
from functools import lru_cache
from pathlib import Path
U=10000
H=U//2
R=sorted((x*1000,y*1000) for y in (9,17,25,33,41)
         for x in range(5 if y in (17,33) else 10,50,10))
OFF=[(5000,0),(4500,-500),(4500,500),(4000,-1000),(4000,1000),(1215,-1215),(1215,1215)]

def mul(p,q):
    a,b,c=p
    d,e,f=q
    return (a*d,a*e+b*d,a*f+b*e+c*d,b*f+c*e,c*f)
def le(p,q):
    return p[0]<=q[0] and p[1]<=q[1] and p[2]<=q[2] and (len(p)==3 or
            (p[3]<=q[3] and p[4]<=q[4]))
def add(p,q):return tuple(x+y for x,y in zip(p,q,strict=True))
def sub(p,q):return tuple(x-y for x,y in zip(p,q,strict=True))
def times(a,p):return tuple(a*x for x in p)

def slab(points,a,b,d):
    # t=(a+bw)/(d+dw), w>=0. Values below are polynomial coefficients.
    C=(d*d-a*a,2*(d*d-a*b),d*d-b*b)
    S=(2*d*a,2*d*(a+b),2*d*b)
    D=(d*d+a*a,2*(d*d+a*b),d*d+b*b)
    lo=times(H,add(C,S))
    hi=sub(times(5*U,D),lo)
    low,high=mul(D,lo),mul(D,hi)
    u0,u1=mul(add(C,S),lo),mul(add(C,S),hi)
    v0,v1=sub(mul(C,lo),mul(S,hi)),sub(mul(C,hi),mul(S,lo))
    @lru_cache(None)
    def proj(w):return mul(C,w),mul(S,w),mul(D,w)
    def out(l,r,g,h):
        if le(r,l) or le(h,g):return True
        cl,sl,dl=proj(l); cr,sr,dr=proj(r)
        cg,sg,dg=proj(g); ch,sh,dh=proj(h)
        return (le(dr,u0) or le(u1,dl) or le(dh,v0) or le(v1,dg) or
                le(sub(cr,sg),low) or le(high,sub(cl,sh)) or
                le(add(sr,ch),low) or le(high,add(sl,cg)))
    z=times(8*U,D); nz=times(-1,z)
    cells={(nz,z,nz,z)}
    half=times(H,D)
    for x,y in points:
        u=add(times(x,C),times(y,S))
        v=sub(times(y,C),times(x,S))
        L,R,B,T=sub(u,half),add(u,half),sub(v,half),add(v,half)
        nxt=set()
        for l,r,g,h in cells:
            if le(r,L) or le(R,l) or le(h,B) or le(T,g):
                nxt.add((l,r,g,h));continue
            # A point outside the mark box is left, right, below or above.
            x0=l if le(L,l) else L
            x1=r if le(r,R) else R
            for z in [(l,L,g,h),(R,r,g,h),(x0,x1,g,B),(x0,x1,T,h)]:
                if not out(*z):nxt.add(z)
        cells=nxt
        if not cells:return True
        if len(cells)>250:return False
    return False

def verify(P):
    todo=[(0,1,1,0)]
    accepted=depth=0
    while todo:
        a,b,d,k=todo.pop()
        if slab(P,a,b,d):
            accepted+=1;depth=max(k,depth)
        elif k==36:
            raise ValueError(('unverified interval',a,b,d))
        else:
            todo.extend(((2*a,a+b,2*d,k+1),(a+b,2*b,2*d,k+1)))
    return accepted,depth

def main():
    # Coordinates are scaled by another factor of 1000 in C++.
    literal=','.join('{%d,%d}'%(1000*x,1000*y) for x,y in OFF)
    source=(Path(__file__).parent/'moved.hpp').read_text()
    if 'for(V offset:Poly{'+literal+'})' not in source:raise ValueError('offset mismatch')
    print("Primary cover",verify(R))
    n=1
    for i,(x,y) in enumerate(R):
        if x not in (H,5*U-H):continue
        for dx,dy in OFF:
            p=R.copy()
            p[i]=(x+(dx if x==H else -dx),y+dy)
            print("Replace",i,"with",p[i],"intervals and depth",verify(p))
            n+=1
    if n!=29:raise ValueError("cover count")
    if slab(R[1:],0,1,256):raise ValueError("missing mark accepted")
    print("PASS 29 covers and missing-mark negative control")
if __name__=='__main__':main()
