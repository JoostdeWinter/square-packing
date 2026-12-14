"""Additional author-side check of the point covers from COVERS.md.
No reference rows or candidate enclosures. Python integer polynomials in w.
"""
from functools import lru_cache

U=10000
H=U//2
R=sorted((x,y) for x in range(H,5*U,H) for y in
         ((17000,33000) if x%U else (9000,25000,41000)))
offsets=[(5000,0),(4500,-500),(4500,500),(4000,-1000),(4000,1000),(1215,-1215),(1215,1215)]

def lin(a,p,b,q):
    return tuple(a*x+b*y for x,y in zip(p,q))
def mul(p,q):
    v=[0]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q): v[i+j]+=x*y
    return tuple(v)
def le(p,q):
    return all(x<=y for x,y in zip(p,q))

def covered(marks,k,d):
    # t in [k/d,(k+1)/d] via t=(k+(k+1)w)/(d+dw), w >= 0.
    num,den=(k,k+1),(d,d)
    C=lin(1,mul(den,den),-1,mul(num,num))
    S=tuple(2*x for x in mul(num,den))
    D=lin(1,mul(den,den),1,mul(num,num))
    low=lin(H,C,H,S)
    high=lin(5*U,D,-1,low)
    lo,hi=mul(low,D),mul(high,D)
    umin,umax=mul(lin(1,C,1,S),low),mul(lin(1,C,1,S),high)
    vmin=lin(1,mul(C,low),-1,mul(S,high))
    vmax=lin(1,mul(C,high),-1,mul(S,low))
    @lru_cache(None)
    def proj(p):return mul(C,p),mul(S,p),mul(D,p)
    def empty(l,r,b,t):
        if le(r,l) or le(t,b):return True
        cl,sl,dl=proj(l)
        cr,sr,dr=proj(r)
        cb,sb,db=proj(b)
        ct,st,dt=proj(t)
        if le(dr,umin) or le(umax,dl) or le(dt,vmin) or le(vmax,db):return True
        return (le(lin(1,cr,-1,sb),lo) or le(hi,lin(1,cl,-1,st))
                or le(lin(1,sr,1,ct),lo) or le(hi,lin(1,sl,1,cb)))
    edge=tuple(8*U*x for x in D)
    neg=tuple(-x for x in edge)
    cells={(neg,edge,neg,edge)}
    for x,y in marks:
        u,v=lin(x,C,y,S),lin(-x,S,y,C)
        L,F=lin(1,u,-H,D),lin(1,u,H,D)
        B,T=lin(1,v,-H,D),lin(1,v,H,D)
        remaining=set()
        for l,r,b,t in cells:
            if le(r,L) or le(F,l) or le(t,B) or le(T,b):
                remaining.add((l,r,b,t))
                continue
            # Any point not covered is to the left, right, below or above.
            # In the middle use endpoints enclosing [l,r] intersect [L,F].
            left=l if le(L,l) else L
            right=r if le(r,F) else F
            for part in [(l,L,b,t),(F,r,b,t),(left,right,b,B),(left,right,T,t)]:
                if not empty(*part):remaining.add(part)
        cells=remaining
        if len(cells)>2500:return False
        if not cells:return True
    return False

def verify(marks,k=0,depth=0):
    if covered(marks,k,1<<depth):return 1,depth
    if depth==26:raise ArithmeticError(('unresolved interval',k,depth))
    a,b=verify(marks,2*k,depth+1)
    c,e=verify(marks,2*k+1,depth+1)
    return a+c,max(b,e)

if __name__=='__main__':
    print('Layout, number of certified intervals, maximum depth')
    print('base',*verify(R),flush=True)
    # For every deleted mark exhibit an axis-aligned witness with wall clearance.
    for missing in R:
        a,b=missing
        cx=max(6000,min(44000,a))
        cy=b
        reduced=[p for p in R if p!=missing]
        if (len(reduced)!=21 or not H<cx<5*U-H or not H<cy<5*U-H
                or max(abs(a-cx),abs(b-cy))>H
                or any(max(abs(x-cx),abs(y-cy))<=H for x,y in reduced)
                or covered(reduced,0,1024)):
            raise RuntimeError(('negative control',missing))
    print('All 22 missing-mark controls passed')
    count=0
    for i,(x,y) in enumerate(R):
        if x not in (H,5*U-H):continue
        for dx,dy in offsets:
            p=(x+(dx if x==H else -dx),y+dy)
            print('change',i,p,*verify(R[:i]+[p]+R[i+1:]),flush=True)
            count+=1
    if count!=28:raise RuntimeError('displaced layout count')
    print('PASS for the base and 28 single-point variants. Blue follows by rotation.')
