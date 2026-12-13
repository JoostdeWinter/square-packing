"""Unbounded integer arithmetic for the five-tile example only."""
from functools import lru_cache
from itertools import chain
U=10**7
H=U//2
L=5*U
red=sorted((x*U//10,y*U//10) for y in (9,17,25,33,41)
           for x in range(5 if y in (17,33) else 10,50,10))
blue=[(L-y,x) for x,y in red]

def require(ok):
    if not ok: raise ValueError('bad proof')

def inner(n,x):return n[0]*x[0]+n[1]*x[1]

def hull(points):
    s=sorted(set(points))
    if len(s)<3:return s
    def chain_on(seq):
        q=[]
        for x,y in seq:
            while len(q)>1:
                (a,b),(c,d)=q[-2:]
                if (c-a)*(y-b)>(d-b)*(x-a): break
                q.pop()
            q.append((x,y))
        return q[:-1]
    return chain_on(s)+chain_on(reversed(s))

def keep(p,cuts):
    if not p:return []
    inside=[x for x in p if any(inner(n,x)>=b for n,b in cuts)]
    if len(inside)==len(p):return p
    if not inside:return []
    for x,y in zip(p,p[1:]+p[:1]):
        for n,b in cuts:
            s,t=inner(n,x)-b,inner(n,y)-b
            if s*t>=0:continue
            def span(i):
                a=(x[i]*abs(t)+y[i]*abs(s))
                d=abs(t)+abs(s)
                return {a//d,-(-a//d)}
            inside.extend((u,v) for u in span(0) for v in span(1))
    return hull(inside)

def ray(k,g):return (g*g-k*k,2*g*k),g*g+k*k
def axes(n):
    x,y=n
    return (n,(-y,x),(-x,-y),(y,-x))
def proj(n,r):
    v,d=r
    return H*(abs(inner(n,v))+abs(inner(n,(-v[1],v[0])))),d

@lru_cache(None)
def sector(k,g):
    e=ray(k,g),ray(k+1,g)
    m,D=ray(2*k+1,2*g)
    a=min(H*sum(v)//d for v,d in e)
    r=max(-(-s//d) for s,d in [proj(m,z) for z in e])
    w=min((H*sum(v)*d-U*v[0]*v[1])//(d*d) for v,d in e)
    if e[0][0][0]>=e[0][0][1] and e[1][0][0]<=e[1][0][1]:w=2071067
    return e,m,D,a,r,w

def initial(g,u,v,marks):
    far=[q for q in marks if q not in (u,v) and
         all(sum((x-y)**2 for x,y in zip(z,q))<=2*U*U for z in (u,v))]
    def sub(k):
        e,m,D,a,r,_=sector(k,g*6)
        b=L-a
        p=[(a,a),(b,a),(b,b),(a,b)]
        for q in (u,v):
            for n in axes(m):
                p=keep(p,[(n,inner(n,q)-r)])
                if not p:return []
        for q in far:
            p=keep(p,[(n,inner(n,q)+H*inner(m,w)//D)
                      for w,_ in e for n in axes(w)])
            if not p:return []
        return p
    return [hull(chain.from_iterable(sub(k) for k in range(i*6,i*6+6))) for i in range(g)]

@lru_cache(None)
def normals(k,l,g):
    e,m,D,*_=sector(k,g)
    f=sector(l,g)[0]
    out=[]
    for v,_ in e:
        radial=H*inner(m,v)//D
        width=radial if k==l else min(s//d for s,d in [proj(v,z) for z in f])
        out.extend((n,radial+width) for n in axes(v))
    return tuple(out)

def pair(A,B,g):
    # Evaluate each bin pair directly. Group the disjunction by equal normals.
    mins={}
    for l,q in enumerate(B):
        if not q:continue
        for k,p in enumerate(A):
            if not p:continue
            for n,d in normals(k,l,g)+normals(l,k,g):
                if (l,n) not in mins:mins[l,n]=min(inner(n,y) for y in q)
    out=[]
    for k,p in enumerate(A):
        if not p:out.append([]);continue
        cuts={}
        for l,q in enumerate(B):
            if not q:continue
            for n,d in normals(k,l,g)+normals(l,k,g):
                cuts[n]=min(cuts.get(n,10**40),mins[l,n]+d)
        out.append(keep(p,list(cuts.items())))
    return out

