"""Verify the exact interval premises of the seven fixed grid caps in CAPS.md."""
from fractions import Fraction as Q
from functools import lru_cache
from typing import NamedTuple
import struct

HALF = Q(1,2)
HLO,HMAX = Q('3.46'),Q('3.46335')
LABELS = {5,8,*range(10,28),30,31,36,38}

def need(cond,msg):
    if not cond:
        raise ValueError(msg)

class I:
    def __init__(self,l,h=None):
        self.l=l
        self.h=l if h is None else h
    def __neg__(self):
        return I(-self.h,-self.l)
    def __add__(self,b):
        if not isinstance(b,I):b=I(b)
        return I(self.l+b.l,self.h+b.h)
    __radd__=__add__
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return -self+b
    def __mul__(self,b):
        if not isinstance(b,I):b=I(b)
        x=self.l*b.l,self.l*b.h,self.h*b.l,self.h*b.h
        return I(min(x),max(x))
    __rmul__=__mul__
    def mag(self):return max(abs(self.l),abs(self.h))

def hull(values):
    seq=list(values)
    return I(min(v.l for v in seq),max(v.h for v in seq))

class Square(NamedTuple):
    x:I
    y:I
    c:I
    s:I

def box(group):
    return Square(*(hull(column) for column in zip(*group)))

def read(path,cuts):
    @lru_cache(None)
    def trig(k,upright):
        neg = upright and k>=144
        if upright:need(neg or k<48,'upright bin')
        def ray(u):
            x=4096**2-u*u
            y=2*4096*u
            d=4096**2+u*u
            return (Q(y,d),Q(-x,d)) if neg else (Q(x,d),Q(y,d))
        (c,s),(d,t)=(ray(cuts[j]) for j in (k,k+1))
        # Nonnegative cosine and no half-open bin straddles zero.
        need(s*t>=0 and 0<min(c,d) and s<t,'angle monotonicity')
        return I(min(c,d),max(c,d)),I(s,t)
    data=path.read_bytes()
    p=0
    seen=set()
    bins38=[]
    z={i:[] for i in LABELS}
    while p<len(data):
        i,k,n,j=struct.unpack_from('<4i',data,p)
        p+=16
        need(i==j and 0<=i<41 and 0<=k<192 and 3<=n<=16 and (i,k) not in seen,'record')
        seen.add((i,k))
        if i==38:bins38.append(k)
        points=struct.unpack_from('<%df'%(2*n),data,p)
        p+=8*n
        need(all(v.is_integer() and abs(v)<2**24 for v in points),'integer coordinates')
        if i not in z:continue
        def coord(v):
            return I(Q(int(min(v)),4000000),Q(int(max(v)),4000000))
        z[i].append(Square(coord(points[:n]),coord(points[n:]),*trig(k,i<26)))
    need(p==len(data) and {i for i,k in seen}==set(range(41)),'complete input')
    return z,bins38

def trans(p,mode,tilted):
    if mode=='xy':return p
    x,y=(p.y,p.x) if mode=='yx' else (p.x,-p.y)
    c,s=(p.s,p.c) if tilted else (p.c,-p.s)
    return Square(x,y,c,s)

def corner(p,k):
    # Centre plus half of each incident axis with the corresponding sign.
    u,v=[(-1,-1),(1,-1),(1,1),(-1,1)][k]
    return p.x+(p.c*u-p.s*v)*HALF,p.y+(p.s*u+p.c*v)*HALF

def corner_hull(zone,k):
    return tuple(hull(column) for column in zip(*(corner(p,k) for p in zone)))

def dot(p,x,y):
    return p.c*x+p.s*y

def across(p,x,y):
    return p.c*y-p.s*x

def order(g,ids,axis):
    for i,j in zip(ids,ids[1:]):
        need(g[j][axis].l-g[i][axis].h>Q(3,10),'chord order')

def chord(g,ids,axis,offset):
    order(g,ids,axis)
    m=g[ids[0]][1-axis]
    out=[]
    for i in ids:
        p=g[i]
        need(p.c.l>0 and p.s.mag()<=Q(3,10)*p.c.l,'upright slope')
        dist=(m-p[1-axis]).mag() if i!=ids[0] else 0
        out.append((p.c.l-p.s.mag())*HALF-offset-dist)
    need(min(out)>0,'chord height '+str(ids))
    return min(out)

def pair(i,j,mode,row,cols,z):
    # In transformed coordinates the reference corner is (H-len(row),H-len(cols[0])).
    g={k:box([trans(p,mode,k>=26) for p in z[k]]) for k in z}
    r=g[i]
    p=g[j]
    need(row[0]==j and [col[0] for col in cols]==row,'stack labels')
    need(len({len(c) for c in cols})==1,'common baseline')
    need(r.c.l>0 and r.s.l>0,'tilted signs')
    need(3*r.c.h<=7*r.s.l and 3*r.s.h<=7*r.c.l,'normal balance')
    margin=min(chord(g,row,0,Q(1,5)),chord(g,cols[0],1,Q(1,5)))
    if i in (26,36):
        wx,wy=corner_hull([trans(p,mode,False) for p in z[j]],0)
        gap=1
        for e in z[i]:
            a=trans(e,mode,True)
            need(dot(a,wx-a.x,wy-a.y).l>0,'corner faces forward')
            gap=min(gap,HALF-across(a,wx-a.x,wy-a.y).mag())
        need(gap>0,'tilted face strip '+str(i))
        print(f'{i}/{j} A. Full chord margin {float(margin):.6f}, face strip margin {float(gap):.6f}.')
        return
    for col in cols:
        margin=min(margin,chord(g,col,1,0))
    for k in row:
        need(g[k].s.mag()*4<=g[k].c.l,'row slope')
        need(g[k].y.l>=HMAX-len(cols[0])+HALF-Q(1,4),'row baseline')
    for u,v in zip(row,row[1:]):
        a,b=g[u],g[v]
        for n in (a,b):
            need(dot(n,b.x-a.x,b.y-a.y).l>0 and across(n,b.x-a.x,b.y-a.y).mag()<1,'row axes')
    for n in (p,r):
        need(dot(n,p.x-r.x,p.y-r.y).l>0 and across(n,p.x-r.x,p.y-r.y).mag()<1,'contact axes')
    need(r.s.l*4>r.c.h,'tilted slope')
    wx,wy=corner_hull([trans(s,mode,True) for s in z[i]],1)
    excess=wy.h-HLO+len(cols[0])
    need(excess<=HALF,'vertex above row midpoint')
    if i==30:need(excess<0,'30 must give A')
    verdict='A' if excess<0 else 'A or B'
    print(f'{i}/{j} {verdict}. Full chord margin {float(margin):.6f}, vertex height excess {float(excess):.6f}.')

def bottom(z):
    p,q=box(z[5]),box(z[31])
    wx,wy=corner_hull(z[31],0)
    need((wx-p.x).l>0,'bottom contact displacement')
    gap=min(u.c.l*HALF-(wx-u.x).h for u in z[5])
    need(gap>0,'lower-left vertex abscissa')
    dx,dy=q.x-p.x,q.y-p.y
    need(dot(p,dx,dy).mag()<1 and across(p,dx,dy).l>0,'5 axes')
    need(across(q,dx,dy).mag()<1 and dot(q,dx,dy).l>0,'31 axes')
    need(p.c.l>0 and q.c.l>0 and q.s.l>=Q(58,100)*q.c.h and q.s.h<=Q(106,100)*q.c.l,'31 slope')
    need(p.s.h<=Q(26,1000)*(1+p.c.l) and -p.s.l<=Q(104,1000)*(1+p.c.l),'5 half tangent')
    print(f'31/5 fixed bottom cap. Remaining rightward allowance {float(gap):.6f}.')

def top(z):
    g={k:box(z[k]) for k in (18,17,16,15)}
    wx,wy=corner_hull(z[27],2)
    order(g,[18,17,16,15],1)
    margin=1
    for p in g.values():
        need(p.s.mag()<=Q(3,10)*p.c.l,'top slope')
        margin=min(margin,(p.c.l-p.s.mag())*HALF-(p.x-wx).mag())
    need(margin>0 and wy.h<g[18].y.l-Q(3,20),'top vertex chord')
    print(f'27/18 fixed top cap. Full chord margin {float(margin):.6f}.')

def possible_B(zone,bins,cuts,H):
    def sum_axis(k):
        a,b=4096,cuts[k]
        return Q(a*a-b*b+2*a*b,a*a+b*b)
    gaps={k:p.x.l+min(sum_axis(k),sum_axis(k+1))*HALF-H+4 for p,k in zip(zone,bins)}
    return [k for k in sorted(gaps) if gaps[k]<=0],min(gaps.values())
