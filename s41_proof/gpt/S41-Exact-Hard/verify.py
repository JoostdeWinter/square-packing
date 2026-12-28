"""Rational arithmetic checker for the four additional angle leaves. No LP solver."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import csv, json, ast
HERE=Path(__file__).resolve().parent
M=4_000_000
K=192
def verify(condition,message="invariant"):
    if not condition:raise ValueError(message)
P=[0,3,5,6,28,8,1,4,31,-1,29,26,-1,2,33,32,30,27,14,40,35,34,32,22,18,13,-1,39,9,21,17,12,37,36,38,24,20,16,11,7,25,23,19,15,10]

SIDE=Q('6.92669309446881')
SCALE=10**11
GRID=10**6
ONE=(Q(1),Q(0))
TRI=(Q(4,5),Q(3,5))
HALF=Q(1,2)
CUT=ast.literal_eval('['+(HERE/'grid_192_48.h').read_text().split('={')[1].split('}')[0]+']')
verify(len(CUT)==K+1 and CUT[0]==0 and CUT[-1]==4096 and all(a<b for a,b in zip(CUT,CUT[1:])))
FILES=['4401200_4000504000_1_10001','4009200_4000504000_1_00','4009200_4000504000_1_01','4009200_4000504000_1_1']

def dot(a,b):return a[0]*b[0]+a[1]*b[1]
def plus(a,b):return a[0]+b[0],a[1]+b[1]
def minus(a,b):return a[0]-b[0],a[1]-b[1]
def J(a,k=1):
    for _ in range(k%4):a=(-a[1],a[0])
    return a
def scale(a,k):return a[0]*k,a[1]*k
def radial(z,r):return abs(z[0])*r[0]+abs(z[1])*r[1]
def rot(u):return (1-u*u)/(1+u*u),2*u/(1+u*u)
def end(k):return J(rot(Q(CUT[k%K],4096)),k//K)
def relative(z,base):return dot(base,z),dot(J(base),z)

class Form(dict):
    def __add__(a,b):
        r=Form(a)
        if not isinstance(b,dict):b={None:b}
        for k,v in b.items():r[k]=r.get(k,0)+v
        return r
    __radd__=__add__
    def __neg__(a):return Form((k,-v) for k,v in a.items())
    def __sub__(a,b):return a+-b
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):return Form((k,b*v)for k,v in a.items())
    __rmul__=__mul__
def e(i):return Form({i:Q(1)})
def B(f,box):return sum(max(v*box[k][0],v*box[k][1]) if k is not None else v for k,v in f.items())
def rng(f,box):return -B(-f,box),B(f,box)

def initial(stem):
    g={}
    for l in (HERE/'data'/('mix'+stem+'.txt')).read_text().splitlines():
        j,x,y,b,a,lo,hi,num,partner=map(int,l.strip(',').split())
        if hi-lo==K:continue
        if lo>128:lo-=K;hi-=K
        base=TRI if lo+hi>=86 else ONE
        verify(0<hi-lo<K and -96<=lo<hi<=160,'angle range')
        g[P[j]]=[Q(x,M),Q(y,M),Q(b,M),Q(a,M),relative(end(lo),base),relative(end(hi),base),base]
    return g

class Sq:
    def __init__(self,id,g,box):
        x,y,b,a,low,high,self.b=g
        self.p=((x+y)/2,(b+a)/2)
        self.r=((y-x)/2,(a-b)/2)
        verify(x<=y and b<=a,'empty centre bound')
        verify(low[0]>0 and high[0]>0 and low[1]<high[1],'invalid slope')
        tl,th=low[1]/low[0],high[1]/high[0]
        self.hi=max(abs(tl),abs(th))
        self.tl=tl;self.th=th
        cl,ch=min(low[0],high[0]),Q(1) if tl*th<=0 else max(low[0],high[0])
        self.rad=min(c-abs(s) for c,s in (low,high))/2
        self.secs=(HALF/low[0]-HALF,HALF/high[0]-HALF)
        px=radial(self.b,self.r);py=radial(J(self.b),self.r)
        for k,w in enumerate([(-px-py*self.hi,px+py*self.hi),(-py-px*self.hi,py+px*self.hi),(tl,th),(HALF/ch-HALF,HALF/cl-HALF),(-px,px),(-py,py),(cl-1,ch-1),(low[1],high[1])]):
            box[id,k]=w
        self.U,self.V,self.t,self.h,self.x,self.y,self.c,self.s=[e((id,j))for j in range(8)]
    def ax(self,k):return J(self.b,k)
    def disp(self,k):return [self.U,self.V,-self.U,-self.V][k%4]
    def px(self,z,f=None):
        a,b=relative(z,self.b)
        val=a*self.x+b*self.y
        if f is not None:val+=dot(z,f)*(1+self.c)+dot(z,J(f))*self.s
        return val
    def corner(self,m):return J(scale(plus(self.b,J(self.b)),HALF),m)

def mcp(f,g,BX,high,endpt):
    l,h=rng(f,BX);a,b=rng(g,BX)
    u,v=([(l,b),(h,a)]if high else [(l,a),(h,b)])[endpt]
    return f*v+g*u-u*v

def link(q,id,box):
    verify(0<=id<28)
    if id<16:
        x,y,h=[(q.t,q.y,q.U-q.x),(q.t,-q.x,q.V-q.y),(q.t,q.c,q.s-q.t),(q.c,q.h,-HALF*q.c-q.h)][id//4]
        high=id%4<2
        gap=h-mcp(x,y,box,high,id%2)
        return gap if high else -gap
    if id<23:
        a=q.tl+(q.th-q.tl)*(id-16)/6
        # The unit disc supports the graph of sqrt(1+t^2).
        r=1+a*a
        u=Q(isqrt(10**30*r.denominator//r.numerator),10**15)
        verify(u*u*r<=1)
        return (u*(1+a*q.t)-1)*HALF-q.h
    if id==23:
        l,h=q.secs
        return q.h-l-((h-l)/(q.th-q.tl))*(q.t-q.tl)
    z=J(ONE,id-24)
    return q.px(z)-radial(z,q.r)
def row(spec,Z,box):
    code,i,*part=spec
    p=Z[i]
    if code=='L':return link(p,*part,box)
    if code=='W':
        k,m=part
        z=J(ONE,k)
        return p.px(z,p.corner(m))+dot(z,p.p)-SIDE/2
    j,k,*w=part
    verify(i!=j and 0<=k<4)
    q=Z[j]
    n=p.ax(k);t=J(n);dp=minus(q.p,p.p)
    a,b=dot(n,dp),dot(t,dp)
    D=p.disp(k)+p.h+HALF
    if code=='F':
        index,=w
        verify(p.b==q.b)
        rp=p.rad-radial(t,p.r)
        rq=q.rad-radial(t,q.r)
        h=(max(-rp,b-rq)+Q(1,GRID),min(rp,b+rq)-Q(1,GRID))[index]
        verify(abs(h)<rp and abs(h-b)<rq,'no full chord')
        verify(a+1>radial(n,plus(p.r,q.r))+HALF*(p.hi+q.hi),'chord order')
        return D-p.t*h+q.disp(k+2)+q.h+HALF-q.t*(b-h)-a
    verify(code=='C')
    m,d,h,j1=w
    h=Q(h,100);verify(0<=h<=1 and d in (-1,0,1))
    v=plus(scale(q.corner(m),1-h),scale(q.corner(m+d),h))
    for u in (p.tl,p.th):
        nt=minus(t,scale(n,u));nn=plus(n,scale(t,u))
        l,H=rng(q.px(nt,v)-q.px(nt)+dot(nt,dp),box)
        radius=radial(nt,plus(p.r,q.r))
        verify(l-radius>-HALF and H+radius<HALF,'point outside transverse strip')
        verify(-B(q.px(nn)-q.px(nn,v),box)+dot(nn,dp)>radial(nn,plus(p.r,q.r)),'point behind centre')
    return D-a-q.px(n,v)-mcp(p.t,q.px(t,v)+b,box,True,j1)

def check(stem,proof):
    bounds=initial(stem)
    combinations=0
    for step,info in enumerate(proof):
        box={}
        Z={i:Sq(i,v,box)for i,v in bounds.items()}
        cache={}
        def evaluate(target,certificate):
            nonlocal combinations
            combinations+=1
            L=target.copy()
            for spec,w in certificate:
                verify(type(w)==int and w>0)
                key=tuple(spec)
                if key not in cache:cache[key]=row(spec,Z,box)
                for k,v in cache[key].items():L[k]=L.get(k,0)+w*v
            gap=sum(min(v*box[k][0],v*box[k][1]) if k is not None else v for k,v in L.items())
            verify(gap>0,'nonpositive margin '+str(float(gap/SCALE)))
            return gap/SCALE
        if 'conclusion' in info:
            verify(step+1==len(proof))
            return evaluate(Form(),info['conclusion']),combinations
        for i,k,r,terms in info['cuts']:
            verify(0<=k<6 and type(r)==int)
            value=Q(r,GRID)
            p=Z[i]
            if k<4:
                f=p.px(J(ONE,k//2))+p.p[k//2]-value
            else:
                value=rot(value)
                verify(value[0]>0)
                f=p.t-value[1]/value[0]
            evaluate(f*(SCALE if k%2==0 else -SCALE),terms)
            bounds[i][k]=value
    raise ValueError('missing contradiction')

def main():
    proof=json.loads((HERE/'extensions.json').read_text())
    verify(set(proof)==set(FILES))
    for stem in FILES:
        gap,n=check(stem,proof[stem])
        print(stem,'PASS',n,'combinations, positive margin at least',int(gap*10**9),'billionths')
    print('Four angle leaves excluded on their entire recorded rectangles.')
if __name__=='__main__':main()
