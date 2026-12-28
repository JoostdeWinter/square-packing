"""Exact verifier for the UUU chain. No numeric solver or floating-point arithmetic."""
from geometry import *
from math import isqrt
import json
IDS=(26,28,29,30,32,34,36,38)
SCALE=10**11
GRID=10**7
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

class Sq:
    def __init__(self,id,g,box):
        x,y,b,a,low,high,self.b=g
        self.ends=(low,high)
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

def initial(G):
    out={}
    for i in IDS:
        w=G[i]
        out[i]=w[:4]+[relative(rot(a),BASE)for a in w[4:]]+[BASE]
    out[27]=G[27][:2]
    return out

class Model:
    def __init__(m,G):
        box=m.box={'x':G[27][:2]}
        m.G=G
        m.rows=[]
        m.nlinks=0
        m.q={i:Sq(i,G[i],box)for i in IDS}
        for p in m.q.values():
            for k in range(28):m.rows.append(link(p,k,box))
            for z in (ONE,J(ONE)):
                x,y=p.px(z),p.px(J(z))
                f=dot(BASE,z)*p.U+dot(J(BASE),z)*p.V-x
                for a in range(2):
                    m.rows.append(f-mcp(p.t,y,box,True,a))
                    m.rows.append(mcp(p.t,y,box,False,a)-f)
        m.nlinks=len(m.rows)
        p=m.q[28]
        z=J(ONE,3)
        for k in range(4):m.rows.append(p.px(z,p.corner(k))+dot(z,p.p)-H)
        for i,j,k in PAIRS:m.pair(m.q[i],m.q[j],k)
        X=H-1
        for i,k,w in [(26,3,(X,-X)),(26,0,(X,H-5)),(29,2,(4-H,-X)),(36,1,(-X,X))]:
            p=m.q[i]
            n=p.ax(k)
            a,b=relative(minus(w,p.p),n)
            m.rows.append(p.disp(k)+p.h+HALF-a-b*p.t)
        for i,k,r in [(26,1,HALF),(29,0,-HALF)]:
            p=m.q[i]
            n=p.ax(k)
            a,b=relative(minus((r,H-5),p.p),n)
            A=a+n[0]*e('x')
            B=b+J(n)[0]*e('x')
            for j in range(2):
                m.rows.append(p.disp(k)+p.h+HALF-A-mcp(p.t,B,box,True,j))

    def pair(m,p,q,k):
        n=p.ax(k);t=J(n)
        a,b=relative(minus(q.p,p.p),n)
        f=p.disp(k)+q.disp(k+2)+1+p.h+q.h-a-b*q.t
        d=p.t-q.t
        def h(s,v):return min(c+v*u for c,u in s.ends)/2
        rp=radial(t,p.r);rq=radial(t,q.r)
        c=max(b+rq-h(q,1),rp-h(p,-1))
        z=min(b-rq+h(q,-1),-rp+h(p,1))
        l,r=rng(d,m.box)
        if l>=0:z=c
        elif r<=0:c=z
        if c<=z:
            m.rows.extend([f-c*d,f-z*d])
        else:
            slope=(c*r-z*l)/(r-l)
            m.rows.append(f-slope*d-(z-slope)*l)

    def variable(m,i,k):
        if i==27:
            verify(k in (0,1))
            return e('x')
        verify(k in range(6))
        p=m.q[i]
        if k>=4:return p.t
        return p.px(J(ONE,k//2))+p.p[k//2]

def check(G,proof):
    bounds=initial(G)
    combinations=0
    for step,info in enumerate(proof):
        model=Model(bounds)
        def evaluate(target,certificate):
            nonlocal combinations
            combinations+=1
            L=target.copy()
            for row,w in certificate:
                verify(type(row)==int and 0<=row<len(model.rows) and type(w)==int and w>0)
                for k,v in model.rows[row].items():L[k]=L.get(k,0)+w*v
            gap=-B(Form((k,-v) for k,v in L.items()),model.box)
            verify(gap>0,'nonpositive proof margin at step '+str(step))
            return gap/SCALE
        if 'conclusion' in info:
            verify(step+1==len(proof))
            return evaluate(Form(),info['conclusion']),combinations
        for i,k,r,terms in info['cuts']:
            verify(type(i)==type(k)==type(r)==int)
            value=Q(r,GRID)
            f=model.variable(i,k)
            if k<4:f-=value
            else:
                value=rot(value)
                verify(value[0]>0)
                f-=value[1]/value[0]
            evaluate(f*(SCALE if k%2==0 else -SCALE),terms)
            bounds[i][k]=value
    raise ValueError('missing contradiction')

def run(G,proof):
    geometry(G)
    print('PASS directed separators, chord stacks and corner replacements.')
    gap,n=check(G,proof)
    print('PASS',n,'positive combinations, final margin at least',int(gap*10**9),'billionths.')
    print('The UUU boxes are excluded at side',str(SIDE.numerator)+'/'+str(SIDE.denominator))
if __name__=='__main__':run(inputs(),json.loads((HERE/'proof.json').read_text()))
