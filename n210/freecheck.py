"""Independently cross-check polynomial contact certificates with integer intervals.
Requires Python, NumPy and SymPy. Reads only the certificate JSON.
"""
import json,sys,math,itertools
import sympy as sp
import numpy as np
from fractions import Fraction as Q
D=10**100
R=10**22 # radius 10^-78 in D units

def check(test):
    if not test: raise ValueError('check failed')

def normalize(d):
    n=d['n']
    check(type(n)==int and n>0 and type(d['stationary'])==bool)
    check(type(d.get('centered',False))==bool)
    check(type(d.get('pivot',0))==int and (d.get('centered') or d.get('pivot',0)==0))
    check(len(d['frames'])==n and len(d['terms'])==2*n and len(d['other'])>0)
    check(all(type(i)==int and 0<=i<len(d['other']) for i in d['frames']))
    if not d.get('centered'):
        d['terms']=[[i,m,1,0] for i,m in d['terms']]
    for i,m,g,h in d['terms']:
        check(all(type(a)==int for a in (i,m,g,h)))
        check(-1<=i<len(d['other']) and g in (-1,1) and h in (-1,0,1))
    for i,k,j,sg in d['walls']:
        check(all(type(a)==int for a in (i,k,j,sg)))
        check(0<=i<n and k in (0,1) and j in (0,1) and sg in (-1,1))
    for i,j,k,w,a,b in d['pairs']:
        check(all(type(z)==int for z in (i,j,k,w,a,b)))
        check(0<=i<n and 0<=j<n and i!=j and k in (0,1) and w in (-1,1) and a in (-1,1) and b in (-1,1))

def contacts(d):
    x=sp.symbols('x:'+str(len(d['other'])))
    L=x[0]
    def pose(i):
        t=x[d['frames'][i]] if d['frames'][i] else 0
        c,s,h=1-t**2,2*t,1+t**2
        a,b=[(2*g*x[k] if k>=0 else 0)+m+coef*L for k,m,g,coef in d['terms'][2*i:2*i+2]]
        return (a,b), (a*c-b*s,a*s+b*c), (c,s), h
    def add(expr):
        v=sorted(expr.free_symbols,key=lambda z:int(str(z)[1:]))
        poly=sp.Poly(expr,*v,domain=sp.ZZ)
        rows.append({tuple(int(str(z)[1:]) for z,n in zip(v,exps) for _ in range(n)):int(c) for exps,c in poly.terms()})
    rows=[]
    for i,k,j,sign in d['walls']:
        local,world,(c,s),h=pose(i)
        absolute=world[k]+(h*(L+d.get("pivot",0)) if d.get('centered') else 0)
        gap=absolute if j==0 else 2*h*L-absolute
        add(gap-c-sign*s)
    for i,j,k,w,a,b in d['pairs']:
        local,_,(c,s),h=pose(i)
        _,world,(C,S),H=pose(j)
        u,v=(c,s) if k==0 else (-s,c)
        # World-space supporting normal, before division by h.
        gap=u*world[0]+v*world[1]-local[k]*h*H
        add(w*gap-h*H-a*(c*C+s*S)-b*(c*S-s*C))
    keys=sorted(set().union(*(row.keys() for row in rows)))
    M=sp.Matrix([[row.get(k,0) for k in keys] for row in rows])
    piv=M.T.rref()[1]
    inds=sorted(set(i for row in rows for k in row for i in k))
    check(inds[0]==0 and max(inds)<len(x))
    F=[{tuple(inds.index(i) for i in k):v for k,v in rows[r].items()} for r in piv]
    n=len(inds)
    if d['stationary']:
        grad=[{} for _ in range(n)];grad[0][()]=-1
        for j,row in enumerate(F):
            for m,c in row.items():
                for a,i in enumerate(m):
                    k=m[:a]+m[a+1:]+(n+j,)
                    grad[i][k]=grad[i].get(k,0)+c
        F.extend(grad)
    return F,inds

def root(d):
    normalize(d)
    F,inds=contacts(d);u=d['root'];n=len(u)
    check(type(d['scale'])==int and d['scale']==D and n==len(F) and all(type(z)==int for z in u))
    # Integer Jacobian at the centre, all rows scaled by D^5.
    den=D**5
    J=np.zeros((n,n),dtype=object)
    ff=np.zeros(n,dtype=object)
    coeff=0
    for j,row in enumerate(F):
        coeff=max(coeff,sum(abs(c) for c in row.values()))
        for m,c in row.items():
            check(len(m)<=5)
            v=c*D**(5-len(m))
            ff[j]+=v*math.prod(u[i] for i in m)
            for k,i in enumerate(m):
                J[j,i]+=v*D*math.prod(u[t] for t in m[:k]+m[k+1:])
    # Floating inverse is only a guess for the integer preconditioner.
    W=10**25
    guess=np.linalg.inv(np.asarray(J/den,dtype=float))
    B=np.array([[int(round(t*W)) for t in row] for row in guess],dtype=object)
    err=W*den*np.eye(n,dtype=object)-B@J
    e=max(sum(abs(row)) for row in err)
    b=max(sum(abs(row)) for row in B)
    v=max(abs(B@ff))
    # For degree at most five, H bounds every row's sum of absolute second partials.
    bound=1+max(abs(z) for z in u)//D+1
    H=20*coeff*bound**3
    q=Q(e,W*den)+Q(R*b*H,D*W)
    res=Q(v,W*den)
    check(q<Q(1,2) and res<Q(R,2*D))
    vals=[]
    for i,x in enumerate(d['other']):
        if i in inds:
            check(x is None)
            v=u[inds.index(i)]
            vals.append(IV(v-R,v+R))
        else:
            check(type(x)==int)
            vals.append(IV(x,x))
    print('Contraction check',len(F),float(q),float(res),flush=True)
    return vals

class IV:
    def __init__(self,l,r=None):
        self.l=l;self.r=l if r is None else r
    def __neg__(a):return IV(-a.r,-a.l)
    def __abs__(a):return IV(max(0,a.l,-a.r),max(-a.l,a.r))
    def __add__(a,b):return IV(a.l+b.l,a.r+b.r)
    def __sub__(a,b):return IV(a.l-b.r,a.r-b.l)
    def __mul__(a,b):
        x=[i*j for i in [a.l,a.r] for j in [b.l,b.r]]
        return IV(min(x)//D,-((-max(x))//D))
    def inv(a):
        check(a.l>0)
        return IV(D**2//a.r,-((-D**2)//a.l))
    def half(a):return IV(a.l//2,-((-a.r)//2))
    def zero(a):return a.l<=0<=a.r

def linear(t,x):
    k,m,g,h=t
    y=x[k] if k>=0 else IV(0)
    z=(x[0] if h==1 else -x[0] if h==-1 else IV(0))
    return (y if g==1 else -y)+IV(m*D//2)+z.half()

def geometry(d,x):
    n=d['n'];frames=d['frames'];tt=d['terms'];check(len(frames)==n and len(tt)==2*n)
    I=IV(D);Z=IV(0);L=x[0]
    poses=[]
    for i,k in enumerate(frames):
        t=x[k] if k else Z;coef=(I+t*t).inv()
        c=(I-t*t)*coef;s=(t+t)*coef
        a,b=[linear(term,x) for term in tt[2*i:2*i+2]]
        offset=(L+IV(d.get("pivot",0)*D)).half() if d.get("centered") else Z
        poses.append((a*c-b*s+offset,a*s+b*c+offset,c,s))
    walls={(i,k,j):sign for i,k,j,sign in d['walls']}
    pairs={(min(i,j),max(i,j)):(i,j,k,w,a,b) for i,j,k,w,a,b in d['pairs']}
    for i,(X,Y,c,s) in enumerate(poses):
        half=(abs(c)+abs(s)).half()
        for k,r in enumerate([X,Y]):
            for j,gap in enumerate((r-half,L-r-half)):
                if gap.l>=0:continue
                if (i,k,j) in walls:
                    check(c.l>0 and (s if walls[i,k,j]==1 else -s).l>0 and gap.zero())
                else:
                    idx,m,sign,h=tt[2*i+k]
                    # Require exact cancellation of the constant and side terms.
                    col=(1 if d.get('centered') else 0)+h+(2*sign if idx==0 else 0)
                    check(not frames[i] and idx in (-1,0) and m+d.get("pivot",0)==1-2*j and col==2*j)
    count=0;direct=0
    for i,j in itertools.combinations(range(n),2):
        X,Y,c,s=poses[i];U,V,C,S=poses[j];dx=U-X;dy=V-Y
        if abs(dx).l>2*D or abs(dy).l>2*D:continue
        count+=1
        if (i,j) in pairs:
            a,b,k,w,sg,sh=pairs[i,j]
            X,Y,c,s=poses[a];U,V,C,S=poses[b];dx=U-X;dy=V-Y
            u,v=(c,s) if k==0 else (-s,c)
            ax=dx*u+dy*v
            cos=c*C+s*S;sin=c*S-s*C
            check((cos if sg==1 else -cos).l>0 and (sin if sh==1 else -sin).l>0)
            check(((ax if w==1 else -ax)-(I+abs(cos)+abs(sin)).half()).zero())
        elif frames[i]==frames[j] and any(tt[2*i+k][0]==tt[2*j+k][0] and tt[2*i+k][2:]==tt[2*j+k][2:] and abs(tt[2*i+k][1]-tt[2*j+k][1])>=2 for k in (0,1)):
            continue
        else:
            direct+=1
            r=(I+abs(c*C+s*S)+abs(c*S-s*C)).half()
            check(max(abs(dx*u+dy*v).l for u,v in [(c,s),(-s,c),(C,S),(-S,C)])>=r.r)
    print('PASS geometry',n,'near pairs',count,'independent interval inequalities',direct,flush=True)

if len(sys.argv)<2:
    raise SystemExit('Usage: python freecheck.py caseNNN.json [...]')
for path in sys.argv[1:]:
    d=json.load(open(path)); print(path,flush=True)
    x=root(d);geometry(d,x)
