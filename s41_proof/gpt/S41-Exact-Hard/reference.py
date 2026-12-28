"""Exact upper certificate for s(41). Python 3 + SymPy. No input files."""
from collections import Counter
import csv
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import argparse
from sympy import QQ, Matrix
from sympy.polys.fields import field


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


# Endpoints stored as arbitrary-precision integers in units of 10^-115.
D = 10**115
class I:
    def __init__(self, lo, hi=None):
        if hi is None:
            v = Q(lo)*D
            lo, hi = v//1, -((-v)//1)
        require(type(lo) is int and type(hi) is int and lo <= hi, 'invalid endpoints')
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        b = iv(other)
        return I(self.lo+b.lo, self.hi+b.hi)
    __radd__ = __add__

    def __sub__(self, other):
        return self + (-iv(other))

    def __rsub__(self, other):
        return iv(other) + (-self)

    def __mul__(self, other):
        b = iv(other)
        prod = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return I(min(prod)//D, -((-max(prod))//D))
    __rmul__ = __mul__

    def __truediv__(self, other):
        b = iv(other)
        require(b.lo*b.hi > 0, 'denominator can vanish')
        return self * I(D**2//b.hi, -((-D**2)//b.lo))

    def mag(self):
        return max(abs(self.lo),abs(self.hi))


def iv(x):
    return x if isinstance(x,I) else I(x)


# Centre and half-width for (half board side, tan(theta1/2), tan(theta2/2)).
CENTRE = (
    '3.46334654723440111579053945678010447434072894920323560221336353732981999142877314168058236922112',
    '0.328967037313882293647167746242494867809212714594170250587225481170536024796369259823040700904329',
    '0.282648957438875715093769755295867617496900169229191745811295133516487597113633951637791072083026')
RADIUS = D//10**80

# Free coordinates from the binary64 readings of PACKING in Gemini's proof41.txt.
RAW = {
    9: (Q(-5282319238943785,144115188075855872), Q(3575631050034721,4503599627370496)),
    32: (Q(-6321877522203217,18014398509481984), Q(-7300187072532847,18014398509481984)),
    33: (Q(-1295823929173737,1125899906842624), Q(-4527513774203655,4503599627370496)),
    34: (Q(-2551737466862145,2251799813685248), Q(586203105133275,2251799813685248)),
    35: (Q(-544143829366777,281474976710656), Q(-1530060795803893,4503599627370496)),
    36: (Q(-8792298349717103,4503599627370496), Q(76867128318589,35184372088832)),
    38: (Q(-323374464519617,281474976710656), Q(1694085814985087,1125899906842624))}


def geometry(H,p,q,mode="algebraic"):
    # Same construction as evalEqs and buildExactPacking in Gemini's check.cpp.
    # All operations work both over intervals and over Q(H,p,q).
    one = H*0+1
    h = one/2
    c1,s1 = (1-p*p)/(1+p*p),2*p/(1+p*p)
    c2,s2 = (1-q*q)/(1+q*q),2*q/(1+q*q)
    u26=(H-1)*c1+(H-5)*s1-h
    v26=-(H-1)*s1+(1-H)*c1+h
    u28=u26-1
    v28=(-H+(c1+s1)*h-u28*s1)/c1
    u30=(H-3)*c1+(H-4)*s1-h
    u27,v27=u30+1,v26+1
    u31=u30-1
    v31=(-H+1+(c1+s1)*h-u31*s1)/c1
    x40=-H+(c2+s2)*h
    y40=(v31+2+h+s1*(x40+(c2+s2)*h))/c1-(s2-c2)*h
    u39=c2*x40+s2*y40+1
    v39=(v28+4+h-(-s1*(u39*c2+(c2+s2)*h)+c1*(u39*s2+(s2-c2)*h)))/(s1*s2+c1*c2)
    v37=v39+1
    u37=(-H+(c2+s2)*h+v37*s2)/c2
    E = (u27*s1+v27*c1+(c1+s1)*h-(H-4),
         u37+1+h-((H-5)*c2+(H-1)*s2),
         u39+1+h-((H-4)*c2+(H-2)*s2))
    basis = [(one,one-1),(c1,s1),(c2,s2)]
    # Seven formerly rounded coordinates, fixed by seven contact equations.
    u35=(1-H)*c1+(3-H)*s1+h             # 2 against 35
    u34=u35+1                           # 35 against 34
    y9=(u34+h-(H-4)*c1)/s1+h           # 34 against 9
    u32=(y9-h-(c1+s1)*h-(v28+3)*c1)/s1 # 9 against 32
    u33=u32-1                           # 32 against 33
    v38=-(H-4)*s2+(y9+h)*c2+h          # 9 against 38
    v36=v38+1                           # 38 against 36
    require(mode in ('algebraic','original','slide'),'unknown construction')
    if mode != 'algebraic':
        y9=one*RAW[9][1]
        u32,u33,u34,u35 = [c1*x+s1*y for x,y in (RAW[i] for i in [32,33,34,35])]
        v36,v38 = [-s2*x+c2*y for x,y in (RAW[i] for i in [36,38])]
        if mode == 'slide':
            u34 = u34 + Q(1,10**15)
            u35 = u35 + Q(16,10**16)
    pts = [(-H+(2*i+1)*h,-H+(2*j+1)*h,0)
           for i,j in [(0,0),(0,1),(0,2),(1,0),(1,1),(2,0),(3,0)]]
    pts.extend([(-H+h,H-h,0),(H-h,-H+h,0),(H-7*h,y9,0)])
    pts.extend((H-(2*i+1)*h,H-(2*j+1)*h,0)
               for i,n in enumerate([5,4,4,2,1]) for j in range(n))
    def add(k,u,v):
        c,s=basis[k]
        pts.append((u*c-v*s,u*s+v*c,k))
    for u,v in [(u26,v26),(u27,v27),(u28,v28),(u30,v28+1),(u30,v28+2),(u31,v31)]:
        add(1,u,v)
    for u,v in [(u32,v28+3),(u33,v31+1),(u34,v28+4),(u35,v31+2)]:
        add(1,u,v)
    for u,v in [(u37+1,v36),(u37,v37),(u39+1,v38),(u39,v39)]:
        add(2,u,v)
    pts.append((x40,y40,2))
    require(len(pts)==41, 'wrong square count')
    return E,basis,pts


def eval_poly(poly, box):
    total = I(0)
    for powers, a in poly.items():
        term = I(Q(int(a.numerator),int(a.denominator)))
        for x,e in zip(box,powers):
            for _ in range(e):
                term = term*x
        total = total+term
    return total


def certify_root(E, centre=CENTRE, radius=RADIUS):
    # Banach contraction x -> x - R F(x) for the three numerator polynomials.
    mid = [I(t) for t in centre]
    require(all(t.lo==t.hi for t in mid), 'inexact centre')
    box = [I(t.lo-radius,t.hi+radius) for t in mid]
    for e in E:
        d=eval_poly(e.denom,box)
        require(d.lo*d.hi>0, 'singular equation')
    F = [e.numer for e in E]
    J = [[eval_poly(f.diff(j),box) for j in range(3)] for f in F]
    A = Matrix([[Q(z.lo+z.hi,2*D) for z in row] for row in J])
    B = A.inv()
    R = [[I(Q(B[i,j])) for j in range(3)] for i in range(3)]
    def dot(v,w):
        return sum(t*s for t,s in zip(v,w))
    norm = max(sum((int(i==j)-dot(row,col)).mag() for j,col in enumerate(zip(*J)))
               for i,row in enumerate(R))
    fmid = [eval_poly(f,mid) for f in F]
    residual = max(dot(row,fmid).mag() for row in R)
    require(norm<D and residual*D+norm*radius < radius*D, 'root contraction failed')
    if radius!=RADIUS:
        require(norm<D//10**5,'wide box norm')
        print('Uniqueness on the larger box certified. Infinity norm < 1e-5.')
        return box
    require(norm<D//10**76 and residual<D//10**95,'loose root bounds')
    print('Root certified. Infinity norm < 1e-76. Centre displacement < 1e-95.')
    return box


def angle(t):
    require(0<t.lo and t.hi<D,'atan domain')
    s=I(0)
    z=t
    for i in range(30):
        s=s+z/(2*i+1)
        z=-z*t*t
    return 2*(s+I(0,z.hi)) # alternating series, next term z/61


def bridge(box):
    half=box[0]
    side=Q(2*half.hi,D)
    target=Q.from_float(6.92669309446881)
    require(half.lo>0 and side<min(target,Q('6.92669309446881')),'side outside search')
    print('L* below decimal and binary64 target. Binary64 clearance >',
          (target-side)*10**19//1,'times 10^-19')
    for t,c in zip([half,angle(box[1]),angle(box[2])],[3.4633465472344009,0.63563150821772252,0.55092677460691619]):
        require((t-I(Q.from_float(c))).mag()<D//10**14,'outside original box')
    print('H and both angles within 1e-14 of original binary64 ROOT.')
    print('Enclosure for L* = 2H, endpoints divided by 10^80:')
    print(2*half.lo//RADIUS, -((-2*half.hi)//RADIUS))


def certify_zero(g,E,box):
    if g == 0:
        return 'identity'
    for k,e in enumerate(E,1):
        m = g/e
        d = eval_poly(m.denom,box)
        if d.lo*d.hi>0:
            require(m*e==g,'invalid rational function identity')
            return 'E'+str(k)
    raise ValueError('unproved gap ' + str(g))


def abs_signed(z):
    if z.lo > 0:
        return 1
    if z.hi < 0:
        return -1
    raise ValueError('projection sign is ambiguous')


def wall(H,basis,pts,i,axis,sign):
    c,s = basis[pts[i][2]]
    return H-sign*pts[i][axis]-(c+s)/2


def pair(basis,pts,i,j,k,signs=None):
    x,y,a=pts[i]
    u,v,b=pts[j]
    c,s=basis[a]
    nx,ny=[(c,s),(-s,c),(-c,-s),(s,-c)][k]
    z = (u-x)*nx+(v-y)*ny
    if a==b:
        return z-1,None
    d,t=basis[b]
    # Support of j on this normal is (|dot(n,e1)| + |dot(n,e2)|) / 2.
    r,w=nx*d+ny*t, -nx*t+ny*d
    if signs is None:
        signs=abs_signed(r),abs_signed(w)
    return z-(1+signs[0]*r+signs[1]*w)/2,signs


def verify(mode="algebraic"):
    K,H,p,q=field('H,p,q',QQ)
    E,B,P=geometry(H,p,q,mode)
    box=certify_root(E)
    bridge(box)
    # A radius 1e-10 covers the image of the whole original H and angle box.
    # On (0,pi/2), the derivative of tan(theta/2) is at most 1.
    wide=certify_root(E,radius=D//10**10)
    geometry(*wide)  # check all denominators on the larger box too
    half=box[0]
    _,b,old=geometry(*box,mode="original")
    oldgap=[pair(b,old,i,j,k)[0] for i,j in [(2,35),(35,2)] for k in range(4)]
    require(-1514*D//10**18 < max(t.lo for t in oldgap)
            and max(t.hi for t in oldgap) < -1513*D//10**18,'original overlap regression')
    print('Original pair (2,35) maximum separating gap between -1.514e-15 and -1.513e-15.')
    _,b,pts=geometry(*box,mode=mode)
    diff=max((z-w).mag() for u,v in zip(pts,old) for z,w in zip(u[:2],v[:2]))
    require(diff<D//10**13,'unexpected displacement')
    print('Maximum coordinate change <',diff*10**19//D+1,'times 10^-19')
    require(all(c.lo>0 and s.lo>=0 for c,s in b),'invalid wall support signs')
    for c,s in B:
        require(c*c+s*s==1, 'non-unit orientation')
    rows=[]
    def record(kind,i,j,axis,g,sym):
        require(g.hi>=0,f'strictly negative gap for {kind} {i} {j}, axis {axis}')
        proof='strict' if g.lo>0 else certify_zero(sym(),E,box)
        rows.append((kind,i,j,axis,proof,g.lo if proof=='strict' else 0))
    for i in range(41):
        for axis in (0,1):
            for sign in (-1,1):
                g=wall(half,b,pts,i,axis,sign)
                record('wall',i,'','xy'[axis]+('+' if sign==1 else '-'),g,
                       lambda:wall(H,B,P,i,axis,sign))
    for a,d in combinations(range(41),2):
        dirs=[]
        for i,j in [(a,d),(d,a)]:
            for k in range(4):
                g,sg=pair(b,pts,i,j,k)
                dirs.append((g,i,j,k,sg))
        # One nonnegative separating gap suffices. For contact classification
        # verify every remaining candidate as well (including corner ties).
        g,i,j,k,sg=max(dirs,key=lambda t:t[0].lo)
        record('pair',i,j,k,g,lambda:pair(B,P,i,j,k,sg)[0])
        if g.lo<=0:
            for z,i,j,k,sg in dirs:
                if z.hi>=0:
                    require(z.lo<=0,'contact classification failed')
                    certify_zero(pair(B,P,i,j,k,sg)[0],E,box)
    for kind,n,touches in [('wall',164,24),('pair',820,77 if mode=='slide' else 84)]:
        stats=Counter(r[4] for r in rows if r[0]==kind)
        print(kind,n,dict(stats))
        require(sum(stats.values())==n and stats['strict']==n-touches,'wrong counts')
    print('PROVED s(41) <= L*. No global lower-bound conclusion.')
    return rows


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('csv',nargs='?',type=Path,help='write all 984 gap witnesses')
    parser.add_argument('--mode',choices=['algebraic','slide','original'],default='algebraic',
                        help='original intentionally fails on pair (2,35)')
    args=parser.parse_args()
    rows=verify(args.mode)
    if args.csv:
        with args.csv.open('w',newline='') as f:
            w=csv.writer(f)
            w.writerow(['kind','i','j','normal','proof','gap_lower_times_10^115'])
            w.writerows(rows)
