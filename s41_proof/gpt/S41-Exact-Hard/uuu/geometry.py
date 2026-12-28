"""Exact geometric reduction for the UUU boxes. All angle parameters are tangents of half angles."""
import ast,csv
from fractions import Fraction as Q
from pathlib import Path
from itertools import product

HERE=Path(__file__).resolve().parent
M=4_000_000
K=192
ONE=(Q(1),Q(0))
HALF=Q(1,2)
SIDE=Q('6.92669309446881')
H=SIDE/2
BASE=(Q(55,73),Q(48,73))
CUT=ast.literal_eval('['+(HERE/'grid_192_48.h').read_text().split('={')[1].split('}')[0]+']')
def verify(a,reason='consistency failure'):
    if not a:raise ValueError(reason)
verify(len(CUT)==K+1 and CUT[0]==0 and CUT[K]==4096 and all(a<b for a,b in zip(CUT,CUT[1:])))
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
def halfangle(k):
    verify(-K<k<K)
    c,s=end(k)
    return s/(1+c)
def relative(z,base):return dot(base,z),dot(J(base),z)
def abounds(v):return (v[4],v[5])
def corners(v):return product(v[:2],v[2:4])

def readcsv(path):
    d={}
    with open(path)as file:
        for r in csv.DictReader(file):
            if r['stratum']!='UUU':continue
            i=int(r['local_label'])
            verify(i not in d)
            v=[Q(int(r[k]),M)for k in ('x_min','x_max','y_min','y_max')]
            v.extend(halfangle(int(r[k]))for k in ('bin_lo','bin_hi'))
            d[i]=v
    verify(sorted(d)==list(range(41)))
    return d

def hull(*boxes):
    return {i:[(max if k%2 else min)(b[i][k]for b in boxes)for k in range(6)]for i in range(41)}

def inputs():return hull(readcsv(HERE/'narrow.csv'),readcsv(HERE/'orbit.csv'))

# Positive half-angle denominator cleared. Check A cos + B sin + C < 0.
def negative(A,B,C,l,r):
    a,b,c=C-A,2*B,A+C
    if (a*l+b)*l+c>=0 or (a*r+b)*r+c>=0:return False
    if a<0 and 2*a*l+b>0 and 2*a*r+b<0:return 4*a*c-b*b>0
    return True

def outside_axis(v,w,k):
    """Prove that separation along J^k u_v directed from v to w is impossible."""
    l,r=abounds(v)
    a,b=abounds(w)
    verify(all(dot(rot(t),rot(p))>0 for t,p in product((l,r),(a,b))),'large angle difference')
    pts=sorted({l,r}|{q for q in (a,b) if l<q<r})
    for i,j in zip(pts,pts[1:]):
        if i>=b or j<=a:
            # At either endpoint angle beta, 2 times the half-width sum
            # is 1 + cos(alpha-beta) + sign sin(alpha-beta).
            sign=1 if i>=b else -1
            terms=[]
            for t in (a,b):
                c,s=rot(t)
                terms.append((c-sign*s,s+sign*c,1))
        else:
            terms=[(0,0,2)]
        for p,q in product(corners(v),corners(w)):
            x,y=J(minus(q,p),-k)
            for u,z,h in terms:
                if not negative(2*x-u,2*y-z,-h,i,j):return False
    return True

def inside(p,v):
    for q in corners(v):
        for k in range(4):
            x,y=J(minus(p,q),-k)
            verify(negative(x,y,-HALF,*abounds(v)),'point not strictly inside')

def exception(G):
    # A putative separator along the first axis of 34 confines 38 to a
    # small corner of its box, where it has a point in common with 24.
    w=G[38].copy()
    for pos,val in [(0,Q('-1.13')),(2,Q('1.56')),(4,Q('0.405'))]:
        left=w.copy()
        verify(w[pos]<val<w[pos+1])
        left[pos+1]=val
        verify(outside_axis(G[34],left,0),'34–38 exceptional separator')
        w[pos]=val
    p=Q('-.454'),Q('1.575')
    inside(p,w)
    inside(p,G[24])

PAIRS=[(26,28,2),(28,29,1),(29,30,1),(30,32,1),(32,34,1),(34,38,1),(38,36,1)]
FIXED=[(26,8,3),(26,14,0),(29,6,2),(36,7,1),(26,27,1),(29,27,0)]
def separators(G):
    for pair in PAIRS+FIXED:
        i,j,k=pair
        for a,b in [(i,j),(j,i)]:
            for t in range(4):
                if a==i and t==k:continue
                if pair in PAIRS and a==j and t==(k+2)%4:continue
                if outside_axis(G[a],G[b],t):continue
                if (a,b,t)==(34,38,0):exception(G)
                else:raise ValueError('additional separator '+str((i,j,a,t)))

def stack(G,chain,axis,direction,transverse):
    # Verify both full-length chords at each endpoint of the range
    # of transverse offsets. Consecutive midpoints cannot be reversed.
    prev=None
    for i in chain:
        v=G[i]
        l,r=abounds(v)
        ang=max(abs(l),abs(r))
        c,s=rot(ang)
        delta=max(abs(x-y)for x,y in product(v[2-2*axis:4-2*axis],transverse))
        verify(2*delta<c-s,'no full stack chord '+str(i))
        a,b=sorted(direction*x for x in v[2*axis:2*axis+2])
        low,high=a-delta*s/c,b+delta*s/c
        if prev is not None:verify(prev-low<1,'stack order')
        prev=high

def stack_tip(G,i,j,flip):
    # In local coordinates the positive corner of i must project at least
    # as far as the nominal tip in the direction from i to j.
    u,v=abounds(G[i])
    if flip:u,v=-v,-u
    slopes=[]
    for a in abounds(G[j]):
        c,s=rot(a)
        verify(c>0 and s>0)
        slopes.append(c/s if flip else s/c)
    lo,hi=min(slopes),max(slopes)
    c,s=rot(max(v,Q(0)))
    c1,s1=rot(max(-u,Q(0)))
    d=1-H+Q('2.8')
    verify(lo>s/c and (lo-s/c)*c*(1-max(v,Q(0)))>=d,'positive stack tilt')
    verify((hi+s1/c1)*max(-u,Q(0))<=d,'negative stack tilt')

def projections(G):
    for i in (7,8):
        v=G[i]
        for j in (0,1):
            verify(all(abs(x)>=H-1 for x in v[2*j:2*j+2]) and v[2*j]*v[2*j+1]>0)
        verify(v[0]>0>v[3] if i==8 else v[2]>0>v[1])
    stack(G,[0,3,5,6],0,1,[Q('-2.8')])
    stack(G,[10,11,12,13,14],1,-1,[Q('2.8')])
    stack_tip(G,6,29,False)
    stack_tip(G,14,26,True)
    p=G[27]
    radius=Q('0.4')
    for s,chain in [(1,[15,16,17,18]),(-1,[19,20,21,22])]:
        # The chord is at x_27 plus or minus 0.4, not a single fixed x.
        xx=[x+s*radius for x in p[:2]]
        stack(G,chain,1,-1,xx)
        c0,s0=rot(max(map(abs,abounds(p))))
        verify(2*radius<c0-s0)
        # Compare the terminal chord midpoint to the last of the four.
        v=G[chain[-1]]
        c1,s1=rot(max(map(abs,abounds(v))))
        verify(p[3]+radius*s0/c0 < v[2]-s1/(2*c1)+1)
    for i in (26,29):
        for t in abounds(G[i]):
            c,s=rot(t)
            verify(c>0 and s>0)
            A=s/c if i==26 else c/s
            verify(A*max(map(abs,abounds(p)))+abs(1-A)<2*radius,'tip of 27')

def geometry(G):
    for i,v in G.items():
        verify(v[0]<v[1] and v[2]<v[3] and -1<v[4]<v[5]<1)
    separators(G)
    projections(G)

if __name__=='__main__':
    geometry(inputs())
    print('PASS directed separators, chord stacks and corner replacements.')
