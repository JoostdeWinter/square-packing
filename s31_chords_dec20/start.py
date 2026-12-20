"""Check the initial 64 x 33 centre enclosures using the wlo2 cert-64 format.
All coordinates, ratios, polynomial sign tests and dual witnesses are exact.
This file only needs the Python standard library.
"""
from pathlib import Path
from hashlib import sha256
import sys
import time

DATA = Path(__file__).resolve().parent / 'data'
D, U, G = 10**6, 6*10**6, 64
MARKS = [(500000*(i+1), 875000+850000*(2*j+1-i%2))
         for i in range(11) for j in range(3)]


def require(ok, label):
    if not ok:
        raise ValueError(label)


def tokens(name, digest):
    b = (DATA/name).read_bytes()
    require(sha256(b).hexdigest() == digest, name + ' digest')
    return (int(t) for line in b.splitlines() for t in line.split())


def dot(a,b):
    return a[0]*b[0]+a[1]*b[1]


def det(a,b):
    return a[0]*b[1]-a[1]*b[0]


def triple(a,b):
    # projective line through two points (x,y,w), in the form ax+by <= c
    return (a[2]*b[1]-a[1]*b[2], a[0]*b[2]-a[2]*b[0], det(a,b))


def nonnegative(k,a,b,c):
    # Check a*t^2 + b*t + c on [k/G, (k+1)/G], including an interior minimum.
    b *= G
    c *= G*G
    if (a*k+b)*k+c < 0 or (a*(k+1)+b)*(k+1)+c < 0:
        return False
    return not (a>0 and 2*a*k < -b < 2*a*(k+1) and b*b>4*a*c)


def basic(k,m,h):
    a,b,c = h
    # Max of ax+by over the wall box, then over the four vertices about m.
    w = D*(abs(a)+abs(b))
    q = 2*(c-U*(max(a,0)+max(b,0)))
    if nonnegative(k,q-w,2*w,q+w):
        return True
    q = 2*(c-dot(h,m))
    for u,v in [(a+b,b-a),(a-b,b+a)]:
        for s in (-D,D):
            if not nonnegative(k,q+s*u,-2*s*v,q-s*u):
                return False
    return True


def children(k,i,z,r):
    require(0<=z<33 and z!=i and 0<=r<4,'nearest-mark split')
    m,p = MARKS[i],MARKS[z]
    for j in (k,k+1):
        a,b = G*G-j*j,2*j*G
        axes = [(a,b),(-b,a),(-a,-b),(b,-a)]
        ref = axes[r]
        require(dot(ref,p)>dot(ref,m),'wrong side for nearest-mark exclusion')
        for s,other in enumerate(axes):
            if s!=r:
                yield (ref[0]-other[0],ref[1]-other[1],dot(ref,m)-dot(other,p))


def inside(poly, points):
    # Every listed edge must be a supporting edge. Consecutive turns are strict.
    require(len(poly)>=3,'polygon length')
    for j,b in enumerate(poly):
        edge = triple(poly[j-1],b)
        require(dot(edge,poly[j-2])<edge[2]*poly[j-2][2],'nonpositive turn')
        for x,y,z in points:
            require(edge[0]*x+edge[1]*y<=edge[2]*z,'polygon containment')


def run():
    it = tokens('initial-64','55f320de1f4df00e8f85deaaad067c9ef65cccc5b9d520ad743a3bac59a01526')
    cert = tokens('cert-64','7d0d3eed29947bcf3590333b8ecfffd2680e5455007fefa5556f3603c2d94176')
    def get(it,n):
        return tuple(next(it) for _ in range(n))
    require(get(it,4)==(U,D,G,33) and get(cert,2)==(64,33),'header')
    for m in MARKS:
        require(get(it,3)==(1,*m),'seed')
    counts=[0,0,0]
    def check(goal):
        tag = next(cert)
        require(0<=tag<=2,'node tag')
        counts[tag]+=1
        if tag==2:
            z,r=get(cert,2)
            for h in children(k,i,z,r):
                rows.append(h)
                check(goal)
                rows.pop()
            return
        inds=get(cert,2+tag)
        require(all(0<=j<len(rows) for j in inds),'bad constraint index')
        a,b=rows[inds[0]],rows[inds[1]]
        d=det(a,b)
        if tag==0:
            s,t=det(goal,b),det(a,goal)
            require(d!=0 and s*d>=0 and t*d>=0 and
                    (s*a[2]+t*b[2]-d*goal[2])*d<=0,'invalid implication')
        else:
            c=rows[inds[2]]
            s,t=det(b,c),det(c,a)
            val=s*a[2]+t*b[2]+d*c[2]
            require((min(s,t,d)>=0 and val<0) or (max(s,t,d)<=0 and val>0),
                    'invalid empty-region witness')
    for k in range(G):
        get(it,12)
        get(it,2*next(it))
        for i,m in enumerate(MARKS):
            outer=[(*get(it,2),1) for _ in range(next(it))]
            require(all(0<=x<=U and 0<=y<=U for x,y,_ in outer),'coordinate bounds')
            rows=[get(cert,3) for _ in range(next(cert))]
            require(all(basic(k,m,h) for h in rows),'invalid starting inequality')
            inner=[]
            for _ in range(next(cert)):
                a,b,c,d=get(cert,4)
                require(b>0 and d>0,'denominator')
                inner.append((a*d,c*b,b*d))
            inside(outer,outer+inner)
            inside(inner,inner)
            for j,b in enumerate(inner):
                check(triple(b,inner[(j+1)%len(inner)]))
    require(next(it,None) is None and next(cert,None) is None,'trailing data')
    print('PASS 2112 initial polygons. Implications, contradictions, nearest-mark splits',*counts)


if __name__=='__main__':
    t=time.process_time()
    run()
    print('Initialization certificates took %.3f CPU seconds' % (time.process_time()-t))
