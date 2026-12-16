"""Verify an exported symmetric density on a general tensor grid."""
from pathlib import Path
from fractions import Fraction as F
from math import floor,ceil
import sys,tempfile,argparse
sys.path.insert(0,str(Path(__file__).parent/'upstream'))
import geometry as geo
if not __debug__:raise SystemExit('enable assertions')
def load(filename, *, mass_only=False):
    lines=Path(filename).read_text().splitlines()
    n,V,N,S,D=map(int,lines[0].split())
    z=list(map(int,lines[1].split()))
    c=list(map(int,lines[2].split()))
    assert 0<n<325 and 0<V<18*S and S>0 and D>0
    assert len(z)==N+1 and z[0]==0 and z[-1]==V
    assert all(v+w==V for v,w in zip(z,z[::-1]))
    assert all(a<b for a,b in zip(z,z[1:]))
    f=(N+1)//2
    assert len(c)==f*(f+1)//2 and min(c)>=0
    rows=[]
    total=0
    for i in range(N):
        for j in range(N):
            p,q=sorted((min(i,N-1-i),min(j,N-1-j)))
            v=c[p+q*(q+1)//2]
            if not v:continue
            mass=(z[i+1]-z[i])*(z[j+1]-z[j])*v
            total+=mass
            # A tile centered in the lower-left quadrant cannot reach either
            # axis beyond half the board plus 3/4. Discarding cells never adds mass.
            if mass_only:continue
            if 4*z[i]>2*V+3*S or 4*z[j]>2*V+3*S:continue
            rows.append(((F(z[i],S),F(z[j],S),F(z[i+1],S),F(z[j+1],S)),F(mass,S*S*D)))
    assert total<n*S*S*D
    return n,F(V,S),F(total,S*S*D),rows
def verify(path,work,binary,workers,depth):
    n,L,mass,rows=load(path)
    print('grid',n,'L',L,'mass',mass,'deficit',float(n-mass),'rectangles',len(rows),flush=True)
    def box(span,p,q):
        return floor(span),floor(span),ceil(geo.G*L/2),ceil(geo.G*L/2)
    geo.replay(work,binary,workers,f'grid n={n} L={L}',rows,box,lambda j:depth)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('paths',nargs='+')
    a.add_argument('--depth',type=int,default=5)
    a.add_argument('--workers',type=int,default=3)
    args=a.parse_args()
    with tempfile.TemporaryDirectory() as d:
        path=Path(d)
        exe=geo.compile_checker(path,'coverage')
        for q in args.paths:verify(q,path,exe,args.workers,args.depth)
