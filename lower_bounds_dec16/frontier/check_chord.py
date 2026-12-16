"""Independent checks at chosen rational tilts, for every horizontal position.
This deliberately does not interpolate between chosen angles. The parent
slices checker is required to establish coverage at the other angles.
"""
import csv,sys,math,time,argparse
from pathlib import Path
from collections import defaultdict
if not __debug__:raise SystemExit("Enable assertions")
S=10**12
V=10**8

def load(path):
    lines=path.read_text().splitlines()
    n,L,T,D,N=map(int,lines[0].split())
    z,f,g=[list(map(int,line.split())) for line in lines[1:]]
    k,u=divmod(L,S)
    assert len(f)==len(g)==N and len(z)==N+1
    assert all(v>=0 for v in f+g) and min(z)==0 and max(z)==L
    assert all(x<y for x,y in zip(z,z[1:]))
    avail=sum((a*L+b*k*(S-u))*(y-x) for a,b,x,y in zip(f,g,z,z[1:]))
    assert avail<n*S*S*T
    return n,L,u,T,D,z,f,g

def check_theta(row,v):
    n,L,u,T,D,z,f,g=row
    A=D*D-v*v
    B=2*v*D
    R=D*D+v*v
    assert A*A+B*B==R*R and 0<v<D
    A,B=sorted((A,B))
    # Transverse coordinate unit is 1/(R^2 S).
    w=R*R
    a=A*R*S
    b=B*R*S
    span=a+b
    area=A*B*S
    bound=2*area*T*w*S
    # At an ordinary density knot, derivative changes by jump times
    # entering slope in the chord. Accumulate every slope change at
    # exact angular and position coordinates, without spatial rounding.
    cuts=[(0,1,0),(a,-1,0),(b,-1,0),(span,1,0)]
    for s,sign in [(u,1),(S,-1),(S+u,1)]:
        c=A*B*s
        if c<a:
            cuts.extend(((c,0,sign),(a,0,-sign),(b,0,-sign),(span-c,0,sign)))
    events=defaultdict(int)
    events[0]=0
    hi=w*L-span
    events[hi]=0
    ff=gg=0
    for t,h,j in zip(z,[*f,0],[*g,0]):
        if h!=ff or j!=gg:
            for y,df,dg in cuts:
                events[t*w-y]+=(h-ff)*df+(j-gg)*dg
            ff,gg=h,j
    Y=Z=C=0
    prev=-span
    for pos,jump in sorted(events.items()):
        width=pos-prev
        z1=Z+width*C
        y1=Y+width*(Z+z1)
        if 0<=prev<hi:
            assert min(Y,y1)>=bound,(n,v,D,prev,pos)
            if Z<0<z1:
                assert C>0 and (Y-bound)*C>=Z*Z,(n,v,D,prev,pos)
        Y=y1;Z=z1;C+=jump
        prev=pos
    assert Y==Z==C==0
    return len(events)

def run(path,samples):
    row=load(path)
    n,L,u,T,D,z,f,g=row
    q=math.isqrt(u*D*D//(2*S+u))
    qmax=math.isqrt(2*D*D)-D
    positions=sorted({max(1,q+i) for i in (-5,-1,0,1,5)}|{1,2,qmax,qmax-1}|{math.isqrt(qmax)*j//samples for j in range(1,samples)}|{qmax*j//samples for j in range(1,samples)})
    count=sum(check_theta(row,v) for v in positions if v>0)
    return len(positions),count
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('dir',nargs='?',type=Path,default=Path(__file__).resolve().parents[1]/'diced/validated')
    ap.add_argument('--samples',type=int,default=6)
    args=ap.parse_args()
    t0=time.process_time()
    profiles=tilts=events=0
    for p in sorted(args.dir.glob('C*.txt')):
        t,e=run(p,args.samples)
        profiles+=1;tilts+=t;events+=e
        print('PASS spot',p.name,t,e,flush=True)
    assert profiles>0
    print('PASS',profiles,'profiles',tilts,'sampled rational tilts',events,'events CPU',round(time.process_time()-t0,3))
