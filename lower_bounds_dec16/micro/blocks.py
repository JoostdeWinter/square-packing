"""Exact local verification of a whole-board grid in four overlapping windows."""
from fractions import Fraction as F
from pathlib import Path
import math,hashlib,os,json,time
import geometry as geo
import replay
if not __debug__:raise SystemExit('Run with assertions enabled.')

def load(path):
    h,z,a=Path(path).read_text().splitlines()
    n,L,N,S,D=map(int,h.split())
    assert 485<=n<=1000 and S>0 and D>0 and 22*S<L<32*S and 0<N<1000
    z=list(map(int,z.split()))
    a=list(map(int,a.split()))
    f=(N+1)//2
    assert len(z)==N+1 and z[0]==0 and z[-1]==L and all(0<q-p<=S for p,q in zip(z,z[1:]))
    assert all(x+y==L for x,y in zip(z,z[::-1]))
    assert len(a)==f*(f+1)//2 and min(a)>=0
    widths=[0]*f
    for i in range(N):
        widths[min(i,N-1-i)]+=z[i+1]-z[i]
    def rho(i,j):
        p,q=sorted((min(i,N-1-i),min(j,N-1-j)))
        return a[p+q*(q+1)//2]
    mass=sum(x*y*rho(i,j) for i,x in enumerate(widths) for j,y in enumerate(widths))
    assert 0<mass<n*S*S*D
    def window(b):
        # Each center in [0, L/2] lies in [0,8] or [8,L/2].
        # Include an extra unit on both sides within the original board.
        o=7*S if b else 0
        r=17*S if b else 9*S
        return [(i,F(max(x,o)-o,S),F(min(y,r)-o,S)) for i,(x,y) in enumerate(zip(z,z[1:]))
                if max(x,o)<min(y,r)]
    parts={}
    for hx in (0,1):
        for hy in (0,1):
            rows=[]
            for i,x,X in window(hx):
                for j,y,Y in window(hy):
                    v=rho(i,j)
                    if v:
                        rows.append(((x,y,X,Y),F(v,D)*(X-x)*(Y-y)))
            parts[f'b{hx}{hy}']=rows
    return n,F(L,S),F(mass,S*S*D),parts


def check(path,binary,workers,hints=None):
    n,L,mass,parts=load(path)
    if not binary:return n,L,mass,[]
    logs=[]
    for name,rows in parts.items():
        _,i,j=name
        def box(low,p,q):
            lo=math.floor(low)
            hi=math.ceil(geo.G*(L/2-7))
            return (lo if i=='0' else geo.G, lo if j=='0' else geo.G,
                    8*geo.G if i=='0' else hi, 8*geo.G if j=='0' else hi)
        got=replay.directions(binary,workers,rows,[(name,box)],hints)
        logs.extend(map(list,got))
        print('window',name,'nodes',sum(e[3] for e in got),flush=True)
    return n,L,mass,logs


def search_check(path,binary):
    st=os.times()
    n,L,mass,logs=check(path,binary,1)
    cpu=sum(os.times()[:4])-sum(st[:4])
    out=dict(n=n,L=str(L),mass=str(mass),cpu_s=cpu,
             sha256=hashlib.sha256(path.read_bytes()).hexdigest(),receipts=logs)
    dest=Path('receipts')/(path.stem+'.json')
    dest.with_suffix('.tmp').write_text(json.dumps(out,indent=1)+'\n')
    dest.with_suffix('.tmp').replace(dest)
    print('PASS large full grid',n,L,'cpu',cpu,flush=True)
    return True
