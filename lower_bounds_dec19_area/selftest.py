"""Regression checks, including independent rational clipping of sampled poses."""
from fractions import Fraction as Q
import csv, os, random, subprocess, sys, tempfile
from pathlib import Path
import fast, verify
from area import G, M, require

ROOT = Path(__file__).resolve().parent


def clip(vertices, A, B):
    out=[]
    for p,q in zip(vertices,vertices[1:]+vertices[:1]):
        u=G//2-A*p[0]-B*p[1]
        v=G//2-A*q[0]-B*q[1]
        if u>=0:
            out.append(p)
        if (u>=0)!=(v>=0):
            out.append(tuple(x+(y-x)*u/(u-v) for x,y in zip(p,q)))
    return out


def axes(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def samples():
    rng=random.Random(74101)
    for i in range(6000):
        b=200*3**rng.randrange(9)
        a=[0,1,b*83//200,rng.randrange(b*83//200+1)][i%4]
        c,s=axes(Q(a,b))
        A,B=[(c,s),(-s,c),(-c,-s),(s,-c)][i//4%4]
        w,h=(rng.randint(2,G>>rng.randint(0,12)) for _ in range(2))
        dx,dy=(rng.randint(1,G>>rng.randint(3,18)) for _ in range(2))
        # Sample near a side, including grazing contacts and corner cases.
        q=rng.randrange(-G//2,G//2)
        x=int(A*G/2-B*q)+dx//2-rng.randrange(w+1)
        y=int(B*G/2+A*q)+dy//2-rng.randrange(h+1)
        yield a,b,x,y,w,h,dx,dy


def check_support():
    cases=list(samples())
    with tempfile.TemporaryDirectory() as d:
        exe=Path(d)/('support.exe' if os.name=='nt' else 'support')
        extra=['-fsanitize=undefined','-fno-sanitize-recover=all'] if '--sanitize' in sys.argv else []
        subprocess.run([os.environ.get('CXX','g++'),'-std=c++17','-O2','-UNDEBUG',*extra,
                        str(ROOT/'tests/support.cpp'),'-o',str(exe)],check=True)
        data=''.join(' '.join(map(str,row))+'\n' for row in cases)
        rows=subprocess.run([str(exe)],input=data,text=True,stdout=subprocess.PIPE,check=True).stdout.splitlines()
    require(len(rows)==len(cases),'missing unit test')
    nr,nonzero,tilted,near=0,0,0,0
    rng=random.Random(317)
    for row,(a,b,x,y,w,h,dx,dy) in zip(rows,cases):
        if row=='skip':
            continue
        num,shift,v,ix,iy,it=map(int,row.split())
        c,s=axes(Q(a,b))
        for u,r,f in [(0,0,-1),(1,1,1),(1,0,0),(0,1,1),
                      (Q(rng.randrange(1025),1024),Q(rng.randrange(1025),1024),Q(rng.randrange(-1024,1025),1024))]:
            A,B=axes((a+Q(f,2))/b)
            lam=(1+(B*c-A*s)*10**7/num)/2
            require(0<=lam<=1,'angular enclosure')
            X,Y=x-u*dx,y-r*dy
            poly=[(X,Y),(X+w,Y),(X+w,Y+h),(X,Y+h)]
            for p,q in [(A,B),(-A,-B),(-B,A),(B,-A)]:
                poly=clip(poly,p,q)
            twice=sum(p*q1-q*p1 for (p,q),(p1,q1) in zip(poly,poly[1:]+poly[:1]))
            estimate=(v+u*ix+r*iy+lam*it)*(1<<shift)
            require(estimate*2*G*G<=twice*M, 'overestimated area')
            nr+=1
            near+=int(a<=1)
            nonzero+=int(estimate>0)
            tilted+=int(it!=0)
    require(min(nonzero,tilted,near)>2000,'insufficient tests')
    print(f'PASS {nr} rational clips, {near} near zero, {nonzero} positive estimates, {tilted} with angular terms.',flush=True)


def check_input():
    k=0
    for name in ('bounds','prior'):
        with (ROOT/(name+'.csv')).open() as f:
            for row in csv.DictReader(f):
                require(verify.inspect(row)==fast.inspect(row),'different geometric input')
                k+=1
    require(k==89,'missing board')
    print('PASS 89 identical verifier inputs and masses.',flush=True)


def controls():
    raw=(ROOT/'logs/731.txt').read_text()
    for data in [raw.replace('END 0 1',''),raw[raw.index('\n')+1:],raw.splitlines()[0]+'\n'+raw]:
        try:
            fast.read_log(data,1,0,3)
        except ValueError:
            continue
        raise ValueError('malformed receipt accepted')
    records=fast.read_log(raw,1,0,3)
    records[0]=((1,1,M-1),{})
    try:
        fast.charge(records)
    except ValueError:
        print('PASS rejected missing marker, omitted root, duplicate root and unreported shortfall.',flush=True)
        return
    raise ValueError('unreported shortfall accepted')


if __name__=='__main__':
    controls()
    check_support()
    check_input()

