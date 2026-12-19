"""Regression checks, including independent rational clipping of sampled poses."""
from fractions import Fraction as Q
import csv, os, random, subprocess, sys, tempfile
from pathlib import Path
from collections import Counter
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
    for i in range(15000):
        b=200*3**rng.randrange(9)
        a=[0,1,rng.randint(0,b//40),b*83//200,rng.randrange(b*83//200+1)][i%5] if i<7000 else rng.randint(b//10,b*83//200)
        c,s=axes(Q(a,b))
        A,B=[(c,s),(-s,c),(-c,-s),(s,-c)][i//4%4]
        w,h=(rng.randint(2,G>>rng.randint(0,12)) for _ in range(2))
        dx,dy=(rng.randint(1,G>>rng.randint(3,18)) for _ in range(2))
        # Sample near a side, including grazing contacts and corner cases.
        q=rng.randrange(-G//2,G//2) if i<7000 else G//2
        x=int(A*G/2-B*q)+dx//2-rng.randrange(w+1)
        y=int(B*G/2+A*q)+dy//2-rng.randrange(h+1)
        yield a,b,x,y,w,h,dx,dy


def check_support():
    cases=list(samples())
    with tempfile.TemporaryDirectory() as d:
        exe=Path(d)/('support.exe' if os.name=='nt' else 'support')
        extra=['-fsanitize=undefined','-fno-sanitize-recover=all'] if '--sanitize' in sys.argv else []
        subprocess.run([os.environ.get('CXX','g++'),'-std=c++17','-O2','-UNDEBUG',*extra,
                        str(ROOT/'tests/v2support.cpp'),'-o',str(exe)],check=True)
        data=''.join(' '.join(map(str,row))+'\n' for row in cases)
        rows=subprocess.run([str(exe)],input=data,text=True,stdout=subprocess.PIPE,check=True).stdout.splitlines()
    require(len(rows)==len(cases),'missing unit test')
    nr,nonzero,near=0,0,0
    counts=Counter()
    positive=Counter()
    rng=random.Random(317)
    for row,(a,b,x,y,w,h,dx,dy) in zip(rows,cases):
        if row=='skip':
            continue
        mode=row.split()[0]
        num,shift,*values=map(int,row.split()[1:])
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
            if mode=='T':
                d0,d1,*areas=values
                phi=lam*d1/((1-lam)*d0+lam*d1)
                coeff=[(1-u)*(1-r),u*(1-r),(1-u)*r,u*r]
                area=sum(c*((1-phi)*areas[i]+phi*areas[i+4]) for i,c in enumerate(coeff))
            else:
                v,ix,iy,it=values
                area=v+u*ix+r*iy+lam*it
            estimate=area*(1<<shift)
            counts[mode]+=1
            if estimate>0:positive[mode]+=1
            require(estimate*2*G*G<=twice*M, 'overestimated area')
            nr+=1
            near+=int(a<=1)
            nonzero+=int(estimate>0)
    require(min(positive[k] for k in ('T','1','2'))>1000,'insufficient positive bounds')
    print(f'PASS {nr} rational clips including {near} near zero and {nonzero} positive bounds.')
    for k,label in [('T','normalized slope'),('1','one side'),('2','two sides')]:
        print(f'{label}   {counts[k]} clips   {positive[k]} positive estimates')


if __name__=='__main__':
    check_support()
