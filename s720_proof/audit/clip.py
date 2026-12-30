"""Exact point tests of the C lower bound using independent polygon clipping.

This audit samples points. The proof over the continuous domain is replay.py.
All coordinates below are in 1/24 board units. Python integers have no rounding.
"""
from pathlib import Path
from fractions import Fraction
import hashlib, math, os, random, subprocess, tempfile
if not __debug__: raise SystemExit('Run without -O')
root=Path(__file__).resolve().parent
def read(p,h):
    b=p.read_bytes().replace(b'\r\n',b'\n')
    assert hashlib.sha256(b).hexdigest()==h
    return b
tab=read(root.parent/'side27.txt','4377dbe0ab417003666fd1c30e2d3ac9feaa6eea3d8fffe5705269c684c38da9')
src=read(root.parent/'verify.c','37d5802a65dc63f04120a05d315560998800f28e775b1a694452d07b3ee8dca9')
assert tab.splitlines()[0]==b'FINITE 27 24 4294967296'
a=[list(map(int,r.split())) for r in tab.splitlines()[1:]]
F=2**48
U=2**50
def fold(i):
    assert 0<=i<648
    return min(i,647-i)
def cut(poly,axis,t):
    # Return the two polygons split by coordinate = t.
    low=[];high=[]
    last=poly[-1]
    d=last[axis]-t
    for v in poly:
        e=v[axis]-t
        if d*e<0:
            w,rem=divmod(d*v[1-axis]-e*last[1-axis],d-e)
            assert rem==0
            z=(w,t) if axis else (t,w)
            low.append(z);high.append(z)
        if e<=0:low.append(v)
        if e>=0:high.append(v)
        last=v;d=e
    return low,high
def split(poly,axis,D):
    left=min(v[axis] for v in poly)//D
    right=(max(v[axis] for v in poly)-1)//D
    for j in range(left,right):
        sub,poly=cut(poly,axis,(j+1)*D)
        yield j,sub
    if left<=right:yield right,poly
def area2(poly):
    # CCW twice-area from the shoelace sum
    return sum(poly[i-1][0]*p[1]-poly[i-1][1]*p[0] for i,p in enumerate(poly))
def exact(x,y,u):
    # The outer coordinate scale includes both edge slope denominators.
    # This makes all cell and line crossings integral as well as the vertices.
    c=U*U-u*u;s=2*U*u;v=U*U+u*u
    common=math.gcd(c,s);c//=common;s//=common;v//=common
    assert c*c+s*s==v*v and 0<s<=c
    D=F*v*c*s
    X=x*(D//F);Y=y*(D//F);S=24*s*(D//v);C=24*c*(D//v)
    P=[(X+S,Y),(X+S+C,Y+S),(X+C,Y+C+S),(X,Y+C)]
    assert 0<X and 0<Y and 2*max(X,Y)+S+C<=648*D
    assert area2(P)==2*(24*D)**2
    total=0;volume=0
    for j,row in split(P,1,D):
        for i,col in split(row,0,D):
            ar=area2(col)
            assert ar>=0
            volume+=ar; total+=ar*a[fold(i)][fold(j)]
    assert volume==2*(24*D)**2
    for axis in (0,1):
        for j in range(1,27):
            z=j*24*D
            if not (X,Y)[axis]<z<(X,Y)[axis]+S+C:continue
            lo,hi=cut(P,axis,z)
            ends={v[1-axis] for v in lo if v[axis]==z}
            assert len(ends)==2
            l,r=sorted(ends)
            weights=a[323+min(j,27-j)]
            for k in range(l//D,1+(r-1)//D):
                length=min(r,(k+1)*D)-max(l,k*D)
                total+=2*24*D*length*weights[fold(k)]
    return Fraction(total,volume*2**32)
def samples():
    # Earlier search failures are only locations to test, not inputs to the proof.
    for r in (root/'stress.txt').read_text(encoding='ascii').splitlines():
        x,y,u=map(Fraction,r.split())
        yield round(x*F),round(y*F),round(u*U)
    rng=random.Random(27720)
    top=math.isqrt(2*U*U)-U
    for i in range(360):
        yield rng.randrange(1,306*F),rng.randrange(1,306*F),rng.randrange(1,top)
    for t in (1,2**9,2**15,2**20,2**24,2**29,2**34,2**38,2**40,2**44,top-1,top):
        for j in range(32):
            # Include extreme tilts and poses on or very near grid lines.
            x=24*F*rng.randrange(1,13)
            y=24*F*rng.randrange(1,13)
            shift=min(12*t,F//2)
            if j<12:x-=shift*j//12;y-=shift*(12-j)//12
            elif j<22:x+=j%3-1;y+=1-j%3
            elif j<27:x=1;y+=j
            else:x+=F;y-=F
            yield x,y,t
def main():
    poses=list(samples())
    with tempfile.TemporaryDirectory() as w:
        tmp=Path(w)
        exe=tmp/('probe.exe' if os.name=='nt' else 'probe')
        (tmp/'verify.c').write_bytes(src)
        (tmp/'side27.txt').write_bytes(tab)
        (tmp/'probe.c').write_bytes((root/'probe.c').read_bytes())
        subprocess.run([os.environ.get('CC','gcc'),'-O3','-march=native','-fsanitize=signed-integer-overflow,shift',
                        '-fsanitize-undefined-trap-on-error','probe.c','-o',str(exe)],cwd=w,check=True)
        run=subprocess.run([str(exe)],cwd=w,input=''.join(f'{x} {y} {u}\n' for x,y,u in poses),
                           check=True,capture_output=True,text=True)
    lines=run.stdout.splitlines()
    assert len(lines)==len(poses)+1
    total=0;minimum=Fraction(1000);gap=Fraction(1000)
    for i,(pose,row) in enumerate(zip(poses,lines[1:])):
        ticks,n=map(int,row.split())
        bound=1+Fraction(ticks,576*(2**44))
        mass=exact(*pose)
        assert mass>=1,('underweight',pose,mass)
        assert n>0 and ticks>0,('unresolved in this audit',pose, ticks,n)
        assert mass>=bound,('overestimated',pose,mass,bound)
        total+=n;minimum=min(minimum,mass);gap=min(gap,mass-bound)
    print('Poses',len(poses),'positive lower bounds compared',total)
    print('Least mass and narrowest comparison slack rounded for display',float(minimum),float(gap))
    print('PASS exact clipping samples. Run replay.py separately for the full theorem.')
if __name__=='__main__':main()
