"""Diagnostic. Compare the clipping shortcut to exact rational polygon areas.

This deliberately independent test is a regression check. It plays no role in
certifying the continuum of poses, which is covered by the proof and replay.
"""
from fractions import Fraction as Q
import argparse, os, random, subprocess, tempfile
from pathlib import Path
if not __debug__:
    raise SystemExit('Enable Python assertions.')
ROOT = Path(__file__).resolve().parent
G, AQ = 2**30, 10**7
HARNESS = r"""
#define main production_main
#include "quick.cpp"
#undef main
int main() {
  I a,b,x,y,X,Y;
  while (std::cin>>a>>b>>x>>y>>X>>Y) {
    angles.clear();
    angles.push_back({b*b-a*a,2*a*b,b*b+a*a,(AQ+b-1)/b,0,0,G,1,0});
    select_direction(0);
    Rect r={x,y,X,Y,x,y,X,Y,DS,0};
    std::cout << short_clip(r,0,0) << ' ' << enclosed(r,{0,0,0,0}) << '\n';
  }
  return 0;
}
"""

def exact(case):
    a,b,x,y,X,Y = case
    u,v,w = b*b-a*a, 2*a*b, b*b+a*a
    num = (AQ+b-1)//b
    bound = AQ*w*G//2
    poly = [(Q(s),Q(t)) for s,t in [(x,y),(X,y),(X,Y),(x,Y)]]
    for A,B in [(u,v),(-v,u)]:
        for i in [1,-1]:
            for j in [1,-1]:
                h,k = i*AQ*A-j*num*B, i*AQ*B+j*num*A
                out = []
                for p,q in zip(poly,poly[1:]+poly[:1]):
                    d = h*p[0]+k*p[1]-bound
                    e = h*q[0]+k*q[1]-bound
                    if d<=0:
                        out.append(p)
                    if (d<=0)!=(e<=0):
                        out.append(tuple(s+(t-s)*d/(d-e) for s,t in zip(p,q)))
                poly=out
    twice = abs(sum((s*q-t*p for (s,t),(p,q) in zip(poly,poly[1:]+poly[:1])),Q()))
    return int(twice*2**48/(2*G*G)), twice==2*(X-x)*(Y-y)

def examples(count):
    rng = random.Random(20261213)
    # Include upright and nearly vertical cuts, a small cell, and a cell
    # crossing both pairs of axes. Test the fallback path too.
    for a,b in [(0,200),(1,200),(83,200),(1,1312200),(1,20)]:
        for d in [1,5,1000,G//7,G//2]:
            yield a,b,-d,G//2-d,d,G//2+d
            yield a,b,-d,-d,d,d
            yield a,b,-2*G,-2*G,2*G,2*G
    for _ in range(count):
        b=rng.choice([200*3**r for r in range(9)])
        a=rng.randrange(0,83*b//200+1)
        x,y=[rng.randrange(-3*G//4,3*G//4) for _ in range(2)]
        yield a,b,x,y,x+rng.randint(1,G//3),y+rng.randint(1,G//3)

def main(count):
    cases=list(examples(count))
    text=''.join(' '.join(map(str,row))+'\n' for row in cases)
    with tempfile.TemporaryDirectory() as work:
        exe=Path(work)/'check'
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O2',
                        '-fsanitize=undefined','-fno-sanitize-recover=all',
                        '-I',str(ROOT),'-x','c++','-','-o',exe],
                        input=HARNESS,text=True,check=True)
        result=subprocess.run([exe],text=True,input=text,check=True,capture_output=True)
    lines=result.stdout.splitlines()
    assert len(lines)==len(cases)
    for case,line in zip(cases,lines):
        found,whole=map(int,line.split())
        upper,inside=exact(case)
        assert 0<=found<=upper and (not whole or inside), (case,line,upper,inside)
    print('PASS exact area comparisons',len(cases))
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--count',type=int,default=2000)
    main(parser.parse_args().count)
