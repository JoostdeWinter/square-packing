"""Extra tests. Rebuild the geometric constants using exact fractions.
Compare the included evidence and test failed or deliberately truncated cases.
This is separate from the timed checker.
"""
from pathlib import Path
import csv, tempfile, subprocess, hashlib, sys, json, math
from fractions import Fraction as F

HERE = Path(__file__).resolve().parent
D = 10**6

def need(ok,name):
    if not ok:
        raise ValueError(name)

def frame(t):
    return ((1-t*t)/(1+t*t), 2*t/(1+t*t))

def turn(x,y,count):
    for _ in range(count):
        x,y=-y,x
    return x,y

def dot(a,b):
    return a[0]*b[0]+a[1]*b[1]

def support(n,u):
    # Evaluate all four corners directly, using a common rational denominator.
    v = turn(*u,1)
    a,b = dot(n,u),dot(n,v)
    return D*max(a+b,a-b,b-a,-a-b)/2

def constants(rows):
    for k in range(64):
        ends = [frame(F(q,64)) for q in (k,k+1)]
        m=frame(F(2*k+1,128))
        expected=min((x+y)/2-x*y for x,y in ends)
        h=math.floor(D*expected)
        if ends[0][0]>=ends[0][1] and ends[1][0]<=ends[1][1]:
            h=(math.isqrt(2*D*D)-D)//2
        for d in range(256):
            row=list(map(int,next(rows).split()))
            i=d%64
            n=turn((64-i)*(64+i),128*i,d//64)
            lam=math.floor(min(support(n,e) for e in ends))
            expected_mid=[]
            for j in (k,k+1):
                q=j%64
                r=turn(4096-q*q,128*q,j//64)
                expected_mid.append(math.floor(D*dot(r,m)/2))
            need(row==[k,d,*n,h,lam,*expected_mid], 'support or chord mismatch')
    need(next(rows,None) is None,'extra constants')
    print('PASS 16,384 directional supports, 128 midpoint constants, 64 chord depths')

def evidence():
    # The reference run and the case tables of the other runs must agree on every field
    # other than timing and memory.
    p=HERE/'evidence'/'reference'
    info=json.loads((p/'summary.json').read_text())
    for n,d in info['source'].items():
        need(hashlib.sha256((HERE/n).read_bytes()).hexdigest()==d,'source mismatch '+n)
    ref=None
    for path in [p/'classes.csv',*sorted((HERE/'evidence'/'other-runs').glob('*.csv'))]:
        with path.open() as f:
            rows=list(csv.DictReader(f))
        ids=[int(r['class_id']) for r in rows]
        need(ids==([68,93,121,139,228,253] if 'six-classes' in path.name else list(range(273))), 'class list')
        stable={i:{k:v for k,v in r.items() if not k.endswith(('_seconds','_kib'))}
                for i,r in zip(ids,rows)}
        if ref is None:
            ref=stable
            for k,v in info['totals'].items():
                need(v==sum(int(r[k]) for r in rows),'count mismatch '+k)
        for idx,r in stable.items():
            need(ref[idx]==r and r['status']=='PASS' and r['failed']==r['stalled']=='0',
                 'different branch counts')
            need(int(r['terminals'])==1+sum(int(r[k]) for k in ('sides','empty_side','bisections')),
                 'tree balance')
        print('PASS',path.parent.name+'/'+path.name,len(ids),'classes agree on all non-timing, non-memory fields')

def main():
    with tempfile.TemporaryDirectory() as td:
        tmp=Path(td)
        src=tmp/'probe.cc'
        src.write_text(r"""#define main solver
#include "check.cc"
#undef main
int main(int argc,char **argv){
 if(argc>1)return solver(argc,argv);
 geom();
 for(int k=0;k<64;k++)for(int d=0;d<256;d++)
   cout<<k<<" "<<d<<" "<<norm[d].x<<" "<<norm[d].y<<" "<<h[k]<<" "
       <<lam[k][d]<<" "<<mid[k][0]<<" "<<mid[k][1]<<"\n";
}
""")
        exe=tmp/'probe'
        subprocess.run(['g++','-std=c++17','-O1','-fsanitize=undefined',
                        '-fno-sanitize-recover=all','-I',str(HERE),str(src),'-o',str(exe)],check=True)
        constants(iter(subprocess.check_output([exe],text=True).splitlines()))
        def run(*args):
            return subprocess.run([exe,*args],cwd=HERE/'data',text=True,capture_output=True)
        p=run('253','6','10','0','3719','65','3000')
        need(p.returncode==1 and p.stdout.startswith('INCOMPLETE '),'zero budget accepted')
        print('PASS zero search budget returns INCOMPLETE with nonzero exit status')
        p=run('68','6','13','1200','7','110','0')
        need(p.returncode==0 and p.stdout.startswith('PASS 68 ') and not p.stderr,'UBSan sample')
        print('PASS class 68 under undefined-behaviour sanitizer')
        p=subprocess.run([sys.executable,'-IB',str(HERE/'data/cover6.py'),'--drop','0'],
                         text=True,capture_output=True)
        need(p.returncode==1 and 'NOT PROVED' in p.stdout, 'missing mark test')
        print('PASS dropping mark 0 makes the cover check fail as expected')
    if '--geometry-only' not in sys.argv:
        evidence()

if __name__=='__main__':
    main()
