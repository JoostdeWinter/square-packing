"""Verify every stored line measure on an exact repeating grid."""
import argparse,concurrent.futures,hashlib,os,re,subprocess,sys,tempfile,csv
from pathlib import Path
from fractions import Fraction
ROOT=Path(__file__).resolve().parent
def audit(f):
    k,r,n,d,T,b=map(int,(f/'params').read_text().split())
    assert f.name==str(n) and 6<=k<=34 and 8<=r<=20 and r%2==0
    g=10**9 if r<=10 else 997920000
    assert g%r==0 and d%r==0 and d%40==0 and 0<d<2*g//r and b in (1,2) and d%b==0
    u=(g-d)//r
    unit=[u]*r+[d//b]*b
    x=[0]
    for width in (unit*k)[:-b]:
        x.append(x[-1]+width)
    assert len(x)-1<=380 and x[0]==0 and x[-1]==k*g-d
    assert all(a+b==x[-1] for a,b in zip(x,x[::-1]))
    v=[b-a for a,b in zip(x,x[1:])]
    assert min(v)>0 and max(v)<2*g//r
    a=[list(map(int,row.split())) for row in (f/'lines.txt').read_text().splitlines()]
    assert a==a[::-1] and len(a)==len(x)
    assert all(z==z[::-1] and len(z)==len(v) and 0<=min(z)<=max(z)<=g for z in a)
    cost=sum(2*((r*w*l+g-1)//g) for z in a for w,l in zip(z,v))
    assert 1<=n<=k*k and 9*g<=10*T<=11*g and n*T>cost
    knots=sorted({g//2,x[-1]//2}|{p+s for p in x for s in (-g//2,g//2) if g//2<=p+s<=x[-1]//2})
    q=len(knots)-1
    assert q<=360 and min(b-a for a,b in zip(knots,knots[1:]))>0
    assert 0<d<g and (k*g-d)%g!=0
    return (k,r,n,d,T,b),Fraction(k*g-d,g),cost,7*q*q
def one(f,exe,jobs,output=None):
    args,L,cost,count=audit(f)
    k,r,n,d,T,b=args
    print(f'{n}   side {L}   cost {cost}   threshold {T}   margin {n*T-cost}   roots {count}',flush=True)
    if not exe:return
    lines=[None]*jobs
    def part(i):
        c=[str(exe),*map(str,args[:5]),str(f/'lines.txt'),str(i),str(jobs),str(b)]
        p=subprocess.run(c,text=True,stdout=subprocess.PIPE,check=True)
        assert p.stdout.startswith(f'PASS {n} part {i} of {jobs} threshold {T} cost {cost} margin {n*T-cost} roots ')
        m=re.search(r'roots (\d+) nodes (\d+) depth (\d+) failures 0 CPU ',p.stdout)
        assert m and int(m[1])==len(range(i,count,jobs))
        lines[i]=p.stdout.strip()
        return tuple(map(int,m.groups()))
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        parts=list(pool.map(part,range(jobs)))
    assert sum(a[0] for a in parts)==count
    if output:output.write_text(chr(10).join(lines)+chr(10))
    print(f'PASS s({n}) > {L}   {count} roots   {sum(a[1] for a in parts)} visits   depth {max(a[2] for a in parts)}',flush=True)

Q=Fraction
def check_log(n, arguments, price, count):
    parts = (ROOT/'logs'/f'{n}.txt').read_text().splitlines()
    k,r,m,d,t,*extras = arguments
    assert extras in ([1],[2])
    assert n == m and parts and len(parts) <= 64
    for i,rec in enumerate(parts):
        expected = f'PASS {n} part {i} of {len(parts)} threshold {t} cost {price} margin {n*t-price} roots {len(range(i,count,len(parts)))}'
        assert rec.startswith(expected+' nodes ') and re.search(r'depth [0-9]+ failures 0 CPU ',rec)

def build(source, dest, o):
    flags = ['-std=c++17','-O3','-UNDEBUG']
    if not o.portable: flags += ['-march=native']
    if o.sanitize: flags += ['-fsanitize=undefined','-fno-sanitize-recover=all']
    if os.name=='nt': flags+=['-Wl,--stack,67108864']
    subprocess.run([os.environ.get('CXX','g++'), *flags, str(source), '-o',str(dest)],check=True)
    return dest

def main():
    if not __debug__: raise SystemExit('Python assertions must be enabled.')
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--audit',action='store_true')
    p.add_argument('--n',type=int,nargs='+',default=[351,352,353,391,392,432,433],choices=[351,352,353,391,392,432,433])
    p.add_argument('--jobs',type=int,default=4,choices=range(1,65),metavar='1..64')
    p.add_argument('--original',action='store_true')
    p.add_argument('--portable',action='store_true')
    p.add_argument('--sanitize',action='store_true')
    o = p.parse_args()
    groups=[]
    for n in o.n:
        target={351:Q('18.898'),352:Q('18.932'),353:Q('18.971'),391:Q('19.936'),392:Q('19.975'),432:Q('20.939'),433:Q('20.974')}[n]
        f=ROOT/'data'/str(n)
        args,side,cost,count=audit(f)
        assert side==target and side**2-n>Q(49,8)
        check_log(n,args,cost,count)
        groups.append(f)
    print('AUDIT PASS',len(groups),'supporting line certificates',flush=True)
    if o.audit:return
    with tempfile.TemporaryDirectory() as tmp:
        tmp=Path(tmp)
        suffix='.exe' if os.name=='nt' else ''
        exe=build(ROOT/('original.cpp' if o.original else 'check.cpp'),tmp/('check'+suffix),o)
        for f in groups:one(f,exe,o.jobs)
    print('COMPLETE',len(groups),'line proofs')
if __name__=='__main__':main()
