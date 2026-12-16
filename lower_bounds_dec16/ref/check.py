"""Exact arithmetic and optional geometry replays for the 13 December search.

Python >=3.10, standard library. Read PROOF.md for the two mathematical reductions.
The short run checks the new arithmetic conditional on the specified coverage
lemmas. Pass --full to establish those inputs from the geometric certificates.
"""
from pathlib import Path
from fractions import Fraction as Q
import hashlib,sys, argparse,tempfile
from math import isqrt
from decimal import Decimal,localcontext

if not __debug__:
    raise SystemExit('Do not disable assertions.')
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'upstream'))
sys.dont_write_bytecode=True
import geometry,periodic,finite
D=10**10
# k: (mesh, a, b, d) for overlap from a/mesh+d to b/mesh
PLAN={
    12:(8,16,28,'0.00018927'),
    13:(8,16,28,'0.00002244'),
    14:(8,48,60,'0.00002168'),
    15:(8,56,68,'0.00002131'),
    16:(16,81,104,'0.00359784'),
    17:(16,81,104,'0.00336782'),
}
def fmt(x):
    with localcontext() as c:
        c.prec=70
        return format(Decimal(x.numerator)/Decimal(x.denominator),'f')

def field(k,m):
    """Integer densities after replacing the supplements by one trimmed union."""
    h,_,bonus,saving,_=periodic.FIELDS[m]
    data=geometry.DATA/f'field{m}.txt'
    f=[list(map(int,l.split())) for l in data.read_text().splitlines()]
    C,W=f[:h],f[h:]
    N=k*m+m//2
    assert len(C)==len(W)==h and N>=2*h+2*m
    assert all(len(r)==h for r in C) and all(len(r)==m for r in W)
    assert all(0<=v<100*D for r in f for v in r)
    assert all(C[i][j]==C[j][i] for i in range(h) for j in range(h))
    assert all(row==row[::-1] for row in W)
    assert sum(map(sum,W))==h*m*D
    assert 4*(Q(h*h,m*m)-Q(sum(map(sum,C)),D*m*m)-Q(bonus,D)*(Q(h,m)+Q(3,2))**2)==saving
    near=[min(i,N-1-i) for i in range(N)]
    B=[]
    for i in near:
        row=[]
        for j in near:
            u,v=sorted((i,j))
            if v<h: base=C[u][v]
            elif u<h: base=W[u][(v-h)%m]
            else: base=D
            # Lower left cell coordinates in folded inward distances are u/m and v/m.
            # Cover x,y <= T+sqrt(2) and x+y <= 2T+sqrt(5).
            if max(v-h,0)**2<=2*m*m and max(u+v-2*h,0)**2<=5*m*m:
                base+=bonus
            row.append(base)
        B.append(row)
    return B

def join(row,a,b):
    # At transition j the unshifted value is row[j] and the shifted value row[j-1].
    # Each such slice has width d. The last slice repeats the last column.
    return [row[j] if j<=a else row[j-1] if j>=b else max(row[j-1],row[j])
            for j in range(len(row)+1)]

def total(A):
    return sum(map(sum,A))

def calculation(k):
    m,a,b,d=PLAN[k]
    d=Q(d)
    f=field(k,m)
    N=len(f)
    assert 0<d< Q(1,m) and 0<=a<b<=N
    overlap=Q(b-a,m)-d
    assert overlap>0 and overlap**2>2
    # In each coordinate N unchanged intervals have width h=1/m-d.
    # N+1 transition intervals have width d. Symmetry gives two equal mixed sums.
    g=[join(r,a,b) for r in f]
    z=[join(c,a,b) for c in zip(*g)]
    F,G,Z=map(total,(f,g,z))
    c0=Q(F,m*m*D)
    c1=Q(2*(G-F),m*D)
    c2=Q(Z-2*G+F,D)
    mass=c0+c1*d+c2*d*d
    assert mass==((Q(1,m)-d)**2*F+2*(Q(1,m)-d)*d*G+d*d*Z)/D
    n=k*k+k-5
    assert mass<n
    # Negative control. A further 1e-8 cannot be certified by this mass inequality.
    bigger=d+Q(1,10**8)
    assert c0+c1*bigger+c2*bigger*bigger>=n
    side=Q(2*k+1,2)+d
    print(f'PASS n={n} side={fmt(side)} mass={fmt(mass)}  surplus={fmt(n-mass)}')
    return n,side,(c0,c1,c2)

def applications(inputs):
    out={}
    for source,B in inputs.items():
        k=isqrt(source)
        for n in range(1,325):
            j=isqrt(n)
            if j>k or source>n+k*k-j*j:continue
            R=B-(k-j)
            if R>out.get(n,(0,None))[0]:out[n]=(R,source)
    return out

def extra_cases():
    path=ROOT/'finite.tsv'
    if not path.exists():return {}
    return {int(t[0]):t[1] for t in (l.split() for l in path.read_text().splitlines()) if t and t[0].isdigit()}

def verify_geometry(meshes,counts,workers):
    with tempfile.TemporaryDirectory() as d:
        work=Path(d)
        binary=geometry.compile_checker(work,'coverage')
        for m in meshes:periodic.verify(work,binary,workers,m)
        for n in counts:
            old,depth=finite.CASES[n]
            new=extra_cases()[n]
            assert Q(new)>Q(old)
            finite.CASES[n]=(new,depth)
            finite.verify(work,binary,workers,n)
            finite.CASES[n]=(old,depth)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=4)
    arg=parser.add_mutually_exclusive_group()
    arg.add_argument('--full',action='store_true')
    arg.add_argument('--mesh',type=int,choices=(8,16))
    arg.add_argument('--finite',type=int,nargs='+')
    opts=parser.parse_args()
    assert opts.workers>0
    for line in (ROOT/'source.sha256').read_text().splitlines():
        sha,path=line.split('  ',1)
        assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==sha, path
    print('PASS pinned geometric inputs and checker hashes')
    extras=extra_cases()
    if opts.full or opts.mesh or opts.finite:
        verify_geometry([8,16] if opts.full else [opts.mesh] if opts.mesh else [],
                        sorted(extras) if opts.full else (opts.finite or []),opts.workers)
    else:
        print('Arithmetic only. Use --full for the underlying coverage tests.')
    inputs={int(n):Q(v) for n,v in extras.items()}
    for k in PLAN:
        n,L,_=calculation(k)
        inputs[n]=L
    out=applications(inputs)
    if (ROOT/'bounds.csv').exists():
        import csv
        with (ROOT/'bounds.csv').open() as f:
            seen=set()
            for row in csv.DictReader(f):
                n=int(row['n'])
                v,origin=out[n]
                assert n not in seen and row['relation']=='>' and Q(row['side'])==v
                assert int(row['source_n'])==origin and v>Q(row['prior_lower'])
                seen.add(n)
        assert set(inputs)<=seen
        print(f'PASS {len(seen)} listed bounds from {len(inputs)} direct certificates')
    print('Done.')
if __name__=='__main__':main()
