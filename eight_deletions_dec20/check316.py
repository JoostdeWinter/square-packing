"""Verify the strict lower endpoint for 316 via finite groups of incompatible cells.
Use --cross for a different geometry calculation or --budget for sums alone.
The two C++ programs are independent code paths for a shared interpolation lemma.
"""
import argparse, os, subprocess, tempfile
from pathlib import Path
from fractions import Fraction
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations_with_replacement
ROOT=Path(__file__).resolve().parent
DATA=ROOT/'line'
T=1000000800
G=10**9
D=25_000_000
N=18*G-D
K=[i*G+j*((G-D)//10) for i in range(18) for j in range(11)]
B=sorted({G//2,N//2}|{a+delta for a in K for delta in (G//2,-G//2) if G//2<a+delta<N//2})
def readints(name):
    return [list(map(int,l.split())) for l in (DATA/name).read_text('ascii').splitlines()]

def check():
    assert len(B)==94 and all(a+b==N for a,b in zip(K,K[::-1]))
    A=readints('lines.txt')
    assert len(A)==len(K)==198 and A==A[::-1]
    assert all(len(row)==197 and row==row[::-1] and min(row)>=0 and max(row)<=G for row in A)
    terms=[10*w*(K[j+1]-K[j]) for row in A for j,w in enumerate(row)]
    exact=Fraction(2*sum(terms),G)
    rounded=2*sum((t+G-1)//G for t in terms)
    assert exact==Fraction(1579997153574,5) and rounded==315999463712
    fees=readints('fine')
    assert all(0<=i<93 and 0<=j<93 and 0<=a<7 and 0<d<T for i,j,a,d in fees)
    assert len(fees)==len({(i,j,a) for i,j,a,d in fees})==264
    required={}
    for i,j,a,d in fees:
        for u in (93*i+j,93*j+i):
            required[u]=max(required.get(u,0),d)
    def distance2(p,q):
        i,j=divmod(p,93)
        r,s=divmod(q,93)
        return max(B[i+1]-B[r],B[r+1]-B[i])**2 + max(B[j+1]-B[s],B[s+1]-B[j])**2
    groups=readints('groups')
    assert len(required)==469 and len(groups)==183
    paid={i:0 for i in required}
    total=0
    for w,*c in groups:
        assert w>0 and c and len(c)==len(set(c))
        for p,q in combinations_with_replacement(c,2):
            assert p in required and q in required and distance2(p,q)<G**2
        for p in c:paid[p]+=w
        total+=w
    assert all(paid[i]>=required[i] for i in required)
    margin=316*T-exact-4*total
    assert total==202773 and margin==Fraction(54966,5)>0
    print('PASS 316 budget. 264 exceptions,',len(required),'cells,',len(groups),'groups.')
    print('T',T,'exact mass',exact,'deduct',4*total,'margin',margin,'ticks',flush=True)
    return rounded

def geometry(which,jobs,rounded):
    cross=which=='cross'
    k=24
    compiler=os.environ.get('CXX','g++')
    flags=['-std=c++17','-O3','-march=native','-UNDEBUG']
    if cross:
        flags+=['-DREPEAT_GRID=1','-DBOARD=18','-DTILES=316','-DRESOLUTION=10','-DSHORTEN=25000000']
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/which
        combined=Path(tmp)/'thresholds'
        combined.write_text(str(T)+'\n'+(DATA/'fine').read_text('ascii'))
        subprocess.run([compiler,*flags,DATA/(which+'.cpp'),'-o',exe],check=True)
        def run(i):
            tails=[DATA/'lines.txt',combined,str(i),str(k)] if cross else [
                '18','10','316',str(D),str(T),DATA/'lines.txt',str(i),str(k),DATA/'fine']
            q=subprocess.run([exe,*tails],stdout=subprocess.PIPE,text=True,check=True)
            a=q.stdout.split()
            if cross:
                assert a[:2]==['CROSS',str(i)] and len(a)==9
                roots,nodes,leaves,empty,depth,cost,delta=map(int,a[2:])
                assert nodes+roots==2*(leaves+empty) and depth<=69 and roots>0
                assert cost==rounded and delta==316*T-cost
                return roots,nodes,depth,0
            assert a[:6]==['GEOMETRY_PASS','316','part',str(i),'of',str(k)]
            def item(key):return int(a[a.index(key)+1])
            assert item('cost')==rounded and item('threshold')==T and item('failures')==0
            assert item('base_balance')==316*T-rounded
            return item('roots'),item('nodes'),item('depth'),item('adjusted_regions')
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            rows=list(pool.map(run,range(k)))
        roots=sum(u[0] for u in rows)
        if cross:
            expected=6*93*93
            for j in (1,8,16,24):
                expected+=sum(3 if 320*(b-a)>j*G else 1 for a,b in zip(B,B[1:]))**2
            assert roots==expected
        else:
            assert roots==7*93*93 and sum(u[3] for u in rows)==264
        print('PASS',which,'roots',roots,'nodes',sum(u[1] for u in rows),'max depth',max(u[2] for u in rows),flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Turn on assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('--jobs',type=int,choices=range(1,25),default=4)
    ap.add_argument('--cross',action='store_true',help='use second geometry checker')
    ap.add_argument('--budget',action='store_true',help='only check groups and costs')
    args=ap.parse_args()
    mass=check()
    if not args.budget:
        geometry('cross' if args.cross else 'main',args.jobs,mass)
        print('PASS s(316) > 17.975')
    else:print('Partial check. Geometry skipped.')
