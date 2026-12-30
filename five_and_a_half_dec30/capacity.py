"""Replay the twelve k^2 + 1 exclusion proofs alone. No use of prior bounds."""
import sys
if not __debug__:raise SystemExit('Do not disable assertions.')
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import argparse,tempfile,time
from fractions import Fraction as Q
import proofcheck as check

def tables():
    for k in [7,*range(21,32)]:
        n = k*k+1
        found = list((check.ROOT/'area').glob('A-'+str(n)+'-*.txt'))
        check.require(len(found)==1, 'Expected one area table for '+str(n))
        p = found[0]
        nn,L,mass,parts = check.area_table(p)
        check.require(nn==n and k<L<k+1 and 0<mass<n,'Wrong board or mass')
        check.require(len(parts)==(1 if k<=21 else 4),'Incomplete window cover')
        gap = L*L - k*k - Q(13,2)
        check.require(gap>0,'Insufficient capacity threshold')
        if k==31:check.require(L>=31+Q(1048,10000),'Uniform side increment')
        print('k',k,'tiles excluded',n,'test side',L,'squared margin',gap,'mass slack',n-mass,flush=True)
        yield p

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--threads',type=int,default=2)
    parser.add_argument('--compiler',default='g++')
    parser.add_argument('--trap',action='store_true')
    parser.add_argument('--portable',action='store_true')
    parser.add_argument('--plain',action='store_true')
    parser.add_argument('--audit',action='store_true',help='Only totals and deductions. Skip the continuous geometry.')
    args=parser.parse_args()
    check.require(1<=args.threads<=128,'Expected 1..128 threads')
    start=time.monotonic()
    work=list(tables())
    check.require(len(work)==len(set(work))==12,'Missing board')
    if args.audit:
        print('AUDIT ONLY. Twelve totals and deductions checked. Run without --audit for geometry.')
        return
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'capacity.exe'
        check.compile_program(exe,'plain' if args.plain else 'area',args.compiler,trap=args.trap,native=not args.portable)
        for p in work:
            check.run_area(p,exe,args.threads,args.plain)
    print('PASS capacity. Twelve exclusion proofs for k = 7 and 21..31, elapsed',round(time.monotonic()-start,1),'s')

if __name__=='__main__':main()
