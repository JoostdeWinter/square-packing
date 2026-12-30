"""Rebuild fifteen enlarged measures, check exact masses, optionally check the geometry."""
import sys, csv, argparse, re, hashlib, subprocess, tempfile
from pathlib import Path
from fractions import Fraction as Q
if not __debug__:raise SystemExit('Run without -O')
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
import verify as prior

def unfold(path):
    raw=path.read_text(encoding='ascii').splitlines()
    G,N,T,k,h=map(int,raw[0].split())
    knots=list(map(int,raw[1].split()))
    lines=list(map(int,raw[2].split()))
    z=(k+1)//2
    cells=[list(map(int,r.split())) for r in raw[3:3+z]]
    edges=[list(map(int,r.split())) for r in raw[3+z:]]
    base=prior.read(raw)
    prior.repeats(base)
    # Copy the physical cell widths and line indices of the first period
    # fifteen extra times. Work on the whole board, without the mass polynomial.
    a=base['c']
    def stretch(axis):
        i=next(i for i,v in enumerate(axis) if v>=a)
        j=next(j for j,v in enumerate(axis) if v>=a+G)
        return list(range(i))+list(range(i,j))*16+list(range(j,len(axis)))
    indices=stretch(knots[:-1])
    widths=[(min(i,k-i-1),knots[i+1]-knots[i]) for i in indices]
    assert sum(w for _,w in widths)==N+15*G
    heights=[min(i,h-i-1) for i in stretch(lines)]
    area=sum(w*t*cells[min(i,j)][abs(i-j)] for i,w in widths for j,t in widths)
    singular=2*sum(w*edges[j][i] for i,w in widths for j in heights)
    return Q(area+2**24*singular,2**24*G*T),N,T

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--threads',type=int,default=3)
    parser.add_argument('--geometry',action='store_true')
    parser.add_argument('--cc',default='g++')
    opt=parser.parse_args()
    assert opt.threads>=1
    data=list(csv.DictReader((root/'above1000.csv').read_text(encoding='utf-8-sig').splitlines()))
    assert [int(r['n']) for r in data]==list(range(1001,1016))
    jobs=[]
    for r in data:
        n=int(r['n']);p=root/r['base_table']
        assert p.parent==root/'historical' and p.suffix=='.txt'
        total,N,T=unfold(p)
        L=Q(N,10**9)+15
        assert int(r['j'])==15 and L==Q(r['side'])
        assert total==Q(r['total_mass']) and n-total==Q(r['mass_slack'])>0
        assert L*L-n-Q(11,2)==Q(r['squared_margin_above_n_plus_5.5'])>0
        print(n,r['side'],'total',total,'slack',n-total,flush=True)
        jobs.append((n,p,N,T))
    print('PASS. All 15 enlarged totals agree by direct summation.',flush=True)
    if not opt.geometry:
        print('Skipped the continuous geometry. Add --geometry to include it.')
        return
    with tempfile.TemporaryDirectory() as work:
        exe=Path(work)/'check.exe'
        subprocess.run([opt.cc,'-O3','-std=c++17','-pthread','-ffp-contract=off','-Wno-psabi',
                        '-march=native','-fsanitize=signed-integer-overflow,shift',
                        '-fsanitize-undefined-trap-on-error',str(root/'src/check.cpp'),'-o',str(exe)],check=True)
        for n,p,N,T in sorted(jobs,key=lambda t:(t[0] not in [1002,1008,1013,1001,1007,1012],t[0])):
            out=subprocess.run([str(exe),str(p),str(opt.threads)],check=True,capture_output=True,text=True)
            st=re.fullmatch(r'PASS side (\d+)/1000000000 T (\d+) weight \S+ regions (\d+) boxes (\d+) depth (\d+)',out.stdout.strip())
            assert st
            num,q,r,b,d=map(int,st.groups())
            assert num==N and q==T and r>0 and b>=r and d>=0
            print(n,p.name,'PASS',r,'starting regions',b,'boxes',d,'depth',flush=True)
        print('PASS. All 15 continuous base-board checks completed with the integer curvature allowance.')
if __name__=='__main__':main()
