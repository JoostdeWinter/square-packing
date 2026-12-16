"""Karakuş mesh-16 with a lower corner supplement. Exact local replay."""
from pathlib import Path
from fractions import Fraction as Q
from math import floor
import tempfile,sys,subprocess,os,time
from audit import ROOT,BASE,read,B,D,H,M,SUPPLEMENT
sys.dont_write_bytecode=True
sys.path.insert(0,str(BASE/'upstream'))
from periodic import grid
from geometry import replay,compile_checker,DATA,G
import gridverify
if not __debug__:raise SystemExit('Enable assertions')
T=Q(H,M)
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from portable_timing import clock as cpu, UNIT, WINDOWS, trap_wall

def corner_box(span,p,q):
    # T + sqrt(2)/2 < T + 3/4. Use this same upper bound for both coordinates.
    high=int(G*(T+Q(3,4)))
    return floor(span),floor(span),high,high
def wall_box(span,p,q):
    if (q+p)**2>=2*q*q:
        high=708*G//1000
        assert 2*high**2>=G**2
    else:
        high=1+G*(q*q+2*p*q-p*p)//(2*(q*q+p*p))
    return floor(span),G,G*113//M+high,2*G
def low(work):
    wall=(trap_wall if WINDOWS else compile_checker)(work,'wall',f'-DMESH={M}')
    result=subprocess.run([wall,DATA/'field16.txt','10000'],check=True,capture_output=True,text=True)
    lines=result.stdout.splitlines()
    assert len(lines)==H+1 and lines[-1]=='Failed 0 rows'
    assert all(s.split()[:2]==[str(i),'1'] for i,s in enumerate(lines[:-1]))
    print('PASS low wall',H,'levels',sum(int(s.split()[2]) for s in lines[:-1]),'boxes',flush=True)
def main():
    C,W=read()
    assert M==16 and H==116 and B==2800000 and D==10**10
    assert max(map(max,C+W))+4*B<78*D
    print('mesh',M,'corner supplement',Q(B,D),flush=True)
    t0=cpu()
    with tempfile.TemporaryDirectory() as d:
        work=Path(d)
        exe=work/'quick'
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',BASE/'quick.cpp','-o',exe],check=True)
        replay(work,exe,1,'corner',grid(C,W,M,B),corner_box,lambda _:6)
        print('Corner and compiler',UNIT,'seconds',round(cpu()-t0,3),flush=True)
        if '--corner-only' in sys.argv:
            print('Partial check. Wall and G70 require the companion proofs.')
            return
        low(work)
        replay(work,exe,1,'wall',grid(C,W,M,0),wall_box,lambda _:6,wall=True)
        if '--field-only' not in sys.argv:gridverify.verify(SUPPLEMENT,work,exe,1,5)
    print('PASS',UNIT,'seconds including compilation',round(cpu()-t0,3))
if __name__=='__main__':main()
