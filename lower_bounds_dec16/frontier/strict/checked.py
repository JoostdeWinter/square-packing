"""Reduced supplement through a eight-cell adjustment of the Karakuş mesh."""
from pathlib import Path
from fractions import Fraction as Q
import tempfile,sys,subprocess,os,math,time
ROOT=Path(__file__).resolve().parent
sys.dont_write_bytecode=True
sys.path.insert(0,str(ROOT.parent/'strong'))
import local as old
from geometry import write_grid,angle_tree,G,M
if not __debug__:raise SystemExit('Enable assertions.')
from parameters import B, EXTRA, TIP, PATCH
def arrays(beta=B):
    C,W=old.read()
    assert old.M==16 and old.H==116 and old.B>=beta>0 and old.D==10**10
    for i,j,v in EXTRA:
        assert i!=j and v>0
        C[i][j]+=v; C[j][i]+=v
    assert max(map(max,C+W))+4*old.B<78*old.D
    return C,W

def build(work):
    exe=work/'quick'
    src=old.BASE/'quick.cpp' if '--stock' in sys.argv else ROOT.parents[1]/'smallgrid/speed/integer.cpp'
    subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',src,'-o',exe],check=True)
    return exe

def test(work,exe,beta,jobs):
    C,W=arrays(beta)
    grid=work/'grid'
    write_grid(grid,old.grid(C,W,16,beta)+[(PATCH,TIP)])
    result=[]
    for j in jobs:
        t=old.cpu()
        path=work/'tree'
        for dep in ((8,) if j==0 else (7,8) if j==1 else (6,7,8)):
            angle_tree(j,dep,old.corner_box,path)
            r=subprocess.run([exe,grid,path,'30000000'],capture_output=True,text=True)
            if r.returncode==0:break
            print('Retry',j,dep,r.stdout.strip(),r.stderr.strip(),flush=True)
        v=r.stdout.split()
        assert r.returncode==0 and len(v)==7 and v[0]=='PASS',(j,r.stdout,r.stderr)
        nodes,leaves,_,_,least,changes=map(int,v[1:])
        assert nodes>=leaves>0 and least>=M
        result.append((nodes,leaves,least,changes))
        print('Bin',j,dep,nodes,leaves,least,changes,old.UNIT,round(old.cpu()-t,3),flush=True)
    return result

def main():
    jobs=[0,1,66,65,81,82,78,79,2,4,75,48,80]+[j for j in range(84) if j not in (0,1,66,65,81,82,78,79,2,4,75,48,80)]
    assert sorted(jobs)==list(range(84)) and (2*83+1+400)**2>=2*400**2
    print('Polished mesh 16',B,EXTRA,TIP,PATCH,flush=True)
    t0=old.cpu()
    with tempfile.TemporaryDirectory() as d:
        work=Path(d);exe=build(work)
        r=test(work,exe,B,jobs)
        nodes,leaves,least,changes=zip(*r)
        print('PASS corner roots',len(nodes),'nodes',sum(nodes),'leaves',sum(leaves),'least',min(least),'angular splits',sum(changes),old.UNIT,round(old.cpu()-t0,3),flush=True)
        if '--corner-only' in sys.argv:
            print('Partial check requires companion wall and G70 coverage.')
            return
        C,W=old.read()
        old.low(work)
        old.replay(work,exe,1,'wall',old.grid(C,W,16,0),old.wall_box,lambda _:6,wall=True)
        old.gridverify.verify(old.SUPPLEMENT,work,exe,1,5)
    print('PASS',old.UNIT,'seconds including compilation',round(old.cpu()-t0,3))
if __name__=='__main__':main()
