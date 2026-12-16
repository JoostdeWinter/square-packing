"""Paired root benchmarks and deliberately broken inputs for the accelerated checker."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import time
import subprocess
import sys
import tempfile

if not __debug__:
    raise SystemExit("Enable assertions.")
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import verify as v
import full_batch
from micro import blocks, fullgrid

G, M = v.geo.G, v.geo.M
Q = v.Q

def inputs():
    """Choose one example per major input format. Use original depth hints."""
    ledger = {int(row['n']):row for row in v.read(ROOT/'best.csv')}
    for n in (19,101,210,297,402,963):
        kind, tag = ledger[n]['proof'].split('/')
        if kind == 'tiny':
            folder = v.replay_small.ROOT
            rec = json.loads((folder/'proofs'/(tag+'.json')).read_text())
            _,L,_,rows = v.replay_small.load(folder/'witness'/rec['witness'])
            yield str(n), rows, v.replay_small.box(L,Q(rec['side'])), {j:d for j,d,*_ in rec['roots']}
            continue
        if kind == 'period':
            paths = [ROOT / d / (tag+'.txt') for d in ('large/fields','large_end/fields','frontier/fam/fields')]
            [p] = [p for p in paths if p.is_file()]
            w = v.cert.Witness(p)
            L, rows = w.L, w.rows()
            hints = {j:d for j,d,*_ in json.loads(p.with_suffix('.json').read_text())['bins']}
        elif kind == 'grid':
            rec,_,L,rows = v.verify_high.validate(n,kind)
            hints = {j:d for _,j,_,d,*_ in rec['bins']}
        else:
            folder = ROOT/('micro' if kind=='micro' else 'smallgrid')
            path = folder/'grids'/(tag+'.txt')
            rec = json.loads((folder/'receipts'/(tag+'.json')).read_text())
            if n==963:
                _,L,_,parts = blocks.load(path)
                for name,rows in parts.items():
                    def box(low,p,q,key=name,high=math.ceil(G*(L/2-7))):
                        a=math.floor(low)
                        return (a if key[1]=='0' else G, a if key[2]=='0' else G,
                                8*G if key[1]=='0' else high, 8*G if key[2]=='0' else high)
                    hints = {j:d for e,j,d,*_ in rec['receipts'] if e==name}
                    yield str(n)+'-'+name,rows,box,hints
                continue
            _,L,_,rows = (fullgrid if n==402 else v.gridverify).load(path)
            hints = {j:d for _,j,d,*_ in rec['receipts']}
        def box(low,p,q,high=math.ceil(G*L/2)):
            return math.floor(low),math.floor(low),high,high
        yield str(n),rows,box,hints

def cpu():
    if os.name=='nt':
        return time.monotonic()
    import resource
    t = resource.getrusage(resource.RUSAGE_CHILDREN)
    return t.ru_utime+t.ru_stime

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sanitize',action='store_true',help='check for C++ undefined behavior')
    parser.add_argument('--output',type=Path,help='write paired timing data to a new CSV')
    args=parser.parse_args()
    unit='elapsed' if os.name=='nt' else 'CPU'
    if os.name=='nt':
        from setup_check import prepare
        prepare()
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        grid, stream, tree = [work/f for f in ('grid','stream','tree')]
        for title, source in [('baseline','smallhigh/speedup/batch_split.cpp'),
                              ('accelerated','accelerated/check.cpp')]:
            flags = ['-fsanitize=undefined','-fno-sanitize-recover=all'] if args.sanitize else []
            if os.name=='nt' and flags: flags.append('-fsanitize-trap=undefined')
            subprocess.run([os.environ.get('CXX','c++'),'-O3','-ffp-contract=off','-std=c++17',
                            *flags,ROOT/source,'-o',work/title],check=True)
        def run(exe,trees,fail=False):
            stream.write_text(str(len(trees))+'\n'+''.join(trees))
            t0=cpu()
            r=subprocess.run([work/exe,'--batch',grid,stream,'full'],text=True,capture_output=True)
            seconds=cpu()-t0
            assert r.returncode==int(fail) and 'runtime error:' not in r.stderr,(r.returncode,r.stdout,r.stderr)
            # Failure must be a rejected deficient pose, never an input or runtime error.
            if fail:
                assert 'unresolved angle' in r.stderr, r.stderr
            result=[]
            for i,line in enumerate(r.stdout.splitlines()):
                status,idx,n,l,clips,depth,least,changes=line.split()
                assert status=='PASS' and i==int(idx)
                assert int(n)>=int(l)>0 and int(least)>=M
                result.append(tuple(map(int,(n,l,clips,depth,least,changes))))
            assert len(result)==len(trees)-int(fail), (result,r.stderr)
            return seconds,result

        records=[]
        total=[0.,0.]
        roots=(1,38,78)
        for i,(tag,rows,box,hints) in enumerate(inputs()):
            v.geo.write_grid(grid,rows)
            jobs=[]
            for j in roots:
                v.geo.angle_tree(j,hints[j],box,tree)
                assert tree.read_text()==full_batch.expand(j,hints[j],box)
                jobs.append(tree.read_text())
            # Alternate execution order. Each process reads the same grid and trees.
            times={}
            for name in (('baseline','accelerated') if i%2==0 else ('accelerated','baseline')):
                times[name], _ = run(name,jobs)
            a,b=times['baseline'],times['accelerated']
            total[0]+=a
            total[1]+=b
            records.append([tag,' '.join(map(str,roots)),f'{a:.6f}',f'{b:.6f}'])
            print('PASS',tag,'baseline %.3f accelerated %.3f %s s'%(a,b,unit),flush=True)
            if tag in ('402','963-b11'):
                # Repeated root across a change of direction, then remove a full neighborhood.
                _,values=run('accelerated',[jobs[1],jobs[2],jobs[1]])
                assert values[0]==values[2]
                for x,y in ((4,4),(1,3)):
                    damaged=[(r,m) for r,m in rows if r[2]<x-1 or r[3]<y-1 or r[0]>x+1 or r[1]>y+1]
                    assert 0<len(damaged)<len(rows)
                    v.geo.write_grid(grid,damaged)
                    run('accelerated',[jobs[1]],fail=True)
                print('PASS repeated root and two rejected holes on',tag,flush=True)
        # One good axis-aligned root followed by a deficient diagonal root.
        v.geo.write_grid(grid,[((Q(3,2),Q(3,2),Q(5,2),Q(5,2)),Q(9,8))])
        fixed=lambda *_: (2*G,)*4
        run('accelerated',[full_batch.expand(j,3,fixed) for j in (0,0,83)],fail=True)
        print('PASS rejected a deficient final root after two valid roots')
        assert len(records)==9
        print('PASS',len(records)*len(roots),'paired roots. Baseline %.3f accelerated %.3f %s s'%(*total,unit))
        if args.output:
            with args.output.open('x',newline='') as f:
                out=csv.writer(f)
                out.writerow(['grid','roots',f'baseline_{unit.lower()}_s',f'accelerated_{unit.lower()}_s'])
                out.writerows(records)

if __name__=='__main__':
    main()
