"""Fast strip checks that assume the corresponding #1246 coverage lemma.
Use --whole to discharge each premise on the enlarged board from scratch.
"""
from replay_small import ROOT,REF,F,replay,gridverify,extension,geo,hashlib,json,tempfile,Path,argparse
from concurrent.futures import ThreadPoolExecutor
import csv, subprocess

def check(n,exe,workers,whole=False,match=False):
    rec=json.loads((ROOT/'strips'/f'{n}.json').read_text())
    cats=[r for r in csv.DictReader((REF/'catalog.csv').read_text().splitlines()) if r['best']=='1' and int(r['n'])==n]
    assert len(cats)==1
    r=cats[0]
    assert rec['n']==n and rec['source']==r['certificate'] and rec['witness']==r['witness'] and rec['kind']==r['kind']
    path=REF/r['witness']
    assert hashlib.sha256(path.read_bytes()).hexdigest()==rec['sha256']
    old=F(r['side']);side=F(rec['side'])
    assert side>old and F(rec['prior'])==old and side-old==F(rec['gain'])
    assert n!=28
    if r['kind']=='grid':
        count,frame,total,rows=gridverify.load(path)
        assert count==n and frame==old
    else:
        frame,_,total,rows=extension.measure(n)
    assert 0<total<n
    roots=rec['roots']
    assert [(a,b) for a,b,*_ in roots]==[(a,b) for a in ('x','y') for b in range(84)]
    for edge,j,k,d,nodes,leaves,least in roots:
        assert F(k,10**8)>=side-old and 1<=d<=8 and nodes>=leaves>0 and least>=geo.M
    assert rec['nodes']==sum(r[4] for r in roots)
    print('AUDIT',n,'L',rec['side'],'deficit',float(n-total),flush=True)
    if not exe:return
    if whole:
        logs=replay.directions(exe,workers,rows,[('full',extension.domain(frame,old,side,'full'))])
        print('PASS',n,'whole','nodes',sum(r[3] for r in logs),'least',min(r[5] for r in logs),flush=True)
        return
    if Path(exe).name in ('batch','packed'):
        import batch
        return batch.strips(exe,workers,frame,old,rows,roots,match)
    with tempfile.TemporaryDirectory() as td:
        grid=Path(td)/'grid'
        geo.write_grid(grid,rows)
        def run(row):
            edge,j,k,d,*saved=row
            tree=Path(td)/f'{edge}_{j}'
            box=extension.domain(frame,old,old+F(k,10**8),edge)
            geo.angle_tree(j,d,box,tree)
            result=subprocess.run([exe,grid,tree,'30000000','strip'],check=True,capture_output=True,text=True)
            label,nodes,leaves,clips,depth,least,splits=result.stdout.split()
            assert label=='PASS' and int(nodes)>=int(leaves)>0 and int(least)>=geo.M
            actual=list(map(int,(nodes,leaves,least)))
            if match:assert actual==saved
            return actual
        with ThreadPoolExecutor(workers) as pool:
            logs=list(pool.map(run,roots))
        assert len(logs)==168
        print('PASS',n,'strips','nodes',sum(r[0] for r in logs),'least',min(r[2] for r in logs),flush=True)

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('n',type=int,nargs='*')
    a.add_argument('--audit-only',action='store_true')
    a.add_argument('--workers',type=int,default=1)
    a.add_argument('--sanitize',action='store_true')
    a.add_argument('--whole',action='store_true')
    a.add_argument('--match',action='store_true')
    o=a.parse_args()
    with tempfile.TemporaryDirectory() as d:
        exe=None if o.audit_only else replay.build(Path(d),sanitize=o.sanitize)
        counts=o.n or sorted(int(p.stem) for p in (ROOT/'strips').glob('*.json'))
        assert counts and o.workers>=1
        for n in counts:check(n,exe,o.workers,o.whole,o.match)
