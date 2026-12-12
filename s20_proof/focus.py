"""Replay a single mask pair, starting from raw points by default. This verifies a subset only."""
import argparse,sys,json,time,subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace
import run,shortcut,finish
from orbits import partition,check
from refine import root,Solver,readrows,stamp,native_tools
if not __debug__:raise SystemExit('enable Python assertions')

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pair',help='two masks, e.g. 1048575_2064383')
    parser.add_argument('destination',type=Path)
    parser.add_argument('--jobs',type=int,default=5)
    parser.add_argument('--reuse-profiles',type=Path,help='your own trusted completed audit, through stage2 or later')
    a=parser.parse_args()
    pair=tuple(map(int,a.pair.split('_')))
    classes=partition()
    if pair not in classes or a.jobs<1:parser.error('expected a representative pair and a positive job count')
    d=a.destination.resolve()
    d.mkdir(parents=True)
    t=time.monotonic()
    print('Partial audit, mask pair',pair,'orbit size',classes[pair],flush=True)
    first=d/'stage1'
    if a.reuse_profiles:
        import checkpoint
        p1,p2=checkpoint.verify_local(a.reuse_profiles.resolve())
        print('Reusing checked local covers, executables and profiles',flush=True)
        checkpoint.screen(p1,pair,first)
    else:
        subprocess.run([sys.executable,'-Bu',root/'cover_all.py','--jobs',str(a.jobs)],check=True)
        run.run(SimpleNamespace(work=first,jobs=a.jobs,sanitize=False,co_build=True),sample=[pair])
    rows=readrows(first/'remaining.txt')
    check(rows,classes)
    assert all(r[:2]==pair for r in rows)
    stage2=d/'stage2'
    s=Solver(stage2)
    if rows:
        if a.reuse_profiles:checkpoint.prepare(p2,pair,stage2)
        else:s.prepare(a.jobs,masks=set(pair),compiled=first if a.jobs>=4 else None)
        with ThreadPoolExecutor(a.jobs) as pool:
            mask=list(pool.map(s.solve,rows))
        if a.reuse_profiles:checkpoint.compare(p2,stage2)
        survivors=[r for r,z in zip(rows,mask,strict=True)if z]
    else:survivors=[]
    expected=[r for r in readrows(root/'results/unresolved-at-five.txt')if r[:2]==pair]
    assert sorted(survivors)==sorted(expected)
    if survivors:
        endpoint=d/'endpoint'
        native_tools(stage2,endpoint,shortcut.TOOLS)
        with ThreadPoolExecutor(a.jobs)as pool:
            found=dict(pool.map(lambda row:shortcut.case(row,s,endpoint),survivors))
        reference=finish.load(root/'results/shortcut.json')
        assert set(found)=={stamp(*row)for row in survivors}
        final=d/'final'
        native_tools(stage2,final,finish.tools)
        closing=finish.load(root/'results/decisions.json')
        routes=finish.load(root/'certs/routes.json')
        mapping={stamp(*r):r for r in survivors}
        tasks={}
        for key,entry in found.items():
            assert entry==reference[key]
            if entry['result']!='open':continue
            for tag,w in entry.items():
                if tag.startswith('turns-') and w[-1]=='OPEN':
                    child=key+('/'+tag[6:]if tag!='turns-whole'else '')
                    tasks[child]=endpoint/key/tag
        assert set(tasks)=={k for k in closing if k.split('/')[0]in found}
        def task(k):return finish.close(k,tasks[k],final,s,mapping,routes)
        with ThreadPoolExecutor(a.jobs)as pool:
            actual=json.loads(json.dumps(dict(pool.map(task,tasks))))
        assert actual=={k:closing[k]for k in tasks}
    print('PASS selected pair only',a.pair,'in',round(time.monotonic()-t,2),'seconds')
    print('Other mask pairs require the full audit.')
if __name__=='__main__':main()

