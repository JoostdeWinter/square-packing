"""Replay the zero-margin elimination from the unit geometry, before finite.py."""
from refine import native_tools,root,Solver,stamp,readrows
from pathlib import Path
from argparse import ArgumentParser
from collections import Counter
import json,time,subprocess
from concurrent.futures import ThreadPoolExecutor
if not __debug__:raise SystemExit('enable Python assertions')
TOOLS=('joint','stripe','combine','turns')
def case(row,s,home):
    d=s.home;k=stamp(*row);o=home/k;o.mkdir()
    t=d/'poses'/k
    rec={}
    def geometry(name,seed,out,spec,rd,cy,rack,marked=False,extra=False):
        owners=(-2,)*4
        if marked:
            z=s.call(row,'check',1,0,6,seed=seed)
            assert len(z)==5 and z[0]=='OPEN'and all(0<=int(x)<2**20 for x in z[1:])
            owners=tuple(-1 if int(x)==0 else -2 for x in z[1:])
            rec[name+'-options']=z
        z=s.call(row,'frame',rd,cy,rack,out,seed,spec,owners=owners,extra=extra)
        rec[name]=z
        assert z[0] in ('CLOSED','CLOSED_FRAME','OPEN_FRAME')
        assert out.exists()==(z[0]=='OPEN_FRAME')
        return z[0]!='OPEN_FRAME'
    def binary(cmd,name,seed,out):
        r=subprocess.check_output([home/'tools'/cmd,d/'start',seed,out],text=True).split()
        rec[name]=r
        return r
    def status(what):
        rec['result']=what
        (o/'case.json').write_text(json.dumps(rec,sort_keys=True))
        print(k,what,flush=True)
        return k,rec
    if geometry('repeat',t,o/'a',(2,3,3),24,2,6):return status('repeat')
    if geometry('marks',o/'a',o/'b',(2,3,3),21,2,14,True,True):return status('marks')
    z=binary('joint','joint',o/'b',o/'c')
    assert z[0] in ('CLOSED','OPEN')
    if z[0]=='CLOSED':return status('joint')
    children=o/'children';children.mkdir()
    r=binary('stripe','stripe',o/'c',children)
    live={}
    if r[7]=='GAPS':
        assert len(r)==10 and len(set(r[1:6]))==5
        todo=sorted(children.iterdir())
        assert len(todo)==int(r[-1])<=int(r[-2])<=20
        if not todo:return status('stripe')
        for p in todo:
            label='local-'+p.name
            if not geometry(label,p,o/label,(2,3,3),22,2,6,True):live[p.name]=o/label
        if not live:return status('local')
    else:
        assert len(r)==8 and r[7]=='PASS_THROUGH'
        live['whole']=o/'c'
    for mode in TOOLS[2:]:
        pending={}
        for tag,seed in live.items():
            label=mode+'-'+tag
            z=binary(mode,label,seed,o/label)
            assert z[-1]in ('OPEN','CLOSED') and (o/label).exists()==(z[-1]=='OPEN')
            if z[-1]=='OPEN':pending[tag]=o/label
        if not pending:return status(mode)
        live=pending
    return status('open')
def run(d,home,jobs,selection=None,build=True,labels=None):
    s=Solver(d)
    tasks=readrows(root/'results/unresolved-at-five.txt')
    keys={stamp(*t)for t in tasks}
    assert len(keys)==len(tasks)==88 and keys=={p.name for p in (d/'poses').iterdir()}
    assert keys=={stamp(*t) for t in readrows(labels or d.parent/'stage1/remaining.txt') if json.loads((d/'checks'/stamp(*t)).read_text())['response'][0]=='OPEN_FRAME'}
    if build:native_tools(d,home,TOOLS)
    if selection is not None:tasks=[r for r in tasks if stamp(*r) in selection]
    # Schedule the costliest congruence classes early. Use recorded labels
    # only as ordering hints. All tests are still applied from fresh inputs.
    advice=json.loads((root/'results/shortcut.json').read_text())
    tasks.sort(key=lambda t:(-len(advice[stamp(*t)]),-(d/'poses'/stamp(*t)).stat().st_size))
    t=time.monotonic()
    with ThreadPoolExecutor(jobs)as pool:ans=dict(pool.map(lambda row:case(row,s,home),tasks))
    assert len(ans)==len(tasks)
    (home/'cases.json').write_text(json.dumps(ans,indent=2,sort_keys=True))
    print(Counter(r['result']for r in ans.values()),round(time.monotonic()-t,2),'seconds')
    return ans
if __name__=='__main__':
    ap=ArgumentParser()
    ap.add_argument('stage2',type=Path)
    ap.add_argument('new_output',type=Path)
    ap.add_argument('--jobs',type=int,default=6)
    ap.add_argument('--labels',type=Path)
    ap.add_argument('--closed-only',action='store_true')
    a=ap.parse_args()
    base=json.loads((root/'results/shortcut.json').read_text())
    if a.closed_only:base={k:v for k,v in base.items()if v['result']!='open'}
    ans=run(a.stage2.resolve(),a.new_output.resolve(),a.jobs,set(base)if a.closed_only else None,labels=a.labels)
    if ans!=base:raise ValueError('recorded decisions differ')
    print('PASS all requested outcomes match')
