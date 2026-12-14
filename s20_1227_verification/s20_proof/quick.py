"""Verify the analytic endpoints, conditional on their recorded enclosures."""
from finish import *
from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext
import os

REFERENCE='769bbb0080466e4bcb38eb4fb25a713c016e182ccf9d0d9cabd0f1b2a5c5351b'
def check_grid(task):
    e,p,dense=task
    _,name,h,v,n=e
    assert digest(p)==h
    vv,data=profile(None,p,False,check_paths=True)
    assert list(vv)==v
    choices=list(selections(vv))
    certs=load(cert/(name+'.json'))
    expected={'1':64,'1b0':64,'1b1':64,'4':96,'7':48,'25':81}
    assert len(choices)==expected[name]
    use={'1':set(range(64))-{17},'1b0':{17},'1b1':{17}}.get(name,set(range(len(choices))))
    assert set(certs)==set(map(str,use)) and len(certs)==n
    for i in sorted(use):
        w=certs[str(i)]
        compact=system(choices[i],vv,data,w)
        if dense:
            full=system(choices[i],vv,data)
            assert len(compact)==len(full)
            assert all(compact[j]==full[j] for j,_ in w)
            check_one(full,w,7*len(choices[i]))
        check_one(compact,w,7*len(choices[i]))
    return name,vv,n

def check_path(task):
    e,p,dense=task
    assert digest(p)==e[2]
    poses=read(p)
    z=proof(poses,certificate=e[3])
    if dense:assert json.loads(json.dumps(proof(poses)))==e[3]
    assert z and json.loads(json.dumps(z))==e[3]

def check_task(task):
    e,p,dense=task
    if e[0]=='grid':return check_grid(task)
    if e[0]=='path':
        check_path(task)
        return 'path'
    assert e[0]=='corner' and digest(p)==e[1]
    subprocess.run([sys.executable,'-B',root/'corner/check.py',p],check=True)
    return 'corner'

def verify(table,folder,dense=False,jobs=1):
    assert jobs>0
    assert len(table)==62 and len({k.split('/')[0] for k in table})==47
    closed=Counter()
    events=[]
    for key,log in table.items():
        assert log[0][0]=='start' and log[-1][0]=='conclusion'
        closed[log[-1][1]]+=1
        events.extend(log)
    assert sum(e[0]=='path' for e in events)==58
    assert sum(e[0]=='corner' for e in events)==1
    tasks=[(e,folder/e[2],dense) for e in events if e[0]=='grid']
    assert len(tasks)==6
    tasks.sort(key=lambda t:-t[0][-1])
    # Give all workers independent work. The longer grid and corner
    # tasks start first. Paths fill the gaps as each worker finishes.
    tasks.insert(1,next((e,folder/e[1],dense) for e in events if e[0]=='corner'))
    tasks.extend((e,folder/e[2],dense) for e in events if e[0]=='path')
    pool=ProcessPoolExecutor(min(jobs,len(tasks))) if jobs>1 else nullcontext()
    cuts={};grid_rows=0;checked=Counter()
    with pool as workers:
        answers=workers.map(check_task,tasks) if workers else map(check_task,tasks)
        for task,answer in zip(tasks,answers,strict=True):
            kind=task[0][0]
            if kind=='grid':
                name,vv,n=answer
                assert name==task[0][1] and name not in cuts
                cuts[name]=vv
                grid_rows+=n
            else:assert answer==kind
            checked[kind]+=1
    assert checked=={'grid':6,'path':58,'corner':1}
    assert grid_rows==290 and cuts['1']==cuts['1b0']==cuts['1b1']
    print('PASS 290 integer certificates, 58 paths and both corner orientations')
    print('Recorded branch conclusions',dict(closed))
    print('Geometry and coverage require the full replay.')
if __name__=='__main__':
    ap=ArgumentParser()
    ap.add_argument('--dense',action='store_true',help='also regenerate every unused row and rediscover the paths')
    ap.add_argument('--jobs',type=int,default=min(5,os.cpu_count() or 1))
    a=ap.parse_args()
    file=root/'results/decisions.json'
    if digest(file)!=REFERENCE:raise ValueError('Terminal record does not match the distributed proof')
    verify(load(file),root/'enclosures',a.dense,a.jobs)

