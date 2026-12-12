"""Read-only reuse of a locally trusted audit for a focused replay."""
import json,re,subprocess
from pathlib import Path
from collections import Counter
from shutil import copy2
import reproduce
from refine import root,readrows
if not __debug__:raise SystemExit('enable Python assertions')

def verify_local(directory):
    """Check all saved input and output digests through the 64-bin screen."""
    records=json.loads((directory/'audit.json').read_text())
    chain=''
    toolchain=reproduce.runtime()
    locations={}
    for stage in ('covers','stage1','stage2'):
        entry=records.get(stage)
        if not entry:raise ValueError('Missing local stage '+stage)
        name=entry['directory']
        if not re.fullmatch(stage+r'(?:-[0-9]+)?',name):raise ValueError('bad stage directory')
        expected=reproduce.signature(stage,chain,toolchain)
        if entry['inputs']!=expected:raise ValueError('Inputs have changed at '+stage)
        home=directory/name
        actual=reproduce.tree(home)
        if actual is None or actual!=entry['outputs']:raise ValueError('Outputs have changed at '+stage)
        locations[stage]=home
        chain=reproduce.fingerprint([expected,actual])
    return locations['stage1'],locations['stage2']

def screen(saved,pair,dest):
    """Repeat the real enumeration and fixed-bijection checks for this pair."""
    a,b=pair
    data=root/'data'
    env=dict(reproduce.env,N20_EXTRA_RACKS=str(data/'racks500.txt'))
    cmd=[saved/'solver','batch',saved/'start',saved/'profiles',data/'moves.txt','0','0','1','1']
    text=subprocess.check_output(cmd,input=f'{a} {b}\n',text=True,env=env)
    r,s,n,*v=map(int,text.split())
    assert (r,s)==pair and n>=0 and len(v)==21*n
    seen=set()
    why=Counter()
    left=[]
    for j in range(n):
        row=tuple(v[21*j:21*j+20])
        status=v[21*j+20]
        assert row not in seen and sorted(row)==[i for i in range(22)if (b>>i)&1]
        seen.add(row)
        if status:
            assert status in (1,2,7,8,9)
            why[str(status)]+=1
        else:left.append(row)
    result=json.dumps(dict(a=a,b=b,total=n,open=left,why=why))
    label=f'{a}_{b}.json'
    assert json.loads(result)==json.loads((saved/'classes'/label).read_text())
    expected=[row for r,s,row in readrows(saved/'remaining.txt')if (r,s)==pair]
    assert sorted(left)==sorted(expected)
    (dest/'classes').mkdir(parents=True)
    (dest/'classes'/label).write_text(result)
    (dest/'remaining.txt').write_text(''.join(f'{a}_{b} '+' '.join(map(str,row))+'\n' for row in sorted(left)))
    print('Recomputed',n,'bijections and',len(left),'remaining assignments',flush=True)

def prepare(saved,pair,dest):
    """Make a private work directory. No old decisions or poses are copied."""
    for name in ('profiles','poses','checks'):(dest/name).mkdir(parents=True)
    for name in ('solve','start','shifts.txt','depth.txt'):
        copy2(saved/name,dest/name)
    for mask in set(pair):
        copy2(saved/'profiles'/str(mask),dest/'profiles'/str(mask))

def compare(saved,stage):
    for group in ('checks','poses'):
        for p in (stage/group).iterdir():
            if (saved/group/p.name).read_bytes()!=p.read_bytes():
                raise ValueError('Recomputed result differs for '+p.name)

