"""Independent of the positive-gap branch. Repeat all deductions on the unit geometry."""
import hashlib,sys,time,json,subprocess
from pathlib import Path
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
from refine import native_tools
from press import root,Solver,readrows,stamp,crop,press
from paths import read,proof
sys.path.insert(0,str(root/'grid'))
from grid import profile,paths,selections,system,check_one
if not __debug__:raise SystemExit('enable Python assertions')
def load(p):return json.loads(Path(p).read_text())
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
cert=root/'certs'
moves=root/'data/moves.txt'
tools=['squeeze','tighten','trim','cap','slice']
def branches(endpoint):
    cases=load(root/'results/shortcut.json')
    if not endpoint:raise ValueError("Fresh endpoint folder required")
    assert load(endpoint/'cases.json')==cases
    live={}
    for k,data in cases.items():
        if data['result']!='open':continue
        row=[]
        for tag,w in data.items():
            if tag.startswith('turns-') and w[-1]=='OPEN':
                key=k+('/'+tag[6:] if tag!='turns-whole' else '')
                assert key not in live
                live[key]=endpoint/k/tag
                row.append(key)
        assert row
    assert len(live)==62 and len({k.split('/')[0] for k in live})==47
    return live
def close(key,start,home,s,rows,routes):
    t0=time.monotonic()
    q=home/'calc'/key;q.mkdir(parents=True)
    row=rows[key.split('/')[0]]
    log=[]
    def record(*event):
        log.append(event)
    def done(method):
        record('conclusion',method)
        (q/'decision.json').write_text(json.dumps(log))
        print(key,method,round(time.monotonic()-t0,1),flush=True)
        return key,log
    def native(tool,src,dst,args):
        w=subprocess.check_output([home/'tools'/tool,s.home/'start',src,dst,*map(str,args)],text=True).split()
        assert w[-1]in ('OPEN','EMPTY')and dst.is_file()==(w[-1]=='OPEN')
        record(tool,args if tool in ('squeeze','trim')else args[1:],w)
        return w[-1]=='EMPTY'
    def checked(src):
        z=proof(read(src))
        if z:record('path',src.name,digest(src),z)
        return bool(z)
    a=start
    record('start',digest(a))
    for f,args in [('squeeze',[2]),('tighten',[moves,3,4]),('trim',[3]),('cap',[moves,2,6,54])]:
        if checked(a):return done('path')
        b=q/f
        if native(f,a,b,args):return done(f)
        a=b
    if checked(a):return done('path')
    route=routes[key];n=route['id']
    def angle(src,tag):
        early=tag=='pr1'
        specs=((1,2,1),(2,3,2),(4,6,2))if early else ((2,3,1),(4,6,3),(7,8,4))
        dst=q/tag
        report,res=press(s,row,src,dst,route[tag],specs,True)
        assert res=='OPEN' or isinstance(res,list)
        record(tag,report,digest(dst))
        return dst
    def frame(src,tag,specs,cuts=(),chart=None,stop=False):
        z=q/(tag+'-seed');v=src.read_text().splitlines()
        if chart:v=crop(v,*chart,True)
        r=q/tag
        for spec in specs:
            z.write_text('\n'.join(v)+'\n')
            w=s.call(row,'frame',24,2,14,r,z,spec,extra=True,cuts=';'.join(cuts) or '-')
            record(tag,chart,cuts,spec,w)
            if w[0]in ('CLOSED','CLOSED_FRAME'):return None
            assert w[0]=='OPEN_FRAME' and r.is_file()
            if stop and checked(r):return None
            v=r.read_text().splitlines()
        return r
    def grid_check(src,file,expected,which=None):
        v,data=profile(None,src,False,check_paths=True)
        table=load(cert/(file+'.json'))
        sel=list(selections(v))
        assert len(sel)==expected
        need=set(range(expected)) if which is None else which
        assert set(table)==set(map(str,need))
        for i in sorted(need):
            check_one(system(sel[i],v,data,table[str(i)]),table[str(i)],7*len(sel[i]))
        record('grid',file,digest(src),v,len(need))
        return v
    if n in (6,31):
        splits=[(4,0,810000),(5,0,1794967),(0,0,716232)]if n==6 else [(8,0,1810000)]
        def visit(p,i,tag):
            if checked(p):return
            assert i<len(splits)
            tile,d,level=splits[i]
            for label,sign in [('0',1),('1',-1)]:
                b=q/(tag+label)
                if not native('slice',p,b,[moves,2,2,tile,d,sign,level]):visit(b,i+1,tag+label)
        visit(a,0,'split')
        return done('coordinate')
    if n in (1,4,7,10,39,40):a=angle(a,'pr1')
    if n in (1,4):a=angle(a,'pr2')
    if n in (25,7,10,39,40):
        a=frame(a,'fine1',[(4,6,3),(6,6,3)],stop=n in (10,39,40))
        if n in (10,39,40):
            assert a is None
            return done('fine-path')
    if n in (9,14,19,26):
        a=frame(a,'fine2',[(4,6,3),(6,7,3)],stop=n==14)
        if n==14:
            assert a is None
            return done('fine-path')
        assert a
    if n==26:
        subprocess.run([sys.executable,'-B',root/'corner/check.py',a],check=True)
        record('corner',digest(a))
        return done('corner')
    if n in (9,19):
        specs=[(1,2,1),(3,4,2),(5,6,3)]
        if n==9:
            limits=[0,5,13,28,49,57,64]
            for i,(l,r)in enumerate(zip(limits,limits[1:])):
                assert frame(a,'sector'+str(i),specs,chart=(13,l,r),stop=True)is None
        else:
            opposite=[]
            for j,(tile,axis,sign,value)in enumerate([(7,0,-1,1800000),(12,0,1,3200000),(9,1,-1,1800000),(10,1,1,3200000)]):
                term=f'{tile},{axis},{sign},{value}'
                assert frame(a,'tail'+str(j),[(1,2,1),(3,4,2),(4,6,3)],cuts=[term],stop=True)is None
                opposite.append(f'{tile},{axis},{-sign},{value}')
            assert frame(a,'central',specs,cuts=opposite,stop=True)is None
        return done('partition')
    assert n in (1,4,7,25)
    if n in (1,7):a=angle(a,'pr3')
    if n==4:
        a=frame(a,'fine3',[(5,6,3),(7,8,4)])
        a=angle(a,'pr4')
    if n==1:
        v=grid_check(a,'1',64,set(range(64))-{17})
        for j,sign in enumerate([1,-1]):
            b=frame(a,'height'+str(j),[(4,5,3)],cuts=[f'1,1,{sign},3375000'])
            assert grid_check(b,'1b'+str(j),64,{17})==v
    else:grid_check(a,str(n),{4:96,7:48,25:81}[n])
    return done('grid')
def replay(s,live,home,jobs):
    routes=load(cert/'routes.json')
    rows={stamp(*t):t for t in readrows(root/'results/unresolved-at-five.txt')}
    t0=time.monotonic()
    # Fixed heavy branches go first. Ordering does not change any test.
    priority=[9,31,19,26,14,7,1,4,6,25,39,40,10]
    def order(k):
        n=routes[k]['id'] if k in routes else None
        return (priority.index(n) if n in priority else len(priority),-live[k].stat().st_size)
    todo=sorted(live,key=order)
    def go(k):return close(k,live[k],home,s,rows,routes)
    with ThreadPoolExecutor(jobs)as pool:table=dict(pool.map(go,todo))
    assert set(table)==set(live)and len(table)==62
    out=home/'decisions.json'
    out.write_text(json.dumps(table,sort_keys=True,indent=2))
    print(Counter(v[-1][-1]for v in table.values()),round(time.monotonic()-t0,1),'seconds')
    return load(out)
if __name__=='__main__':
    ap=ArgumentParser()
    ap.add_argument('stage2',type=Path)
    ap.add_argument('endpoint',type=Path)
    ap.add_argument('work',type=Path)
    ap.add_argument('--jobs',type=int,default=7)
    a=ap.parse_args()
    native_tools(a.stage2,a.work,tools)
    out=replay(Solver(a.stage2.resolve()),branches(a.endpoint),a.work,a.jobs)
    assert out==load(root/'results/decisions.json')
    print('PASS 62 branches for 47 assignments. No open assignments.')

