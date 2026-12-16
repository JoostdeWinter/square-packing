from verify_high import *
import time
sys.path.insert(0,str(ROOT.parent/'smallalt'/'deliver'))
import replay_economy as tiny
import batch
def cpu():
    t=os.times()
    return t.user+t.system+t.children_user+t.children_system

def small(n):
    old_rec=json.loads((tiny.ROOT/'strips'/f'{n}.json').read_text())
    catalog=[r for r in csv.DictReader((BASE/'catalog.csv').read_text().splitlines()) if r['best']=='1' and int(r['n'])==n]
    assert len(catalog)==1
    r=catalog[0];old=F(r['side'])
    if r['kind']=='grid':
        _,frame,total,rows=gridverify.load(BASE/r['witness'])
    else:
        frame,_,total,rows=extension.measure(n)
    return frame,old,rows,old_rec['roots']

def large(n):
    rec,new,frame,rows=validate(n,'strip')
    return frame,frame,rows,rec['bins']

def check(n,exe,workers,compare=False):
    start=cpu()
    frame,old,rows,roots=(small(n) if n<101 else large(n))
    prep=cpu()
    done=batch.strips(exe,workers,frame,old,rows,roots,True,crop=n>=101)
    assert len(done)==168
    finish=cpu()
    print('PASS',n,'time',round(finish-start,4),'prep',round(prep-start,4),'geo',round(finish-prep,4),'nodes',sum(t[3] for t in done),'least',min(t[-1] for t in done),flush=True)
    if compare:
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'direction'
            for edge,j,u,depth,*_ in roots:
                if j not in (0,38,83):continue
                side=old+F(u,10**8)
                geo_box=extension.domain(frame,old,side,edge)
                geometry.angle_tree(j,depth,geo_box,path)
                assert batch.tree(edge,j,depth,frame,old,side)==path.read_text()
            print('PASS angle trees',n,flush=True)

if __name__=='__main__':
    t0=cpu()
    selected=sys.argv[1:] or ['all']
    if selected==['all']:
        selected=[int(p.stem) for p in (tiny.ROOT/'strips').glob('*.json')]+[int(p.stem) for p in (ROOT/'receipts').glob('*.json')]
    for n in sorted(map(int,selected)):
        check(n,ROOT/'batch',1,n in (19,42,124,303))
    print('DONE',len(selected),'CPU',round(cpu()-t0,4),flush=True)
