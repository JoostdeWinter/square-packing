"""Use the fresh terminal checker also on the original release's enclosures."""
from gridcheck import *
from cornercheck import view
base=Path(sys.argv[1])
def readbox(digest):
    source=(base/'enclosures'/digest).read_bytes()
    assert hashlib.sha256(source).hexdigest()==digest
    data=iter(source.splitlines())
    assert next(data).split()==[b'64',b'22',b'5000000']
    a=[]
    for j in range(20):
        u={}
        for k in range(-1,64):
            m,*row=map(int,next(data).split())
            assert m>=0 and len(row)==2*m
            if k>=0 and m:u[k]=tuple((F(min(row[d::2]),10**6),F(max(row[d::2]),10**6)) for d in (0,1))
        assert u
        a.append(u)
    assert not list(data)
    return a
decisions=json.loads((base/'results/decisions.json').read_text())
assert len(decisions)==62
nr=ncert=npath=ncorner=used=0;seen=set()
badpaths=[]
for branch,actions in decisions.items():
    for step in actions:
        if step[0]=='grid':
            _,label,digest,vacancy,count=step
            assert label not in seen;seen.add(label)
            t=readbox(digest)
            if label=='1b0':assert bounds(t[1])[1][1]<=F(27,8)
            if label=='1b1':assert bounds(t[1])[1][0]>=F(27,8)
            row={'1':1608,'4':2079,'7':3353,'25':6420}[label.split('b')[0]]
            E,systems=envelope(64,t,row)
            certs=json.loads((base/'certs'/f'{label}.json').read_text())
            assert len(certs)==count
            total=0
            for i,(nc,rows) in enumerate(systems):
                total+=1
                if label=='1' and i==17 or label.startswith('1b') and i!=17:continue
                witness=certs.pop(str(i))
                verify_combination(rows,witness,7*nc)
                used+=len(witness)
                nr+=len(rows);ncert+=1
            assert not certs and total=={1608:64,2079:96,3353:48,6420:81}[row]
            print(label,E,count,'verified',flush=True)
        if step[0]=='path':
            _,_,digest,paths=step
            t=readbox(digest)
            try:check_paths(64,t,[[d,m,sg,len(l),*l,*r] for d,m,sg,l,r in paths])
            except AssertionError as ex:badpaths.append([branch,ex])
            else:npath+=1
        if step[0]=='corner':
            t=readbox(step[1])
            for flip in [False,True]:
                try:view(64,t,flip)
                except AssertionError as ex:print('corner requires additional bounds',flip,ex)
                else:ncorner+=1
print(nr,'rows,',used,'used,',ncert,'certificates,',npath,'paths,',ncorner,'corner frames',badpaths)
assert (nr,used,ncert,npath,ncorner)==(76814,4410,290,58,2)
