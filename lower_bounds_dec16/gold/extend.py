"""A short extra strip for 28 using the numerical rectangle data of issue 1260."""
from pathlib import Path
from fractions import Fraction as Q
import hashlib, json, sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'ref'))
import replay,extension
import geometry as geo
if not __debug__:raise SystemExit('Use Python with assertions enabled')
FRAME=Q('5.745')
OLD=Q('5.74608')
S=10**9
M=10**14

def load():
    data=(ROOT/'rectangles.txt').read_bytes()
    assert hashlib.sha256(data).hexdigest()=='b4356e88712c71b77677a7bf20fa42c3714c05d900059d95c72734547bac2dc9'
    head,*seeds=data.decode('ascii').splitlines()
    assert int(head)==len(seeds)==3074
    table={}
    L=int(FRAME*S)
    assert L==FRAME*S and OLD==FRAME+Q(108,100000)
    for text in seeds:
        x,y,X,Y,m=map(int,text.split())
        assert 0<=x<X<=L and 0<=y<Y<=L and 0<m<=M
        for a,b in ((x,X),(L-X,L-x)):
            for c,d in ((y,Y),(L-Y,L-y)):
                for box in ((a,c,b,d),(c,a,d,b)):
                    assert table.setdefault(box,m)==m
    assert len(table)==7068 and sum(table.values())==2799997560568080<28*M
    return [(tuple(Q(v,S) for v in box),Q(m,M)) for box,m in table.items()
            if max(box[:2])<=S*(FRAME/2+Q(3,4))]

def check(binary,workers,whole,match):
    rows=load()
    info=json.loads((ROOT/'strip.json').read_text())
    L=Q(info['side'])
    assert info['n']==28 and OLD<L
    roots=info['roots']
    assert [(e,j) for e,j,*_ in roots]==[(e,j) for e in ('x','y') for j in range(84)]
    for e,j,k,d,nodes,leaves,least in roots:
        assert Q(k,10**8)==L-OLD and 1<=d<=8 and nodes>=leaves>0 and least>=geo.M
    if binary:
        if not whole and Path(binary).name in ('batch','packed'):
            import batch
            batch.strips(binary,workers,FRAME,OLD,rows,roots,match)
        else:
            domains=['full'] if whole else ['x','y']
            results=replay.directions(binary,workers,rows,[(e,extension.domain(FRAME,OLD,L,e)) for e in domains],{(e,j):d for e,j,k,d,*_ in roots})
            if match and not whole:
                assert results==[(e,j,d,a,b,c) for e,j,k,d,a,b,c in roots]
    return L
