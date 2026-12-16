"""Full-board coverage of the n <= 100 packet, using the #1246 integer checker."""
import argparse, csv, gzip, hashlib, json, os, sys, tempfile
from collections import defaultdict
from pathlib import Path
from fractions import Fraction as F

ROOT=Path(__file__).resolve().parent
DEFAULT_REF=next((p/"ref" for p in (ROOT.parent,ROOT.parent.parent) if (p/"ref"/"catalog.csv").is_file()),ROOT.parent/"ref")
REF=Path(os.environ.get("SMALL_REF",os.environ.get("DW1246_ROOT",str(DEFAULT_REF)))).resolve()
sys.path.insert(0,str(REF))
import replay, extension, gridverify, geometry as geo
if not __debug__:raise SystemExit("Use Python without -O")

def load(path):
    if path.suffix=='.txt':
        return gridverify.load(path)
    obj=json.loads(gzip.decompress(path.read_bytes()))
    n=obj['n']; frame=F(obj['L'])
    assert type(n) is int and 0<n<=100 and 0<frame<=11
    assert not obj['points']
    total=F()
    cells=defaultdict(F)
    for r in obj['rectangles']:
        x,y,X,Y=map(F,r['rectangle']);m=F(r['mass'])
        assert 0<=x<X<=frame and 0<=y<Y<=frame and m>0
        total+=m
        for a,b,A,B in ((x,y,X,Y),(y,x,Y,X)):
            for u,U in ((a,A),(frame-A,frame-a)):
                for v,V in ((b,B),(frame-B,frame-b)):
                    cells[u,v,U,V]+=m/8
    assert 0<total<n and sum(cells.values())==total
    rows=[(b,m) for b,m in cells.items() if max(b[:2])<=frame/2+F(3,4)]
    return n,frame,total,rows

def box(frame,side):
    assert 0<frame<=11 and 1<side<=11
    return extension.domain(frame,F(1),side,'full')

def check(n,exe,workers,tag=None):
    tag=str(n) if tag is None else tag
    assert tag in (str(n),str(n)+"-new")
    proof=json.loads((ROOT/'proofs'/f'{tag}.json').read_text())
    path=ROOT/'witness'/proof['witness']
    assert hashlib.sha256(path.read_bytes()).hexdigest()==proof['sha256']
    count,frame,total,rows=load(path)
    side=F(proof['side'])
    assert n==count==proof['n'] and frame==F(proof['frame']) and total==F(proof['mass'])
    assert 0<total<n and side>F(proof['prior'])
    cats=[r for r in csv.DictReader((REF/'catalog.csv').read_text().splitlines()) if r['best']=='1' and int(r['n'])==n]
    assert len(cats)==1
    prior=F('5.74608') if n==28 else F(cats[0]['side'])
    assert prior==F(proof['prior']) and side-prior==F(proof['gain'])
    logs=proof['roots']
    assert len(logs)==84 and [r[0] for r in logs]==list(range(84))
    assert sum(r[2] for r in logs)==proof['nodes']
    for j,d,num,leaves,least in logs:
        assert 1<=d<=8 and num>=leaves>0 and least>=geo.M
    print('AUDIT',n,'L',proof['side'],'deficit',float(n-total),flush=True)
    if exe:
        receipt=replay.directions(exe,workers,rows,[('full',box(frame,side))],{('full',r[0]):r[1] for r in logs})
        assert len(receipt)==84 and [r[1] for r in receipt]==list(range(84))
        assert all(r[5]>=geo.M for r in receipt)
        print('PASS',n,'L',proof['side'],'nodes',sum(r[3] for r in receipt),'least',min(r[5] for r in receipt),'receipt_match',logs==[list(r[1:]) for r in receipt],flush=True)

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('n',type=int,nargs='*')
    a.add_argument('--audit-only',action='store_true',help='check arithmetic and recorded receipts only')
    a.add_argument('--workers',type=int,default=1)
    a.add_argument('--sanitize',action='store_true')
    o=a.parse_args()
    with tempfile.TemporaryDirectory() as d:
        exe=None if o.audit_only else replay.build(Path(d),sanitize=o.sanitize)
        counts=o.n or sorted(int(p.stem) for p in (ROOT/'proofs').glob('*.json') if p.stem.isdigit())
        assert counts and o.workers>=1
        for n in counts:check(n,exe,o.workers)
