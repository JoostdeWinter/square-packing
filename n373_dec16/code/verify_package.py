"""Offline integer checks of every packing, three formats, hashes and comparison arithmetic."""
import csv,hashlib,json,sys
from fractions import Fraction as F
from pathlib import Path
from verify import verify
from verify_vertices import verify as second
ROOT=Path(__file__).resolve().parents[1]
if not __debug__:raise SystemExit('Enable assertions to check this package.')
def verify_case(row):
    n=int(row['n'])
    pin=ROOT/'exact'/f'n{n}.pin'
    assert hashlib.sha256(pin.read_bytes()).hexdigest()==row['pin_sha256']
    N,S,count=verify(pin)
    assert (N,count)==second(pin)==(n,n*(n-1)//2)
    assert S==F(row['exact_fraction'])==F(row['certified_side'])
    w=json.loads((ROOT/'SquareMath'/f'n{n}.yaml').read_bytes())['witness']
    assert n==w['n']==len(w['squares']) and S==F(w['side'])
    assert w['representation']=='center-basis' and w['scalar']['kind']=='rational'
    assert w['square_size']=='1' and w['certificate']['pairs_tested']==count
    tx=(ROOT/'coordinates'/f'n{n:04d}.txt').read_text().splitlines()
    assert tx[0].split()==[str(n),str(S)] and len(tx)==n+1
    parts=pin.read_text().splitlines()
    d=int(parts[0].split()[2])
    for j,(r,line) in enumerate(zip(w['squares'],parts[1:]),1):
        x,y,t=map(int,line.split())
        a=d*d+t*t
        center=list(map(str,[F(x,d),F(y,d)]))
        basis=list(map(str,[F(d*d-t*t,a),F(2*d*t,a)]))
        assert w['squares'][j-1]['id']==j and r['center']==center and r['basis']==basis
        assert tx[j].split()==center+basis
    for name in ['SquareMath','kaggle_full','prior','public_fit','before_polish']:
        value=row[name]
        diff=row['gain_vs_'+name]
        if not value:
            assert not diff
        else:
            assert abs(F(value)-S-F(diff))<F(1,10**95),(n,name)
    assert S<F(row['SquareMath'])
    if row['prior']:assert S<=F(row['prior'])
    if row['before_polish']:assert S<=F(row['before_polish'])
    if row['category']=='New count':
        assert not row['prior'] or F(row['prior'])>=F(row['SquareMath'])
        assert F(row['public_fit'])-S>F('1e-12')
    if row['category']=='Refinement':
        assert S<F(row['prior'])<F(row['SquareMath'])
    assert (row['ahead_of_Kaggle']=='yes')==bool(row['kaggle_full'] and S<F(row['kaggle_full']))
    return n,count
if __name__=='__main__':
    manifest=ROOT/'SHA256SUMS'
    if manifest.exists():
        for line in manifest.read_text().splitlines():
            h,path=line.split('  ',1)
            assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==h,path
    rows=list(csv.DictReader((ROOT/'benchmarks.csv').open()))
    ns={int(r['n']) for r in rows}
    assert len(ns)==len(rows)
    for name,ext in [('exact','pin'),('SquareMath','yaml'),('coordinates','txt')]:
        assert {int(p.stem[1:]) for p in (ROOT/name).glob('n*.'+ext)}==ns
    total=0
    for r in rows:
        n,pairs=verify_case(r)
        total+=pairs
        print('PASS',n,pairs,'pairs by each test')
    print('PASS',len(ns),'packings and',total,'pairs per method. Coordinates and comparisons agree.')
