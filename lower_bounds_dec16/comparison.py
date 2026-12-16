"""Rebuild or check the 1,000-row crosswalk and the exact-value extract."""
from pathlib import Path
import csv,sys,io,math
from fractions import Fraction as Q
from collections import Counter
if not __debug__:raise SystemExit('Enable assertions')
root=Path(__file__).resolve().parent
def read(p):
    with (root/p).open(newline='') as f:
        rows=list(csv.DictReader(f))
        ns=[int(r['n']) for r in rows]
        assert ns==sorted(set(ns))
        return dict(zip(ns,rows))
def check(name,rows):
    f=io.StringIO()
    w=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
    w.writeheader();w.writerows(rows)
    content=f.getvalue().encode('utf-8')
    path=root/name
    if '--write' in sys.argv:path.write_bytes(content)
    assert path.read_bytes()==content,name
    print('PASS',name,len(rows),'rows')
def main():
    base=read('frontier/baseline/baseline.csv')
    assert list(base)==list(range(1,1001))
    ns={n for n,b in base.items() if b['status']=='open'}
    assert len(ns)==817 and sum(n<325 for n in ns)==219
    files=['best','standalone','economy']
    tables={t:read(t+'.csv') for t in files}
    assert all(set(table)==ns for table in tables.values())
    output=[]; exact=[]
    for n,b in base.items():
        row=dict(n=n,baseline_status=b['status'],comparison=b['lower'],comparison_source=b['source'])
        row['result']='excluded'
        if n in ns:
            z=tables['best'][n]
            row['result']={'=':'exact','>':'strict','>=':'weak'}[z['relation']]
            if row['result']=='exact':
                k=math.isqrt(n+6)
                assert k*k==n+6 and 10<=k<=31 and k!=14 and Q(z['side'])==k
                assert z['source']==str(n) and z['border']=='0'
                exact.append(dict(n=n,k=k,comparison=b['lower'],gain=z['gain'],proof=z['proof']))
        for t in files:
            r=tables[t].get(n,{})
            if r:
                assert r['comparison']==b['lower']
                assert Q(r['side'])-Q(b['lower'])==Q(r['gain'])>0
                assert Q(r['side'])<=Q(tables['best'][n]['side'])
                assert (r['relation']=='=')==(row['result']=='exact')
            for key in ('relation','side','gain','proof','source','border'):
                row[t+'_'+key]=r.get(key,'')
        output.append(row)
    assert len(exact)==21
    print(Counter(r['result'] for r in output))
    check('comparison.csv',output)
    check('exact.csv',exact)
if __name__=='__main__':main()
