"""Audit proof IDs, row counts, timings and successful log summaries. No geometry."""
import csv, re, sys, math
from pathlib import Path
from collections import Counter
if not __debug__:raise SystemExit('Enable assertions')
root=Path(__file__).resolve().parents[1]
def read(path):
    with path.open(newline='') as f:return list(csv.DictReader(f))
files={'best':'best','standalone':'standalone','fast':'economy','ab':'economy',
       'exact':'economy','large':'economy','stock':'best','shortlist':'best'}
for stem,table in [('recheck','standalone'),('whole-economy','economy')]:
    if (root/'timings'/(stem+'.csv')).exists():files[stem]=table
for name,table in files.items():
    data=read(root/(table+'.csv'))
    if name=='shortlist':
        sys.path.insert(0,str(root))
        import shortlist
        data,cost,jobs=shortlist.choose(550)
        assert cost==54976 and jobs==43 and len(data)==427
    if name=='large':data=[r for r in data if int(r['n'])>=325]
    if name=='exact':data=[r for r in data if r['relation']=='=']
    if name=='stock':data=[r for r in data if int(r['n']) in {19,75,94,115,138,325,326,355,1000}]
    expected=Counter(r['proof'] for r in data)
    if 'core' in expected:expected.setdefault('refit',0)
    if 'refit' in expected:expected.setdefault('fractional',0)
    if 'fractional' in expected:expected.setdefault('exact12-31',0)
    base=root/'timings'/name
    timing=read(base.with_suffix('.csv'))
    log=base.with_suffix('.log').read_text().splitlines()
    if name=='shortlist':
        assert log[0]=='427 strongest rows including all 21 exact, 17 below 325, 43 jobs'
        assert log[1].startswith('549.76 recorded CPU seconds')
        assert log[2].split()==['Counts']+[r['n'] for r in data]
        log=log[3:]
    assert len(timing)==len(expected) and set(r['proof'] for r in timing)==set(expected)
    assert sum(int(r['rows']) for r in timing)==len(data)
    assert log[0]==f"{table} counts {len(data)} n below 325 {sum(int(r['n'])<325 for r in data)} exact {sum(r['relation']=='=' for r in data)}"
    assert len(log)==len(timing)+2+int(name in ('fast','ab'))
    for i,r in enumerate(timing,1):
        p=r['proof']
        assert int(r['rows'])==expected[p]
        assert log[i]==f"PASS {p} rows {r['rows']} CPU {r['cpu_s']} s"
        assert all(math.isfinite(float(r[c])) and float(r[c])>=0 for c in ('cpu_s','wall_s'))
    m=re.fullmatch(r'PASS (\d+) shared certificates CPU ([0-9.]+) s wall ([0-9.]+) s',log[1+len(timing)])
    assert m and int(m[1])==len(expected)
    assert float(m[2])>=sum(float(r['cpu_s'])-.0051 for r in timing)
    if name in ('fast','ab'):assert log[-1].startswith('Uses prior T-403')
    print('PASS',name,len(data),'entries',len(expected),'jobs',m[2],'CPU seconds')
