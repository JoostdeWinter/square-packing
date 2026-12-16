"""Audit unchanged inputs, the recorded replay, and the division of proofs. No geometry."""
from collections import Counter
import hashlib
from pathlib import Path
import re
import sys
if not __debug__:
    raise SystemExit('Enable assertions.')
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
sys.dont_write_bytecode = True
import plan

def unchanged():
    source = ROOT/'accelerated/original.sha256'
    assert hashlib.sha256(source.read_bytes()).hexdigest() == 'a766629d04043afe4205276037ccbda2d0b81441a34e8fca95a52746009e1e71'
    changed = []
    entries=source.read_text().splitlines()
    for entry in entries:
        digest, name = entry.split('  ',1)
        if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=digest:
            changed.append(name)
    assert len(entries)==2631
    assert set(changed)=={'README.md','VERIFICATION.md','index.html','verify.py',
                          'frontier/strong/local.py','frontier/periodic/local.py',
                          'frontier/periodic/supplement.py','frontier/polish/checked.py',
                          'frontier/strict/checked.py'},changed
    print('PASS',len(entries)-len(changed),'unchanged original files including all ledgers and witnesses')

def timing(table):
    rows, costs=plan.inputs(table)
    label='accelerated' if table=='best' else 'accelerated-standalone'
    per_id=Counter(row['proof'] for row in rows)
    data=plan.read(ROOT/'timings'/(label+'.csv'))
    old=plan.read(ROOT/'timings'/(table+'.csv'))
    assert {r['proof']:r['rows'] for r in data}=={r['proof']:r['rows'] for r in old}
    log=(ROOT/'timings'/(label+'.log')).read_text().splitlines()
    assert len(log)==len(data)+3
    assert log[0]=='Accelerated verification from scratch. Historical traversal counters may differ.'
    assert log[1]==f'{table} counts 817 n below 325 219 exact 21'
    for i,rec in enumerate(data,2):
        name=rec['proof']
        assert per_id[name]==int(rec['rows'])
        assert float(rec['wall_s'])>=0
        assert log[i]==f"PASS {name} rows {rec['rows']} CPU {rec['cpu_s']} s"
    end=re.fullmatch(rf'PASS {len(data)} shared certificates CPU ([0-9.]+) s wall ([0-9.]+) s',log[-1])
    assert end and float(end[1])>=sum(costs.values())/100-1.6
    assert sum(per_id.values())==817 and len(per_id)==len(set(r['proof'] for r in old if int(r['rows'])))
    assert sum(r['relation']=='=' for r in rows)==21
    print('PASS recorded',table,'run covers 817 rows and',len(data),'checks')
    for count in (1,2,4,8,16,32):
        parts=plan.divide(rows,costs,count)
        assert all(parts) and len(parts)==count
    for seconds in (120,300,550,900,1800,10000):
        selected=plan.budget(rows,costs,seconds)
        amount=plan.weight(plan.needed(selected),costs)
        assert amount<=100*seconds and sum(r['relation']=='=' for r in selected)==21
    assert len(selected)==817
    print('PASS six ways of dividing the proofs and six CPU budgets')

if __name__=='__main__':
    unchanged()
    timing('best')
    timing('standalone')
    expected=[{k:str(v) for k,v in r.items()} for r in plan.assignments()]
    assert expected==plan.read(ROOT/'review-parts.csv')
    print('PASS 817 assignments to 32 strongest and 16 standalone parts')
    for file in ('check.cpp','spatial.h','group.h','mesh.py'):
        digest=hashlib.sha256((ROOT/'accelerated'/file).read_bytes()).hexdigest()
        assert digest+'  '+file in (ROOT/'audit-logs/mesh-sources.sha256').read_text().splitlines()
    print('PASS accelerated sources match mesh test build')
    quick=plan.read(ROOT/'timings/quick.csv')
    prior=plan.read(ROOT/'timings/fast.csv')
    log=(ROOT/'timings/quick.log').read_text().splitlines()
    assert len(quick)==len(prior)==230
    assert {r['proof']:r['rows'] for r in quick}=={r['proof']:r['rows'] for r in prior}
    assert log[0]=='economy counts 817 n below 325 219 exact 21'
    for i,rec in enumerate(quick,1):
        assert log[i]==f"PASS {rec['proof']} rows {rec['rows']} CPU {rec['cpu_s']} s"
    assert log[-2].startswith('PASS 230 shared certificates CPU ') and log[-1].startswith('Uses prior T-403')
    print('PASS recorded conditional economy run covers 817 rows and 230 checks')
    print('Audit only. Run verify.py --replay best --fast for the geometry.')
