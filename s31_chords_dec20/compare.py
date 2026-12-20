"""Read-only comparison of another complete Chords run."""
import csv,json,sys
from pathlib import Path
if len(sys.argv)!=2:
    raise SystemExit('Pass the run directory containing classes.csv and summary.json')
folder=Path(sys.argv[1])
def read(p):
    with (p/'classes.csv').open() as f:
        rows=list(csv.DictReader(f))
    if len(rows)!=273 or [int(r['class_id']) for r in rows]!=list(range(273)):
        raise ValueError('Missing or duplicated case')
    if any(r['status']!='PASS' or int(r['failed']) or int(r['stalled']) for r in rows):
        raise ValueError('Unfinished case')
    s=json.loads((p/'summary.json').read_text())
    if s['scope']!='FULL' or s['classes']!=273:
        raise ValueError('Incomplete summary')
    return [{k:v for k,v in r.items() if k not in ('search_seconds','root_seconds','peak_kib')} for r in rows],s
a,x=read(Path(__file__).resolve().parent/'evidence'/'reference')
b,y=read(folder)
bad=[i for i in range(273) if a[i]!=b[i]]
print('Recorded run',y['overall'])
print('Matching source manifest',x['source']==y['source'])
print('Matching input digests',x['input_sha256']==y['input_sha256'])
print('Cases with different non-resource fields',bad)
if bad or x['source']!=y['source'] or x['input_sha256']!=y['input_sha256']:
    raise SystemExit(1)
print('All 273 case records match, ignoring timing and memory.')
