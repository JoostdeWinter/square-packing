"""Integrity, handover and the four grid systems from the supplied extrema."""
from pathlib import Path
import hashlib,json,subprocess,sys
home=Path(__file__).resolve().parent
def check(ok,reason):
    if not ok: raise ValueError(reason)
def run(*a):
    subprocess.run([sys.executable,'-IB',*a],check=True)
for d in ['v3','37-cases','11-cases']:
    root=home/d
    lines=(root/'SHA256SUMS').read_text().splitlines()
    for line in lines:
        digest,name=line.split('  ',1)
        check(hashlib.sha256((root/name).read_bytes()).hexdigest()==digest,name)
    print('PASS',d,len(lines),'file digests',flush=True)
expected=json.loads((home/'fast'/'expected.json').read_text())
for label in ['1608','2079','3353','6420']:
    check(hashlib.sha256((home/'rows'/'data'/(label+'.txt')).read_bytes()).hexdigest()==expected[label],label)
run(home/'11-cases'/'coverage.py',home/'v3',home/'37-cases')
run(home/'rows'/'grid_rows.py')
print('PASS quick checks. Geometric replay and exhaustive enumeration are separate.')
