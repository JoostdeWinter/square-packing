"""Reconstruct every conditional strip tree from the economy table twice, then replay."""
import os,subprocess,csv,sys
from pathlib import Path
if not __debug__: raise SystemExit('Enable assertions')
root=Path(__file__).resolve().parents[1]
with (root/'economy.csv').open() as f:
    rows=[r for r in csv.DictReader(f) if r['proof'].split('/')[0] in ('tinystrip','strip','gold28')]
jobs=len(set(r['proof'] for r in rows))
print('Verifying',jobs,'strip witnesses and',168*jobs,'trees',flush=True)
subprocess.run([sys.executable,'-Bu',root/'verify.py','--replay','economy','--compact','--match',
                '--case',*(r['n'] for r in rows),'--jobs',sys.argv[1] if len(sys.argv)>1 else '1'],
                cwd=root,env=dict(os.environ,CHECK_STRIP_INPUT='1'),check=True)
print('PASS all strip trees and replay statistics')
