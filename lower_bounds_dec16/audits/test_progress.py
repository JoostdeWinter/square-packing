"""Simulate an interruption immediately after a real proof, then finish the selection."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

if not __debug__:
    raise SystemExit('Enable assertions.')

ROOT = Path(__file__).resolve().parents[1]
# This process runs the actual checker and stops immediately after the parent
# has durably saved its first success. The verifier files remain unchanged.
stop = """
import verify, progress
save = progress.Progress.passed
def stop_after(self, name):
    save(self, name)
    print('Saved first successful proof', name)
    raise SystemExit(44)
progress.Progress.passed = stop_after
verify.main()
"""

def run(args, env, code=0):
    p = subprocess.run([sys.executable,'-B',*args],cwd=ROOT,env=env,capture_output=True,text=True)
    assert p.returncode==code, (p.returncode,p.stdout,p.stderr)
    return p.stdout+p.stderr

with tempfile.TemporaryDirectory() as work:
    env = dict(os.environ, LOCALAPPDATA=work)
    flags=['--fast','--replay','best','--case','628','680','733','--resume']
    out=run(['-c',stop,*flags],env,44)
    [path]=list(Path(work).rglob('*.json'))
    data=path.read_bytes()
    record=json.loads(data)
    [identifier]=record['body']['done']
    assert identifier.startswith('chord/') and 'Saved first successful proof '+identifier in out
    print('PASS interrupted after one real proof',identifier)
    # Changing the list while retaining the original digest must be rejected.
    record['body']['done']=[]
    path.write_text(json.dumps(record))
    assert 'Cannot read saved progress' in run(['verify.py',*flags],env,1)
    print('PASS damaged local progress rejected')
    path.write_bytes(data)
    out=run(['verify.py','--fast','--replay','best','--case','628','--resume'],env)
    assert 'Finished 1 checks now and 0 in earlier' in out and path.read_bytes()==data
    print('PASS different selection isolated')
    out=run(['verify.py',*flags,'--jobs','2'],env)
    assert 'Finished 2 checks now and 1 in earlier' in out and 'PASS 3 shared certificates' in out
    assert 'PASS '+identifier+' rows' not in out
    assert not list(Path(work).rglob('*.json'))
    print('PASS two remaining proofs completed, saved work reused once and journal removed')
