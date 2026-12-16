"""Small non-geometry controls for continue_best.py in a pair of disposable copies."""
import argparse
from contextlib import contextmanager, redirect_stdout, redirect_stderr
import io
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from unittest.mock import patch

@contextmanager
def change(path, *, missing=False):
    data = path.read_bytes()
    try:
        if missing:
            path.unlink()
        else:
            path.write_bytes(data+b'\n')
        yield
    finally:
        path.write_bytes(data)

def controls(new, original):
    sys.path.insert(0,str(new))
    import continue_best as cb
    def run(label, *args, folder=original, status=2, marker='', launch=False):
        cmd = ['continue_best.py',str(folder),*args]
        record = io.StringIO()
        with patch.object(sys, 'argv', cmd), redirect_stdout(record), redirect_stderr(record), \
             patch.object(subprocess,'run',return_value=subprocess.CompletedProcess([],1)) as stub:
            try:
                code = cb.main()
            except SystemExit as error:
                code = error.code
        assert code==status and marker in record.getvalue(), (label,code,record.getvalue())
        if launch:
            stub.assert_called_once_with([sys.executable,'-B',new/'verify.py','--replay','best','--fast',
                                      '--after-standalone','--jobs','3'], cwd=new)
        else:
            stub.assert_not_called()
        print('PASS',label,flush=True)
    flag='--standalone-passed'
    run('unfiltered file and overlap check','--check-only',status=0,marker='66 matching rows')
    run('missing acknowledgement')
    run('abbreviated acknowledgement','--standalone')
    run('conflicting options',flag,'--check-only')
    run('reject filtering',flag,'--case','94')
    run('reject zero workers',flag,'--jobs','0')
    run('reject new folder as original',flag,folder=new,marker='original extraction')
    with change(original/'SHA256SUMS'):
        run('modified original manifest',flag,marker='original extraction')
    with change(original/'smallhigh/newgrids/269.txt'):
        run('modified shared witness',flag,marker='differs at smallhigh/newgrids/269.txt')
    with change(original/'verify.py'):
        run('modified final manifest entry',flag,marker='differs at verify.py')
    with change(original/'README.md',missing=True):
        run('missing archived documentation',flag,marker='README.md')
    with change(new/'accelerated/original.sha256'):
        run('modified embedded manifest',flag,marker='reference manifest is damaged')
    with change(new/'best.csv'):
        run('modified current ledger',flag,marker='proof data at best.csv')
    run('command construction and failure propagation',flag,'--jobs','3',status=1,marker='STOP',launch=True)
    print('All checks used disposable copies. The proof subprocess was stubbed and no geometry replayed.')

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('original',type=Path)
    parser.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[1])
    args=parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        new=Path(work)/'new copy'
        old=Path(work)/'old copy'
        new.mkdir()
        for line in (args.root/'SHA256SUMS').read_text(encoding='ascii').splitlines()+['  SHA256SUMS','  continue_best.py']:
            name=line.split('  ',1)[1]
            (new/name).parent.mkdir(exist_ok=True,parents=True)
            shutil.copyfile(args.root/name,new/name)
        old.mkdir()
        for line in (args.root/'accelerated/original.sha256').read_text(encoding='ascii').splitlines()+['  SHA256SUMS']:
            name=line.split('  ',1)[1]
            (old/name).parent.mkdir(exist_ok=True,parents=True)
            shutil.copyfile(args.original/name,old/name)
        controls(new,old)

if __name__=='__main__':
    main()
