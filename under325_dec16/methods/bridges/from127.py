"""Regenerate the 127-square seed, starting from the bundled geometric replay."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess, sys, os, shutil
HERE=Path(__file__).resolve().parent
REPLAY=HERE.parent.parent/'replay'
env=os.environ.copy()
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    env[v]='1'
env.pop('PYTHONPATH',None)
def call(work,*args):
    subprocess.run([sys.executable,'-B',*args],cwd=work,env=env,check=True)

with TemporaryDirectory() as tmp:
    work=Path(tmp)
    (work/'data').mkdir()
    shutil.copyfile(REPLAY/'data'/'base.csv',work/'data'/'base.csv')
    call(work,HERE.parent/'127'/'replay.py',work/'trial.txt')
    call(work,REPLAY/'engine'/'curve.py',work/'trial.txt',work/'stage')
    first=work/'stage'/'127.txt'
    call(work,HERE/'contact127.py',first)
    aligned=work/'aligned127.txt'
    if aligned.read_bytes().replace(b'\r\n',b'\n')!=(REPLAY/'seeds'/'127.txt').read_bytes():
        raise ArithmeticError('Numerical trajectory differs. See the packaged seed and exact certificate.')
    print('Recovered the 127-square refinement seed byte for byte.')
