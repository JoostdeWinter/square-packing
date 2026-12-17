"""Rebuild the rational 902-square packing from either of the public source files."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent

def run(script,*args):
    subprocess.run([sys.executable,'-u',str(ROOT/script),*map(str,args)],check=True)

def replay(source,destination):
    for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
        os.environ[k]="1"
    with tempfile.TemporaryDirectory() as work:
        path=Path(work)
        run('begin/replay902.py', source, path, '--strict')
        run('finish/finish.py', path/'switch902-5.rect', path/'new.txt')
        data=(path/'new.txt').read_bytes()
        if data != (ROOT.parent/'witnesses/n-0902.txt').read_bytes():
            raise RuntimeError('coordinate mismatch')
        print('PASS    The rational witness is byte-identical.',hashlib.sha256(data).hexdigest())
        if destination:
            with destination.open('xb') as stream:stream.write(data)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path)
    parser.add_argument('destination',nargs='?',type=Path)
    args=parser.parse_args()
    replay(args.source,args.destination)
