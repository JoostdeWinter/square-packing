"""Replay the listed certificates for the suggested mask pair, without deriving the list."""
import os,subprocess,sys,hashlib,tempfile
from pathlib import Path
w=Path(__file__).resolve().parent/'v3'
if hashlib.sha256((w/'assignments.txt').read_bytes()).hexdigest()!='8880b7655d9bcb84940789d47edba7ba2e21d61df5d4716810f390734fb117a2':
    raise ValueError('assignments changed')
data=(w/'assignments.txt').read_text().splitlines()
proof=(w/'proofs.txt').read_text().splitlines()
ids=[i for i,a in enumerate(data) if a.split()[0]=='2097119_3145725']
if ids!=list(range(5055,5068)):raise ValueError('mask pair')
print('Rows 5056–5068, mask pair 2097119_3145725',flush=True)
subprocess.run([sys.executable,'-IB',w/'covers.py'],check=True)
with tempfile.TemporaryDirectory() as t:
    exe=Path(t)/'check'
    subprocess.run(['g++','-std=c++17','-O3','-fopenmp',w/'check.cpp','-o',exe],check=True)
    subprocess.run([exe],input=''.join(data[i]+' '+proof[i]+'\n' for i in ids),text=True,
                   env=dict(os.environ,OMP_NUM_THREADS='2'),check=True)
print('This pilot checks the 13 listed assignments only. It does not derive the list or compare original branches.')
