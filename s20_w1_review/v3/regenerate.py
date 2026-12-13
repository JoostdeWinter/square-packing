"""Rebuild certificates using the supplied schedule, without reading proof commands."""
import tempfile,subprocess,sys,os
from pathlib import Path
from collections import defaultdict
root=Path(__file__).resolve().parent
inputs=(root/'assignments.txt').read_text().splitlines()
plan=(root/'schedule.txt').read_text().splitlines()
groups=defaultdict(list)
out=['-']*len(inputs)
example='--example' in sys.argv
def select(i):
    if example:return 5055<=i<5068
    if '--added' in sys.argv:return plan[i]!='-' and plan[i].split()[2]!='0'
    return True
if len(plan)!=len(inputs): raise ValueError('schedule length')
for i,line in enumerate(plan):
    if line=='-' or not select(i):continue
    g,r,m=map(int,line.split())
    if g not in (32,40,64,128,240,256) or not 1<=r<=44 or m not in range(4):raise ValueError('schedule')
    groups[g,r,m].append(i)
with tempfile.TemporaryDirectory() as td:
    exe=Path(td)/'producer'
    subprocess.run(['g++','-std=c++17','-O3','-fopenmp',root/'produce.cpp','-o',exe],check=True)
    for (g,r,m),indices in sorted(groups.items()):
        run=subprocess.run([exe,str(g),str(r),str(m)],input=''.join(inputs[i]+'\n' for i in indices),
            text=True,stdout=subprocess.PIPE,check=True,
            env=dict(os.environ,OMP_NUM_THREADS=str(int(sys.argv[1]) if len(sys.argv)>1 else 4)))
        for i,p in zip(indices,run.stdout.splitlines(),strict=True):out[i]=p
for i,(p,q) in enumerate(zip(out,(root/'proofs.txt').read_text().splitlines(),strict=True),1):
    if select(i-1) and p!=q:raise ValueError('first mismatch at row '+str(i))
print('PASS regenerated',sum(map(len,groups.values())),'scheduled records')
