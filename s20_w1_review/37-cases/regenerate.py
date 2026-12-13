"""Generate certificate strings from the assignments and search plan."""
from pathlib import Path
import argparse,subprocess,tempfile,os,csv
home=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--jobs',type=int,choices=range(1,65),default=4)
parser.add_argument('--rows',type=int,nargs='+')
args=parser.parse_args()
table=list(csv.DictReader((home/'cases.csv').open()))
plan=(home/'plan.txt').read_text().splitlines()
rows=(home/'assignments.txt').read_text().splitlines()
if len(plan)!=len(rows) or len(rows)!=37:raise ValueError('input size')
ids=[i for i,r in enumerate(table) if not args.rows or int(r['original_row']) in args.rows]
if args.rows and len(ids)!=len(set(args.rows)):raise ValueError('unknown row')
inp=''.join(plan[i]+' '+rows[i]+'\n' for i in ids)
with tempfile.TemporaryDirectory() as tmp:
    exe=Path(tmp)/'produce'
    subprocess.run(['g++','-std=c++17','-O3','-fopenmp',home/'produce.cpp','-o',exe],check=True)
    got=subprocess.run([exe],input=inp,text=True,stdout=subprocess.PIPE,check=True,
        env=dict(os.environ,OMP_NUM_THREADS=str(args.jobs))).stdout.splitlines()
ref=(home/'proofs.txt').read_text().splitlines()
for i,line in zip(ids,got,strict=True):
    if line!=ref[i]:raise ValueError('regeneration mismatch on '+table[i]['original_row'])
print('PASS regenerated',sum(p!='-' for p in got),'certificates. Skipped',got.count('-'),'open cases.')
