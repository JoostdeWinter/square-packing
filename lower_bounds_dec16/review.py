"""Small review targets. Defaults always recheck all necessary geometry."""
import sys,csv,argparse,subprocess
from pathlib import Path
if not __debug__:raise SystemExit("Enable assertions")
root=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("target",choices=["exact","large","small","sample"])
parser.add_argument("--jobs",type=int,default=1)
parser.add_argument("--timing",type=Path)
parser.add_argument("--stock",action="store_true")
a=parser.parse_args()
assert a.jobs>0
mode=dict(exact='economy',large='economy',small='standalone',sample='best')[a.target]
with (root/(mode+'.csv')).open() as f:
    data=list(csv.DictReader(f))
samples={19,75,94,115,138,325,326,355,1000}
def want(r):
    n=int(r['n'])
    if a.target=='exact':return r['relation']=='='
    if a.target=='large':return n>=325
    if a.target=='small':return n<325
    return n in samples
counts=[r['n'] for r in data if want(r)]
assert len(counts)==dict(exact=21,large=598,small=219,sample=len(samples))[a.target]
flags=['--replay',mode,'--whole','--match','--jobs',str(a.jobs),'--case',*counts]
if a.stock:flags+=['--stock']
if a.timing:flags+=['--timing',str(a.timing.resolve())]
subprocess.run([sys.executable,'-Bu',root/'verify.py',*flags],cwd=root,check=True)
