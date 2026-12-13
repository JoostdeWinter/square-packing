"""Replay the three sets in order of decreasing cost per assignment."""
import argparse,sys,subprocess,tempfile,time,resource
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
from prepare import prepare
home=here.parent
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--jobs',type=int,choices=range(1,65),default=4)
p.add_argument('--only',choices=['11-cases','37-cases','v3'])
args=p.parse_args()
def cpu():
    u=resource.getrusage(resource.RUSAGE_CHILDREN)
    return u.ru_utime+u.ru_stime
def run(*a):subprocess.run([sys.executable,'-IB',*a],check=True)
if not args.only:
    run(home/'11-cases'/'coverage.py',home/'v3',home/'37-cases')
    run(home/'rows'/'grid_rows.py')
for name in ([args.only] if args.only else ['11-cases','37-cases','v3']):
    with tempfile.TemporaryDirectory() as td:
        start=time.monotonic();c=cpu()
        dest=Path(td)/name
        prepare(home/name,dest)
        print('Checking',name,flush=True)
        run(dest/'verify.py','--jobs',str(args.jobs))
        print('PASS',name,'elapsed seconds %.2f, CPU seconds %.2f'%(time.monotonic()-start,cpu()-c),flush=True)
