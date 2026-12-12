"""Time the quick analytic check against an extracted original proof."""
from argparse import ArgumentParser
from pathlib import Path
import statistics, time, subprocess, sys, platform, hashlib

root=Path(__file__).resolve().parent
def digest(p):
    return hashlib.sha256(p.read_bytes()).digest()

def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('original',type=Path,help='directory containing the original quick.py')
    parser.add_argument('--runs',type=int,default=3)
    parser.add_argument('--jobs',type=int,default=5)
    a=parser.parse_args()
    base=a.original.resolve()
    if a.runs<1 or a.jobs<1 or base==root:parser.error('check directories and positive counts')
    for folder in ('certs','enclosures'):
        for p in (root/folder).iterdir():
            if p.is_file() and digest(p)!=digest(base/folder/p.name):raise ValueError(p)
    if digest(root/'results/decisions.json')!=digest(base/'results/decisions.json'):
        raise ValueError('Different terminal records')
    print(platform.machine(),platform.python_version(),a.jobs,'workers')
    modes={'original':[base/'quick.py'],'single':[root/'quick.py','--jobs','1'],
           'parallel':[root/'quick.py','--jobs',str(a.jobs)]}
    times={k:[] for k in modes}
    for i in range(a.runs):
        names=list(modes)
        j=i%len(names)
        for k in names[j:]+names[:j]:
            t=time.perf_counter()
            subprocess.run([sys.executable,'-B',*modes[k]],check=True,stdout=subprocess.DEVNULL)
            elapsed=time.perf_counter()-t
            print(k,round(elapsed,4),'s',flush=True)
            times[k].append(elapsed)
    orig=statistics.median(times['original'])
    for k,v in times.items():
        med=statistics.median(v)
        print(k,'median',round(med,4),'s',round(orig/med,2),'x')
if __name__=='__main__':main()
