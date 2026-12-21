"""Recheck three cases with every ray and undefined behavior checks."""
from pathlib import Path
import sys
import tempfile
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify import ROOT, demand, build, evaluate
from cover import check_geometry

def main():
    check_geometry()
    tests=[(0,1,2),(0,11,15),(11,13,20)]
    with tempfile.TemporaryDirectory() as work:
        exe=Path(work)/'audit'
        build(ROOT/'exclude.cpp',exe,sanitizer=True,all_rays=True)
        for t in tests:
            [(u,s,n,d)]=evaluate(exe,[t])
            print(*u,s,n,d,flush=True)
            demand(s=='EMPTY' and n%2==1 and 2*d+1<=n, "audit failure")
    print("Three diagnostic cases passed. Use verify.py for the full check.")

if __name__=="__main__":
    main()
