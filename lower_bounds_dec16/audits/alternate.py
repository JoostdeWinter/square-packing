"""Optional second implementations for all 21 integer endpoints."""
import os,sys,subprocess,tempfile,argparse
from pathlib import Path
if not __debug__:raise SystemExit('Enable assertions')
root=Path(__file__).resolve().parents[1]
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sanitize',action='store_true')
    a=parser.parse_args()
    t=sum(os.times()[:4])
    def run(*cmd):
        subprocess.run(cmd,cwd=root,check=True)
    run(sys.executable,'-Bu',root/'audits/axes.py')
    with tempfile.TemporaryDirectory() as d:
        exe=Path(d)/'second'
        checks=['-D_GLIBCXX_ASSERTIONS','-fsanitize=undefined','-fno-sanitize-recover=all'] if a.sanitize else []
        run(os.environ.get('CXX','c++'),'-O3','-std=c++17',*checks,root/'analytical/ten/second.cpp','-o',exe)
        original=root/'analytical/ninetyfour'
        run(exe,original/'lines.txt',original/'selectors.txt',original/'points.txt')
    run(sys.executable,'-Bu',root/'secondary/confirm.py',*(['--sanitize'] if a.sanitize else []))
    print('PASS secondary computations, CPU s',round(sum(os.times()[:4])-t,2))
if __name__=='__main__':main()
