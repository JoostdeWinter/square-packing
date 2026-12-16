"""Cross-check all 20 new integer endpoints with a second implementation."""
import argparse, csv, os, re, subprocess, sys, tempfile
from pathlib import Path
if not __debug__:
    raise SystemExit('Run with assertions enabled')
HERE = Path(__file__).resolve().parent
BASE = HERE.parent
FAMILY = BASE/'analytical/eighteen'
sys.path.insert(0,str(FAMILY))
import verify as family


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sanitize',action='store_true')
    args=parser.parse_args()
    for folder in (BASE/'eleven', FAMILY):
        subprocess.run([sys.executable,'-B',folder/'verify.py','--quick'],check=True)
    A=family.decode()
    with tempfile.TemporaryDirectory() as d:
        tmp=Path(d)
        for k in (12,13,15):
            table=family.seam12(A) if k==12 else family.make(A,k)
            (tmp/str(k)).write_text(''.join(' '.join(map(str,row))+'\n' for row in table))
        flags=['-std=c++17','-O3']
        if args.sanitize:
            flags+=['-fsanitize=undefined','-fno-sanitize-recover=all']
        subprocess.run([os.environ.get('CXX','c++'),*flags,HERE/'all.cpp','-o',tmp/'second'],check=True)
        proc=subprocess.run([tmp/'second',tmp/'15',tmp/'13',tmp/'12',BASE/'eleven/lines.txt'],
                            stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
        if proc.returncode:
            print(proc.stderr,file=sys.stderr)
            proc.check_returncode()
        print(proc.stdout,end='')
        got=re.findall(r'PASS board (\d+) roots (\d+)',proc.stdout)
        assert got==[('11','15000'),('12','7056'),('13','2106'),('15','29400')]
    print('PASS all four geometry domains')


if __name__=='__main__':
    main()
