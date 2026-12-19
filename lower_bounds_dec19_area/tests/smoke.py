"""Replay four roots with undefined-behavior checks and exercise an insufficient witness."""
import csv, os, subprocess as sp, sys, tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from fast import inspect
from area import require

def main():
    with (ROOT/'bounds.csv').open() as f:
        rows={int(r['n']):r for r in csv.DictReader(f)}
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'checked'
        sp.run([os.environ.get('CXX','g++'),'-std=c++17','-O2','-UNDEBUG',
                '-fsanitize=undefined','-fno-sanitize-recover=all',
                str(ROOT/'fastsrc/cover.cpp'),'-o',str(exe)],check=True)
        for n,j in [(388,12),(362,11),(628,7),(731,75)]:
            _,_,_,rule,body=inspect(rows[n])
            p=sp.run([str(exe),str(j),'84',str(rule)],input=body,capture_output=True,text=True,check=True)
            lines=p.stdout.splitlines()
            require(lines[-1]==f'END {j} 84' and not p.stderr,'incomplete root or diagnostic')
            log=(ROOT/f'benchmark/fast/{n}.txt').read_text()
            expected=[l for l in log.splitlines() if l.startswith((f'{j} ',f'D {j} '))]
            require(lines[:-1]==expected,'different traversal, check before comparing receipts')
            print(f'PASS UBSan and matching root record at n={n}, root {j}',flush=True)
        data=body.splitlines()[0]+'\n1\n0 0 1 1 0 0 1 1 1 0\n'
        p=sp.run([str(exe),'12','84','0'],input=data,capture_output=True,text=True)
        require(p.returncode==1 and 'END' not in p.stdout and 'Undecided root' in p.stderr,
                'wrong response to a zero-credit input')
        print('PASS rejected a one-cell input with zero mass credit and no allowed deficit.')

if __name__=='__main__':
    main()

