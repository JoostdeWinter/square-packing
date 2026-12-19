"""Negative controls and selected real roots for the v2 replay on GCC/Linux."""
import csv,os,subprocess,sys,tempfile
from pathlib import Path
from unittest.mock import patch
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import replay
from area import M,require


def reject(data):
    with patch.object(Path,'read_text',return_value=data):
        try:
            replay.budget(731,730)
        except ValueError:
            return
        raise RuntimeError('invalid schedule accepted')


def main():
    reject(f'{M//2} 0\n')
    reject('0 1\n1 2 4\n')
    reject('0 2\n2 2 4\n2 2 4\n')
    reject('0 1\n1 1 -100\n')
    reject('0 2\n2 3 400\n3 2 401\n')
    print('PASS rejected unaffordable, incomplete, duplicate, negative and asymmetric schedules.',flush=True)
    with (ROOT/'bounds.csv').open() as f:
        rows={int(r['n']):r for r in csv.DictReader(f)}
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'checked'
        subprocess.run([os.environ.get('CXX','g++'),'-std=c++17','-O2','-UNDEBUG',
                        '-fsanitize=undefined','-fno-sanitize-recover=all',
                        str(ROOT/'v2src/cover.cpp'),'-o',str(exe)],check=True)
        for n,j in [(388,3),(362,11),(426,35),(628,7),(731,75)]:
            _,_,_,_,body=replay.inspect(rows[n])
            p=subprocess.run([str(exe),str(j),'84'],input=body,capture_output=True,text=True,check=True)
            out=replay.read_log(p.stdout,84,j,0)
            require(not p.stderr and out[j][0][2]>=M,'incomplete root or diagnostic')
            log=(ROOT/f'measurements/roots/{n}.txt').read_text()
            expected=replay.read_log(log,1,0,0)
            require(out[j]==expected[j],'traversal differs from archived GCC run')
            print(f'PASS UBSan and matching record at n={n}, root {j}',flush=True)
        data=body.splitlines()[0]+'\n1\n0 0 1 1 0 0 1 1 1 0\n0 0\n'
        p=subprocess.run([str(exe),'12','84'],input=data,capture_output=True,text=True)
        require(p.returncode==1 and 'END' not in p.stdout and 'Undecided root' in p.stderr,
                'wrong response to a zero-credit input')
        print('PASS rejected a one-cell input with zero mass credit and no allowance.')


if __name__=='__main__':
    main()

