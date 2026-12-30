"""Replay only Joost de Winter's earlier n=731 input of #1344.
Everything in this subset other than this wrapper comes from the referenced release.
"""
import argparse, csv, hashlib, os, subprocess, sys, tempfile
from pathlib import Path
from fractions import Fraction as Q
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D))
if not __debug__:raise SystemExit('Enable assertions.')
import replay as v

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--threads',type=int,default=2)
    parser.add_argument('--compiler',default='g++')
    parser.add_argument('--audit',action='store_true')
    parser.add_argument('--portable',action='store_true')
    parser.add_argument('--trap',action='store_true')
    a=parser.parse_args()
    v.require(1<=a.threads<=64,'Threads must be in 1..64')
    manifest=D/'SHA256SUMS'
    v.require(hashlib.sha256(manifest.read_bytes()).hexdigest()=='a4c3fd80f4b4d8497b3fbb7272b123ed2607bf929ba0bd22167ba9712279e5d5','Original manifest')
    hashes={p:h for h,p in [line.split('  ') for line in manifest.read_text().splitlines()]}
    for path in D.rglob('*'):
        if path.is_file() and path.name not in ['check731.py','SHA256SUMS','get731.py'] and '__pycache__' not in path.parts:
            key=path.relative_to(D).as_posix()
            v.require(hashlib.sha256(path.read_bytes()).hexdigest()==hashes[key],'Mismatched '+key)
    with (D/'bounds.csv').open() as f:
        row,=[r for r in csv.DictReader(f) if r['n']=='731']
    info=v.inspect(row)
    n,L,cost,_,_=info
    v.require(n==731 and L==Q('27.145') and cost<n,'Incorrect budget')
    v.require(L**2>731+Q(11,2) and (L-1)**2>678+Q(11,2),'Insufficient unused area')
    print('731 input',hashes['data/731.txt'],'adjusted mass',cost,flush=True)
    if a.audit:
        print('AUDIT ONLY. Skipping n=731 geometry.')
        return
    with tempfile.TemporaryDirectory() as tmp:
        binary=Path(tmp)/'cover731.exe'
        flags=['-std=c++17','-O3','-UNDEBUG']
        if not a.portable:flags+=['-march=native']
        if a.trap:flags+=['-fsanitize=signed-integer-overflow,shift','-fsanitize-undefined-trap-on-error']
        if os.name=='nt':flags+=['-Wl,--stack,67108864']
        subprocess.run([a.compiler,*flags,str(D/'v2src/cover.cpp'),'-o',str(binary)],check=True)
        v.parallel([info],binary,a.threads,None)
    print('PASS 731 and its border consequence for 678')
if __name__=='__main__':main()
