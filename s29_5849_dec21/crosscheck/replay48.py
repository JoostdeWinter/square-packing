#!/usr/bin/env python3
"""Optional comparison with FFMeat's 48-bin geometric engine. See README.md."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import argparse
import os
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from cover import demand, check_expansion, census, marks, check_geometry

PIN = "d0f86062a086592834b87d587424d96d3a505299"
ORIG = "9542291f2d7c6b116ee2cff4101b618aea1b7d7e0d1d893b6d739c5bda6b9a27"
MOD = "4313ea055e9488179f0dac29a155381c2c1370da94177410a6f0ab50167e4fc0"
CUTS = [0,8,17,25,34,42,50,59,67,76,85,93,102,111,119,128,137,146,155,165,
        174,183,193,202,212,222,232,242,252,263,274,285,296,307,318,330,342,
        354,367,380,393,406,420,434,449,464,480,496,512]

def patch(original):
    demand(sha256(original).hexdigest()==ORIG, f"need proof/geometry.cpp from {PIN}")
    s = original.decode('utf-8')
    for a,b in [('H=11648900, rad=1998000','H=11698000, rad=2000000'),
                ('int id,a,b,c,d;', 'int id,a,b,c;'),
                ('>>b>>c>>d;','>>b>>c;'),
                ('&&c<d&&d<32','&&c<32'),
                ('|(1u<<d)','')]:
        demand(s.count(a)==1,"unexpected upstream source")
        s=s.replace(a,b)
    result = s.encode('utf-8')
    demand(sha256(result).hexdigest()==MOD, "unexpected patched source")
    return result

def make_input(ids,cases):
    # The reference record is inert. It has 28 labels. No 29-label mask
    # matches it, so neither the capture nor the refinement code can fire.
    data = '32\n'+''.join(f'{x} {y}\n' for x,y in marks())
    data += ''.join(f'{i} 0 0\n' for i in range(28))
    data += ' '.join(map(str,[512,48,*CUTS]))+'\n'
    data += f'22 255 0 0 {len(ids)}\n'
    return data+''.join(str(i)+' '+' '.join(map(str,cases[i]))+'\n' for i in ids)

def accept(lines,ids):
    demand(len(lines)==len(ids),"record count")
    rows = []
    for line,i in zip(lines,ids):
        words=line.split()
        demand(len(words)==9 and int(words[0])==i and words[1]=='EMPTY', "unresolved case")
        nodes,depth,captures,passes,calls,cuts,kills=map(int,words[2:])
        demand(0<nodes<=255 and nodes%2 and 0<=depth<80 and 2*depth+1<=nodes and
               captures==0 and passes>=0 and 0<=kills<=calls and 0<=cuts<=calls,
               "bad result")
        rows.append((i,nodes,line))
    return rows

def run(args):
    start=time.monotonic()
    check_geometry()
    cases=census()
    with tempfile.TemporaryDirectory() as temp:
        dest=Path(temp)/'check.cpp'
        exe=Path(temp)/'cross'
        dest.write_bytes(patch(args.source.read_bytes()))
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-Wall','-Wextra','-std=c++17',
                        dest,'-o',exe],check=True)
        def batch(i):
            ids=list(range(i,len(cases),args.jobs))
            p=subprocess.run([exe],input=make_input(ids,cases),stdout=subprocess.PIPE,
                             check=True,text=True)
            return accept(p.stdout.splitlines(),ids)
        with ThreadPoolExecutor(args.jobs) as pool:
            rows=sorted(row for result in pool.map(batch,range(args.jobs)) for row in result)
        demand([i for i,n,r in rows]==list(range(len(cases))),"incomplete cross-check")
        check_expansion([cases[i] for i,n,r in rows])
        text=''.join(r+'\n' for i,n,r in rows)
        if args.out:
            with args.out.open('x',encoding='ascii',newline='\n') as f:
                f.write(text)
        if args.compare:
            demand(text==(HERE/'expected-48.txt').read_text(encoding='ascii'),"ledger differs")
            print("Exact ledger match.")
        print("PASS.",len(rows),"EMPTY cases.",sum(n for i,n,r in rows),"nodes.",
              "Elapsed seconds", round(time.monotonic()-start,1))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path,help="path to the pinned proof/geometry.cpp")
    p.add_argument('--jobs',type=int,default=2,choices=range(1,33))
    p.add_argument('--out',type=Path)
    p.add_argument('--compare',action='store_true')
    run(p.parse_args())
