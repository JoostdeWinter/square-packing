"""Build the portable checker, bind certificates to assignment rows, test controls."""
import sys, argparse, collections, hashlib, os, subprocess, tempfile
from pathlib import Path
EXPECTED={'2':7806,'1':506,'0':51}
ROOT=Path(__file__).resolve().parent
def must(value,why):
    if not value:raise ValueError(why)
def call(binary,lines,expect=True):
    env=dict(os.environ,OMP_NUM_THREADS=str(args.jobs))
    done=subprocess.run([binary],input=''.join(row+'\n' for row in lines),env=env,
                        text=True,capture_output=True)
    if expect:
        must(done.returncode==0,done.stderr)
        print(done.stdout.strip(),flush=True)
    else:
        must(done.returncode==1 and 'REJECT record' in done.stderr,repr(done))
        print('Negative control:',done.stderr.strip())
def main(args):
    subprocess.run([sys.executable,'-IB',ROOT/'covers.py'],check=True)
    a=ROOT/'assignments.txt'
    must(hashlib.sha256(a.read_bytes()).hexdigest()=='8880b7655d9bcb84940789d47edba7ba2e21d61df5d4716810f390734fb117a2','changed assignments')
    rows=a.read_text().splitlines()
    proofs=(ROOT/'proofs.txt').read_text().splitlines()
    must(len(set(rows))==len(rows)==len(proofs)==8400,'size')
    ids=[i for i,p in enumerate(proofs) if p!='-']
    stats=collections.Counter(rows[i].split()[-1] for i in ids)
    print('Claims supplied for',len(ids),'of 8400 input rows',flush=True)
    with tempfile.TemporaryDirectory() as td:
        exe=Path(td)/'replay'
        opts=['-O3'] if not args.sanitize else ['-O2','-fsanitize=undefined','-fno-sanitize-recover=all']
        subprocess.run(['g++','-std=c++17','-fopenmp',*opts,ROOT/'check.cpp','-o',exe],check=True)
        short=min((i for i in ids if len(proofs[i].split())>2 and int(proofs[i].split()[-1])<400),key=lambda i:len(proofs[i].split()))
        if args.row:
            must(args.row-1 in ids,'this row has no certificate')
            batch=[args.row-1]
        elif args.added:
            batch=[i for i in ids if '404' in proofs[i].split()]
            must(len(batch)==46,'new claims count')
        elif args.sample:
            batch=sorted({short,5062,5781,8270}|{min((i for i in ids if proofs[i].endswith(' '+op)),key=lambda i:len(proofs[i])) for op in ('400','401')})
        else:batch=ids
        print('Checking',len(batch),'records',flush=True)
        call(exe,[rows[i]+' '+proofs[i] for i in batch])
        if not (args.row or args.sample or args.added):
            must(dict(stats)==EXPECTED,'unexpected cohort counts')
        p=proofs[short].split()
        def bad(v):call(exe,[rows[short]+' '+' '.join(v)],False)
        bad(p[:-1])
        bad([p[0],str((int(p[1])+1)%20),*p[2:]])
        bad(p[:2]+['0'])
        bad(p[:2]+['999'])
        w=rows[short].split()
        w[1]=w[2]
        call(exe,[' '.join(w+p)],False)
        k=min((i for i in ids if proofs[i].endswith(' 400')),key=lambda i:len(proofs[i].split()))
        call(exe,[rows[k]+' '+proofs[k].rsplit(' ',1)[0]],False)
        k=min((i for i in ids if proofs[i].endswith(' 401')),key=lambda i:len(proofs[i].split()))
        call(exe,[rows[k]+' '+proofs[k].rsplit(' ',1)[0]],False)
        pieces=proofs[5062].split()
        must(pieces[3318]=='20' and pieces[-20]=='402','wrong example format')
        # Zero-based token 3318 starts the right child in this release.
        call(exe,[rows[5062]+' '+' '.join(pieces[:3318])],False)
        pieces[-1]=pieces[-2]
        call(exe,[rows[5062]+' '+' '.join(pieces)],False)
        # Remove every child after the five distinct gap indices.
        pieces=proofs[5781].split()
        end=pieces.index('405')+7
        must(end<len(pieces),'gap has no child')
        call(exe,[rows[5781]+' '+' '.join(pieces[:end])],False)
        # Truncate a proof immediately before it uses the displacement rule.
        pieces=proofs[463].split()
        call(exe,[rows[463]+' '+' '.join(pieces[:pieces.index('404')])],False)
        print('PASS eleven certificate negative controls')
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,default=4,choices=range(1,65))
    parser.add_argument('--sanitize',action='store_true')
    group=parser.add_mutually_exclusive_group()
    group.add_argument('--row',type=int)
    group.add_argument('--added',action='store_true')
    group.add_argument('--sample',action='store_true')
    args=parser.parse_args()
    main(args)
