"""Recompute the evidence in a new directory. No supplied executables needed."""
import argparse,os,shutil,hashlib,subprocess,sys
from pathlib import Path
from validate import checks,priority
ap=argparse.ArgumentParser()
ap.add_argument('destination',type=Path)
ap.add_argument('--all',action='store_true',help='also exclude all 7,997 other listed cases')
ap.add_argument('--controls',action='store_true',help='compile and run extra controls')
ap.add_argument('--jobs',type=int,default=5)
ap.add_argument('--only-eliminations',action='store_true',help='assume coverage, start with the recorded 403 rows')
args=ap.parse_args()
if not __debug__ or args.jobs<=0:raise ValueError('enable assertions, use positive job count')
root=Path(__file__).resolve().parent
dest=args.destination.resolve()
dest.mkdir(parents=True)
os.chdir(root)
env={**os.environ,'OMP_NUM_THREADS':str(args.jobs)}
for key in ['W1A_W','W1A_MUT']:env.pop(key,None)
def invoke(cmd,work=dest,**opts):
    print('Running',cmd[0],cmd[1] if len(cmd)>1 else '',flush=True)
    subprocess.run(list(map(str,cmd)),check=True,cwd=work,env=env,**opts)
def compilefile(src,dst,test=False):
    flags=['-O1','-fsanitize=undefined','-fno-sanitize-recover=all'] if test else ['-O3','-march=native']
    invoke(['g++','-std=c++17' if src.startswith(('coverage','w1a')) else '-std=c++20','-fopenmp',*flags,root/src,'-o',dest/dst])
def tests():
    for src,binary in [('coverage-tests.cpp','test-a'),('tests.cpp','test-b')]:
        compilefile(src,binary,True)
        invoke([dest/binary])
def census():
    compilefile('w1a.cpp','enumerate')
    expected={s.split()[1]:s.split()[0] for s in Path('expected-chain.sha').read_text().splitlines()}
    prev=None
    for letter,params,target in zip('ABCDE',[(20,9),(10,4,6,0),(20,6,12,0),(30,7,15,1),(54,6,18,3)],[138241,16194,3522,1491,403]):
        inp=['pass',*params,prev] if prev else ['passA',*params]
        out=dest/f'survivors_{letter}.txt'
        counts=dest/f'counts_{letter}.txt'
        invoke([dest/'enumerate',*inp,out,counts])
        for p in (out,counts):assert hashlib.sha256(p.read_bytes()).hexdigest()==expected[p.name]
        assert len(out.read_text().splitlines())==target
        prev=out
    assert prev.read_bytes()==Path('expected403.txt').read_bytes()
    print('All five coverage passes match',flush=True)
def eliminate():
    compilefile('geometry.cpp','geometry')
    path=dest/'spec/v3/proofs.txt'
    proofs=path.read_text().splitlines()
    todo=priority() if not args.all else set(range(1,8401))
    alternate=set()
    for line in Path('evidence/alternate.txt').read_text().splitlines():
        idx,old,kept,end,*record=map(int,line.split())
        assert len(record)==end+2 and len(proofs[idx-1].split())==old+2
        assert idx not in alternate and 1<=idx<=8400
        alternate.add(idx)
        if idx in todo:proofs[idx-1]=' '.join(map(str,record))
    print('Adjusted direct proofs',sorted(alternate & todo),flush=True)
    path.write_text('\n'.join(proofs)+'\n')
    order=sorted(todo,key=lambda i:len(proofs[i-1]) if proofs[i-1]!='-' else 999999,reverse=True)
    with (dest/'results.txt').open('x') as out:
        invoke([dest/'geometry',*order],stdout=out)
    checks(dest,'all' if args.all else '403')
if __name__=='__main__':
    shutil.copytree(root/'spec',dest/'spec')
    shutil.copytree(root/"tests",dest/"tests")
    (dest/'out').mkdir()
    invoke([sys.executable,'-B',root/'cover.py'])
    if args.controls:tests()
    if not args.only_eliminations:census()
    eliminate()
    print('COMPLETED', 'assuming coverage' if args.only_eliminations else 'from marks through contradictions')
