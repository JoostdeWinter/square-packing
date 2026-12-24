"""Fresh proof of s(476)=22. Use --search to regenerate the complete tree."""
from pathlib import Path
import argparse, hashlib, lzma, os, shutil, subprocess, sys, tempfile, time
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parent
CERT=ROOT/'original/certificates/cover_k22.txt'
PACK=ROOT/'guide.xz'
WITNESS='55854bd30375177610b2dcba338ffd6f64c43f125777fafbb15df06a0dc578ed'
TREE='c00e35823dbbeff829bae74f90a85dbf21afacfa886564b2e7d5f5d617a1cc82'
FLAGS=['-O3','-march=native','-fopenmp','-fsanitize=signed-integer-overflow,shift',
       '-fsanitize-undefined-trap-on-error']
TOTAL='roots 470448 splits 34759717 first 28010571 paired 7137901 outside 81693 open 0 minimum 7899'
def need(ok,msg):
    if not ok: raise ValueError(msg)
def digest(file):
    h=hashlib.sha256()
    with file.open('rb') as f:
        for chunk in iter(lambda:f.read(1048576),b''): h.update(chunk)
    return h.hexdigest()
def unpack(tmp):
    tree=tmp/'guide.txt'
    with lzma.open(PACK,'rb') as g,tree.open('wb') as out:
        for chunk in iter(lambda:g.read(1048576),b''):
            need(out.tell()+len(chunk)<=70460330,'guide too long')
            out.write(chunk)
    need(digest(tree)==TREE,'changed guide')
    return tree
def compile_c(source,tmp):
    compiler=shutil.which('gcc')
    if not compiler and os.name=='nt':
        for name in (r'C:\msys64\ucrt64\bin',r'C:\msys64\mingw64\bin'):
            if (Path(name)/'gcc.exe').is_file():
                os.environ['PATH']=name+os.pathsep+os.environ.get('PATH','')
                compiler=shutil.which('gcc')
                break
    if not compiler:
        raise RuntimeError('64-bit GCC with OpenMP and __int128 is required. See README.md.')
    exe=tmp/('checker.exe' if os.name=='nt' else 'checker')
    print('Compiling',source+'.c','with signed overflow and shift traps enabled.',flush=True)
    subprocess.run([compiler,*FLAGS,ROOT/'src'/(source+'.c'),'-o',exe],check=True,cwd=tmp)
    return exe
def cpu():
    t=os.times()
    return t.children_system+t.children_user+t.user+t.system
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=min(4,os.cpu_count() or 1))
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--search',action='store_true',help='ignore the guide, generate and verify all splits')
    mode.add_argument('--tests',action='store_true',help='run rejection tests and independent spot checks')
    mode.add_argument('--quick',action='store_true',help='original limited checks, no C compilation')
    mode.add_argument('--original',action='store_true',help='original full 538-million-evaluation replay')
    args=parser.parse_args()
    need(1<=args.workers<=256,'invalid worker count')
    need(digest(CERT)==WITNESS,'wrong certificate')
    if args.original or args.quick:
        opts=['--full','--workers',str(args.workers)] if args.original else []
        subprocess.run([sys.executable,'-B',ROOT/'original/check.py',*opts],check=True,cwd=ROOT/'original')
        return
    start=time.monotonic()
    t0=cpu()
    with tempfile.TemporaryDirectory(prefix='sq476-') as name:
        tmp=Path(name)
        program='probe' if args.tests else 'search' if args.search else 'replay'
        exe=compile_c(program,tmp)
        guide=tmp/'new.txt' if args.search else unpack(tmp)
        if args.tests:
            from diagnostics import test
            test(tmp,exe,guide,CERT,ROOT)
            return
        env=dict(os.environ,OMP_NUM_THREADS=str(args.workers),OMP_WAIT_POLICY='PASSIVE')
        print('Rebuilding the tree.' if args.search else 'Checking all regions from the supplied splits.',flush=True)
        print('Workers:',args.workers,flush=True)
        start_c=time.monotonic()
        t1=cpu()
        lines=[]
        with subprocess.Popen([exe,CERT,guide],cwd=tmp,env=env,stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT,text=True,errors='replace') as p:
            for line in p.stdout:
                print(line.rstrip(),flush=True)
                lines.append(line.strip())
            need(p.wait()==0,'checker rejected the run')
        elapsed_c=time.monotonic()-start_c
        cpu_c=cpu()-t1
        need(lines[-2:]==[TOTAL,'PASS: s(476) = 22'],'unexpected proof result')
        need(len([a for a in lines if a.startswith('column ')])==11,'incomplete output')
        if args.search:
            need(digest(guide)==TREE,'search produced different splits')
            print('Regenerated tree matches byte for byte.')
    print('Verification took %.2f seconds elapsed. Total including setup %.2f seconds.'%(
        elapsed_c,time.monotonic()-start))
    if os.name=='posix':
        print('CPU seconds across workers %.2f for the checker, %.2f including setup.'%(cpu_c,cpu()-t0))
if __name__=='__main__':
    try: main()
    except (OSError,ValueError,RuntimeError,subprocess.CalledProcessError,lzma.LZMAError) as err:
        print('FAILED:',err,file=sys.stderr)
        sys.exit(1)
