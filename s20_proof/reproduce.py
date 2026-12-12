"""Run a cold audit, or revisit a trusted local audit with --resume."""
from pathlib import Path
from contextlib import ExitStack
from argparse import ArgumentParser
import sys, os, subprocess, json, time, hashlib, platform, shutil
if not __debug__:raise SystemExit('enable Python assertions')
src=Path(__file__).resolve().parent
env={k:v for k,v in os.environ.items()if not k.startswith('N20_')}
stages=('covers','stage1','stage2','endpoint','final')
def fingerprint(obj):
    return hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
    return h.hexdigest()
def tree(path):
    # Hash file contents every time, including the native executables. Sizes
    # and mtimes alone cannot detect silent changes to an earlier calculation.
    if not path.is_dir() or path.is_symlink():return None
    items=[]
    # scandir supplies the entry type without repeated path construction.
    # This still reads every byte, including binaries, on each resume.
    def visit(directory,prefix):
        with os.scandir(directory) as entries:
            for entry in entries:
                if entry.is_symlink():return False
                rel=prefix+entry.name
                if entry.is_dir(follow_symlinks=False):
                    if not visit(entry.path,rel+'/'):return False
                    continue
                if not entry.is_file(follow_symlinks=False):return False
                info=entry.stat(follow_symlinks=False)
                with open(entry.path,'rb',buffering=0) as f:
                    if info.st_size<=131072:h=hashlib.sha256(f.read())
                    else:
                        h=hashlib.sha256()
                        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
                items.append((rel,h.hexdigest(),bool(info.st_mode&0o111)))
        return True
    if not visit(path,''):return None
    return fingerprint(sorted(items)) if items else None

def dependencies():
    common=['cover_all.py','marks_cover.py','marks_endpoint.py','angle.py','orbits.py','data/*.txt']
    native=['src/*.cpp','src/*.hpp','src/*.inc']
    return {
        'covers':common,
        'stage1':native+['run.py'],
        'stage2':['refine.py','results/frame-targets.txt'],
        'endpoint':['shortcut.py','results/unresolved-at-five.txt','results/shortcut.json'],
        'final':['paths.py','press.py','grid/*.py','finish.py','corner/check.py','certs/*.json','results/decisions.json']
    }

def runtime():
    compiler=Path(shutil.which('g++') or 'g++').resolve()
    return [sys.version,str(Path(sys.executable).resolve()),platform.platform(),str(compiler),digest(compiler),
            subprocess.check_output([compiler,'--version'],text=True),digest(Path(__file__))]
def signature(stage,previous,toolchain):
    files={}
    for pattern in dependencies()[stage]:
        found=list(src.glob(pattern))
        if not found:raise FileNotFoundError(pattern)
        for p in found:files[str(p.relative_to(src))]=digest(p)
    return fingerprint([stage,previous,toolchain,files])

def commands(stage,dest,done,jobs):
    flags=['--jobs',str(jobs)]
    if stage=='covers':return [['cover_all.py',*flags],['orbits.py']]
    if stage=='stage1':return [['run.py',dest,'--co-build',*flags]]
    if stage=='stage2':
        first=done['stage1']
        compiled=['--compiled',first] if (first/'solve').is_file() else []
        return [['refine.py',dest,'--labels',first/'remaining.txt',*compiled,*flags]]
    if stage=='endpoint':return [['shortcut.py',done['stage2'],dest,'--labels',done['stage1']/'remaining.txt',*flags]]
    if stage=='final':return [['finish.py',done['stage2'],done['endpoint'],dest,*flags]]
    raise ValueError(stage)
def run_stage(stage,dest,done,jobs):
    if stage=='covers':dest.mkdir()
    for cmd in commands(stage,dest,done,jobs):
        # Retain partial logs on error or interruption, never checkpoint them.
        argv=[sys.executable,'-Bu',src/cmd[0],*map(str,cmd[1:])]
        step={'stage2':50,'endpoint':10,'final':10}.get(stage)
        last='';count=0;log=None
        with ExitStack() as logs, subprocess.Popen(argv,cwd=src,env=env,stdout=subprocess.PIPE,text=True) as proc:
            for line in proc.stdout:
                # Some scripts make their directory only after startup.
                if log is None:log=logs.enter_context((dest/(cmd[0]+'.log')).open('x',buffering=1))
                log.write(line)
                last=line.rstrip()
                if step and last[:1].isdigit():
                    count+=1
                    if count%step==0:print(stage,count,'cases checked',flush=True)
            if proc.wait():raise subprocess.CalledProcessError(proc.returncode,argv)
        print(last,flush=True)

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('destination',type=Path)
    ap.add_argument('--jobs',type=int,default=7)
    ap.add_argument('--resume',action='store_true',help='allow verified reuse from your trusted local run')
    ap.add_argument('--from-stage',choices=stages,help='with --resume, rerun this stage and all following ones')
    ap.add_argument('--through',choices=stages,default='final',help='stop after this stage and save a checkpoint')
    args=ap.parse_args()
    if args.jobs<1 or (args.from_stage and not args.resume):ap.error('check --jobs and --resume')
    if args.from_stage and stages.index(args.from_stage)>stages.index(args.through):ap.error('invalid stage range')
    d=args.destination.resolve()
    d.mkdir(parents=True,exist_ok=args.resume)
    metadata=d/'audit.json'
    if args.resume and not metadata.is_file():ap.error('no local audit.json here, use a fresh path for a cold audit')
    records=json.loads(metadata.read_text()) if args.resume else {}
    def save():
        tmp=metadata.with_suffix('.tmp')
        tmp.write_text(json.dumps(records,indent=2,sort_keys=True)+'\n')
        tmp.replace(metadata)
    if not args.resume:save()
    done={};chain='';toolchain=runtime();reused=[];t0=time.monotonic()
    fresh=not args.resume
    for stage in stages:
        t=time.monotonic()
        entry=records.get(stage,{})
        key=signature(stage,chain,toolchain)
        fresh=fresh or args.from_stage==stage or entry.get('inputs')!=key
        if not fresh:
            name=entry.get('directory','')
            if name!=stage and not (name.startswith(stage+'-') and name[len(stage)+1:].isdigit()):
                raise ValueError('bad checkpoint directory')
            dest=d/name
            h=tree(dest)
            fresh=h is None or h!=entry.get('outputs')
        if fresh:
            dest=d/stage
            i=1
            while dest.exists() or dest.is_symlink():
                dest=d/(stage+'-'+str(i));i+=1
            print('Running',stage,'in',dest,flush=True)
            run_stage(stage,dest,done,args.jobs)
            if signature(stage,chain,toolchain)!=key:raise ValueError('source changed during run')
            h=tree(dest)
            if not h:raise ValueError('unusable stage output')
            records[stage]=dict(inputs=key,outputs=h,directory=dest.name,seconds=round(time.monotonic()-t,3))
            for later in stages[stages.index(stage)+1:]:records.pop(later,None)
            save()
        else:reused.append(stage)
        print('RECALCULATED' if fresh else 'REUSED',stage,round(time.monotonic()-t,3),'seconds',flush=True)
        done[stage]=dest
        chain=fingerprint([key,h])
        if stage==args.through:break
    print('PASS through',args.through,'in',round(time.monotonic()-t0,3),'seconds')
    if reused:print('Trusted local stages reused after hashing:',', '.join(reused))
    else:print('All requested stages recomputed.')
if __name__=='__main__':main()

