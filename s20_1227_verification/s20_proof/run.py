"""Recompute the side-five assignment screen from raw points, without external software or saved polygons."""
from pathlib import Path
import os,json,sys,tempfile,time,hashlib,subprocess
from collections import Counter
from concurrent.futures import ThreadPoolExecutor,as_completed
from argparse import ArgumentParser
from orbits import partition,M,A,check
if not __debug__:raise SystemExit("enable assertions")
root=Path(__file__).resolve().parent
def run(args,sample=None):
    t=time.monotonic()
    work=args.work.resolve()
    data=root/'data'
    profile=work/'profiles'
    out=work/'classes'
    for d in [profile,out]:d.mkdir(exist_ok=True,parents=True)
    env={k:v for k,v in os.environ.items()if not k.startswith('N20_')}
    env['N20_EXTRA_RACKS']=str(data/'racks500.txt')
    def execute(argv,inp=''):
        p=subprocess.run(argv,input=inp,text=True,capture_output=True,env=env)
        if p.returncode!=0:raise ValueError((argv,p.returncode,p.stderr[-500:]))
        return p.stdout
    def write(p,b):
        q=p.with_suffix('.tmp');q.write_text(b);q.replace(p)
    exe=work/'solver';gen=work/'generate'
    flags=['g++','-O3','-std=c++17','-ffp-contract=off']
    if args.sanitize:flags+=['-fsanitize=undefined','-fno-sanitize-recover=all']
    if any(out.iterdir()) or any(profile.iterdir()):raise ValueError('Choose an empty work directory')
    together=getattr(args,'co_build',False) and args.jobs>=4
    def make(file,target):
        subprocess.run([*flags,'-pthread',root/'src'/file,'-o',target],check=True)
    # Independent compiler tasks can use idle workers while the first
    # profiles are prepared. The dispatch program has the longest build.
    from contextlib import ExitStack
    with ExitStack() as context:
        builders=context.enter_context(ThreadPoolExecutor(min(args.jobs,4)))
        later=[]
        if together:
            later=[builders.submit(make,'dispatch.cpp',work/'solve'),
                   builders.submit(make,'depth.cpp',work/'depth')]
        first=builders.submit(make,'screen.cpp',exe)
        table=builders.submit(make,'generate.cpp',gen)
        table.result()
        inp=work/'marks.txt'
        write(inp,'5000000 32 6 22\n'+''.join(f'{x} {y}\n'for x,y in A))
        init=work/'start';write(init,inp.read_text()+execute([gen,inp]))
        orbs=partition()
        def command(mode,a,b,n,m):return [exe,mode,init,profile,data/'moves.txt',str(a),str(b),str(n),str(m)]
        def prep(a):
            s=execute(command('profile',a,a,10,1))
            assert list(map(int,s.split()))[0]==a
            assert s.split()[1]=='0'
            return s.split()[1]
        masks=M if sample is None else {m for pair in sample for m in pair}
        if sample is not None:assert set(sample)<=set(orbs)
        first.result()
        slots=args.jobs-sum(not f.done() for f in later)
        with ThreadPoolExecutor(slots) as pool:
            stats=Counter(pool.map(prep,sorted(masks)))
        for f in later:f.result()
    print('profiles',stats,'seconds',round(time.monotonic()-t),flush=True)
    todo=sorted(orbs if sample is None else sample)
    from random import Random
    Random(20).shuffle(todo)
    inp=''.join(f'{a} {b}\n' for a,b in todo)
    start=time.monotonic()
    report=subprocess.run(command('batch',0,0,args.jobs,1),input=inp,text=True,stdout=subprocess.PIPE,env=env,check=True)
    pending=[];tot=0
    for (a,b),line in zip(todo,report.stdout.splitlines(),strict=True):
        ma,mb,n,*v=map(int,line.split())
        assert (ma,mb)==(a,b) and n>=0 and len(v)==21*n
        seen=set();keep=[];why=Counter()
        for i in range(n):
            row=tuple(v[21*i:21*i+20]);reason=v[21*i+20]
            assert sorted(row)==[j for j in range(22)if (b>>j)&1] and row not in seen
            seen.add(row)
            if reason==0:keep.append(row)
            else:
                assert reason in (1,2,7,8,9)
                why[str(reason)]+=1
        doc=dict(a=a,b=b,total=n,open=keep,why=why)
        write(out/f'{a}_{b}.json',json.dumps(doc))
        pending.extend((a,b,m)for m in keep)
        tot+=n
    print('Native batch and validation',round(time.monotonic()-start,3),'seconds')
    print('completed',len(todo),'enumerated',tot,'pending',len(pending),'seconds',round(time.monotonic()-t,3),flush=True)
    if sample is None:assert (len(todo),tot,len(pending))==(6787,8400,594)
    assert len(set(pending))==len(pending)
    candidates=sorted(pending)
    write(work/'remaining.txt',''.join(f'{a}_{b} '+' '.join(map(str,m))+'\n'for a,b,m in candidates))
if __name__=='__main__':
    ap=ArgumentParser()
    ap.add_argument('work',type=Path)
    ap.add_argument('--jobs',type=int,default=4)
    ap.add_argument('--co-build',action='store_true',help='with at least four jobs, also compile the 64-bin programs')
    ap.add_argument('--sanitize',action='store_true')
    run(ap.parse_args())

