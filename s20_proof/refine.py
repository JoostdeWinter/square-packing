"""Second pass. Rebuild geometry in 64 angular intervals starting from the marks."""
from pathlib import Path
import os,json,sys,hashlib,time,subprocess
from concurrent.futures import ThreadPoolExecutor,as_completed
from argparse import ArgumentParser
from orbits import A,M,check,partition
if not __debug__:raise SystemExit("Assertions required")
root=Path(__file__).resolve().parent
data=root/'data'
# Starting with a frame test is valid for *any* row. The preliminary
# 22-round call has no output consumed by the independent 24-round call.
# The list is a scheduling hint only. Every row still reaches a native test.
direct=frozenset((root/'results/frame-targets.txt').read_text().split())
stamp=lambda a,b,m:f'{a}_{b}_'+hashlib.sha256(bytes(m)).hexdigest()[:16]
def shift_file(out):
    rows=[]
    for d,t in [(300000,850000),(150000,760000),(400000,905000)]:
        assert d+500000<=t and (2*t+1000000)**2<=8*10**12
        for sites in (A,[(5000000-y,x)for x,y in A]):
            for ax in [0,1]:
                for sign in [1,-1]:
                    rows.append(' '.join(map(str,[ax,sign,d,t,22,*(k for v in sites for k in v)])))
    out.write_text(f'5000000 {len(rows)}\n'+'\n'.join(rows)+'\n')
class Solver:
    def __init__(self,dir):
        self.home=Path(dir).resolve()
        self.env={k:v for k,v in os.environ.items()if not k.startswith('N20_')}
    def call(self,row,mode,rounds,cycles,racks,output=None,seed=None,spec=(1,1,1),owners=(-2,)*4,cuts='-',extra=False):
        a,b,m=row
        d=self.home
        inp=[d/'solve',mode,d/'start',d/'profiles',data/'moves.txt',str(a),str(b),str(rounds),str(cycles),','.join(map(str,owners)),cuts]
        if output is not None:
            output.unlink(missing_ok=True)
            inp.append(output)
        env=dict(self.env,N20_FINE=str(spec[0]),N20_FRAME_SUB=str(spec[1]),N20_UNION_PASSES=str(spec[2]),N20_EXTRA_RACKS=str(data/f'racks{racks}.txt'),N20_DEPTH_TABLE=str(d/'depth.txt'))
        if extra:env['N20_SHIFT_FILE']=str(d/'shifts.txt')
        if seed:env['N20_CERTIFIED_MATCHING_STATE']=str(seed)
        proc=subprocess.run(inp,text=True,input=' '.join(map(str,m))+'\n',env=env,capture_output=True)
        if proc.returncode:raise ValueError((inp,proc.returncode,proc.stderr[-500:]))
        w=proc.stdout.split()
        if mode=='profile':
            assert len(w)==2 and int(w[0])==a and int(w[1])==0,w
        else:
            assert w[0] in ('CLOSED','CLOSED_FRAME','OPEN','OPEN_FRAME'),w
            if output and w[0].startswith('OPEN'):assert output.is_file()
        return w
    def prepare(self,jobs,build=True,masks=M,compiled=None):
        d=self.home
        for sub in ('profiles','poses','checks'):(d/sub).mkdir(parents=True,exist_ok=True)
        if build:
            def make(pair):
                src,exe=pair
                subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off',root/'src'/(src+'.cpp'),'-o',d/exe],check=True)
            if compiled:
                from shutil import copy2
                for name in ('solve','generate','depth'):
                    copy2(compiled/name,d/name)
            else:
                with ThreadPoolExecutor(min(jobs,3)) as pool:
                    list(pool.map(make,[('dispatch','solve'),('generate','generate'),('depth','depth')]))
            marks=d/'marks.txt'
            marks.write_text('5000000 64 6 22\n'+''.join(f'{x} {y}\n' for x,y in A))
            (d/'start').write_bytes(marks.read_bytes()+subprocess.check_output([d/'generate',marks]))
            (d/'depth.txt').write_bytes(subprocess.check_output([d/'depth',data/'moves.txt','128','2']))
        shift_file(d/'shifts.txt')
        def prep(a):return self.call((a,a,()),'profile',14,2,6)
        with ThreadPoolExecutor(jobs) as pool:list(pool.map(prep,sorted(masks)))
        print('Rebuilt',len(masks),'independent profiles',flush=True)
    def solve(self,row):
        d=self.home;name=stamp(*row);output=d/'poses'/name
        t=time.monotonic()
        if name not in direct:
            w=self.call(row,'check',22,2,6,output)
        if name in direct or w[0]=='OPEN':
            w=self.call(row,'frame',24,2,6,output,spec=(2,3,2))
        if w[0] not in ('CLOSED','CLOSED_FRAME','OPEN_FRAME'):
            raise RuntimeError('no final decision for '+name)
        save=dict(key=name,labels=row,response=w)
        (d/'checks'/name).write_text(json.dumps(save))
        print(name,*w,round(time.monotonic()-t,2),flush=True)
        return w[0].startswith('OPEN')
def readrows(path):
    ans=[]
    for l in path.read_text().splitlines():
        key,*m=l.split();a,b=map(int,key.split('_'));ans.append((a,b,tuple(map(int,m))))
    return ans
def native_tools(stage2, home, names):
    # A regular copy keeps the executable names stable across filesystems.
    from shutil import copy2
    dest=home/'tools'
    dest.mkdir(parents=True)
    for name in names:copy2(stage2/'solve',dest/name)
if __name__=='__main__':
    ap=ArgumentParser()
    ap.add_argument('work',type=Path)
    ap.add_argument('--jobs',type=int,default=3)
    ap.add_argument('--compiled',type=Path,help='programs compiled together during this audit')
    ap.add_argument('--labels',type=Path,required=True)
    cfg=ap.parse_args();s=Solver(cfg.work)
    if cfg.work.exists():raise ValueError('Use a new output directory')
    tasks=readrows(cfg.labels)
    check(tasks,partition())
    tasks.sort(key=lambda t:stamp(*t)not in direct)
    s.prepare(cfg.jobs,compiled=cfg.compiled)
    with ThreadPoolExecutor(cfg.jobs)as pool:print('Open',sum(pool.map(s.solve,tasks)),'of',len(tasks))


