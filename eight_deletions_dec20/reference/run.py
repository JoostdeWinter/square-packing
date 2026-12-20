"""Recheck the side-23 covering computation from Vachharajani's pinned inputs."""
import argparse, csv, hashlib, io, json, os, shutil, subprocess, sys, tarfile, tempfile, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
from fractions import Fraction as Q
D=Path(__file__).resolve().parent
TAR=D.parent/'base/FAMILY66P_c22518d8f2f4b052.tar.gz'
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def unpack(tmp):
    assert sha(TAR)=='c22518d8f2f4b052e729caa9f2618a6e341820dc83304d3319a56f893463de47'
    with tarfile.open(TAR) as src:
        for record in src:
            dest=tmp/record.name
            assert tmp in dest.resolve().parents and record.isfile()
            dest.parent.mkdir(parents=True,exist_ok=True)
            with dest.open('xb') as f:f.write(src.extractfile(record).read())
    entries=(tmp/'ALL_SOURCES.sha256').read_text().splitlines()
    assert len(entries)==83
    for line in entries:
        checksum,name=line.split('  ')
        assert sha(tmp/name)==checksum
    u=tmp/'work/r63_astra'
    for name in ['sweep.py','geometry.py']:shutil.copyfile(D/name,u/name)
    return u,tmp/'work/r49_astra'

def caps(base):
    import cap_verify as cv
    cv.verify('cap_inc_narrow',cv.INC)
    for name,limits in [('low',(Q(1,32),Q(1,8))),('high',(Q(167,512),Q(414213562374,10**12)))]:
        path=base/('widecap_'+name+'.json')
        spec=cv.doc(path)
        assert spec['board']==cv.pin(cv.INC)
        cv.verify_rows(name,cv.INC,[tuple(map(Q,r)) for r in spec['rows']],limits,cv.pin(path))
def split(base,jobs):
    # First rederive the entire angular schedule with the pinned checker.
    # An OPEN is a subdivision instruction. Both angular children must occur.
    import direct_verify
    tasks=[]
    for tag in ['wide_low','direct_sharp','wide_high']:
        direct_verify.check(tag,False,1)
        spec=json.loads((base/(tag+'.json')).read_bytes())
        count=0
        for stage,_ in enumerate(spec['tapes']):
            prefix=base/f'{tag}_{stage}'
            splitset=defaultdict(set)
            for rec in prefix.with_suffix('.out').read_bytes().splitlines():
                if rec.startswith(b'OPEN '):
                    _,idx,x,y=rec.split()
                    splitset[int(idx)].add((int(x),int(y)))
            lines=iter(prefix.with_suffix('.tasks').read_bytes().splitlines())
            for head in lines:
                label,n,*chart=head.split()
                omit=splitset[int(label)]
                raw=[next(lines) for _ in range(int(n))]
                if omit:
                    raw=[r for r in raw if tuple(map(int,r.split())) not in omit]
                assert len(raw)+len(omit)==int(n)
                count+=len(raw)
                if raw:tasks.append((chart,raw))
        assert count==spec['stats']['origins']-spec['stats']['failed']
        print('Partition verified',tag,count,'final origins. Repricing follows.',flush=True)
    table=base/'wide_low.board'
    assert all(sha(table)==sha(base/(n+'.board')) for n in ('direct_sharp','wide_high'))
    # Make a balanced set of stripes, including hard origins in later stages.
    def worker(worker_id):
        path=base/f'part{worker_id}'
        counts=[]
        with path.open('wb') as f:
            for chart,raw in tasks:
                data=raw[worker_id::jobs]
                if not data:continue
                head=b' '.join([str(len(counts)).encode(),str(len(data)).encode(),*chart])
                f.write(head+b'\n'+b'\n'.join(data)+b'\n')
                counts.append(len(data))
        output=subprocess.run([base/'positive',table,path],check=True,capture_output=True).stdout.splitlines()
        assert len(output)==2*len(counts)
        total=0
        for idx,cnt in enumerate(counts):
            a,b=output[2*idx:2*idx+2]
            assert a.split()[:2]==[b'CAP',str(idx).encode()]
            kind,index,n,holes,visited=b.split()
            assert kind==b'END' and (int(index),int(n),int(holes))==(idx,cnt,0) and int(visited)>=cnt
            total+=int(visited)
        return sum(counts),total
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        items=list(pool.map(worker,range(jobs)))
    expected=sum(len(raw) for chart,raw in tasks)
    assert sum(c for c,n in items)==expected
    print('PASS positive-angle geometry',expected,'final origins,',sum(n for c,n in items),'boxes, zero holes',flush=True)

def execute(tmp,o):
    near,base=unpack(tmp)
    sys.path.insert(0,str(base))
    flags=[os.environ.get('CXX','g++'),'-std=c++17','-O3','-UNDEBUG']
    if not o.portable:flags+=['-march=native']
    if o.sanitize:flags+=['-fsanitize=undefined','-fno-sanitize-recover=all','-D_GLIBCXX_ASSERTIONS']
    def build(src,exe,extra=()):
        subprocess.run([*flags,*extra,src,'-o',exe],check=True)
    def py(src,*args):
        subprocess.run([sys.executable,'-B',src,*args],check=True)
    def bad():
        p=subprocess.run([sys.executable,'-B',near/'price.py','bad'],capture_output=True)
        assert p.returncode==1 and p.stdout.strip()==b'REFUSED bad literal at vertex 109, (45,65), t=1/1024. Independently integrated price 81985274740414119235595654744037108271/81985294654230000000000000000000000000'
        print('PASS rejection of negative control',flush=True)
    with ThreadPoolExecutor(max_workers=o.jobs) as pool:
        tasks=[pool.submit(build,D/'filter.cpp',near/'lower.so',['-fPIC','-shared']),
               pool.submit(build,D/'positive.cpp',base/'positive'),
               pool.submit(build,base/'cap_verify.cpp',base/'cap_verify'),
               pool.submit(py,near/'geometry.py'),pool.submit(py,near/'price.py','packed'),
               pool.submit(py,near/'price.py','good'),pool.submit(bad),
               pool.submit(py,base/'seed_prices.py')]
        for v in tasks:v.result()
    assert sha(base/'SEED_PRICES.json')=='b37e4d478391ff14d541af61e7b5c3dd676e26b5d420131a6ca77a0d2e5ddcb6'
    with ThreadPoolExecutor(max_workers=min(o.jobs,3)) as pool:
        cap=pool.submit(caps,base)
        sweep=pool.submit(py,near/'sweep.py',str(max(1,min(7,o.jobs-1))))
        cap.result()
        sweep.result()
        finish=pool.submit(py,near/'finish.py')
        if o.jobs==1:finish.result()
        split(base,o.jobs)
        finish.result()
    assert sha(near/'NEAR_EXTERNAL.json')=='0129c26f5e2b59ccdbf811d4c1d67a298122844e768e52525feed9eed3964f67'

if __name__=='__main__':
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):raise SystemExit('Enable assertions.')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--jobs',type=int,choices=range(1,33),default=8)
    p.add_argument('--portable',action='store_true')
    p.add_argument('--sanitize',action='store_true')
    args=p.parse_args()
    for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[name]='1'
    start=time.monotonic()
    with tempfile.TemporaryDirectory() as td:execute(Path(td).resolve(),args)
    print('PASS side 23 covering and seed prices, %.2f seconds.'%(time.monotonic()-start),flush=True)
