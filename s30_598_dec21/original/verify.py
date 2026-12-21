#!/usr/bin/env python3
"""Replay the three-vacancy reduction. Python 3.9+, GNU C++17 or Clang on Linux.
Every case is regenerated from the initial polygons. The counts are outputs.
"""
import argparse, csv, hashlib, itertools, os, subprocess, sys, tempfile, time
from concurrent.futures import ThreadPoolExecutor, as_completed
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FULL = (1 << 33) - 1
SOURCE = {
    'data/cover6.py':'ce83884ff3a49c97eaaa1a8cad69cddbe841898ceb2527a340e9f051a4dcdd8c',
    'data/initial-64':'55f320de1f4df00e8f85deaaad067c9ef65cccc5b9d520ad743a3bac59a01526',
    'data/cert-64':'7d0d3eed29947bcf3590333b8ecfffd2680e5455007fefa5556f3603c2d94176',
    'data/LICENSE':'de3c3fb98a8d2fe4fa97a7d8a65dbfe42bdb248454b72870707c1f213a2c204f'
}
COORD = 'index child root limit mode penalty threshold gap'.split()
FIELDS = ('status index mask mirror child root mode penalty nodes central sides other '
          'empty sweep depth stalled failed cpu initial_cpu sources threshold lines splits '
          'empty_side empty_central empty_binary rss_kib gap fine fine_closed').split()
COLUMNS = FIELDS + ['bins','limit','terminals']

def need(f,s):
    if not f:
        raise ValueError(s)

def masks():
    def reflect(m):
        return sum(((m>>i)&1) << (30-3*(i//3)+i%3) for i in range(33))
    all_m = {FULL-sum(1<<i for i in v) for v in itertools.combinations(range(33),3)}
    reps = sorted(m for m in all_m if m <= reflect(m))
    need(len(reps)==2751 and len(all_m)==5456 and all_m==set(reps)|{reflect(m) for m in reps},'coverage')
    need(sum(reflect(m)==m for m in reps)==46,'fixed count')
    cut = [next((i for i in (16,15,17) if m>>i&1),-1) if m==reflect(m) else -1 for m in reps]
    need(sum(y>=0 for y in cut)==45,'extra symmetry')
    return reps,cut

def read(fname,full):
    rep,cut=masks()
    with open(fname,newline='') as f:
        rows=list(csv.DictReader(f))
    seen=set()
    for r in rows:
        i=int(r['index'])
        need(0<=i<len(rep) and i not in seen and int(r['mask'],16)==rep[i],'mask')
        r['mirror']=str(cut[i])
        seen.add(i)
        need(int(r['bins']) in (48,56,64),'mesh')
        need(0<=int(r['gap'])<=500000,'gap')
        v=[int(r[x]) for x in ('child','root','limit','mode','penalty','threshold')]
        need(all(0<x<1000000000 for x in v),'settings')
    if full:
        need(len(seen)==2751,'incomplete schedule')
    return rows

def build(out,b,source,args):
    cmd=[args.cxx,'-std=c++17','-O3','-DNDEBUG','-DBINS='+str(b)]
    if not args.portable:
        cmd+=['-march=native']
    if 'clang' not in args.cxx and not args.portable and sys.platform.startswith('linux') and os.uname().machine in ('x86_64','amd64'):
        cmd+=['-mprefer-vector-width=512']
    if args.plain:
        cmd+=['-DPLAIN','-DSCALAR']
    if args.ubsan:
        cmd+=['-O1','-fsanitize=undefined','-fno-sanitize-recover=all']
    cmd+=[source,'-o',str(out)]
    print(' '.join(cmd),flush=True)
    subprocess.run(cmd,check=True)

def validate(z,r,code):
    need(len(z)==len(FIELDS) and (z[0],code) in [('PASS',0),('INCOMPLETE',1)],'bad result')
    data=dict(zip(FIELDS,z))
    for k in ('index','child','root','mode','penalty','threshold','gap','mirror'):
        need(int(data[k])==int(r[k]),'argument mismatch '+k)
    need(int(data['mask'],16)==int(r['mask'],16),'wrong mask')
    data['bins']=r['bins']
    data['limit']=r['limit']
    def total(*keys):
        return sum(int(data[k]) for k in keys)
    leaves=total('central','other')
    data['terminals']=str(leaves)
    if code==0:
        need(data['stalled']==data['failed']=='0','open leaves')
        need(leaves==1+total('splits','sides','empty_side'),'tree balance')
        need(int(data['other'])==total('empty','sweep','empty_side','empty_central','empty_binary'),'terminal reasons')
    else:
        need(total('stalled','failed')>0,'unexplained failure')
    return data

def run(exes,r):
    cmd=[str(exes[int(r['bins'])])]+[str(int(r[k])) for k in COORD]
    p=subprocess.run(cmd,encoding='utf8',stdout=subprocess.PIPE)
    return validate(p.stdout.split(),r,p.returncode)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,default=min(os.cpu_count() or 1,4))
    parser.add_argument('--cxx',default='g++')
    parser.add_argument('--portable',action='store_true')
    parser.add_argument('--plain',action='store_true')
    parser.add_argument('--ubsan',action='store_true')
    parser.add_argument('--classes',type=int,nargs='+')
    parser.add_argument('--out',type=Path,help='new CSV path for the run, flushed after each case')
    parser.add_argument('--controls',action='store_true')
    group=parser.add_mutually_exclusive_group()
    group.add_argument('--exact-subset',action='store_true',help='replay only the saved side-6 exclusions')
    group.add_argument('--try-six',action='store_true',help='research run, force every requested row to margin zero')
    parser.add_argument('--remaining',action='store_true',help='with --try-six, skip classes in the supplied zero-margin subset')
    parser.add_argument('--chains',action='store_true',help='with --try-six, switch to 64 bins and both chain tests')
    parser.add_argument('--penalty',type=int,help='only with --try-six, override the branch penalty in thousandths (1 to 500)')
    parser.add_argument('--batch',type=int,nargs=2,metavar=('FIRST','LAST'),
                        help='take this inclusive 1-based rank range in six-open.csv, requires --remaining')
    parser.add_argument('--limit',type=int,help='override the per-class node limit')
    args=parser.parse_args()
    if args.out:
        args.out=args.out.resolve()
        need(not args.out.exists(),'choose an unused output path')
    os.chdir(ROOT)
    t=time.monotonic()
    need(args.jobs>0,'jobs')
    for f,h in SOURCE.items():
        need(hashlib.sha256(Path(f).read_bytes()).hexdigest()==h,f)
    full=not args.exact_subset
    rows=read('schedule.csv' if full else 'exact-subset.csv',full)
    if args.batch:
        need(args.remaining and args.classes is None,'--batch requires --remaining and no --classes')
    if args.chains or args.remaining:
        need(args.try_six,'--remaining and --chains require --try-six')
    if args.remaining:
        full=False
        saved=read('exact-subset.csv',False)
        need(all(int(r['gap'])==0 for r in saved),'nonzero gap')
        skip={int(r['index']) for r in saved}
        remaining={int(r['index']):r for r in rows if int(r['index']) not in skip}
        with open('six-open.csv',newline='')as f:
            queue=list(csv.DictReader(f))
        ids=[int(r['index']) for r in queue]
        need(len(ids)==len(remaining) and set(ids)==set(remaining),'incorrect remaining queue')
        for q,j in enumerate(queue,1):
            need(int(j['rank'])==q and j['mask']==remaining[ids[q-1]]['mask'],'queue')
        rows=[remaining[i] for i in ids]
        if args.batch:
            first,last=args.batch
            need(1<=first<=last<=len(rows),'rank range')
            rows=rows[first-1:last]
    if args.classes is not None:
        full=False
        selected=set(args.classes)
        rows=[r for r in rows if int(r['index']) in selected]
        need(len(rows)==len(selected),'unknown class')
    need(len(rows)>0,'empty selection')
    if args.exact_subset:
        need(all(int(r['gap'])==0 for r in rows),'nonzero gap')
    if args.try_six:
        for r in rows:
            r['gap']='0'
            if args.chains:
                r.update(bins='64',mode='61189',penalty='90',threshold='6000')
    if args.penalty is not None:
        need(args.try_six and 1<=args.penalty<=500,'penalty requires --try-six and a value between 1 and 500')
        for r in rows:r['penalty']=str(args.penalty)
    if args.limit is not None:
        need(0<=args.limit<10**9,'limit')
        for r in rows:r['limit']=str(args.limit)
    goal=max(int(r['gap']) for r in rows)
    print('Classes',len(rows),'largest wall margin',goal,flush=True)
    for f in ('data/cover6.py','start.py'):
        subprocess.run([sys.executable,'-IB',f],check=True)
    with tempfile.TemporaryDirectory() as td:
        tmp=Path(td)
        exes={}
        data=subprocess.check_output([sys.executable,'-IB','known.py'])
        for b in sorted(set(int(r['bins']) for r in rows)):
            exe=tmp/('s30_'+str(b))
            if args.controls:
                build(tmp/'tests',b,'controls.cc',args)
                subprocess.run([str(tmp/'tests')],input=data,check=True)
            build(exe,b,'check.cc',args)
            exes[b]=exe
            negative=subprocess.run([str(exe),'258','6','13','0','3989','65','5500','0'],stdout=subprocess.PIPE)
            need(negative.returncode==1 and negative.stdout.startswith(b'INCOMPLETE '),'zero budget')
        if not args.remaining:
            rows.sort(key=lambda r:-float(r['cost']))
        records=[]
        f=args.out.open('x',newline='') if args.out else None
        try:
            if f:
                w=csv.DictWriter(f,fieldnames=COLUMNS)
                w.writeheader()
            with ThreadPoolExecutor(max_workers=args.jobs) as pool:
                tasks=[pool.submit(run,exes,r) for r in rows]
                try:
                    for a in as_completed(tasks):
                        rec=a.result()
                        records.append(rec)
                        if f:
                            w.writerow(rec)
                            f.flush()
                        if len(records)%50==0 or len(records)==len(rows):
                            print(f'{len(records)}/{len(rows)}    {time.monotonic()-t:.1f} s',flush=True)
                except BaseException:
                    for a in tasks:a.cancel()
                    raise
        finally:
            if f:f.close()
    print('Search CPU %.2f s, max per-process RSS %d KiB, terminals %d, elapsed %.1f s'%(
        sum(float(r['cpu'])for r in records),max(int(r['rss_kib'])for r in records),sum(int(r['terminals'])for r in records),time.monotonic()-t))
    bad=[int(r['index']) for r in records if r['status']!='PASS']
    if bad:
        print('INCOMPLETE',len(bad),'open cases, beginning with',sorted(bad)[:12])
        sys.exit(1)
    if full:
        print('FULL PASS 2751 classes. s(30) >=', Fraction(6000000-2*goal,1000000))
    else:
        print('SUBSET PASS',len(records),'classes. No global bound inferred.')
if __name__=='__main__':main()
