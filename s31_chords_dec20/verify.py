#!/usr/bin/env python3
"""Offline verification of the 33-mark chord proof. Python 3.9+ and g++."""
import argparse, csv, hashlib, itertools, json, os, platform, subprocess, sys
import tempfile, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
try:
    import resource
except ImportError:
    resource = None

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'data'
INPUT = {
    'classes.csv': 'ad47ca604ff56c9da7d566150ea797940f7ed854e7c84bdc8362c59ecbc74028',
    'initial-64': '55f320de1f4df00e8f85deaaad067c9ef65cccc5b9d520ad743a3bac59a01526',
    'cert-64': '7d0d3eed29947bcf3590333b8ecfffd2680e5455007fefa5556f3603c2d94176',
    'cover6.py': 'ce83884ff3a49c97eaaa1a8cad69cddbe841898ceb2527a340e9f051a4dcdd8c'
}
FIELDS = ('status class_id mask mirror child_rounds root_rounds mode penalty nodes '
          'central sides other_terminals empty_tile sweep depth stalled failed '
          'search_seconds root_seconds sources threshold line_nodes bisections '
          'empty_side empty_central empty_bisection peak_kib').split()

def require(condition, label):
    if not condition:
        raise RuntimeError(label)

def stamp():
    cpu = time.process_time()
    if resource is not None:
        usage = resource.getrusage(resource.RUSAGE_CHILDREN)
        cpu += usage.ru_utime + usage.ru_stime
    return (time.perf_counter(), cpu)

def elapsed(start):
    now = stamp()
    return dict(wall_s=round(now[0]-start[0],6),
                cpu_s=round(now[1]-start[1],6) if resource is not None else None)

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def inspect_inputs():
    for name, value in INPUT.items():
        require(digest(DATA/name)==value, 'input digest mismatch '+name)
    # Choose the lexicographically first vacancy pair of every mirror orbit.
    pairs = list(itertools.combinations(range(33), 2))
    reflect = lambda k: 3*(10-k//3)+k%3
    orbit = lambda pair: tuple(sorted(map(reflect,pair)))
    fixed = sum(orbit(p)==p for p in pairs)
    reps = {min(p,orbit(p)) for p in pairs}
    masks = sorted(((1<<33)-1) ^ (1<<i) ^ (1<<j) for i,j in reps)
    require((len(pairs),fixed,len(masks))==(528,18,273),'class census')
    with (DATA/'classes.csv').open() as f:
        rows = list(csv.DictReader(f))
    require([(int(r['index']),int(r['mask'],16)) for r in rows]==list(enumerate(masks)),
            'upstream mask mismatch')
    with (ROOT/'schedule.csv').open() as f:
        cfg = list(csv.DictReader(f))
    require([int(r['index']) for r in cfg]==list(range(273)), 'schedule coverage')
    print('PASS 528 vacancy pairs, 18 fixed, 273 classes. All masks agree.',flush=True)
    return rows,cfg

def run(args):
    p = subprocess.run(args,cwd=DATA,text=True,stdout=subprocess.PIPE)
    if p.returncode:
        raise RuntimeError('command failed '+str(args)+'\n'+p.stdout)
    return p.stdout.strip()

def one(exe, idx, ref, cfg):
    f = cfg[idx]
    args = [int(f[k]) for k in ('child','root','limit','mode','penalty','threshold')]
    raw = run([str(exe),str(idx),*map(str,args)]).split()
    require(len(raw)==len(FIELDS),'short result')
    row = {k:v if k in ('status','mask') else float(v) if k.endswith('_seconds')
           else int(v) for k,v in zip(FIELDS,raw)}
    require(row['status']=='PASS' and row['class_id']==idx and
            row['mask']==ref[idx]['mask'] and not (row['failed'] or row['stalled']),
            'class mismatch or incomplete check')
    require([row[k] for k in ('child_rounds','root_rounds','mode','penalty','threshold')]
            ==args[:2]+args[3:], 'parameters')
    row['terminals'] = row['other_terminals'] + row['central']
    require(row['terminals']==1+row['sides']+row['empty_side']+row['bisections'],
            'branch balance')
    require(row['other_terminals']==sum(row[k] for k in
                ('empty_tile','sweep','empty_side','empty_central','empty_bisection')),
            'closure balance')
    return row

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,default=min(4,os.cpu_count() or 1))
    parser.add_argument('--classes',type=int,nargs='+',help='optional subset of class IDs')
    parser.add_argument('--plain',action='store_true',help='test all finite arc planes')
    parser.add_argument('--portable',action='store_true',help='omit host-specific compiler flags')
    parser.add_argument('--out',type=Path,help='write a new evidence directory')
    parser.add_argument('--cxx',default=os.environ.get('CXX','g++'))
    a = parser.parse_args()
    start = stamp()
    ids = list(range(273)) if a.classes is None else sorted(set(a.classes))
    require(1<=a.jobs<=273 and ids and min(ids)>=0 and max(ids)<273,'bad parameters')
    if a.out:
        a.out.mkdir(parents=True,exist_ok=False)
    ref,cfg = inspect_inputs()
    flags = ['-std=c++17','-O3','-ffp-contract=off']
    if not a.portable:
        flags += ['-march=native']
        if platform.machine().lower() in ('x86_64','amd64'):
            flags += ['-mprefer-vector-width=512']
    if a.plain:
        flags += ['-DPLAIN']
    info = dict(jobs=a.jobs,flags=flags,compiler=run([a.cxx,'--version']).splitlines()[0],
                python=sys.version.split()[0],platform=platform.platform(),cpu=platform.processor(),
                source={f:digest(ROOT/f) for f in ('check.cc','verify.py','start.py','controls.cc','schedule.csv')},
                input_sha256=INPUT)
    if sys.platform.startswith('linux') and Path('/proc/cpuinfo').exists():
        info['cpu'] = next((s.split(':',1)[1].strip() for s in
            Path('/proc/cpuinfo').read_text().splitlines() if s.startswith('model name')),info['cpu'])
    print(info['cpu'],info['compiler'],flags,flush=True)
    with tempfile.TemporaryDirectory() as d:
        path = Path(d)
        exe = path/('check.exe' if os.name=='nt' else 'check')
        tests = path/('controls.exe' if os.name=='nt' else 'controls')
        t=stamp()
        for source,binary in [('check.cc',exe),('controls.cc',tests)]:
            run([a.cxx,*flags,str(ROOT/source),'-o',str(binary)])
        info['build']=elapsed(t)
        t=stamp()
        info['controls']=run([str(tests)])
        print(info['controls'],flush=True)
        info['control_time']=elapsed(t)
        for name,src in [('cover',DATA/'cover6.py'),('initial',ROOT/'start.py')]:
            t=stamp()
            info[name+'_log']=run([sys.executable,'-I','-B',str(src)])
            print(info[name+'_log'],flush=True)
            info[name]=elapsed(t)
        # Heavier classes go first. Ordering has no mathematical role.
        t=stamp()
        results=[]
        order=sorted(ids,key=lambda i:-int(cfg[i]['priority']))
        with ThreadPoolExecutor(max_workers=a.jobs) as pool:
            jobs=[pool.submit(one,exe,i,ref,cfg) for i in order]
            for f in as_completed(jobs):
                r=f.result()
                results.append(r)
                print('%3d/%d  class %3d  PASS  %6d terminals  %.3fs search' %
                      (len(results),len(ids),r['class_id'],r['terminals'],r['search_seconds']),flush=True)
        info['geometry']=elapsed(t)
    results.sort(key=lambda r:r['class_id'])
    require([r['class_id'] for r in results]==ids,'missing result')
    info['classes']=len(ids)
    info['scope']='FULL' if len(ids)==273 else 'PARTIAL'
    info['totals']={k:sum(r[k] for r in results) for k in
        ('nodes','line_nodes','bisections','sides','terminals','central','empty_tile','sweep',
         'empty_side','empty_central','empty_bisection','stalled','failed','sources')}
    info['max_depth']=max(r['depth'] for r in results)
    info['peak_single_worker_kib']=max(r['peak_kib'] for r in results)
    info['search_seconds']=round(sum(r['search_seconds'] for r in results),6)
    if a.out:
        with (a.out/'classes.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=results[0].keys())
            w.writeheader()
            w.writerows(results)
    info['overall']=elapsed(start)
    if a.out:
        (a.out/'summary.json').write_text(json.dumps(info,indent=2)+'\n')
    print(info['scope'],'PASS',info['classes'],'classes',info['totals'],flush=True)
    print('Overall',info['overall'],'Geometry',info['geometry'],
        'Largest Linux worker KiB',info['peak_single_worker_kib'],flush=True)

if __name__=='__main__':
    main()
