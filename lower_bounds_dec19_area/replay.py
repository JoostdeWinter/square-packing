"""Verify the area certificates, and optionally the supporting line certificates."""
import argparse, csv, hashlib, os, re, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed
import time
from pathlib import Path
from fractions import Fraction as Q
import fast
from verify import read_log, charge, check_range
from area import M, G, require, ceil

ROOT = Path(__file__).resolve().parent


def budget(n,mass):
    """Only symmetric, nonnegative schedules with an affordable total are allowed."""
    raw=(ROOT/f'allowances/{n}.txt').read_text().splitlines()
    base,count=map(int,raw[0].split())
    require(0<=base<M and count==len(raw)-1 and count<=1024,'malformed allowance schedule')
    extra={}
    for line in raw[1:]:
        i,j,value=map(int,line.split())
        require(0<=i<32 and 0<=j<32 and (i,j) not in extra,'invalid allowance index')
        require(0<value<M-base,'invalid allowance')
        extra[i,j]=value
    require(all(extra.get((j,i))==v for (i,j),v in extra.items()),'asymmetric allowances')
    cost=Q(n*base+4*sum(extra.values()),M)
    require(mass+cost<n,'nonpositive proof margin')
    # Serialize the checked integers canonically for C++.
    text=f'{base} {count}\n'+''.join(f'{i} {j} {v}\n' for (i,j),v in sorted(extra.items()))
    return cost,text


def inspect(row):
    n,L,total,rule,body=fast.inspect(row)
    cost,limits=budget(n,total)
    return n,L,total+cost,rule,body+limits



def parallel(runs, binary, jobs, logdir):
    # Stored node counts influence only work partitioning and scheduling.
    tasks, records, raw, needed, failed = [], {}, {}, {}, set()
    for n,L,total,rule,body in runs:
        old=read_log((ROOT/f'benchmark/fast/{n}.txt').read_text(),1,0,rule)
        sizes=[old[j][0][0] for j in range(84)]
        stride=min(84, max(jobs if len(runs)<jobs else 1, (sum(sizes)+1599999)//1600000))
        records[n],raw[n],needed[n]={},[],stride
        for i in range(stride):
            tasks.append((sum(sizes[i::stride]),n,i,stride,rule,body))
    tasks.sort(reverse=True)
    next_report=time.monotonic()+15
    def part(task):
        _,n,i,stride,rule,body=task
        p=subprocess.run([str(binary),str(i),str(stride)],input=body,text=True,stdout=subprocess.PIPE)
        if p.returncode==1:
            print(f'Undecided n={n}, offset={i}, stride={stride}',flush=True)
            return n,None,None
        p.check_returncode()
        return n,read_log(p.stdout,stride,i,0),p.stdout
    lookup={a[0]:a for a in runs}
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for fut in as_completed([pool.submit(part,t) for t in tasks]):
            n,group,output=fut.result()
            needed[n]-=1
            if group is None:
                failed.add(n)
            else:
                require(records[n].keys().isdisjoint(group),'root repeated')
                records[n].update(group)
                if logdir:
                    raw[n].extend(output.splitlines()[:-1])
            if time.monotonic()>=next_report:
                roots=sum(map(len,records.values()))
                print(f'Progress {roots}/{84*len(runs)} angular roots checked',flush=True)
                next_report=time.monotonic()+30
            if needed[n] or n in failed: continue
            _,L,total,rule,body=lookup[n]
            loss,bins,leaves=charge(records[n])
            gap=n-total-Q(loss,M)
            if gap<=0:
                failed.add(n)
                continue
            if logdir:
                rows=sorted(raw[n],key=lambda s:int(s.split()[1 if s.startswith('D ') else 0]))
                data='\n'.join(rows)+'\nEND 0 1\n'
                require(read_log(data,1,0,0)==records[n],'log serialization failed')
                (logdir/f'{n}.txt').write_text(data)
            print(f'PASS s({n}) > {L}, 84 intervals, {leaves} leaves, adjusted margin {float(gap):.9g}',flush=True)
    require(not any(needed.values()),'unfinished task')
    require(not failed,f'unverified boards {sorted(failed)}')

def cpu():
    try:
        import resource
    except ImportError:
        return None
    r=resource.getrusage(resource.RUSAGE_CHILDREN)
    return time.process_time()+r.ru_utime+r.ru_stime

def report(start,elapsed):
    message=f'{time.monotonic()-elapsed:.2f} wall seconds'
    if start is not None:
        cost=cpu()-start
        message+=f', {cost:.2f} CPU seconds ({cost/3600:.5f} CPU hours)'
    print(message,flush=True)



def main():
    start,elapsed=cpu(),time.monotonic()
    if not __debug__: raise SystemExit('Run with assertions enabled.')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--new',action='store_true',help='check only the new area results')
    p.add_argument('--audit',action='store_true',help='check hashes, arithmetic and stored receipts only')
    p.add_argument('--n',type=int,nargs='+',help='select area or line certificates')
    p.add_argument('--jobs',type=int,default=4,choices=range(1,65),metavar='1..64')
    p.add_argument('--cxx',default=os.environ.get('CXX','g++'))
    p.add_argument('--portable',dest='native',action='store_false',help='omit -march=native')
    p.add_argument('--logs',type=Path,help='write fresh fast area logs into a new directory')
    p.add_argument('--sanitize',action='store_true',help='check undefined behavior')
    o=p.parse_args()
    for rec in (ROOT/'SHA256SUMS').read_text().splitlines():
        h,f=rec.split('  ',1)
        require(hashlib.sha256((ROOT/f).read_bytes()).hexdigest()==h,'digest mismatch '+f)
    with (ROOT/'bounds.csv').open() as f: table=list(csv.DictReader(f))
    fresh=[int(row['n']) for row in table]
    require(fresh==sorted(set(fresh)) and len(fresh)>0,'new count list')
    with (ROOT/'prior.csv').open() as f: old=list(csv.DictReader(f))
    require(len(old)==32 and not set(fresh).intersection(int(r['n'])for r in old),'previous count list')
    table=sorted(table+old,key=lambda r:int(r['n']))
    ids=[int(row['n']) for row in table]
    require(ids and ids==sorted(set(ids)), 'bad count list')
    line_ids=sorted(int(a.name) for a in (ROOT/'lines/data').iterdir() if a.is_dir())
    require(not (o.new and o.n),'select --new or --n')
    # A certificate that excludes n tiles also excludes every larger count.
    with (ROOT/'improvements.csv').open() as f: changes=list(csv.DictReader(f))
    lookup={int(row['n']):Q(row['side']) for row in table}
    consequences = {}
    require([int(r['n']) for r in changes if r['method']=='direct']==fresh, 'direct changes')
    for r in changes:
        m,k=int(r['n']),int(r['proof_n'])
        require(k in fresh and m>=k and r['relation']=='>' and lookup[k]==Q(r['side']), 'invalid deduction')
        require(Q(r['side'])-Q(r['previous'])==Q(r['gain'])>0, 'incorrect gain')
        require(Q(r['side'])**2-m==Q(r['empty_area']), 'empty area')
        if m>k:
            require(r['method']=='monotonicity' and m not in lookup and m not in consequences, 'duplicate deduction')
            consequences[m]=k
        else:
            require(r['method']=='direct', 'invalid direct row')
    # Removal results that rest on one of the 32 earlier area certificates (Public-comparison.csv).
    with (ROOT/'Public-comparison.csv').open() as f: public=list(csv.DictReader(f))
    for r in public:
        if r['basis']!='removal of squares': continue
        m,k=int(r['n']),int(r['certificate_n'])
        require(k in lookup and m>k and m not in lookup and r['relation']=='>' and lookup[k]==Q(r['lower_bound']), 'invalid removal row')
        require(consequences.setdefault(m,k)==k, 'conflicting removal row')
    select=set(fresh if o.new else o.n or ids+line_ids)
    select={consequences.get(n,n) for n in select}
    require(select<=set(ids+line_ids),'requested count missing')
    if o.logs and not o.audit: o.logs.mkdir(parents=True,exist_ok=False)
    runs=[inspect(r) for r in table if int(r['n']) in select]
    if not o.n and not o.new: check_range(table)
    print('AUDIT PASS',len(runs),'area certificates',flush=True)
    if runs and not o.audit:
        with tempfile.TemporaryDirectory() as tmp:
            binary=Path(tmp)/('cover.exe' if os.name=='nt' else 'cover')
            flags=['-std=c++17','-O3','-UNDEBUG']
            if o.native:flags+=['-march=native']
            if o.sanitize:flags+=['-fsanitize=undefined','-fno-sanitize-recover=all']
            if os.name=='nt':flags+=['-Wl,--stack,67108864']
            subprocess.run([o.cxx,*flags,str(ROOT/'v2src/cover.cpp'),'-o',str(binary)],check=True)
            parallel(runs,binary,o.jobs,o.logs)
            if select.intersection(line_ids): report(start,elapsed)
    lines=sorted(select.intersection(line_ids))
    if lines:
        opt=(['--audit'] if o.audit else [])+(['--sanitize'] if o.sanitize else [])+([] if o.native else ['--portable'])
        subprocess.run([sys.executable,'-B',str(ROOT/'lines/verify.py'),'--jobs',str(o.jobs),'--n',*map(str,lines),*opt],
                       env=dict(os.environ,CXX=o.cxx),check=True)
    if not o.audit:
        for m,k in consequences.items():
            if k in select and (not o.n or m in o.n):
                print(f'PASS s({m}) >= s({k}) > {lookup[k]} by deletion.')
    if o.audit:print('No geometry replay requested.')
    else:print('COMPLETE',len(runs),'area proofs and',len(lines),'supporting line proofs.')
    report(start,elapsed)
if __name__=='__main__':main()
