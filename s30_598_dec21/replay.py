#!/usr/bin/env python3
"""Regenerate all 2,751 exclusions for 5.98. Partial runs cannot report FULL PASS."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import runpy
import subprocess as sp
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

ROOT=Path(__file__).resolve().parent
BASE=ROOT/'original'
V=runpy.run_path(str(BASE/'verify.py'))
C=runpy.run_path(str(BASE/'compare.py'))
need=V['need']
meshes=(56,64)

def log(*a):
    print(*a,flush=True)

def checksum(folder):
    for line in (folder/'SHA256SUMS').read_text().splitlines():
        h,name=line.split('  ',1)
        need(hashlib.sha256((folder/name).read_bytes()).hexdigest()==h,'changed file '+name)

def load():
    checksum(ROOT)
    checksum(BASE)
    for name,h in V['SOURCE'].items():
        need(hashlib.sha256((BASE/name).read_bytes()).hexdigest()==h,'changed input '+name)
    rows=V['read'](BASE/'schedule.csv',True)
    need(len(rows)==2751 and all(int(r['gap'])==10000 for r in rows),'5.98 scope')
    need({int(r['bins']) for r in rows}==set(meshes),'meshes')
    return sorted(rows,key=lambda r:float(r['cost']))

def select(rows,args):
    if args.bench:
        return [rows[(2*i+1)*len(rows)//128] for i in range(64)][::-1]
    if args.smoke:
        return [r for r in rows if int(r['index']) in (2361,2490)][::-1]
    # Submit the largest estimated jobs first, without a synchronization
    # barrier between a benchmark and the rest of the proof.
    return rows[::-1]

def build(b,exe,args):
    flags=[args.cxx,'-std=c++17','-O3','-DNDEBUG','-DBINS='+str(b)]
    if not args.portable:
        flags+=['-march=native']
        if os.uname().machine in ('x86_64','amd64') and 'clang' not in args.cxx:
            flags+=['-mprefer-vector-width=512']
    if args.ubsan:
        flags+=['-O1','-fsanitize=undefined','-fno-sanitize-recover=all']
    flags += [str(ROOT/'driver.cc'),'-o',str(exe)]
    log(' '.join(flags))
    sp.run(flags,check=True)
    neg=sp.run([exe,'258','6','13','0','3989','65','5500','0'],stdout=sp.PIPE)
    need(neg.returncode==1 and neg.stdout.startswith(b'INCOMPLETE '),'zero budget problem')
    log('PASS zero-budget negative control on mesh',b)
    for mode in ('controls','audit'):
        data=sp.check_output([sys.executable,'-IB','known.py']) if mode=='controls' else b''
        out=sp.run([exe,mode],input=data,stdout=sp.PIPE,check=True)
        log('Mesh',b,mode,'\n'+out.stdout.decode('utf-8').strip())

def prereqs(args,exes):
    with ThreadPoolExecutor(min(args.jobs,4)) as pool:
        tests=[pool.submit(build,b,exes[b],args) for b in meshes]
        for name in ('start.py','data/cover6.py'):
            tests.append(pool.submit(sp.run,[sys.executable,'-IB',name],check=True))
        for t in as_completed(tests):
            t.result()

def audit_results(csv_path,rows):
    # The reference file is read for comparison only after the actual run.
    got=C['read'](csv_path)
    ref=C['read'](BASE/'schedule-counts.csv')
    keys={int(row['index']) for row in rows}
    need(set(got)==keys and len(got)==len(rows),'incomplete output')
    need(set(ref)==set(range(2751)),'incomplete reference')
    need(C['compare']({i:ref[i] for i in keys},got)==0,'integer mismatch')
    return list(got.values())

def run(rows,args,exes,path):
    start=time.monotonic()
    weight=sum(float(r['cost']) for r in rows)
    finished=0
    count=0
    last=start
    with path.open('x',newline='') as f,ThreadPoolExecutor(args.jobs) as pool:
        writer=csv.DictWriter(f,fieldnames=V['COLUMNS'])
        writer.writeheader()
        futures={pool.submit(V['run'],exes,r):r for r in rows}
        try:
            for a in as_completed(futures):
                rec=a.result()
                writer.writerow(rec)
                f.flush()
                need(rec['status']=='PASS','incomplete case '+rec['index'])
                count+=1
                finished+=float(futures[a]['cost'])
                now=time.monotonic()
                if count==len(rows) or now-last>=12 or count%100==0:
                    last=now
                    line=f'{count}/{len(rows)} classes complete in {now-start:.1f} s'
                    if count>=args.jobs*3 and count<len(rows) and len(rows)==2751:
                        eta=(now-start)*max(0,weight/finished-1)
                        line+=f', roughly {eta/60:.1f} min left by recorded work'
                    log(line)
        except BaseException:
            for a in futures:
                a.cancel()
            raise
    return time.monotonic()-start

def main():
    cpus=len(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else (os.cpu_count() or 1)
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,default=min(64,cpus),
                        help='parallel cases, default all available logical CPUs, capped at 64')
    parser.add_argument('--out',type=Path,help='new run CSV, default a fresh timestamped file')
    parser.add_argument('--cxx',default='g++')
    parser.add_argument('--portable',action='store_true',help='omit native CPU flags')
    parser.add_argument('--ubsan',action='store_true',help='compile with undefined behavior checks')
    sample=parser.add_mutually_exclusive_group()
    sample.add_argument('--smoke',action='store_true',help='controls and two cases, no proof')
    sample.add_argument('--bench',action='store_true',help='controls and 64 cost quantiles, no proof')
    args=parser.parse_args()
    need(args.jobs>=1,'worker count')
    part='bench' if args.bench else 'smoke' if args.smoke else 'full'
    path=(args.out or Path(time.strftime('s30-'+part+'-%Y%m%d-%H%M%S.csv'))).resolve()
    need(not path.exists() and path.parent.is_dir(),'choose an unused CSV path in an existing folder')
    then=time.monotonic()
    os.chdir(BASE)
    allrows=load()
    rows=select(allrows,args)
    log('5.98 replay,',part,len(rows),'classes,',args.jobs,'workers. Output',path.name)
    with tempfile.TemporaryDirectory() as td:
        exes={b:Path(td)/('s30_'+str(b)) for b in meshes}
        prereqs(args,exes)
        setup=time.monotonic()-then
        log('Setup and controls passed in %.1f s'%setup)
        elapsed=run(rows,args,exes,path)
    got=audit_results(path,rows)
    def total(k):
        return sum(int(z[k]) for z in got)
    log('Nodes',total('nodes'),'terminals',total('terminals'),'stalled',total('stalled'),'failed',total('failed'))
    log('Class CPU %.3f s, class wall %.3f s, end-to-end %.3f s, largest search process %d KiB'%
        (sum(float(z['cpu']) for z in got),elapsed,time.monotonic()-then,max(int(z['rss_kib']) for z in got)))
    if args.bench:
        projection=elapsed*sum(float(r['cost']) for r in allrows)/sum(float(r['cost']) for r in rows)
        log('Estimated full time at this throughput including setup %.1f minutes. This is a sample estimate.'%
            ((setup+projection)/60))
    if args.smoke or args.bench:
        log('SUBSET PASS',len(got),'classes. No global bound inferred.')
        return
    need(len(got)==2751 and total('nodes')==314078 and total('terminals')==1902504,'totals')
    log('FULL PASS 2751 classes. s(30) >= 299/50 (5.98)')

if __name__=='__main__':
    main()
