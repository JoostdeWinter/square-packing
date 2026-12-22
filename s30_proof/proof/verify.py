#!/usr/bin/env python3
"""Replay the zero-margin computation from scratch. Python 3.10+ and g++.
The schedule supplies search parameters. All terminal counts are outputs.
Includes the ordinary and conditional searches adapted from Joost de Winter's verify.py and replay.py, under LICENSE.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from fractions import Fraction
import hashlib
import itertools
import os
from pathlib import Path
import subprocess as sp
import sys
import tempfile
import time

ROOT=Path(__file__).resolve().parent
FULL=(1<<33)-1
TABLE='55f320de1f4df00e8f85deaaad067c9ef65cccc5b9d520ad743a3bac59a01526'
ARGS='index child root limit mode penalty threshold gap'.split()
KEYS=('status index mask mirror child root mode penalty nodes central sides other '
      'empty sweep depth stalled failed cpu initial_cpu sources threshold lines splits '
      'empty_side empty_central empty_binary rss_kib gap fine fine_closed').split()
COLUMNS=KEYS+['bins','limit','terminals']
COMPARE=[k for k in COLUMNS if k not in ('rss_kib','cpu','initial_cpu')]
def need(test,msg):
    if not test:raise ValueError(msg)
def masks():
    def reflect(m):
        return sum(((m>>i)&1) << (30-3*(i//3)+i%3) for i in range(33))
    all_m={FULL-sum(1<<k for k in v) for v in itertools.combinations(range(33),3)}
    reps=sorted(m for m in all_m if m<=reflect(m))
    need(len(reps)==2751 and len(all_m)==5456 and all_m==set(reps)|{reflect(m) for m in reps},'coverage')
    need(sum(reflect(m)==m for m in reps)==46,'fixed count')
    cut=[next((i for i in (16,15,17) if m>>i&1),-1) if m==reflect(m) else -1 for m in reps]
    need(sum(y>=0 for y in cut)==45,'mirror count')
    return reps,cut

def schedule(file,full=True):
    rep,cut=masks()
    tasks={}
    with open(file,newline='') as f:
        for r in csv.DictReader(f):
            i=int(r['index'])
            need(0<=i<len(rep) and i not in tasks and int(r['mask'],16)==rep[i],'incorrect mask or repeated index')
            r['mirror']=str(cut[i])
            need(int(r['bins']) in (56,64),'invalid mesh')
            need(0<=int(r['gap'])<=500000,'wall margin')
            need(0<int(r['child'])<=100 and 0<int(r['root'])<=100 and 0<int(r['limit'])<=1000000,'budget')
            need(0<int(r['penalty'])<=500 and 0<=int(r['threshold'])<=1000000,'heuristic')
            need(int(r['mode']) in {3989,12037,28421,61189,454405,978693,1044229,9367301,9432837,26144517,26210053,2027269,4124421,3075845,4124417,12513029,10415877,2027265},'unknown mode')
            tasks[i]=r
    if full:need(len(tasks)==2751,'incomplete schedule')
    return tasks

def checked(z,r):
    need(len(z)==len(KEYS) and z[0]=='PASS','unfinished or malformed result '+str(z))
    d=dict(zip(KEYS,z))
    for k in ('index','child','root','mode','penalty','threshold','gap','mirror'):
        need(int(d[k])==int(r[k]),'argument mismatch '+k)
    need(int(d['mask'],16)==int(r['mask'],16),'wrong mask')
    d['bins']=r['bins']
    d['limit']=r['limit']
    def total(*keys):
        return sum(int(d[k]) for k in keys)
    leaves=total('central','other')
    d['terminals']=str(leaves)
    for k in 'nodes central sides other empty sweep depth sources lines splits empty_side empty_central empty_binary fine fine_closed'.split():
        need(int(d[k])>=0,'negative count')
    need(d['stalled']==d['failed']=='0','open leaves')
    need(int(d['nodes'])<=int(d['limit']),'work budget')
    need(leaves==1+total('splits','sides','empty_side'),'tree balance')
    need(int(d['other'])==total('empty','sweep','empty_side','empty_central','empty_binary'),'terminal reasons')
    return d

def integrity():
    need(hashlib.sha256((ROOT/'data/initial-64').read_bytes()).hexdigest()==TABLE,'input hash')
    for line in (ROOT/'SHA256SUMS').read_text().splitlines():
        h,name=line.split(None,1)
        need(hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==h,'changed file '+name)
    print('PASS file hashes',flush=True)

def build(exe,source,b,a):
    flags=[a.cxx,'-std=c++17','-O3','-DBINS='+str(b)]
    if not a.portable:flags+=['-march=native']
    if a.scalar:flags+=['-DSCALAR','-DPLAIN']
    if a.ubsan:flags+=['-O1','-fsanitize=undefined','-fno-sanitize-recover=all']
    sp.run(flags+[source,'-o',str(exe)],check=True)

def preliminaries(a,exes,tmp):
    for cmd in [['cover.py'],['initial.py','data/initial-64']]:
        sp.run([sys.executable,'-IB']+cmd,check=True)
    data=sp.check_output([sys.executable,'-IB','known.py'])
    for b,exe in exes.items():
        print('Checking',b,'bins',flush=True)
        build(exe,'driver.cc',b,a)
        neg=sp.run([exe,'258','6','13','0','3989','65','5500','0'],stdout=sp.PIPE)
        need(neg.returncode==1 and neg.stdout.startswith(b'INCOMPLETE '),'zero budget did not stop')
        sp.run([exe,'controls'],check=True,input=data)
        sp.run([exe,'audit'],check=True)
    edge=tmp/'edges'
    build(edge,'edges.cc',64,a)
    sp.run([edge],check=True)
    test=tmp/'mandatory'
    build(test,'mandatory.cc',64,a)
    sp.run([test],check=True)
    print('PASS preliminary checks',flush=True)

def run(exes,r):
    cmd=[exes[int(r['bins'])]]+[str(int(r[k])) for k in ARGS]
    p=sp.run(cmd,encoding='utf8',stdout=sp.PIPE,check=True)
    return checked(p.stdout.split(),r)

def records(file,tasks):
    out={}
    with open(file,newline='') as f:
        for r in csv.DictReader(f):
            i=int(r['index'])
            need(i in tasks and i not in out,'record duplication or unknown index')
            d=checked([r[k] for k in KEYS],tasks[i])
            need(all(r[k]==d[k] for k in COLUMNS),'inconsistent record')
            out[i]=d
    need(set(out)==set(tasks),'missing records')
    return out

def summary(out):
    n=sum(int(r['nodes']) for r in out.values())
    t=sum(int(r['terminals']) for r in out.values())
    g=max(int(r['gap']) for r in out.values())
    print(len(out),'classes,',n,'nodes,',t,'terminals, maximum wall margin',g,flush=True)
    return Fraction(6000000-2*g,1000000)


advanced={}
def combined(partial=False):
    global advanced
    import rotated
    ordinary=schedule("schedule.csv",False)
    refs=records("reference.csv",ordinary)
    advanced=schedule("extra.csv",False)
    need(not advanced.keys()&ordinary.keys(),"repeated extra cases")
    need(all(r["bins"]=="64" for r in advanced.values()),"extra mesh")
    refs.update(records("extra-reference.csv",advanced))
    ordinary.update(advanced)
    others,comparisons,batches=rotated.plans()
    need(not ordinary.keys()&others.keys(),"overlapping schedules")
    wanted=set(range(len(masks()[0])))
    pending=set()
    rep=masks()[0]
    with open('remaining.csv',newline='') as f:
        for r in csv.DictReader(f):
            i=int(r['index'])
            need(i in wanted and i not in pending and int(r['mask'],16)==rep[i],"wrong residual mask")
            need([int(r['vacancy'+k]) for k in '123']==[j for j in range(33) if not(rep[i]>>j)&1],"vacancies")
            pending.add(i)
    need(pending==wanted-ordinary.keys()-others.keys() and len(pending)==0,"wrong residual set")
    order=list(map(int,Path('order').read_text().split()))
    need(set(order[:164])==set(others),"expected 164 conditional classes first")
    need(len(ordinary)-len(advanced)==1034 and len(advanced)==1553,"expected direct proof partition")
    print("Ordinary",len(ordinary)-len(advanced),"extra",len(advanced),"conditional",len(others),"open",len(pending))
    need(all(int(x["gap"])==0 for x in ordinary.values()),"invalid wall margin")
    return ordinary,refs,others,comparisons,batches

def main():
    if not __debug__:raise SystemExit("Use Python without -O")
    os.chdir(ROOT)
    sys.path.insert(0,str(ROOT))
    import rotated
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs",default=1,type=int)
    p.add_argument("--cxx",default="g++")
    p.add_argument("--out",type=Path)
    p.add_argument("--ubsan",action="store_true")
    p.add_argument("--portable",action="store_true")
    p.add_argument("--scalar",action="store_true")
    modes=p.add_mutually_exclusive_group()
    modes.add_argument("--audit-only",action="store_true")
    modes.add_argument("--smoke",action="store_true")
    modes.add_argument("--classes",type=int,nargs="+")
    modes.add_argument("--controls",action="store_true")
    a=p.parse_args()
    need(a.jobs>=1,'invalid worker count')
    t0=time.perf_counter()
    integrity()
    ordinary,refs,others,comparisons,batches=combined(partial=a.controls)
    reference={**refs,**comparisons}
    if a.audit_only:
        summary(reference)
        print("Inventory and stored counts agree. Geometry has not been rerun.")
        return
    if a.controls:
        selected=set()
    elif a.smoke:
        batches.sort(key=lambda t:int(reference[t[0]]["nodes"]))
        selected={batches[0][0]}
        batches=[[batches[0][0]]]
        for b in (56,64):
            choices=[i for i in ordinary if int(ordinary[i]["bins"])==b and i not in advanced]
            if choices:selected.add(min(choices,key=lambda i:int(refs[i]["nodes"])))
        for flag in (True,False):
            choices=[i for i in advanced if bool(int(ordinary[i]["mode"])&8388608)==flag]
            if choices:selected.add(min(choices,key=lambda i:int(refs[i]["nodes"])))
    elif a.classes:
        selected=set(a.classes)
        need(selected<=reference.keys(),"unknown case")
    else:selected=set(reference)
    results={}
    def work(ids):
        if ids[0] in others:
            return rotated.run_batch(exe,ids,others,comparisons)
        i=ids[0]
        backend=direct
        if i in advanced:
            backend={64:deep[bool(int(ordinary[i]["mode"])&8388608)]}
        d=run(backend,ordinary[i])
        for k in COMPARE:need(d[k]==refs[i][k],f"{i} differs at {k}")
        return {i:d}
    with tempfile.TemporaryDirectory()as name:
        tmp=Path(name)
        direct={b:tmp/("checker"+str(b))for b in (56,64)}
        preliminaries(a,direct,tmp)
        exe=rotated.build(a,tmp)
        build(tmp/"extra-controls","ranked-control.cc",64,a)
        sp.run([tmp/"extra-controls","controls"],input=Path("profile_control.in").read_bytes(),check=True)
        sp.run([tmp/"extra-controls","audit"],check=True)
        deep={False:tmp/"direct",True:tmp/"ranked"}
        build(deep[False],"direct.cc",64,a)
        build(deep[True],"ranked-direct.cc",64,a)
        if a.controls:
            print("All controls passed. No scheduled trees replayed.")
            return
        jobs=[[i]for i in selected if i in ordinary]+[g for g in batches if set(g)&selected]
        jobs.sort(key=lambda g:-sum(float(reference[i]["cpu"])for i in g))
        with ThreadPoolExecutor(max_workers=a.jobs)as pool:
            futures=[pool.submit(work,ids)for ids in jobs]
            for k,fut in enumerate(as_completed(futures),1):
                found=fut.result()
                need(not results.keys()&found.keys(),"duplicate result")
                results.update(found)
                if k%50==0 or k==len(futures):
                    print(len(results),"classes checked in",round(time.perf_counter()-t0,1),"seconds",flush=True)
    need(selected<=results.keys(),"missing return value")
    bound=summary(results)
    if a.out:
        with a.out.open('x',newline='')as f:
            w=csv.DictWriter(f,fieldnames=COLUMNS)
            w.writeheader()
            w.writerows(results[i]for i in sorted(results))
    if a.smoke or a.classes:
        print("Subset passed. No global bound from a subset.")
        return
    need(results.keys()==reference.keys() and bound==6,"incomplete scheduled work")
    print("Geometry CPU seconds",round(sum(float(r['cpu'])for r in results.values()),3))
    need(len(results)==2751,"expected 2751 recomputed classes")
    print("FULL PASS. 2751 classes at zero wall margin. s(30) = 6.")
if __name__=="__main__":main()
