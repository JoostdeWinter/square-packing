#!/usr/bin/env python3
"""Replay conditional four-view batches from their initial polygons."""
import argparse
import os
import subprocess as sp
import sys
import tempfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import verify as v

def plans():
    t=v.schedule('views.csv',False)
    r=v.records('views-reference.csv',t)
    order=list(map(int,Path('order').read_text().split()))
    v.need(sorted(order)==list(range(2751)),'invalid class permutation')
    batches=[]
    def add_batches(tasks,file):
        seen=set()
        for line in Path(file).read_text().splitlines():
            ids=list(map(int,line.split()))
            v.need(ids and set(ids)<=set(tasks) and not seen.intersection(ids) and len(ids)==len(set(ids)),'invalid batch')
            seen.update(ids)
            for i in ids:
                v.need(tasks[i]['bins']=='64' and int(tasks[i]['gap'])==0,'invalid geometry')
                v.need(all(tasks[i][f]==tasks[ids[0]][f] for f in v.ARGS[1:]),'mixed settings in a single batch')
            batches.append(ids)
        v.need(set(tasks)==seen,'missing conditional jobs')
    add_batches(t,'views-batches.txt')
    if Path('views-rank.csv').exists():
        extra=v.schedule('views-rank.csv',False)
        check=v.records('views-rank-reference.csv',extra)
        v.need(extra and not extra.keys()&t.keys(),'invalid additional classes')
        add_batches(extra,'views-rank-batches.txt')
        t.update(extra)
        r.update(check)
    return t,r,batches

def build(a,tmp):
    exe=tmp/'sight'
    v.build(exe,'sight.cc',64,a)
    v.build(tmp/'rotation-control','views_test.cc',64,a)
    sp.run([tmp/'rotation-control'],check=True)
    v.build(tmp/'profile-control','profile_control.cc',64,a)
    known=sp.check_output([sys.executable,'-IB','known.py'])
    sp.run([tmp/'profile-control','controls'],check=True,input=known)
    sp.run([tmp/'profile-control','audit'],check=True)
    if Path('views-rank.csv').exists() and any(
            int(t['mode'])&8388608 for t in v.schedule('views-rank.csv',False).values()):
        import checkrank
        sp.run([sys.executable,'-IB','check_ninth.py'],cwd='slope',check=True)
        proof='import sys,runpy;sys.path.insert(0,".");runpy.run_path("ninth.py",run_name="__main__")'
        sp.run([sys.executable,'-IB','-c',proof],cwd='slope',check=True)
        checkrank.rank_proof(tmp,a.ubsan,a.cxx)
        v.build(tmp/'rank-control','rank_control.cc',64,a)
        sp.run([tmp/'rank-control'],check=True)
        v.build(tmp/'sight-rank','sight-rank.cc',64,a)
    return exe

def run_batch(exe,ids,t,r):
    if int(t[ids[0]]['mode'])&8388608:exe=exe.with_name('sight-rank')
    cmd=[str(exe)]+[str(int(t[ids[0]][k])) for k in v.ARGS]+[str(i) for i in ids[1:]]
    p=sp.run(cmd,text=True,stdout=sp.PIPE,check=True)
    lines=p.stdout.splitlines()
    v.need(len(lines)==len(ids),'missing batch output')
    out={}
    for i,line in zip(ids,lines):
        d=v.checked(line.split(),t[i])
        for k in v.COMPARE:v.need(d[k]==r[i][k],f'{i} differs at {k}')
        out[i]=d
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cxx',default='g++')
    for s in ('portable','scalar','ubsan','audit-only'):p.add_argument('--'+s,action='store_true')
    a=p.parse_args()
    os.chdir(Path(__file__).resolve().parent)
    t,r,batches=plans()
    if a.audit_only:
        print('AUDIT ONLY.',len(t),'conditional jobs in',len(batches),'batches.')
        return
    with tempfile.TemporaryDirectory() as d:
        exe=build(a,Path(d))
        done={}
        for ids in batches:
            out=run_batch(exe,ids,t,r)
            done.update(out)
            print('PASS batch',*ids,flush=True)
        v.need(done.keys()==t.keys(),'incomplete conditional replay')
        print('SUBSET PASS.',len(t),'conditional trees. No global bound from this subset.')
if __name__=='__main__':main()
