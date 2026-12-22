#!/usr/bin/env python3
"""Check the inventory from the mark coordinates and compare the two sets of tree totals.
The optional --rerun repeats the second grouping only. For the proof use verify.py."""
from pathlib import Path
import argparse
from collections import Counter
import csv
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
import os
import subprocess
import tempfile

ROOT=Path(__file__).resolve().parent
HEAD=('status index mask mirror child root mode penalty nodes central sides other empty '
      'sweep depth stalled failed cpu initial_cpu sources threshold lines splits empty_side '
      'empty_central empty_binary rss_kib gap fine fine_closed').split()
TIMING={'cpu','initial_cpu','rss_kib'}

def check(ok,details):
    if not ok:
        raise ValueError(details)

def read(name):
    with open(name+'.csv',newline='') as f:
        return list(csv.DictReader(f))

def inventory():
    marks=sorted((x,35+34*j) for j in range(6) for x in range(40 if j%2==0 else 20,240,40))
    check(len(marks)==33,'mark count')
    def number(vacant):
        return sum(1<<marks.index(w) for w in set(marks)-set(vacant))
    def canon(vacant):
        return min(number(vacant),number([(240-a,b) for a,b in vacant]))
    raw=list(combinations(marks,3))
    classes=Counter(canon(x)for x in raw)
    keys=sorted(classes)
    check(len(keys)==2751 and Counter(classes.values())==Counter({1:46,2:2705}),'orbit sizes')
    order=list(map(int,Path('order').read_text().split()))
    check(sorted(order)==list(range(2751)),'class permutation')
    conditional=set(order[:164])
    alljobs={}
    for schedule,ref,expect in [('schedule','reference',1034),('extra','extra-reference',1553),
                                ('views-rank','views-rank-reference',164)]:
        rows,rr=read(schedule),read(ref)
        check(len(rows)==len(rr)==expect,schedule)
        check(len({int(q['index']) for q in rows})==expect,'duplicate input')
        out={int(q['index']):q for q in rr}
        check(len(out)==expect,'duplicate record')
        for q in rows:
            i=int(q['index'])
            w=out[i]
            check(q.items()<=w.items() and i not in alljobs,'schedule mismatch')
            check(int(w['mask'],16)==keys[i] and w['status']=='PASS',i)
            check((i in conditional)==(schedule=='views-rank'),'conditional prefix')
            check(w['gap']==w['stalled']==w['failed']=='0','nonzero gap or open leaf')
            check(0<int(w['nodes'])<=int(w['limit']),i)
            check(int(w['terminals'])==int(w['central'])+int(w['other']),i)
            check(int(w['terminals'])==1+int(w['splits'])+int(w['sides'])+int(w['empty_side']),i)
            check(int(w['other'])==sum(int(w[k])for k in 'empty sweep empty_side empty_central empty_binary'.split()),i)
            alljobs[i]=w
        print(schedule,expect,'representatives,',sum(classes[keys[i]]for i in out),'raw')
    check(set(alljobs)==set(range(2751)),'partition')
    check(sorted(map(int,Path('views-rank-batches.txt').read_text().split()))==sorted(conditional),'batch cover')
    check({keys.index(canon(x))for x in raw if sorted(b for a,b in x)==[69,137,205]}==set(order[:108]),'balanced family')
    print('All mark, reflection, order, partition and leaf checks passed.')
    print('Nodes and leaves',*(sum(int(w[k])for w in alljobs.values()) for k in ('nodes','terminals')))
    print('Successful CPU seconds',round(sum(float(w['cpu'])for w in alljobs.values()),2))
    return {i:alljobs[i]for i in conditional}

def compare(lines,original):
    result=[]
    for line in lines:
        fields=line.split()
        check(len(fields)==len(HEAD),'column count')
        job=dict(zip(HEAD,fields))
        i=int(job['index'])
        for key in HEAD:
            if key not in TIMING|{'sources'}:
                check(job[key]==original[i][key],(i,key))
        result.append(job)
    check(result and len({q['mode']for q in result})==1,'batch settings')
    return result

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rerun',action='store_true')
    parser.add_argument('--jobs',type=int,default=1)
    parser.add_argument('--cxx',default='g++')
    args=parser.parse_args()
    os.chdir(ROOT)
    original=inventory()
    batches=[compare(f.read_text().splitlines(),original) for f in sorted(Path('second').glob('*.out'))]
    jobs=sum(batches,[])
    check(sorted(int(r['index'])for r in jobs)==sorted(original),'second coverage')
    print('All 164 conditional classes have matching tree counts in the two runs.')
    print('Reused root computations changed the source-visit counts of',
          sum(r['sources']!=original[int(r['index'])]['sources'] for r in jobs),'classes.')
    print('Second run CPU seconds',round(sum(float(r['cpu']) for r in jobs),2))
    if not args.rerun:
        print('Records only. No geometric computation was repeated.')
        return
    with tempfile.TemporaryDirectory() as d:
        path=Path(d)/'compare'
        subprocess.run([args.cxx,'-O3','-march=native','-std=c++17','-DBINS=64',
                        'sight-rank.cc','-o',str(path)],check=True)
        def run(batch):
            head=batch[0]
            args=[str(path),head['index'],head['child'],head['root'],'30000',head['mode'],
                  head['penalty'],head['threshold'],'0']+[r['index'] for r in batch[1:]]
            out=subprocess.check_output(args,text=True)
            data=compare(out.splitlines(),original)
            check(len(data)==len(batch),'incomplete batch')
            for new,prev in zip(data,batch):
                for key in HEAD:
                    if key not in TIMING:
                        check(new[key]==prev[key],(prev['index'],key))
            print('PASS batch starting with',head['index'],len(batch),'classes',flush=True)
        with ThreadPoolExecutor(max_workers=args.jobs)as pool:
            list(pool.map(run,batches))
        print('Second grouping reproduced. This subset alone cannot establish the result.')
if __name__=='__main__':
    main()

