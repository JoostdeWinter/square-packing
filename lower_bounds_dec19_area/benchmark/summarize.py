"""Recompute the original time estimate, visit counts and all fast margins.

This script checks archived output. For fresh geometry run fast.py.
"""
from pathlib import Path
import csv, heapq, sys
from fractions import Fraction as Q
from collections import defaultdict

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0,str(ROOT))
from verify import read_log, charge, M, require

def table(file):
    with file.open() as f:
        return list(csv.DictReader(f))

def main():
    boards={int(row['n']):(family,row) for family in ['bounds','prior']
            for row in table(ROOT/(family+'.csv'))}
    records={}
    nodes=defaultdict(list)
    gaps=defaultdict(list)
    for n,(name,row) in boards.items():
        rec=[]
        for folder in (ROOT/'logs',HERE/'fast'):
            log=read_log((folder/f'{n}.txt').read_text(),1,0,int(row['rule']))
            d,b,l=charge(log)
            g=n-Q(row['mass'])-Q(d,M)
            require(g>0,f'failed proof budget at {n}')
            rec.append((sum(x[0][0] for x in log.values()),l,g))
            if folder==ROOT/'logs':
                records[n]=log
                require(g==Q(row['margin']),'stored margin')
        nodes[name].append((rec[0][0],rec[1][0]))
        gaps[name].append((rec[1][2],n))
        if n in (628,731):print(n,rec[0][0],'->',rec[1][0],'visits. Fast margin',float(rec[1][2]))
    pieces=defaultdict(list)
    samples=table(HERE/'original.csv')
    for s in samples:
        n=int(s['n'])
        j=int(s['root'])
        r=int(s['visits'])
        require(records[n][j][0][0]==r==int(s['observed_visits']),'wrong visit count')
        pieces[(n,int(s['block']))].append((int(s['block_visits']),float(s['cpu_seconds'])/r))
    estimates=defaultdict(float)
    exposure=defaultdict(int)
    for (n,k),part in pieces.items():
        require(len(part)==2 and part[0][0]==part[1][0],'incomplete sampling block')
        weight=part[0][0]
        estimates[n]+=weight*(part[0][1]+part[1][1])/2
        exposure[n]+=weight
    for n in boards:
        require(exposure[n]==sum(x[0][0] for x in records[n].values()),'incomplete sampling')
    print(len(samples),'original timed probes across',len(boards),'boards')
    for family in ['bounds','prior']:
        print(family,'visits',sum(x for x,y in nodes[family]),'->',sum(y for x,y in nodes[family]))
        g,n=min(gaps[family])
        print(family,'lowest fast margin',float(g),'at n =',n)
    for label,which in [('new',[n for n in boards if boards[n][0]=='bounds']),('all area',list(boards))]:
        loads=[0.0]*8
        for n in sorted(which):
            heapq.heapreplace(loads,loads[0]+estimates[n])
        print(label,'estimated original geometry',round(sum(loads),2),'CPU seconds,',
              round(max(loads)/60,2),'minutes on eight workers under original scheduling')
    for n in [628,731]:
        print(n,'estimated original',round(estimates[n],2),'CPU seconds')
    print('PASS all archived fast area receipts. Geometry has not been rerun by this script.')

if __name__=='__main__':
    main()

