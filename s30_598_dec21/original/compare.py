"""Compare the integer records of a replay against a stored run."""
import csv, sys
from pathlib import Path
from argparse import ArgumentParser

def read(path):
    book={}
    with open(path,newline='') as f:
        rows=csv.DictReader(f)
        for r in rows:
            i=int(r['index'])
            if i in book or r['status']!='PASS':
                raise ValueError(f'bad entry {i}')
            book[i]=r
    return book

def compare(a,b):
    if set(a)!=set(b) or not a:
        raise ValueError('class sets differ or are empty')
    ignore={'rss_kib','cpu','initial_cpu','limit'}
    if set(next(iter(a.values())))!=set(next(iter(b.values()))):
        raise ValueError('column sets differ')
    diff=[i for i in a if any(a[i][k]!=b[i][k]for k in a[i]if k not in ignore)]
    if diff:
        print('Structural differences',len(diff),'first',sorted(diff)[:10])
        return 1
    print('MATCH',len(a),'classes. Times, memory and node budgets omitted.')
    return 0
if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('run',type=Path)
    p.add_argument('--exact-subset',action='store_true')
    p.add_argument('--subset',action='store_true',help='compare only the classes found in the rerun file')
    a=p.parse_args()
    ref='exact-subset-counts.csv' if a.exact_subset else 'schedule-counts.csv'
    x=read(Path(__file__).with_name(ref))
    y=read(a.run)
    if a.subset:
        x={k:v for k,v in x.items() if k in y}
    sys.exit(compare(x,y))
