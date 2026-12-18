"""Replay the certificates containing one-dimensional charges."""
import argparse
import csv
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
from fractions import Fraction
import charge

ROOT = Path(__file__).resolve().parent


def cases():
    with (ROOT/'charges.csv').open(newline='') as data:
        rows = list(csv.DictReader(data))
    charge.require(len(set(r['n'] for r in rows))==len(rows)>0, 'charge counts')
    for row in rows:
        if int(row['shorten']) == 0:
            k = int(row['board'])
            charge.require(int(row['n']) == k*k-7 and Fraction(row['side'])==k, 'exact count')
    return rows


def relation(row):
    return '=' if int(row['shorten']) == 0 else '>='


def replay(row,args,folder):
    n = int(row['n'])
    a,b,c,t,gap,_ = charge.check_data(row)
    print(f'{n}   total <= {a+b+c}   required {n} x {t}   margin {gap}',flush=True)
    if args.audit:
        return
    cross = getattr(args,'cross',False)
    exe = Path(folder)/('charge'+str(n)+('.exe' if os.name=='nt' else ''))
    charge.build(row,exe,args.cxx,args.sanitize,cross)
    start = perf_counter()
    stats = charge.run(row,exe,args.jobs,cross)
    print(f"PASS s({n}) {relation(row)} {row['side']}   "
          f"{stats['roots']} roots   {stats['nodes']} visits   depth {stats['depth']}   "
          f"{perf_counter()-start:.2f} s elapsed",flush=True)


def options(parser):
    parser.add_argument('--n',type=int,nargs='+',help='one or more square counts')
    parser.add_argument('--audit',action='store_true',help='arithmetic and file integrity only')
    parser.add_argument('--jobs',type=int,default=1,choices=range(1,65),metavar='1..64')
    parser.add_argument('--sanitize',action='store_true',help='run under the undefined behavior sanitizer')
    parser.add_argument('--cxx',default=os.getenv('CXX','g++'),help='C++17 compiler supporting __int128')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    options(parser)
    parser.add_argument('--cross',action='store_true',help='second checker for line-only integer boards')
    args = parser.parse_args()
    rows = cases()
    if args.cross:
        rows = [r for r in rows if r['selector_cost']==r['point_cost']==r['shorten']=='0']
    if args.n:
        rows = [r for r in rows if int(r['n']) in args.n]
        charge.require({int(r['n']) for r in rows}==set(args.n),'requested count unavailable in this mode')
    charge.require(rows,'empty selection')
    with TemporaryDirectory() as folder:
        for row in rows:
            replay(row,args,folder)
    print('AUDIT ONLY. Geometry was skipped.' if args.audit else f'COMPLETE   {len(rows)} charge certificates')


if __name__=='__main__':
    main()
