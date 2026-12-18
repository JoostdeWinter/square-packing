"""Verify lower bounds from the accompanying table, using no optimization software."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from math import isqrt
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter
import area
import lineproof
from area import require

ROOT = Path(__file__).resolve().parent


def read(name):
    with (ROOT/name).open(newline='') as stream:
        return list(csv.DictReader(stream))


def reference():
    rows = read('comparison.csv')
    out = {int(x['n']):Q(x['issue_1290']) for x in rows}
    require(len(out)==len(rows)==209, 'target count')
    for row in rows:
        n = int(row['n'])
        require(1<=n<325 and out[n]>=max(Q(row[k]) for k in ('survey_verified','survey_reported')),
                'reference value')
    return out


def six_counts():
    """The last six deletions of each grid are outside this finite statement."""
    return {n for k in range(9,18)
              for n in range(k*k+1, (k+1)*(k+1)-6)}


def selection(options):
    old = reference()
    six = six_counts()
    require(len(six)==180 and six<=old.keys(),'range for the area corollary')
    extra = set(range(66,75))
    require(extra<=old.keys(),'range near side nine')
    require(not (options.six and options.n),'--six already specifies a set of counts')
    requested = (six | extra) if options.six else set(options.n or old.keys())
    require(requested and requested<=old.keys(),'count outside table')
    catalog = read('catalog.csv')
    records = {x['id']:x for x in catalog}
    require(len(records)==len(catalog),'duplicate proof ID')
    charges = {'charge'+x['n']:x for x in lineproof.cases()}
    require(records.keys().isdisjoint(charges),'ID collision')
    for row in [*catalog,*charges.values()]:
        n = int(row['n'])
        require(Q(row['side'])>old[n],'expected an improvement')
    table = 'economy.csv' if options.economy else 'direct.csv' if options.direct else 'bounds.csv'
    rows = read(table)
    require({int(r['n']) for r in rows}==old.keys() and len(rows)==len(old),'table incomplete')
    ids = set()
    for row in rows:
        n = int(row['n'])
        value = Q(row['side'])
        require(Q(row['comparison'])==old[n] and Q(row['gain'])==value-old[n]>0,'gain')
        if n in six and table=='bounds.csv':
            require(value**2 > n+Q(49,8),'area corollary')
        if n in extra and table=='bounds.csv':
            require(value**2 > n+6,'area near side nine')
        key = row['proof']
        if key in charges:
            proof = charges[key]
            direct = lineproof.relation(proof)
        else:
            proof = records[key]
            direct = '>'
        m = int(proof['n'])
        t = int(row['border'])
        k = isqrt(n)
        require(int(row['source'])==m and t>=0 and m<=n+(2*k+t)*t,'border')
        require(not options.direct or (m==n and t==0),'direct proof required')
        require(Q(proof['side'])-t==value,'endpoint')
        symbol = '>' if direct=='>' else '>='
        if direct=='=' and (isqrt(n-1)+1)==value:
            symbol = '='
        require(symbol==row['relation'],'comparison symbol')
        if n in requested:
            ids.add(key)
    if options.archive:
        ids = {k for k,v in {**records,**charges}.items() if int(v['n']) in requested}
    return (len(requested), [charges[k] for k in sorted(ids) if k in charges],
            sorted([records[k] for k in ids if k in records],key=lambda x:-float(x['search_cpu_s'])))


def verify_area(row,exe,audit):
    start=perf_counter()
    data = area.prepare(row)
    if audit:
        return
    stats = area.run(exe,data)
    print(f"PASS {row['id']}   s({row['n']}) > {row['side']}   84 roots   "
          f"{sum(x[2] for x in stats)} leaves   {perf_counter()-start:.2f} s elapsed",flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    lineproof.options(parser)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--six',action='store_true',help='the 189 counts in the unused-area corollaries')
    group.add_argument('--economy',action='store_true',help='a faster, usually weaker set of improvements')
    group.add_argument('--direct',action='store_true',help='best own-count proofs without implications')
    group.add_argument('--archive',action='store_true',help='also replay superseded witnesses')
    args = parser.parse_args()
    counts,charges,grids = selection(args)
    total = len(charges)+len(grids)
    summary = f"{counts} claim{'s' if counts!=1 else ''}   {total} proof{'s' if total!=1 else ''}"
    print(f'{summary}   ({len(charges)} charge, {len(grids)} area)', flush=True)
    start=perf_counter()
    with TemporaryDirectory() as folder:
        for row in charges:
            lineproof.replay(row,args,folder)
        exe = Path(folder)/('cover.exe' if os.name=='nt' else 'cover')
        if grids and not args.audit:
            flags = ['-fsanitize=undefined','-fno-sanitize-recover=all'] if args.sanitize else []
            subprocess.run([args.cxx,'-O3','-std=c++17',*flags,str(ROOT/'src'/'cover.cpp'),'-o',str(exe)],
                           check=True)
        with ThreadPoolExecutor(args.jobs) as pool:
            for task in [pool.submit(verify_area,row,exe,args.audit) for row in grids]:
                task.result()
    if args.audit:
        print(f'AUDIT ONLY   {total} inputs   geometry skipped')
    else:
        if args.six or (not args.n and not (args.economy or args.direct)):
            print('PASS   s(n)^2 > n + 49/8   for all 180 specified counts')
            print('PASS   s(n)^2 > n + 6   for 66 through 74')
        print(f'COMPLETE   {summary}   {perf_counter()-start:.2f} s elapsed')


if __name__=='__main__':
    main()
