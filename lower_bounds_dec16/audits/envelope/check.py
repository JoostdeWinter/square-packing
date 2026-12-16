"""Finite linear bound from a small selection of verified ledger rows."""
import argparse
from collections import defaultdict
import csv
from fractions import Fraction as Q
import json
from math import isqrt
import os
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise SystemExit("Run with assertions enabled.")
ROOT = Path(__file__).resolve().parents[2]


def target(k, m):
    return k + Q(m + 3, 2*k)


def claims(first):
    tables = {}
    for name in ('best', 'economy', 'standalone'):
        with (ROOT/(name+'.csv')).open(newline='') as f:
            rows = list(csv.DictReader(f))
        table = {}
        for r in rows:
            n = int(r['n'])
            assert n not in table
            j, L = isqrt(n), Q(r['side'])
            assert j < L <= j+1 and r['relation'] in ('>', '>=', '=')
            table[n] = (r['proof'], L)
        tables[name] = table
    wanted = {}
    for n in range(first, 1001):
        k = isqrt(n)
        m = n-k*k
        if 1 <= m <= 2*k-4:
            wanted[n] = target(k, m)
    return tables, wanted


def score(key):
    # Rough scheduling weights only. They enter no comparison of bounds.
    name, proof = key
    kind, _, serial = proof.partition('/')
    if kind == 'period':
        files = [ROOT/path/'fields'/(serial+'.json') for path in
                 ('large', 'large_end', 'frontier/fam')]
        receipt, = [p for p in files if p.is_file()]
        data = json.loads(receipt.read_text())
        return 1 + sum(x[2] for x in data['bins'])//900000
    if kind == 'micro':
        data = json.loads((ROOT/'micro/receipts'/(serial+'.json')).read_text())
        return 1 + sum(x[3] for x in data['receipts'])//700000
    return {'chord':1,'projection':1,'clearance':1,'exact12-31':10,'refit':14,
            'polish':95,'strict':145,'half':117,'phase':120,'wedge':122}.get(kind,20)


def links(tables, wanted):
    # Each key denotes a single certificate and one ledger that contains it.
    # Its different rows can be checked with a single pose traversal.
    groups = defaultdict(dict)
    min_k = isqrt(min(wanted))
    for name, table in tables.items():
        for i,(proof,L) in table.items():
            j = isqrt(i)
            for k in range(j, min_k-1, -1):
                t = j-k
                for n in range(i-(j*j-k*k), min(k*k+2*k-3,1001)):
                    if n not in wanted or L-t <= wanted[n]:
                        break
                    row = (L-t, i)
                    key = name, proof
                    if row > groups[key].get(n, (0,0)):
                        groups[key][n] = row
            # A replay of exact12-31 establishes all twenty cases together,
            # including the previously known 190 omitted from the ledger.
            if 190 in wanted and proof == 'exact12-31' and i == 138:
                groups[name,proof][190] = (Q(14), i)
                groups[name,proof][191] = (Q(14), i)
    return groups


def select(groups, wanted):
    active = set()
    unproved = set(wanted)
    keys = sorted(groups)
    weights = {key:score(key) for key in keys}
    sizes = {key:set(groups[key]) for key in keys}
    inverted = {n:set() for n in wanted}
    for key,covered in sizes.items():
        for n in covered:
            inverted[n].add(key)
    missing = sorted(n for n,v in inverted.items() if not v)
    assert not missing, ('No qualifying ledger witness', missing)
    # Essential witnesses first, then a greedy cover and redundancy pruning.
    while unproved:
        rare = min(unproved,key=lambda n:(len(inverted[n]),n))
        if len(inverted[rare])==1:
            best = next(iter(inverted[rare]))
        else:
            best = max(keys,key=lambda p:Q(len(sizes[p]&unproved),weights[p]))
        assert best not in active
        active.add(best)
        unproved -= sizes[best]
    for key in sorted(active, key=lambda p:(weights[p],p), reverse=True):
        if all(len(inverted[n]&active)>1 for n in sizes[key]):
            active.remove(key)
    return active


def build(first):
    tables,wanted = claims(first)
    groups = links(tables,wanted)
    active = select(groups,wanted)
    requests = defaultdict(set)
    margins = []
    for n,endpoint in wanted.items():
        (L,i),(name,proof) = max((groups[key][n],key) for key in active if n in groups[key])
        requests[name].add(i)
        original, side = tables[name][i]
        assert original==proof and L>endpoint
        if n in (190,191) and i==138:
            assert proof=='exact12-31' and side==12 and L==14
        else:
            j,k = isqrt(i),isqrt(n)
            assert j>=k and i<=n+j*j-k*k and L==side-(j-k)
        margins.append((L-endpoint,n))
    print('PASS',len(wanted),'rational comparisons from',min(wanted),'to',max(wanted),
          'using',sum(map(len,requests.values())),'source rows in',len(active),'certificate groups')
    margin,n=min(margins)
    print('Smallest selected margin',margin,'at',n)
    return requests


def cpu():
    return sum(os.times()[:4])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--include-small',action='store_true',help='also check k=6 through 17')
    parser.add_argument('--replay',action='store_true',help='replay all required geometry')
    parser.add_argument('--jobs',type=int,default=1,help='parallel certificate jobs')
    parser.add_argument('--commands',action='store_true',help='print the replay commands')
    args=parser.parse_args()
    if args.jobs<1:
        parser.error('Use at least one job.')
    start=cpu()
    requests=build(37 if args.include_small else 325)
    for name,rows in sorted(requests.items()):
        flags=['--replay',name,'--whole','--jobs',str(args.jobs),'--case',*map(str,sorted(rows))]
        if args.commands:
            print('python3 -B verify.py',*flags,flush=True)
        if args.replay:
            subprocess.run([sys.executable,'-B',ROOT/'verify.py',*flags],cwd=ROOT,check=True)
    mode='including pose coverage' if args.replay else 'from ledger entries only, geometry assumed'
    print('PASS linear bound',mode,'CPU seconds',round(cpu()-start,2))


if __name__=='__main__':
    main()
