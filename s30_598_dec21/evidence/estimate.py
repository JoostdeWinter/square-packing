#!/usr/bin/env python3
"""Extrapolate sample timings only. This does not run the geometry."""
import csv
from pathlib import Path
p=Path(__file__).resolve().parent
def read(name):
    with name.open(newline='') as f:
        return list(csv.DictReader(f))
sample=read(p/'transfer.csv')
full=read(p.parent/'original'/'schedule-counts.csv')
# Search totals in S31-Chords/evidence/four/summary.json
t31={'ref':809.083797, 'nodes':19820, 'sources':1506230, 'classes':273}
# The user's four-worker laptop run reported overall CPU, including setup.
laptop_s31_cpu=273
def total(rows,k):
    return len(rows) if k=='classes' else sum(float(r[k]) for r in rows)
for proxy in ('ref','sources','nodes','classes'):
    projected={}
    for group,n in (('31',16),('56',15),('64',3)):
        subsample=[r for r in sample if r['group']==group]
        if len(subsample)!=n:
            raise ValueError(group)
        weight=t31[proxy] if group=='31' else total([r for r in full if r['bins']==group],
                                                  'cpu' if proxy=='ref' else proxy)
        projected[group]=weight*total(subsample,'cpu')/total(subsample,proxy)
    ratio=(projected['56']+projected['64'])/projected['31']
    cpu=ratio*laptop_s31_cpu
    print('%-9s   S30/S31 %.2f   laptop CPU proxy %.0f s    effective workers for 280 s search %.2f'%
          (proxy,ratio,cpu,cpu/280))
print('All projections are approximate. No complete S30 run is timed by this script.')
