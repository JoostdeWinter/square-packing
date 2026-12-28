"""Reconcile the initial comparisons and the two further exclusions."""
import csv,sys
from pathlib import Path
from collections import Counter
if not __debug__:raise SystemExit('enable assertions')
here=Path(__file__).resolve().parent
def table(f):return list(csv.DictReader(open(here/f)))
rows=table('leaves.csv')
raw={a['leaf']:a for a in rows if a['status']=='open'}
u={k[0]for k in csv.reader(open(here/'uuu/paired-map.csv'))}
d=set((here/'diamond/inputs').read_text().split())
assert d=={'joint8160000_802080200_1_0','joint9120000_802080200_1_0','jointc060000_802080200_1_'}
assert not d&u and d|u<=set(raw)
assert len(u)==111
rem={k:v for k,v in raw.items()if k not in d|u}
def pair(a):return a['orbit_first'],a['orbit_second']
g={r['hard_mask_hex']for r in table('groups.csv')if r['status'] in {'needs higher-side proof','open in handoff'}}
h={a[k]for a in rem.values()for k in ['source_group','target_group']}
assert len(g)==28 and len(h)==21 and h<=g
assert g-h==set('108021000 402080400 a0a0000 8160000 802080200 9120000 c060000'.split())
assert len(raw)==321 and len(rem)==207 and len({pair(a)for a in rem.values()})==67
assert {k for k in rem if '4401200_4000504000_1_1001100'in k}=={'mix4401200_4000504000_1_10011000','mix4401200_4000504000_1_10011001'}
if '--write'in sys.argv:
 with open(here/'remaining.csv','w')as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rem.values())
assert table('remaining.csv')==list(rem.values())
print('207 remaining regions, 67 paired orbits, 21 original masks.')
print('No remaining partner in the 28 for',' '.join(sorted(g-h)))
