"""Cross-check a fresh original replay with the pinned inputs and the second route."""
from pathlib import Path
import hashlib,sys,json
from collections import Counter
from validate import priority,identifiers
src=Path('s20_proof')
fresh=Path(sys.argv[1])
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
original={p.name for p in (src/'enclosures').iterdir()}
assert len(original)==65
assert all(digest(src/'enclosures'/s)==s for s in original)
assert (src/'results/decisions.json').read_bytes()==(fresh/'final/decisions.json').read_bytes()
want=set(original)
for p in fresh.rglob('*'):
    if p.is_file() and p.stat().st_size>10000:want.discard(digest(p))
print('Decision table reproduced, matching enclosure hashes',len(original)-len(want),'of',len(original))
assert not want
ix=identifiers()
a=[k.rsplit(' ',1) for k in Path('spec/v3/assignments.txt').read_text().splitlines()]
u=priority()
counts=Counter(v for i,(k,v) in enumerate(a,1) if i in u)
after1=(fresh/'stage1/remaining.txt').read_text().splitlines()
assert len(after1)==594 and set(after1)=={k for k,v in a if v in ['0','1']}
after2=(src/'results/unresolved-at-five.txt').read_text().splitlines()
assert len(after2)==88 and set(after2)=={k for k,v in a if v=='0'}
totals=Counter(k.split()[0] for k,v in a)
actual={p.stem:json.loads(p.read_bytes())['total'] for p in (fresh/'stage1/classes').glob('*.json')}
assert len(actual)==6787 and Counter(actual)==totals
print('The counts per mask pair, the 594 and the 88 agree. Of the 403, labels 2, 1, 0 occur',*[counts[k] for k in '210'])
