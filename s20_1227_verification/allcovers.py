"""Recheck each use with the moving-frame polynomial method. No quotient."""
from pathlib import Path
import cover
cover.U=10**6
cover.H=cover.U//2
root=Path("original-marks")
red=[(100*x,100*y) for x,y in cover.R]
uses=[red]
hdr,*changes=(root/"moves.txt").read_text().splitlines()
assert hdr.split()==['22','5000000'] and len(changes)==22
for i,line in enumerate(changes):
    x,y,k,*changes=map(int,line.split())
    assert red[i]==(x,y) and len(changes)==2*k
    for p in zip(changes[::2],changes[1::2]):
        uses.append(red[:i]+[p]+red[i+1:])
for name,num in [('racks500',2),('racks6',6),('racks14',14),('racks50',50)]:
    first,*rows=(root/(name+'.txt')).read_text().splitlines()
    assert first.split()==['5000000',str(num)] and len(rows)==num
    for row in rows:
        k,*a=map(int,row.split())
        assert len(a)==2*k
        uses.append(list(zip(a[::2],a[1::2])))
assert len(uses)==141
for i,u in enumerate(uses):
    assert len(set(u))==len(u) and all(0<=x<=5*cover.U for p in u for x in p)
    print(i,len(u),*cover.verify(sorted(u)),flush=True)
print('All 141 layouts verified, without reducing by board symmetry.')
