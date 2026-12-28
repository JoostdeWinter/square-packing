"""Enumerate the 1,268 paired orbits of the 28 remaining masks."""
from collections import Counter, defaultdict
from decimal import Decimal
from functools import lru_cache
from pathlib import Path
import csv, sys
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
base = Path(__file__).resolve().parent
dst = Path(sys.argv[1]) if len(sys.argv)>1 else base
points = [tuple(map(Decimal,line.split())) for line in (base/'m41.txt').read_text().splitlines()]
assert len(points)==len(set(points))==45
X=[points.index((-x,y)) for (x,y) in points]
Y=[points.index((x,-y)) for (x,y) in points]
def perm(mask,pi):
    return sum(1<<j for i,j in enumerate(pi) if mask>>i&1)
@lru_cache(None)
def flipx(m):return perm(m,X)
@lru_cache(None)
def flipy(m):return perm(m,Y)
def turn(m):return flipx(flipy(m))
def mirrors(m):return {m,flipx(m),flipy(m),turn(m)}
def key(label):
    a,b,d=label
    a,b=int(a,16),int(b,16)
    if d==-1:b=turn(b)
    # P=(A,R B) with positive quarter-turn R. Reflection of A in x
    # reflects B in y. R P=(R^2 B,R A), represented by (turn(B),A).
    def diag(a,b):
        return {(a,b),(flipx(a),flipy(b)),(flipy(a),flipx(b)),(turn(a),turn(b))}
    return min(diag(a,b)|diag(turn(b),a))
def wanted():
 with (base/'groups.csv').open() as f:
  rows=[row for row in csv.DictReader(f) if row['status'] in ['needs higher-side proof','open in handoff']]
 all28=[int(row['hard_mask_hex'],16)for row in rows]
 assert len(all28)==len({min(mirrors(a))for a in all28})==28
 masks=sorted(set().union(*(mirrors(a)for a in all28)))
 order=[0x4401200,0x4009200,0x8101100,0x8109000,0x4501000,0x4010102000,0x1101040000,0x4000504000]
 order+=list(reversed(sorted(a for a in all28 if min(mirrors(a))not in [min(mirrors(i))for i in order])))
 assert len(order)==28
 result={}
 for j,a in enumerate(order):
  for target in order[j:]:
   for b in (target,flipx(target)):
    for t in (1,-1):
     tag=f'{a:x}',f'{b:x}',t
     result.setdefault(key(tag),tag)
 assert set(result)=={key((f'{a:x}',f'{b:x}',1)) for a in masks for b in masks}
 assert len(masks)==99 and len(result)==1268
 return result
if __name__=='__main__':
 for tag in wanted().values():print(*tag)
