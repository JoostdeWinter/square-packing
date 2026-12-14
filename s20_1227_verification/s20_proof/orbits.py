"""Rebuild the orbit partition from physical coordinates and check the claimed label list."""
from itertools import combinations, product
from pathlib import Path
from collections import Counter
import json, hashlib
from cover_all import read_inputs,folder,S
if not __debug__:raise RuntimeError('Assertions required')
A=read_inputs()[0][1]
B=[(S-y,x) for x,y in A]
allbits=(1<<22)-1
def act(p,g):
 x,y=p
 if g>=4: x=S-x
 for _ in range(g%4):x,y=S-y,x
 return (x,y)
def make_group():
 assert len(A)==len(B)==22 and not (set(A)&set(B))
 coloridx={p:(k,i) for k,L in enumerate((A,B))for i,p in enumerate(L)}
 actions=[]
 for g in range(8):
  right=[coloridx[act(p,g)] for p in A+B]
  sw=right[0][0]
  assert all(t[0]==(int(j>=22)^sw) for j,t in enumerate(right))
  u=tuple(i for _,i in right[:22]);v=tuple(i for _,i in right[22:])
  assert sorted(u)==sorted(v)==list(range(22))
  actions.append((sw,u,v))
 assert len(set(actions))==8
 for g,h in product(range(8),repeat=2):
  assert any(all(act(act(p,g),h)==act(p,k) for p in A+B)for k in range(8))
 return actions
group=make_group()
M=[allbits^(1<<i)^(1<<j) for i,j in combinations(range(22),2)]
def partition():
 # Remove whole orbits from the set of all ordered mask pairs.
 pending=set(product(M,repeat=2)); O={}
 maps=[(sw,*[{m:sum(1<<p[j] for j in range(22)if (m>>j)&1)for m in M}for p in (u,v)]) for sw,u,v in group]
 while pending:
  a,b=pending.pop()
  C={(v[b],u[a]) if sw else (u[a],v[b]) for sw,u,v in maps}
  assert (a,b) in C and C-{(a,b)}<=pending
  pending.difference_update(C)
  O[min(C)]=len(C)
 assert sum(O.values())==53361 and len(O)==6787
 return O
def check(rows,O):
 assert len(rows)==len(set(rows))
 for a,b,m in rows:
  assert (a,b) in O
  assert [i for i in range(22) if b>>i&1]==sorted(m)
  pair=list(zip((i for i in range(22)if a>>i&1),m,strict=True))
  assert len(pair)==20
  for i,j in pair:
   dx,dy=(x-y for x,y in zip(A[i],B[j]))
   assert dx*dx+dy*dy<2*10**12
def census():
 O=partition()
 print('PASS 53361 ordered mask pairs, 6787 orbits',dict(sorted(Counter(O.values()).items())))
 return O
if __name__=='__main__':census()
