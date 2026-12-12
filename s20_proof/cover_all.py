"""Independent exact verification of the full side-five primary and auxiliary point data."""
from pathlib import Path
import json
from angle import orbit, verify_half
from collections import Counter
if not __debug__:raise RuntimeError('Assertions required')
folder=Path(__file__).parent/'data'
S=5000000
def read_inputs():
 lines=(folder/'moves.txt').read_text().splitlines()
 assert lines[0].split()==['22',str(S)] and len(lines)==23
 A=sorted((100000*x,100000*y) for y in (9,17,25,33,41) for x in range(5 if y in (17,33) else 10,50,10))
 L=[('base',A)]
 for i,line in enumerate(lines[1:]):
  x,y,n,*v=map(int,line.split()); assert (x,y)==A[i] and len(v)==2*n
  for j in range(n):
   B=A.copy();B[i]=tuple(v[2*j:2*j+2]);L.append(('move',B))
 for file,n in [('racks500',2),('racks6',6),('racks14',14),('racks50',50)]:
  l=(folder/(file+'.txt')).read_text().splitlines()
  assert list(map(int,l[0].split()))==[S,n] and len(l)==n+1
  for t in l[1:]:
   m,*b=map(int,t.split());assert len(b)==2*m
   L.append((file,list(zip(b[::2],b[1::2]))))
 for key,r in L:assert len(set(r))==len(r) and all(0<=v<=S for p in r for v in p)
 return L
def check_rep(A):
 B=sorted((S-x,y)for x,y in A)
 u=verify_half(A)
 v=u if list(A)==B else verify_half(B)
 return u,v

def run(jobs=1):
 from concurrent.futures import ProcessPoolExecutor
 from contextlib import nullcontext
 assert jobs>=1
 L=read_inputs()
 # Quotient by board isometry. Re-prove both signs for each representative.
 reps=sorted(set(orbit(r)[0]for k,r in L))
 rec=[]
 print('input',Counter(k for k,r in L),'D4 representatives',len(reps),flush=True)
 with (ProcessPoolExecutor(min(jobs,len(reps))) if jobs>1 else nullcontext()) as pool:
  results=pool.map(check_rep,reps) if pool else map(check_rep,reps)
  for i,(A,(u,v)) in enumerate(zip(reps,results,strict=True)):
   print(i,len(A),u,v,flush=True)
   rec.append(dict(points=A,positive=u,negative=v))
 assert all(q['positive'] and q['negative'] for q in rec)
 print('PASS all',len(reps),'representatives,',len(L),'uses')
 return rec
if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser()
 p.add_argument('--jobs',type=int,default=4)
 run(p.parse_args().jobs)

