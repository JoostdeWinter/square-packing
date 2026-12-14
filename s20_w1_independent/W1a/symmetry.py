"""Reconstruct the group and compare survivor sets to the pinned reference."""
import sys, hashlib, csv, io, zipfile, itertools, collections
from pathlib import Path
from functools import lru_cache

def need(ok,why):
    if not ok: raise ValueError(why)
def digest(b):return hashlib.sha256(b).hexdigest()
M=(1<<22)-1
R=sorted((x,y) for x in range(5,50,5) for y in ([17,33] if x%10 else [9,25,41]))
P=R+[(50-y,x) for x,y in R]
pm=[]
for s,t,k in itertools.product((0,1), repeat=3):
    pm.append([P.index((u,v)) for x,y in P for a,b in [(y,x) if k else (x,y)] for u,v in [(50-a if s else a,50-b if t else b)]])
need(len(set(map(tuple,pm)))==8 and all(sorted(p)==list(range(44)) for p in pm),'group')
masks=[M-(1<<i)-(1<<j) for i,j in itertools.combinations(range(22),2)]
@lru_cache(None)
def bits(a): return tuple(j for j in range(22) if a>>j&1)
def maskimg(r,p,offset):
    return M-sum(1<<(p[i+offset]%22) for i in bits(M^r))
def images(a,b):
    for p in pm:
        u,v=maskimg(a,p,0),maskimg(b,p,22)
        yield ((u,v) if p[0]<22 else (v,u)),p
todo=set(itertools.product(masks,repeat=2))
st={}; hist=collections.Counter()
while todo:
    a,b=todo.pop();orb={r for r,p in images(a,b)}; todo-=orb
    r=min(orb);hist[len(orb)]+=1
    st[r]=[p for z,p in images(*r) if z==r]
need(hist=={1:3,2:11,4:212,8:6561},'orbit counts')
def transport(a,js,p):
    z=[]
    for i,j in zip(bits(a),js):
        x,y=p[i],p[22+j]
        z.append((x,y-22) if x<22 else (y,x-22))
    return bytes(j for i,j in sorted(z))
def parse(line,reference=False):
    key,*js=line.split()
    if reference: js.pop()
    a,b=map(int,key.split(b'_'))
    if (a,b) not in st or len(js)!=20:raise ValueError('key or length')
    v=bytes(map(int,js))
    if tuple(sorted(v))!=bits(b):raise ValueError('bad bijection')
    return a,b,v
def line_for(item):
    a,b,v=item
    return f'{a}_{b} '+' '.join(map(str,v))+'\n'
def reference(path):
    data=Path(path).read_bytes()
    need(digest(data)=='8880b7655d9bcb84940789d47edba7ba2e21d61df5d4716810f390734fb117a2','reference digest')
    L={parse(x,True) for x in data.splitlines()}
    need(len(L)==len(data.splitlines())==8400 and len({(a,b) for a,b,v in L})==3177,'reference')
    C={(a,b,transport(a,v,p)) for a,b,v in L for p in st[a,b]}
    need(len(C)==8409,'closure')
    return L,C
