from refine import Solver,stamp,readrows,root
from paths import read,proof,E
from pathlib import Path
import json,time
def crop(lines,i,l,r,take):
 w=lines[:]
 for k in range(64):
    if (l<=k<r)!=take:w[2+i*65+k]='0'
 return w
def press(s,row,src,dst,ops,specs=((1,2,1),(3,4,2),(5,6,3)),audit=False):
 dt=time.monotonic();z=dst.parent/(dst.name+'.tmp');w=src.read_text().splitlines();events=[]
 dst.parent.mkdir(exist_ok=True,parents=True)
 for i,l,r in ops:
    v=crop(w,i,l,r,True)
    if not any(t!='0' for t in v[2+i*65:66+i*65]):continue
    for level,spec in enumerate(specs):
        z.write_text('\n'.join(v)+'\n')
        res=s.call(row,'frame',24,2,14,dst,z,spec,extra=True)
        if res[0] in ('CLOSED','CLOSED_FRAME'):
            w=crop(w,i,l,r,False)
            events.append([i,l,r,level])
            if not any(t!='0' for t in w[2+i*65:66+i*65]):
                return events,'EMPTY'
            break
        v=dst.read_text().splitlines()
    else:
        if audit:raise ValueError(('failed exclusion',i,l,r))
        events.append([i,l,r,-1])
 z.write_text('\n'.join(w)+'\n')
 res=s.call(row,'frame',24,2,14,dst,z,specs[1],extra=True)
 if res[0] in ('CLOSED','CLOSED_FRAME'):return events,'EMPTY'
 return events,proof(read(dst)) or 'OPEN'
def ops_for(src,steps):
 p=read(src)
 for l,r in steps:
    for i in sorted(range(20),key=lambda j:-sum(l<=k<r for k in p[j])):
        if any(l<=k<r for k in p[i]):yield i,l,r

