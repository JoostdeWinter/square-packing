"""Optional rediscovery of B weights. Check the rounded weights by exact arithmetic."""
import os
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix,vstack
from check import (H, ROOT, PAIRS, CHOICE, HERE, Pose, angles, upper, M, relative, J, E,
                   initial,restricted,certificate,verify)
import json
from pathlib import Path
import sys

A={(26,3):(H-1,1-H),(26,0):(H-1,H-5),(36,0):(H-5,H-1),(30,0):(H-3,H-4)}
W={(28,3):H,(40,2):H,(37,2):H,(27,1):H-4,(31,3):H-1,(38,0):H-4}

def find(z,case):
    P={i:Pose(p)for i,p in z.items()}
    pairs=PAIRS+[CHOICE['A'+case[1]]]
    rows=[('C',*q)for q in A]+[('W',*q)for q in W]+[
        ('F',i,j,k,b)for i,j,k in pairs for b in (0,1)]
    m=len(rows)
    ids=sorted(z)
    blocks=[]
    for ix,i in enumerate(ids):
        x,y,t,h,w=np.array([
            (X/M,Y/M,n/d,5*r/(2*d)-float(angles(k)[1]),q/(2*r))
            for k,V in z[i].items()for n,d,r,q in angles(k)[0]for X,Y in V
        ]).T
        u=((4-3*t)*x+(3+4*t)*y)/5
        v=((-3-4*t)*x+(4-3*t)*y)/5
        D=(u,v,-u,-v)
        mat=np.zeros((len(x),m+len(ids)))
        mat[:,m+ix]=1
        for idx,(tag,a,b,*rest)in enumerate(rows):
            if tag=='F' and i in (a,b):
                k,q=rest
                slope,c=map(float,upper(P[a],P[b],k,q))
                mat[:,idx]=-(D[k]+h-slope*t-c if i==a else -D[k]+h+slope*t)
            elif tag=='C' and i==a:
                r,s=map(float,relative(A[a,b],J(E,b)))
                mat[:,idx]=-(D[b]+h-s*t-r)
            elif tag=='W' and i==a:
                mat[:,idx]=-((x,y,-x,-y)[b]+w-float(W[a,b]))
        blocks.append(csr_matrix(mat))
    U=vstack(blocks)
    n=len(ids)
    sol=linprog([0]*m+[-1]*n,U,np.zeros(U.shape[0]),[[1]*m+[0]*n],[1],
                bounds=[(0,None)]*m+[(None,None)]*n,method='highs')
    verify(sol.success,case,sol.message)
    terms=[[round(t*1e11),*r]for t,r in zip(sol.x,rows)if round(t*1e11)>0]
    print('Exact certificate',case,len(terms),'rows, normalized gap',float(certificate(z,H,case,terms)))
    return terms

if __name__=='__main__':
    out=Path(sys.argv[1])if len(sys.argv)>1 else Path('B-new.json')
    z=restricted(*initial(ROOT/'united/E.remain'))
    data={c:find(z,c)for c in ('BA','BB')}
    body=',\n  '.join('"'+c+'": [\n    '+',\n    '.join(map(json.dumps,x))+'\n  ]' for c,x in data.items())
    out.write_text('{\n  '+body+'\n}\n')
