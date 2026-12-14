"""Integer outer boxes and a projection test for paths of five tiles."""
from fractions import Fraction as F
from itertools import product
from math import ceil
from pathlib import Path
U=1000000
B=1000
tiles=range(20)
def trig(k):
    return F(4096-k*k,4096+k*k),F(128*k,4096+k*k)
def entries(k):
    c,s=trig(k);d,t=trig(k+1)
    if c>=s and d<=t:return B,207106
    a=max(c+s,d+t)
    return ceil(B*max(min(s/c,c/s) if s else 0,min(t/d,d/t) if d else 0)),int(U*(1+a-a*a)/2)
E,R=zip(*(entries(k)for k in range(64)))
def read(p):
    data=iter(Path(p).read_text().splitlines())
    if next(data).split()!=['64','22','5000000']:raise ValueError('bad header')
    def coords():
        line=next(data)
        if line=="0":return None
        n,*v=map(int,line.split())
        if len(v)!=2*n or not all(0<=a<=5*U for a in v):raise ValueError('bad polygon')
        if n:return tuple((min(v[i::2]),max(v[i::2]))for i in [0,1])
    out=[]
    for i in tiles:
        coords()
        out.append({k:b for k in range(64)if(b:=coords())})
    if next(data,None)!=None:raise ValueError('trailing records')
    return out
def span(e):
    return U*(2*B*B-3*B*e-e*e)*B*B//(2*(B*B+e*e)**2)
def proof(poses,verbose=False,certificate=None):
    """Use a recorded path as a hint only. Check all of its hypotheses."""
    if certificate is not None:
        assert len(certificate) in (1,2)
        assert all(type(c[0]) is int and c[0] in (0,1) for c in certificate)
        if len(certificate)==2:assert [c[0] for c in certificate]==[0,1]
    slope=[max(E[k]for k in p)for p in poses]
    choices=[]
    for axis in (0,1):
        if certificate is not None and not any(c[0]==axis for c in certificate):
            continue
        def outer(i,d):
            return min(b[d][0]for b in poses[i].values()),max(b[d][1]for b in poses[i].values())
        X=[outer(i,axis)for i in tiles];Y=[outer(i,1-axis)for i in tiles]
        chord=[(max(b[axis][1]-R[k]for k,b in p.items()),min(b[axis][0]+R[k]for k,b in p.items())) for p in poses]
        def follows(i,j):
            x=X[j][0]-X[i][1];xx=X[j][1]-X[i][0]
            y=max(Y[j][1]-Y[i][0],Y[i][1]-Y[j][0])
            a=max(slope[i],slope[j])
            if B*x<=a*y:return 0
            return 2 if B*xx>=U*a and (B*y+a*xx)**2 <=(B*B+a*a)*U**2 else 1

        def arm(i,depth,sign):
            if depth==0:return True
            def reaches(seq):
                a=max(slope[j]for j in seq)
                if a>440:return False
                width=max(X[j][1]for j in seq)-min(X[j][0]for j in seq)
                if width>span(a):return False
                if any(4*max(X[j][1]-X[i][0],X[i][1]-X[j][0])>2*U-slope[i]**2 for j in seq[:-1]):return False
                if len(seq)==depth+1:return True
                for j in tiles:
                    if j in seq:continue
                    u,v=(j,seq[0]) if sign>0 else (seq[0],j)
                    b=max(slope[u],slope[v])
                    x=Y[v][0]-Y[u][1];xx=Y[v][1]-Y[u][0]
                    y=max(X[v][1]-X[u][0],X[u][1]-X[v][0])
                    if B*x>b*y and B*xx>=U*b and (B*y+b*xx)**2<=(B*B+b*b)*U**2:
                        if reaches((j,)+seq):return True
                return False
            return reaches((i,))
        def ok(i,m,sign):
            depth=m-1 if sign>0 else 4-m
            y0=m*U-sign*(U//2)
            if any(4*(U-max(sign*(v-y0)for v in b[1-axis]))<E[k]**2 for k,b in poses[i].items()):return False
            for k,b in poses[i].items():
                lo,hi=sorted(sign*(v-y0)for v in b[1-axis])
                if 4*(U-hi)<E[k]**2:return False
                if 4*lo>=E[k]**2:continue
                l,r=b[axis]
                if sum(chord[j][0]<=l and chord[j][1]>=r and (b[1-axis][0]-Y[j][1] if sign>0 else Y[j][0]-b[1-axis][1])>=208000 for j in tiles)<depth:return arm(i,depth,sign)
            return True
        def extend(chain,pool,n):
            if len(chain)==n:yield chain;return
            for j in pool:
                if not chain or edge[chain[-1]][j]==2:
                    yield from extend(chain+(j,),pool,n)
        def narrow(arm,add=0):
            return max(Y[i][1]for i in arm)-min(Y[i][0]for i in arm)<=span(max(add,max(slope[i]for i in arm)))
        if certificate is not None:
            _,m,s,left,right=next(c for c in certificate if c[0]==axis)
            assert type(m) is int and 1<=m<=4 and type(s) is int and s in (-1,1)
            assert left and right and len(left)+len(right)==5
            assert len(set(left+right))==5 and all(type(i) is int and i in tiles for i in left+right)
            i,j=left[-1],right[0]
            for arm_ids,sign,opposite in ((left,s,j),(right,-s,i)):
                assert all(ok(t,m,sign)for t in arm_ids)
                assert all(follows(a,b)==2 for a,b in zip(arm_ids,arm_ids[1:]))
                assert narrow(arm_ids,slope[opposite])
            assert follows(i,j)>0
            if len(certificate)==1:assert follows(i,j)==2
            choices.append(tuple(sorted((i,j))))
            continue
        edge=[[follows(i,j)for j in tiles]for i in tiles]
        for seq in extend((),tiles,5):
            if narrow(seq):return [('row',axis,seq)]
        diags={}
        for m in range(1,5):
            pools={s:[i for i in tiles if ok(i,m,s)]for s in (1,-1)}
            if verbose:print(axis,m,pools)
            for s in (1,-1):
                for n in range(1,5):
                    for left in extend((),pools[s],n):
                        for right in extend((),pools[-s],5-n):
                            i=left[-1];j=right[0]
                            if not edge[i][j]:continue
                            if not narrow(left,slope[j]) or not narrow(right,slope[i]):continue
                            path=(axis,m,s,left,right)
                            if edge[i][j]==2:return [path]
                            diags[tuple(sorted((i,j)))]=path
        if verbose:print(diags)
        choices.append(diags)
    if certificate is not None:
        assert len(choices)==len(certificate) and len(set(choices))==1
        return certificate
    for k in sorted(choices[0].keys() & choices[1].keys()):
        return [v[k]for v in choices]
    return None

