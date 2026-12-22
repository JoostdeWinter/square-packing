#!/usr/bin/env python3
"""Exact check of the slope 1/9 theorem. Run with Python 3.9+."""
from grid12 import grid, move, propagate, transform
from math import isqrt
from collections import Counter
from itertools import permutations, product

D = 10**7
def up(a,b):
    return (a+b-1)//b
def root(a,b):
    return isqrt(up(a,b))+1

def additional(chosen,neg,sign,ray,make):
    marked={(v,a) for a,s,seq,need,m in chosen for v in seq}
    extra=set()
    for B,a in sorted(neg):
        r=1-a
        dx,dy=sign[B,a],sign[B,r]
        d=move(move(B,a,-dx),r,dy)
        if sign.get((d,a))!=dx or sign[d,r]!=-dy:
            continue
        if not all(sign[u,r]==-dy for u in ray[d,a]):
            continue
        if True:
            extra.add(make(B,d,r))
    return sorted(extra)

def diagonals(cells,sign,make):
    pairs=[]
    for v in cells:
        for dy in (-1,1):
            u=(v[0]+1,v[1]+dy)
            if (u,0) not in sign:
                continue
            opts=[]
            for a,d in enumerate((1,dy)):
                s=dy*(1-2*a)
                h,k=d*sign[v,a],-d*sign[u,a]
                if h==k==1:
                    opts.append((0,make(v,u,a)))
                elif h==1:
                    opts.append((1,(v,u,a,s)))
                elif k==1:
                    opts.append((1,(u,v,a,s)))
            if len(opts)==2 and any(val for val,data in opts):
                pairs.append(opts)
    return pairs

def constraints(chosen,sign,ray,ranks,make,stats):
    res=propagate(chosen)
    if res is None:
        stats['sign or gap']+=1
        return True
    neg,forced=res
    extra=additional(chosen,neg,sign,ray,make)
    cells=[v for v,a in sign if a==0]
    Z={(v,s):D for v in cells for s in (-1,1)}
    for v,t in forced.items():
        Z[v,-t]=0
    X={tag:5*D for tag in sign}
    U={tag:5*D for tag in sign}
    K={(v,a,s):6*D for v,a in sign for s in (-1,1)}
    for v,a in neg:
        X[v,a]=0
    tags=sorted(sign,key=lambda t:ranks[t][0])
    pairs=diagonals(cells,sign,make)
    nodes=0
    def refine(Z,X,U,K,chains,edges,rem):
        nonlocal nodes
        nodes+=1
        if nodes>500:
            return False
        for step in range(24):
            Q={v:max(Z[v,1],Z[v,-1])for v in cells}
            Y={}
            def drift(i,j,a):
                r=1-a
                ca=sign[i,a]*(1-2*a)
                vi=sign[i,r]*ca*U[i,r]
                vj=sign[j,r]*ca*U[j,r]
                num=max(max(Z[i,1],Z[j,1])*(max(vj,0)+max(-vi,0)),
                        max(Z[i,-1],Z[j,-1])*(max(-vj,0)+max(vi,0)))
                return up(num,9*D)
            steps={}
            for tag in tags:
                v,a=tag
                k,nxt,ot,it=ranks[tag]
                U[tag]=min(U[tag],up(k*21*D,20)-469*D//1000,X[tag]+up(Q[v],2))
                Y[tag]=up(498*Q[v],1000) if k!=5 else 0
            for tag in reversed(tags):
                v,a=tag
                k,nxt,ot,it=ranks[tag]
                if nxt in sign:
                    steps[tag]=drift(v,nxt[0],a)
                    Y[nxt]=min(Y[nxt],Y[tag]+steps[tag])
            for tag in tags:
                v,a=tag
                k,nxt,ot,it=ranks[tag]
                val=max([0]+[X[u,b]+Q[u] for u,b in ot]+[Y[u,a]+up(Q[u]**2,18*D) for u in it])
                X[tag]=min(X[tag],val+up(Q[v]**2,18*D))
                if nxt in sign:
                    j=nxt[0]
                    X[tag]=min(X[tag],X[nxt]+steps[tag])
                    for s in (-1,1):
                        K[v,a,s]=min(K[v,a,s],K[j,a,s]+steps[tag])
                X[tag]=min(X[tag],K[v,a,1],K[v,a,-1])
                for s in (-1,1):
                    K[v,a,s]=min(K[v,a,s],X[tag]+up(5*Z[v,-s],6))
                    Z[v,-s]=min(Z[v,-s],up(6*(K[v,a,s]+Y[tag]),5))
            def edgeval(i,j,a,s):
                return K[j,a,-s]+drift(i,j,a)+up(76*Q[i]+212*Q[j],1000)
            for i,j,a,s in edges:
                K[i,a,s]=min(K[i,a,s],edgeval(i,j,a,s))
            def params(ch):
                a,s,seq,need,m=ch
                R=0
                partners={}
                for part in (seq[:m],seq[m:][::-1]):
                    events=[]
                    for tag,later in need:
                        if tag[0] not in part:
                            continue
                        cap=min(Z[u,s] for u in later) if later else max(Z[seq[m-1],s],Z[seq[m],s])
                        height=X[tag] if ch in chosen else U[tag]+up(Q[tag[0]]**2,36*D)
                        events.append((cap,height))
                        if len(later)==1:
                            b=tag[0]
                            partners[b]=later[0]
                            partners[later[0]]=b
                    last=0
                    for cap,val in sorted(events):
                        R+=max(y for x,y in events if x>=cap)*(cap-last)
                        last=cap
                return R,partners
            def lower(v,a):
                pos=max([0]+[U[u,1-a] for u in ray[v,a] if sign[u,1-a]==1])
                negx=max([0]+[U[u,1-a] for u in ray[v,a] if sign[u,1-a]==-1])
                return max(2*D//1000,min(469*D//1000,496*D//1000-up((pos+negx),9)),469*D//1000 if len(ray[v,a])==1 else 0)
            for ch in chains:
                if ch in extra:
                    a,s,seq,need,m=ch
                    B=next(t[0]for t,later in need if not later)
                    L=seq[m] if seq[m-1]==B else seq[m-1]
                    h,d=lower(B,a),lower(L,a)
                    if 100*U[L,a]>441*D or min(h,d)<=28*D//1000 or 4*(h-28*D//1000)*(d-28*D//1000)<=(528*D//1000-h)**2: continue
                a,s,seq,need,m=ch
                R,partners=params(ch)
                if R==0:
                    return True
                A=up(R,9*D)
                span=max(sum(max([0]+[U[u,1-a] for u in part if sign[u,1-a]==direction]) for direction in (-1,1)) for part in (seq[:m],seq[m:]))
                delta=753*D//1000-min(525*D//1000,up(span,9))
                C=up(R,9*delta)
                for v in seq:
                    Z[v,-s]=min(Z[v,-s],C)
                    X[v,a]=min(X[v,a],A)
                    K[v,a,s]=min(K[v,a,s],up(5*C,6))
                    if ch in chosen:
                        if v==seq[m-1] or v==seq[m]:
                            B=Z[partners[v],s] if v in partners else 0
                            pos=root(500*B*B+1000*(R+Y[v,1-a]*Z[v,s]),442)
                        elif v in partners:
                            pos=Z[partners[v],s]
                        else:
                            pos=root(100*R,49)
                    else:
                        pos=root(1000*(R+Y[v,1-a]*Z[v,s]),442)
                    Z[v,s]=min(Z[v,s],pos+C)
            if max(Z.values())<D:
                return True
        def score(opt):
            val,o=opt
            if val:
                i,j,a,s=o
                return K[i,a,s]-edgeval(*o)
            a,s,seq,need,m=o
            R,_=params(o)
            return max(max(X[v,a]-up(R,9*D),Z[v,-s]-up(488*R,1000*D)) for v in seq)
        if not rem:
            return False
        best=max(rem,key=lambda j:min(score(x) for x in pairs[j]))
        if min(score(x) for x in pairs[best])<=0:
            return False
        for val,data in pairs[best]:
            if not refine(Z.copy(),X.copy(),U.copy(),K.copy(),
                          chains+([] if val else [data]),edges+([data] if val else []),rem-{best}):
                return False
        return True
    ok=refine(Z,X,U,K,chosen+extra,[],set(range(len(pairs))))
    stats['branches']+=(nodes-1)//2
    stats['direct' if nodes==1 else 'split']+=1
    return ok

def main():
    stats=Counter()
    for p in permutations(range(6)):
        if p!=min(transform(p)):
            continue
        stats['words']+=1
        pairs,sign,ray,ranks,make=grid(p)
        for chosen in product(*pairs):
            stats['assignments']+=1
            if not constraints(list(chosen),sign,ray,ranks,make,stats):
                print('UNRESOLVED',p,tuple(c[0]for c in chosen),flush=True)
                stats['unresolved']+=1
    print(dict(stats))
    if stats['unresolved'] or stats['words']!=115 or stats['assignments']!=6656:
        raise ArithmeticError('incomplete')
    print('PASS')

if __name__=='__main__':
    main()
