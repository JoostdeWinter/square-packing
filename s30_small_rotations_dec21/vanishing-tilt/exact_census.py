#!/usr/bin/env python3
"""Finite inference for the small-tilt theorem. No floating point arithmetic.
Cells are (column,row), ranks 0 through 5. Tags are (cell,axis), x=0, y=1.
This file uses only the Python standard library.
"""
from collections import Counter
from itertools import product, permutations

def transform(p):
    q = tuple(p.index(j) for j in range(6))
    for word in (p, q, p[::-1], q[::-1]):
        yield word
        yield tuple(5-i for i in word)

def move(c, a, offset):
    return (c[0]+offset, c[1]) if a == 0 else (c[0], c[1]+offset)

def grid(p):
    inv = tuple(p.index(i) for i in range(6))
    cells = [(x,y) for x in range(6) for y in range(6) if p[y]!=x]
    sign = {(v,a): 1 if v[a] < (p,inv)[a][v[1-a]] else -1
            for v in cells for a in range(2)}
    # A tag's "forward" direction points to its vacancy.
    ray = {}
    for (v,a), s in sign.items():
        steps = v[a] if s>0 else 5-v[a]
        ray[v,a] = tuple(move(v,a,-i*s) for i in range(steps,-1,-1))
    def make(c,d,a):
        if c[a]>d[a]: c,d=d,c
        r = 1-a
        m = c[a]+1
        seq = ray[c,a] + ray[d,a][::-1]
        assert len(seq)==6 and seq[m-1:m+1]==(c,d)
        sigma = (1-2*a)*(d[r]-c[r])
        assert abs(sigma)==1
        # Each entry gives the transverse tag and all strictly later
        # cells on this part in its reading order from wall to join.
        need = []
        for k,v in enumerate(seq):
            assert sign[v,a] == (1 if k<m else -1)
            if sign[v,r]*sign[v,a]*(1-2*a) != sigma:
                later = seq[k+1:m] if k<m else seq[m:k][::-1]
                need.append(((v,r), later))
        return (a, sigma, seq, tuple(need), m)
    pairs=[]
    for c in cells:
        if sign[c,0]<0: continue
        d = (c[0]+1, c[1]+sign[c,1])
        if (d,0) in sign and sign[d,0]<0 and sign[d,1] != sign[c,1]:
            pairs.append((make(c,d,0),make(c,d,1)))
    assert pairs
    ranks = {}
    for tag,s in sign.items():
        v,a = tag
        k = 5-v[a] if s>0 else v[a]
        assert k>0
        nxt = (move(v,a,s),a)
        group = [u for u in cells if u[a]==nxt[0][a]]
        outgoing = {(u,a) for u in group if sign[u,a]==s}
        inward = {u for u in group if sign[u,a]!=s}
        ranks[tag] = (k,nxt,outgoing,inward)
    return pairs,sign,ray,ranks,make

def force(chains):
    forced={}
    while True:
        n=len(forced)
        filtered=[]
        for a,s,seq,need,m in chains:
            active=tuple((u,after) for u,after in need
                         if all(forced.get(v,s)==s for v in after))
            if not active: return None
            common=set.intersection(*(set(after) for u,after in active))
            for v in common: forced[v]=s
            filtered.append((a,s,seq,active,m))
        if n==len(forced): return forced,filtered

def auxiliary(chains,sign,ray,make):
    extra=set()
    for a,s,seq,need,m in chains:
        r=1-a
        for part in (seq[:m],seq[m:][::-1]):
            # Only one part has adverse tiles. Its last adverse is
            # followed by a run of favourable cells with negative gap.
            if not all(v in part for (v,_),later in need): continue
            start=1+max(part.index(v) for (v,_),later in need)
            for B in part[start:]:
                dx,dy=sign[B,a],sign[B,r]
                D=move(move(B,a,-dx),r,dy)
                if sign.get((D,a))!=dx or sign[D,r]!=-dy: continue
                if all(sign[u,r]==-dy for u in ray[D,a]):
                    aux=make(B,D,r)
                    assert any(v==B and not later for (v,_),later in aux[3])
                    extra.add(aux)
    return extra

def infer(A,chains,extra,forced,ranks):
    # The normalizing scale is the maximum raw offset on A.
    bound=set(A)                 # raw displacement O(M)
    small=set()                  # raw displacement o(M)
    tight=set()                  # raw displacement <= (.5+o(1)) q + o(M)
    Q=set(v for v,a in A)        # slope magnitude O(M)
    Z=set()                      # slope magnitude o(M)
    marks={1:set(),-1:set()}
    all_chains=list(chains)+list(extra)
    done=set()
    while True:
        n=sum(map(len,(bound,small,tight,Q,Z,marks[1],marks[-1])))
        for i,(a,s,seq,need,m) in enumerate(all_chains):
            if i in done: continue
            if all(t in bound for t,later in need):
                marks[s].update(seq)
                Q.update(seq)
                Z.update(v for v in seq if v in marks[-s] or forced.get(v,s)!=s)
                bound.update((v,a) for v in seq)
                tight.update((v,a) for v in seq)
                if all(t in small for t,later in need):
                    small.update((v,a) for v in seq)
                    Z.update(seq)
                    done.add(i)
                    continue
            if i>=len(chains) or not all(t in bound for t,after in need):
                continue
            # Every active source is tight or its useful slope interval is o(M).
            if all(t in tight or not Z.isdisjoint(after) for t,after in need):
                keep=set()
                for (v,r),after in need:
                    if len(after)==1 and v not in Z and after[0] not in Z:
                        keep.update((v,after[0]))
                for v in seq:
                    if v not in keep:
                        Z.add(v)
                        small.add((v,a))
                if not keep: done.add(i)
        for tag,(k,nxt,outward,inward) in ranks.items():
            v,a=tag
            if tag in small:
                bound.add(tag)
                tight.add(tag)
                Z.add(v)
            if tag in bound: Q.add(v)
            if nxt in bound: bound.add(tag)
            if nxt in small: small.add(tag)
            if nxt in tight and nxt[0] in Q: tight.add(tag)
            if k==1 and (v,1-a) in bound: tight.add(tag)
            if inward<=Q:
                if outward<=small: tight.add(tag)
                if outward<=bound and v in Q: bound.add(tag)
            if tag in tight:
                if v in Z: small.add(tag)
                if v in Q: bound.add(tag)
        Q.update(Z)
        if n==sum(map(len,(bound,small,tight,Q,Z,marks[1],marks[-1]))):
            return small,bound,Z,Q,tight

def prove(p,chosen,sign,ray,ranks,make):
    result=force(chosen)
    if result is None: return 'sign'
    forced,chains=result
    extra=auxiliary(chosen,sign,ray,make)
    A={tag for a,s,seq,need,m in chains for tag,later in need}
    while A:
        small,bound,Z,Q,tight=infer(A,chains,extra,forced,ranks)
        if A<=small: return 'scale'
        B=A&small
        if not B: break
        A=B
    return 'manual'

def main():
    stats=Counter()
    left=[]
    for p in permutations(range(6)):
        if p!=min(transform(p)): continue
        stats['words']+=1
        pairs,sign,ray,ranks,make=grid(p)
        for choices in product((0,1),repeat=len(pairs)):
            chosen=[pair[i] for pair,i in zip(pairs,choices)]
            stats['assignments']+=1
            if any(not c[3] for c in chosen):
                stats['empty']+=1
                continue
            how=prove(p,chosen,sign,ray,ranks,make)
            stats[how]+=1
            if how=='manual':
                left.append((''.join(map(str,p)),''.join(map(str,choices))))
    print(dict(stats))
    print('Remaining',len(left),left)
    expected = [('130524', '01'+str(x)+'00'+str(y)+'10')
                for x,y in product((0,1), repeat=2)] + [('135024','0000000')]
    if left!=expected or dict(stats)!=dict(words=115, assignments=6656,
                                           empty=3424, sign=292, scale=2935,
                                           manual=5):
        raise ArithmeticError('Census differs from the proof')
if __name__=='__main__': main()
