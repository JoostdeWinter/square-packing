#!/usr/bin/env python3
"""Grid construction and implications for thirty tiles. No floating point arithmetic.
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


def propagate(chosen):
    neg=set(); signs={}
    while True:
        n=len(neg)+len(signs)
        for a,s,seq,need,m in chosen:
            active=[(tag,after)for tag,after in need if tag not in neg and all(signs.get(v,s)==s for v in after)]
            if not active:return None
            common=set.intersection(*(set(after) for tag,after in active))
            for v in common:
                signs[v]=s
                if v not in {tag[0]for tag,after in need}:neg.add((v,a))
        if n==len(neg)+len(signs):return neg,signs
