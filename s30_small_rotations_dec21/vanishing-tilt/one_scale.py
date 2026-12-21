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
    negative=set()
    for a,s,seq,need,m in chains:
        r=1-a
        for part in (seq[:m],seq[m:][::-1]):
            # Only one part has adverse tiles. Its last adverse is
            # followed by a run of favourable cells with negative gap.
            if not all(v in part for (v,_),later in need): continue
            start=1+max(part.index(v) for (v,_),later in need)
            for B in part[start:]:
                negative.add((B,a))
                dx,dy=sign[B,a],sign[B,r]
                D=move(move(B,a,-dx),r,dy)
                if sign.get((D,a))!=dx or sign[D,r]!=-dy: continue
                if all(sign[u,r]==-dy for u in ray[D,a]):
                    aux=make(B,D,r)
                    assert any(v==B and not later for (v,_),later in aux[3])
                    extra.add(aux)
    return extra,negative

def unit_check(clauses, trials):
    # A positive integer names a Boolean variable. A minus sign negates it.
    # occurrences[x] indexes clauses in which setting x true removes -x.
    occurrences = {i: [] for c in clauses for i in c}
    for c in clauses:
        for i in c:
            occurrences.setdefault(-i, []).append(c)
    def propagate(known, stack):
        while stack:
            x = stack.pop()
            if x in known:
                continue
            if -x in known:
                return False
            known.add(x)
            for c in occurrences[x]:
                missing = None
                for y in c:
                    if y in known:
                        break
                    if -y not in known:
                        if missing is not None:
                            break
                        missing = y
                else:
                    if missing is None:
                        return False
                    stack.append(missing)
        return True
    known = set()
    if not propagate(known, [c[0] for c in clauses if len(c)==1]):
        return True
    return all(not propagate(known.copy(), [x]) for x in trials)

def at_limit(chains, extra, forced, sign, ranks):
    ids = {}
    clauses = []
    def atom(*args):
        return ids.setdefault(args,len(ids)+1)
    def add(*parts):
        clauses.append(tuple(dict.fromkeys(parts)))
    def tilt(v,s):
        return atom('tilt',v,s)
    def excess(v,a):
        return atom('excess',v,a)
    def corner(v,a,s):
        return atom('corner',v,a,s)
    def moved(v,a):
        return atom('moved',v,a)
    cells = [v for v,a in sign if a==0]
    for v in cells:
        p,n = tilt(v,1), tilt(v,-1)
        add(-p,-n)
        if v in forced:
            add(-tilt(v,-forced[v]))
        for a in range(2):
            f,m = excess(v,a),moved(v,a)
            add(-p,m)
            add(-n,m)
            add(-f,m)
            add(-m,p,n,f)
            _,nxt,outgoing,_ = ranks[v,a]
            for s in (-1,1):
                c,t = corner(v,a,s),tilt(v,-s)
                add(-c,f,t)
                add(-f,c)
                add(-t,c)
                if nxt in sign:             # consecutive axial step
                    add(-c,corner(*nxt,s))
            # Match unit-chord intervals to the next rank.
            add(-f,*(moved(*x) for x in outgoing))

    # Additional diagonal constraints. Each option is a conjunction of
    # clauses. Distribute the disjunction of the two options into clauses.
    for v in cells:
        for dy in (-1,1):
            u = (v[0]+1,v[1]+dy)
            if (u,0) not in sign:
                continue
            options = []
            for a,d in enumerate((1,dy)):
                s = dy*(1-2*a)
                h,k = d*sign[v,a], -d*sign[u,a]
                c,e = corner(v,a,h*s), corner(u,a,k*s)
                if h==k==1:
                    options.append([(-c,),(-e,)])
                elif h==1:
                    options.append([(-c,e)])
                elif k==1:
                    options.append([(-e,c)])
                else:
                    options.append([])
            for x in options[0]:
                for y in options[1]:
                    add(*x,*y)

    for a,s,seq,need,m in list(chains)+list(extra):
        for v in seq:
            add(-tilt(v,-s))
            add(-excess(v,a))
    for i,(a,s,seq,need,m) in enumerate(chains):
        losses = []
        partners = {}
        for tag,later in need:
            event = atom('loss',i,tag)
            losses.append(event)
            add(-event,excess(*tag))
            for u in later:
                add(-event,tilt(u,s))
            if len(later)==1:
                b = tag[0]
                partners[b] = later[0]
                partners[later[0]] = b
        for v in seq:
            clause = [-tilt(v,s)] + losses
            if v in partners:
                clause.append(tilt(partners[v],s))
            add(*clause)
    for a,s,seq,need,m in extra:
        for v in seq:
            add(-tilt(v,s),*(moved(*tag) for tag,later in need))
    return unit_check(clauses,[tilt(v,s) for v in cells for s in (-1,1)])

def prove(chosen,sign,ray,ranks,make):
    if any(not c[3] for c in chosen):
        return 'empty'
    result = force(chosen)
    if result is None:
        return 'sign'
    forced,chains = result
    extra,negative = auxiliary(chosen,sign,ray,make)
    # Use only a single adverse tile with negative rotated gap.
    if any(len(need)==1 and need[0][0] in negative
           for a,s,seq,need,m in chosen):
        return 'turn'
    if at_limit(chains,extra,forced,sign,ranks):
        return 'limit'
    return 'unresolved'

def main():
    stats = Counter()
    unresolved = []
    for p in permutations(range(6)):
        if p!=min(transform(p)):
            continue
        stats['words'] += 1
        pairs,sign,ray,ranks,make = grid(p)
        for choices in product((0,1),repeat=len(pairs)):
            chosen = [pair[i] for pair,i in zip(pairs,choices)]
            stats['assignments'] += 1
            how = prove(chosen,sign,ray,ranks,make)
            stats[how] += 1
            if how=='unresolved':
                unresolved.append((p,choices))
    print(dict(stats))
    if unresolved:
        raise ArithmeticError(unresolved)
    expected = dict(words=115, assignments=6656, empty=3424, sign=292,
                    turn=1005, limit=1935)
    if dict(stats)!=expected:
        raise ArithmeticError('Different assignment counts')
    print('PASS')
if __name__=='__main__':
    main()
