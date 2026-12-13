"""Finite part of the grid argument in Proof.md. Python 3.10+ standard library only."""
import json
from collections import Counter, defaultdict
from fractions import Fraction, Fraction as Q
from itertools import combinations, permutations, product
from math import ceil
from functools import cache
from pathlib import Path
from typing import NamedTuple


def require(condition, context):
    if not condition:
        raise ValueError(context)


class Chain(NamedTuple):
    k: int    # longitudinal axis, x=0, y=1
    i: int    # cut after longitudinal rank i
    d: int    # physical signed slope times d in the rising frame
    path: tuple
    out: tuple  # transverse outward sites, by longitudinal rank

    def edge(self):
        return tuple(sorted(self.path[self.i:self.i+2]))

    def next_sites(self, j):
        if j in (self.i, self.i+1):
            return (self.i, self.i+1)
        return (j+1 if j < self.i else j-1,)



E=Q(1,10)
pen=Q(205,1000)
def width(n):
    return max(0,104*n-47)  # units 1/1000


def orbit(v):
    u = tuple(v.index(j) for j in range(5))
    return {tuple((4-r if flip else r) for r in p[::step])
            for p in (v,u) for step in (1,-1) for flip in (False,True)}


def chains(v):
    """Enumerate diagonals compressed longitudinally along each possible axis."""
    grid = [(x,y) for x in range(5) for y in range(5) if v[x] != y]
    sign = {(x,y): (1 if x < v.index(y) else -1, 1 if y < v[x] else -1)
            for x,y in grid}
    cuts = {(k,i): [] for k in range(2) for i in range(4)}
    edges = defaultdict(list)
    for a,b in combinations(grid,2):
        if any(abs(a[k]-b[k]) != 1 for k in (0,1)):
            continue
        for k in (0,1):
            lo,hi = sorted((a,b), key=lambda pt: pt[k])
            if sign[lo][k] != 1 or sign[hi][k] != -1:
                continue
            i = lo[k]
            rise = hi[1-k]-lo[1-k]
            path = tuple((j, (lo if j <= i else hi)[1-k])[::1-2*k]
                         for j in range(5))
            require(all(p in sign for p in path), (v,a,b,k))
            out = tuple(j for j,p in enumerate(path)
                        if sign[p][1-k] != (rise if j <= i else -rise))
            c = Chain(k,i,rise*(1-2*k),path,out)
            require(c.edge() == (a,b), c)
            cuts[k,i].append(c)
            edges[a,b].append(c)
    require(all(cuts.values()), v)
    return cuts, {edge:opts for edge,opts in edges.items() if len(opts)==2}


def representatives():
    count = 0
    reps = Counter()
    for v in permutations(range(5)):
        _, both = chains(v)
        if any(all(not c.out for c in options) for options in both.values()):
            count += 1
        else:
            reps[min(orbit(v))] += 1
    require(count == 98 and sum(reps.values()) == 22, (count,reps))
    for v,m in reps.items():
        require(len(orbit(v)) == m, (v,m))
    return reps


def selections(v):
    cuts, both = chains(v)
    # Choose the direction of every double compression. A missing cut must
    # then use at least one of its singly compressed edges.
    for chosen in product(*both.values()):
        covered = {(c.k,c.i) for c in chosen}
        extra = [[c for c in options if c.edge() not in both]
                 for key,options in cuts.items() if key not in covered]
        for others in product(*extra):
            yield chosen+others


def transfer_bounds(arcs, seeds):
    """Each tuple L at u certifies 2*clipped_slope(u) <= sum(eta[l] for l in L).
    Repeated indices are charged with multiplicity. Discarding any bound is safe.
    """
    bounds = defaultdict(list)
    # Keep tuples intact, including multiplicities. Only the old set
    # comparisons use bit masks instead of constructing temporary sets.
    for u,l in seeds:
        bounds[u].append(((l,),1<<l))
    for _ in range(20):
        changed = False
        for u,v,fee in arcs:
            for tail,mask in bounds[v]:
                bits=mask if fee is None else mask | (1<<fee)
                if any((old & bits)==old for _,old in bounds[u]):
                    continue
                path = tail if fee is None else tuple(sorted(tail+(fee,)))
                bounds[u] = [e for e in bounds[u] if (bits & e[1])!=bits]
                bounds[u].append((path,bits))
                changed = True
        if not changed:
            break
    return defaultdict(list,{u:[p for p,m in t] for u,t in bounds.items()})


# Sparse vectors. Column 7*m+j stores the twice F of the clipped slope of site j
# in chain m. Columns 7*m+5 and 7*m+6 are B_m and eta_m.
def x(m,j):
    return 7*m+j

def B(m):
    return 7*m+5

def T(m):
    return 7*m+6


def system(sel,v,data,witness=None):
    """Keep row numbering identical. Skip arithmetic for zero multipliers.
    With no witness, generate every row for a dense cross-check or search.
    """
    needed=None if witness is None else {idx for idx,_ in witness}
    E,pen0,cap0,beta0,lo,mul,mul2,D,gamma=data
    @cache
    def pen(c):
        def spread(js):
            ds=[(-1 if j in c.out else 1)*D[c.path[j],1-c.k] for j in js]
            return max([0]+ds)-min([0]+ds)
        w=max(spread(range(c.i+1)),spread(range(c.i+1,5)))
        return -Q(ceil(1000*(-gamma+w/2+E/4)),1000)
    """Return rows (strict, coefficients), all oriented >= 0 or > 0."""
    rows = []
    def skip():
        if needed is not None and len(rows) not in needed:
            rows.append(None)
            return True
        return False

    def add(terms, strict=False):
        if skip():return
        a={}
        for col,val in terms:
            a[col]=a[col]+val if col in a else val
        # ceil(10000*v) via exact integer division for ints and fractions.
        rows.append((strict,{j:-((-v.numerator*10000)//v.denominator)
                             for j,v in a.items() if v}))

    seen = defaultdict(list)
    pins = defaultdict(list)
    arcs, seeds = [], []
    zero = set()
    for m,c in enumerate(sel):
        k,i,_,path,out = c
        for j,site in enumerate(path):
            seen[site].append((m,j))
            pins[site,k].append(m)
            if j in (i,i+1):
                add([(B(m),1),(x(m,j),-1)])
            else:
                r, = c.next_sites(j)
                add([(x(m,r),1),(x(m,j),-1)])
                arcs.append(((m,j),(m,r),None))
        add([(x(m,i),1),(x(m,i+1),1),(B(m),-1)])
        if i not in out and i+1 not in out:
            if i==0: zero.add((path[1],k))
            if i==3: zero.add((path[3],k))
    # upper estimates for excess along two axes at shared sites
    def top(m,j):
        c=sel[m];y=c.path[j][1-c.k]
        sense=c.d*(1-2*c.k)*(1 if j>c.i else -1)
        return cap0[c.path[j],1-c.k]
    cap={(c.path[j],1-c.k):top(m,j) for m,c in enumerate(sel) for j in c.out}
    half=Q(1,2)
    floor_rate=Q(1,100)
    base_rate=[E*sum(j in (c.i,c.i+1) for j in c.out)/2 for c in sel]
    def rate(m,site):
        c=sel[m]
        a=c.path.index(site)
        r=sum(max((cap[c.path[j],1-c.k] for j in c.out if (j<=c.i)==left and (j>=a if a<=c.i else j<=a)), default=0) for left in [False,True])
        return max(floor_rate,r+base_rate[m])
    for _ in range(4):
        updated={key:min([value]+[E*rate(m,key[0]) for m in pins[key]]) for key,value in cap.items()}
        if cap==updated:break
        cap=updated
    # All cap updates are complete. Only now is rate immutable.
    rate=cache(rate)
    @cache
    def costs(l):
        h=rate(l,sel[l].path[0])/pen(sel[l])
        return mul*h*h/4,mul*(h+h*h/4)
    for items in seen.values():
        for (m,j),(l,r) in permutations(items,2):
            if sel[m].d != sel[l].d:
                if not skip():add([(T(l),E/2),(x(m,j),-1)])
                if not skip():add([(B(l),costs(l)[0]),(x(m,j),-1)])
                seeds.append(((m,j),l))
            else:
                if not skip():add([(T(l),E),(x(l,r),1),(x(m,j),-1)])
                if not skip():add([(B(l),costs(l)[1]),(x(l,r),1),(x(m,j),-1)])
                arcs.append(((m,j),(l,r),l))

    bounds = transfer_bounds(arcs, seeds)
    for m,c in enumerate(sel):
        k,i,_,path,out = c
        terms = [(T(m),-pen(c))]
        for j in range(5):
            prev=j-1 if j<=i else j+1
            if j not in out:
                beta=beta0[c.path[j],k]
                terms.append((x(m,j),-(half-beta)))
                if 0<=prev<5: terms.append((x(m,prev),-beta))
            else:
                terms.append((x(m,j),half))
                if 0<=prev<5:terms.append((x(m,prev),-lo))
        choices = []
        for j in out:
            key = path[j],1-k
            if key in zero:
                choices.append([[]])
                continue
            opts = []
            for l in pins[key]:
                cost = rate(l,key[0])*(mul/2)
                opts.append([(B(m),cost),(B(l),cost)])
            for transfers in product(*(bounds[m,r] for r in c.next_sites(j))):
                opts.append([(T(l),cap[key]/2) for walk in transfers for l in walk])
            choices.append(opts)
        for group in product(*choices):
            add(terms+[term for option in group for term in option], True)
    return rows


def check_one(rows, witness, ncols):
    require(type(witness) is list and witness, "missing multipliers")
    total = [0]*ncols
    strict = False
    last = -1
    for idx,weight in witness:
        require(type(idx) is int and last < idx < len(rows), "bad row index")
        require(type(weight) is int and weight > 0, "bad integer multiplier")
        last = idx
        s,a = rows[idx]
        strict |= s
        for col,val in a.items():
            require(0 <= col < ncols and type(val) is int, "bad coefficient")
            total[col] += weight*val
    require(strict and max(total) <= 0, "failed integer contradiction")


