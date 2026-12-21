"""Repeat the Boolean proof over all words with no symmetry reduction.

Reuse the geometric rule implementation. Resolve the 60 possible trial signs
by the alternative bit-mask propagation in check_units. Build the opposing
pairs independently from the row and column vacancies.
"""
from itertools import permutations, product, combinations
from collections import Counter
import one_scale as proof
from check_units import parallel_check

def all_pairs(word):
    tiles=[(x,y) for y in range(6) for x in range(6) if word[y]!=x]
    out=set()
    for i,j in combinations(tiles,2):
        if i[0]>j[0]:
            i,j=j,i
        dy=j[1]-i[1]
        if j[0]!=i[0]+1 or abs(dy)!=1:
            continue
        if word[i[1]]<j[0] or word[j[1]]>i[0]:
            continue
        if (word.index(i[0])-i[1])*dy>0 and (word.index(j[0])-j[1])*dy<0:
            out.add((i,j))
    return out

def main():
    proof.unit_check=parallel_check
    stats=Counter()
    for p in permutations(range(6)):
        stats['words']+=1
        pairs,sign,ray,ranks,make=proof.grid(p)
        direct=all_pairs(p)
        check=set()
        for h,v in pairs:
            (a,s,seq,need,m)=h
            (b,t,sq,other,n)=v
            if a!=0 or b!=1 or s!=-t or set(seq[m-1:m+1])!=set(sq[n-1:n+1]):
                raise ArithmeticError('inconsistent chain endpoints')
            check.add(seq[m-1:m+1])
        if check!=direct or len(pairs)!=len(check):
            raise ArithmeticError('incorrect opposing pairs')
        stats['pairs']+=len(pairs)
        for chosen in product(*pairs):
            stats['assignments']+=1
            how=proof.prove(chosen,sign,ray,ranks,make)
            stats[how]+=1
            if how=='unresolved':
                raise ArithmeticError((p,chosen))
    print(dict(stats))
    if (stats['words'],stats['pairs'],stats['assignments'])!=(720,4000,40384):
        raise ArithmeticError('inconsistent total')
    print('PASS all words')

if __name__=='__main__':main()
