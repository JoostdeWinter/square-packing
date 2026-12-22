"""Cross-check all vacancy words without using symmetry, using the same inequalities."""
from itertools import permutations, product
from collections import Counter
from ninth import constraints, grid
stats = Counter()
for p in permutations(range(6)):
    stats['words'] += 1
    pairs, sign, rays, ranks, make = grid(p)
    # Construct the opposing diagonal pairs independently of the grid routine.
    cells = [(x,y) for y in range(6) for x in range(6) if p[y]!=x]
    opposing = []
    for x,y in cells:
        for dy in (-1,1):
            X,Y=x+1,y+dy
            if (X,Y) not in cells:
                continue
            if p[y]>x and p[Y]<X and (p.index(x)-y)*dy>0 and (p.index(X)-Y)*dy<0:
                opposing.append((make((x,y),(X,Y),0),make((x,y),(X,Y),1)))
    if sorted(pairs) != sorted(opposing):
        raise ArithmeticError(p)
    for chosen in product(*opposing):
        stats['assignments'] += 1
        if not constraints(list(chosen), sign, rays, ranks, make, stats):
            print('UNRESOLVED', p, tuple(c[0] for c in chosen), flush=True)
            stats['unresolved'] += 1
print(dict(stats))
if stats['words']!=720 or stats['assignments']!=40384 or stats['unresolved']:
    raise ArithmeticError('incomplete')
print('PASS')
