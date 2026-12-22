"""Enumerate the displacement-restricted vacancy permutations and their chain choices."""
from itertools import permutations, product
from collections import Counter
from grid import grid, propagate, transform


def record_closure(records, sign, ray):
    # Every active record must trace back to an unmarked adverse tile.
    marked = set(records)
    while True:
        size = len(marked)
        for v, a in tuple(marked):
            if (v,1-a) in marked:
                return None
            for j in ray[v,a][-2::-1]:
                if sign[j,1-a] == sign[v,1-a]:
                    marked.add((j,a))
                elif (j,1-a) not in marked:
                    break
            else:
                return None
        if size == len(marked):
            return frozenset(marked)


def feasible(needs, records, sign, ray):
    for k, options in enumerate(needs):
        if any(tag in records for tag in options):
            continue
        for tag in options:
            closed = record_closure(records | {tag},sign,ray)
            if closed and feasible(needs[k+1:],closed,sign,ray):
                return True
        return False
    return True


def test(p):
    pairs, sign, ray, ranks, make = grid(p)
    counts = Counter()
    for chosen in product(*pairs):
        counts['assignments'] += 1
        if propagate(chosen) is None:
            continue
        counts['after_propagation'] += 1
        needs = [((seq[m-1],axis), (seq[m],axis))
                 for axis,sg,seq,adverse,m in chosen]
        if feasible(needs,frozenset(),sign,ray):
            counts['after_branching'] += 1
    counts['permutations'] = 1
    counts['remaining_permutations'] = int(counts['after_branching'] > 0)
    return counts


if __name__ == '__main__':
    all_cases, canonical = Counter(), Counter()
    for p in permutations(range(6)):
        counts = test(p)
        all_cases += counts
        if counts['remaining_permutations']:
            for word in transform(p):
                if word[0] == 0 or (word[0] == 1 and word[1] == 0):
                    raise RuntimeError('corner exception')
        if p == min(transform(p)):
            canonical += counts
            if counts['remaining_permutations']:
                print('Remaining', ''.join(map(str,p)), counts['after_branching'])
    print('Up to symmetry', dict(canonical))
    print('All permutations', dict(all_cases))
