"""Generate the signed moving-rank cases from the vacancy permutations."""
from itertools import permutations, product
from grid import grid, propagate, transform


def remaining():
    for word in permutations(range(6)):
        if word != min(transform(word)):
            continue
        choices, directions, rays, _, make = grid(word)
        for selected in product(*choices):
            deduction = propagate(selected)
            if deduction is None:
                continue
            records, signs = deduction
            yield word, selected, records, signs

def cell_id(cell):
    x, y = cell
    return x + 6*y


def main():
    count = 0
    for word, selected, records, signs in remaining():
        label = ''.join(str(v) for v in word)
        axes = ''.join(str(c[0]) for c in selected)
        print(label, axes)
        print(len(selected), len(records), len(signs))
        for axis, _, seq, _, cut in selected:
            print(cell_id(seq[cut-1]), cell_id(seq[cut]), axis)
        for cell, axis in sorted(records):
            print(cell_id(cell), axis)
        for cell, sign in sorted(signs.items()):
            print(cell_id(cell), sign)
        count += 1
    if count != 1666:
        raise ArithmeticError('case count')


if __name__ == '__main__':
    main()
