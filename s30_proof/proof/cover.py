#!/usr/bin/env python3
"""Verify the 33-mark covering lemma for side six. See Cover.md."""

# Coordinates relative to the centre, in fortieths of a unit.
MARKS = [(x, 34*r - 85) for r in range(6)
         for x in range(-80 - 20*(r % 2), 81 + 20*(r % 2), 40)]


def linear(a, x, b, y):
    """a*x + b*y on homogeneous coefficient vectors of equal degree."""
    if len(x) != len(y):
        raise ValueError("degree mismatch")
    return tuple(a*i + b*j for i, j in zip(x, y))


def product(x, y):
    """Multiply two homogeneous quadratics."""
    a, b, c = x
    e, f, g = y
    return (a*e, a*f + b*e, a*g + b*f + c*e, b*g + c*f, c*g)


def ge(x, y):
    """Coefficient dominance suffices for x >= y on the whole interval."""
    if len(x) != len(y):
        raise ValueError("degree mismatch")
    return all(a >= b for a, b in zip(x, y))


def fixed(edge, choose):
    """Suggest a constant sweep line. Its validity is checked independently."""
    v = choose(edge[0], edge[1] // 2, edge[2])
    return (v, 2*v, v)


def checked(a, b, m):
    # t in [a/m,b/m]. The variables of the homogeneous forms are (1-z,z).
    c = (m*m - a*a, 2*(m*m - a*b), m*m - b*b)
    s = (2*m*a, 2*m*(a+b), 2*m*b)
    d = (m*m + a*a, 2*(m*m + a*b), m*m + b*b)
    w = linear(1, c, 1, s)
    A = linear(120, d, -20, w)
    C = product(A, d)
    B = product(A, w)
    negB = tuple(-x for x in B)

    # Rectangle [left,right] x [low,high] of centres for each mark.
    left, right, low, high = [], [], [], []
    for x, y in MARKS:
        X = linear(x, c, y, s)
        Y = linear(-x, s, y, c)
        left.append(linear(1, X, -20, d))
        right.append(linear(1, X, 20, d))
        low.append(linear(1, Y, -20, d))
        high.append(linear(1, Y, 20, d))
    ids = range(len(MARKS))

    # Order is a heuristic. Every forward step is verified.
    if a == 0:
        lines = left + right
    else:
        lines = [fixed(x, max) for x in left] + [fixed(x, min) for x in right]
    lines.sort(key=sum)
    if not ge(negB, product(lines[0], d)) or not ge(product(lines[-1], d), B):
        return False

    # Edges of the overlap graph for the vertical intervals.
    meet = [{j for j in ids if ge(high[i], low[j]) and ge(high[j], low[i])}
            for i in ids]
    bottom = {i for i in ids if ge(negB, product(low[i], d))}
    top = {i for i in ids if ge(product(high[i], d), B)}
    clo = [product(c, y) for y in low]
    slo = [product(s, y) for y in low]
    chi = [product(c, y) for y in high]
    shi = [product(s, y) for y in high]

    for L, R in zip(lines, lines[1:]):
        if ge(L, R) or ge(product(L, d), B) or ge(negB, product(R, d)):
            continue  # no interior point needs this step
        active = {i for i in ids if ge(L, left[i]) and ge(right[i], R)}
        # Wall bounds for L <= X <= R. For t > 0, s and c are positive.
        # s*Y >= p, c*Y >= q, s*Y <= r, c*Y <= u.
        p = linear(1, product(c, L), -1, C)
        q = linear(-1, product(s, R), -1, C)
        r = linear(1, product(c, R), 1, C)
        u = linear(-1, product(s, L), 1, C)
        seen = {i for i in active if i in bottom or ge(p, slo[i]) or ge(q, clo[i])}
        todo = set(seen)
        while todo:
            i = todo.pop()
            if i in top or ge(shi[i], r) or ge(chi[i], u):
                break  # a connected chain spans every admissible Y
            extra = (active & meet[i]) - seen
            todo.update(extra)
            seen.update(extra)
        else:
            return False
    return True


def sweep(a, b, m, depth=0):
    if checked(a, b, m):
        return 1, depth
    if depth >= 12:
        raise RuntimeError(f"unverified interval [{a}/{m}, {b}/{m}]")
    n1, k1 = sweep(2*a, a+b, 2*m, depth+1)
    n2, k2 = sweep(a+b, 2*b, 2*m, depth+1)
    return n1+n2, max(k1, k2)


if __name__ == "__main__":
    leaves, depth = sweep(0, 5, 12)
    print(f"PASS marks={len(MARKS)} intervals={leaves} max_depth={depth}")
