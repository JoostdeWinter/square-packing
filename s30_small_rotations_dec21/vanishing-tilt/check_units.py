"""Recheck one_scale.py's unit propagations, running 60 trials in parallel."""
import one_scale

def parallel_check(clauses, trials):
    assert len(trials) == len(set(trials)) == 60
    full = (1 << len(trials)) - 1
    # bits[L] records the tilt trials that force literal L. Python negative
    # indices wrap into the second half of a vector of length 2n+1.
    size = 1 + 2 * max(abs(x) for clause in clauses for x in clause)
    bits = [0] * size
    pending = []
    implied = [[] for _ in bits]
    multi = [[] for _ in bits]
    for clause in clauses:
        if len(clause) == 1:
            bits[clause[0]] = full
            pending.append(clause[0])
        elif len(clause) == 2:
            a,b = clause
            implied[-a].append(b)
            implied[-b].append(a)
        else:
            assert len(clause) > 2
            for x in clause:
                multi[-x].append(clause)
    for k,x in enumerate(trials):
        bits[x] |= 1 << k
        pending.append(x)
    bad = 0
    while pending and bad != full:
        x = pending.pop()
        bad |= bits[x] & bits[-x]
        active = bits[x] & ~bad
        if not active:
            continue
        for y in implied[x]:
            if active & ~bits[y]:
                bits[y] |= active
                pending.append(y)
        for clause in multi[x]:
            for y in clause:
                if y == -x:
                    continue
                new = active & ~bits[y]
                if not new:
                    continue
                for z in clause:
                    if z != y:
                        new &= bits[-z]
                        if not new:
                            break
                if new:
                    bits[y] |= new
                    pending.append(y)
    return bad == full

if __name__ == '__main__':
    one_scale.unit_check = parallel_check
    one_scale.main()
