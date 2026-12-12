"""Optional rediscovery. Needs NumPy and SciPy. Replay needs neither."""
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path
import json
import numpy as np
from scipy.optimize import linprog
from localLP import check_one


def exact_vertex(equations,n):
    # Solve homogeneous equations rationally after fixing the first weight to 1.
    base = {}
    for a in [[1]+[0]*(n-1)+[1]]+[row+[0] for row in equations]:
        a = list(map(Fraction,a))
        for j in range(n):
            if not a[j]:
                continue
            if j not in base:
                base[j] = [v/a[j] for v in a]
                break
            a = [u-a[j]*v for u,v in zip(a,base[j])]
        if len(base) == n:
            break
    if len(base) != n:
        return None
    sol = [Fraction(0)]*n
    for j in reversed(range(n)):
        sol[j] = base[j][-1]-sum(base[j][i]*sol[i] for i in range(j+1,n))
    denom = lcm(*(v.denominator for v in sol))
    a = [int(x*denom) for x in sol]
    g = gcd(*a)
    return [v//g for v in a]


def find_one(rows,n,attempt):
    mat = np.zeros((len(rows),n),dtype=np.int64)
    for i,(_,a) in enumerate(rows):
        for j,v in a.items():
            mat[i,j] = v
    norm = np.array([int(s) for s,a in rows])
    A = mat / np.maximum(1,abs(mat).max(axis=1))[:,None]
    rng=np.random.default_rng(attempt)
    cost=np.ones(len(rows)) if attempt==0 else (rng.random(len(rows))+.05)*(1-0.98*norm)
    res = linprog(cost, A_ub=np.vstack([A.T,-norm]),
                  b_ub=np.r_[np.zeros(n),-1.0], bounds=(0,None),method='highs-ds',
                  options={'primal_feasibility_tolerance':1e-9,
                           'dual_feasibility_tolerance':1e-9})
    if not res.success:
        raise ArithmeticError(res.message)
    for threshold in (0,1e-14,1e-10,1e-8,1e-12):
        ids = np.where(res.x > threshold)[0].tolist()
        gap = abs(res.x @ A)
        equations = mat[ids].T[np.argsort(gap)].tolist()
        weights = exact_vertex(equations,len(ids))
        if weights:
            proof = [list(pair) for pair in zip(ids,weights)]
            try:
                check_one(rows,proof,n)
                return proof
            except ValueError:
                pass
    raise ArithmeticError("could not reconstruct an exact vertex")


def discover(rows,n):
    for attempt in range(10):
        try:return find_one(rows,n,attempt)
        except ArithmeticError:pass
    raise ArithmeticError('No verified vertex')

