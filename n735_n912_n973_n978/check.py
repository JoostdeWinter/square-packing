# Exact check of the Witness/v2 files in witnesses/: every square has a unit edge direction, lies in the closed container,
# and overlaps no other square (contact is allowed). Standard library only. Run: python3 check.py
import json, sys
from fractions import Fraction as F
def chk(p):
    w = json.load(open(p))['witness']; L = F(w['side']); S = []; C = []; AX = []
    for q in w['squares']:
        x, y = map(F, q['center']); b = q.get('basis') or q.get('u') or q.get('direction')
        c, s = map(F, b[0] if isinstance(b[0], list) else b)
        assert c*c + s*s == 1, 'basis not unit'
        h = F(1, 2)
        cs = [(x + i*h*c - j*h*s, y + i*h*s + j*h*c) for i, j in [(-1,-1),(1,-1),(1,1),(-1,1)]]
        for px, py in cs: assert 0 <= px <= L and 0 <= py <= L, 'outside'
        S.append(cs); C.append((x, y)); AX.append([(c, s), (-s, c)])
    n = len(S); assert n == w['n']
    o = sorted(range(n), key=lambda i: C[i][0]); pairs = 0
    for a in range(n):
        i = o[a]
        for bb in range(a+1, n):
            j = o[bb]
            if C[j][0]-C[i][0] > F(3, 2): break
            if abs(C[j][1]-C[i][1]) > F(3, 2): continue
            pairs += 1
            for ux, uy in AX[i] + AX[j]:
                pi = [px*ux+py*uy for px, py in S[i]]; pj = [px*ux+py*uy for px, py in S[j]]
                if max(pi) <= min(pj) or max(pj) <= min(pi): break
            else: raise AssertionError(f'overlap {i} {j}')
    print('PASS', n, '%.15f' % float(L), 'close pairs', pairs)
from pathlib import Path
for p in sys.argv[1:] or sorted(str(q) for q in Path(__file__).parent.glob("witnesses/*.yaml")): chk(p)
