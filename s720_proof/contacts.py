"""Exact arithmetic for the contact bounds in CHAINS.md.

Uses the same measure as replay.py. Run replay.py separately for the continuous
covering premise. The max-flow and geometric arguments are in CHAINS.md.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import replay
from bisect import bisect_left
from fractions import Fraction
from itertools import accumulate
from math import ceil

K, q = 27, 24
LENGTH = q*(1<<32)
H = K*q//2

def independent_intervals(row):
    """Entry m maximizes the weight of at most m disjoint 24-segment windows."""
    prefix = [0]+list(accumulate(row))
    n = len(row)
    best = [0]*(n+1)
    ans = [0]
    for m in range(1,K+1):
        nextrow = [0]*(n+1)
        for t in range(q,n+1):
            nextrow[t] = max(nextrow[t-1],best[t-q]+prefix[t]-prefix[t-q])
        best = nextrow
        ans.append(best[n])
    replay.require(ans[-1]==prefix[-1] and ans==sorted(ans),'Interval comparison')
    return ans

def compute():
    tab = replay.read_file('side27.txt',replay.TABLE)
    M = replay.mass(tab)
    v = list(map(int,tab.split()[4:]))
    part = [v[i*H:(i+1)*H] for i in range(H,H+K//2)]
    scores = [independent_intervals(x+x[::-1]) for x in part]
    scores += scores[::-1]
    ceiling = min(r[-1] for r in scores)
    cuts = sorted({x for row in scores for x in row if x<=ceiling})
    replay.require(ceiling==465109856748 and cuts[0]==0 and cuts[-1]==ceiling,'Cut totals')
    def needed(f):
        replay.require(0<=f<=ceiling,'Range of cut')
        m = [0]+[bisect_left(row,f) for row in scores]+[0]
        return sum(max(a,b) for a,b in zip(m,m[1:]))
    def add_counts(t):
        # If X+Y >= t, round X up to the nearest breakpoint x.
        # This leaves needed(X) unchanged and cannot increase needed(t-x).
        return min(needed(x)+needed(max(0,t-x)) for x in cuts if t-x<=ceiling)
    print('Mass',M)
    print('Cut ceiling in units of 1/'+str(LENGTH),ceiling)
    out=[]
    for n in range(720,730):
        d=n-719
        delta=(n-M)*LENGTH
        t=ceil(delta)
        general=K*d-(d*d//4)
        one=needed((t+1)//2)
        both=add_counts(t)
        force=delta>ceiling
        # Both directions give p_x*p_y >= d-1 grid tiles.
        grid=max(both-n,d-1 if force else 0,0)
        out.append((n,general,one,both,max(general,one),grid))
    return out

if __name__=='__main__':
    expected=[(720,27,27,27,27,0),(721,53,27,54,53,0),(722,79,54,108,79,0),
              (723,104,106,187,106,0),(724,129,158,293,158,0),(725,153,231,447,231,5),
              (726,177,316,626,316,6),(727,200,422,842,422,115),(728,223,551,1098,551,370),
              (729,245,701,1389,701,660)]
    rows=compute()
    print('n  general  one_axis  sum_of_axis_counts  upright  grid')
    for r in rows:print(*r)
    replay.require(rows==expected,'Contact theorem table')
    print('PASS contact arithmetic. This check is separate from the full coverage proof.')
