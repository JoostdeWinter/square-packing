"""Plan or run a subset of best.csv including every exact improvement."""
import sys, subprocess, argparse
from collections import defaultdict
from decimal import Decimal
from pathlib import Path
from cpu import needed,read
if not __debug__:raise SystemExit('Enable assertions')
root=Path(__file__).resolve().parent

def choose(limit):
    rows=read(root/'best.csv')
    cost={r['proof']:int(100*Decimal(r['cpu_s'])) for r in read(root/'timings/best.csv')}
    groups=defaultdict(list)
    for r in rows:groups[r['proof']].append(r)
    assert set(cost)==needed(rows)
    # Reserve the exact proofs. Only core uses two additional prerequisites.
    fixed=needed([r for r in rows if r['relation']=='='])
    assert len(fixed)==3
    spare=100*limit-sum(cost[p] for p in fixed)
    if spare<0:raise ValueError("Increase seconds to cover all 21 exact rows.")
    # Maximize the number of strongest rows using recorded centiseconds.
    # A bit mask records the selected groups. Disjoint job sets are essential.
    used=set(fixed)
    options=[]
    for p in sorted(groups.keys()-fixed):
        extra=needed(groups[p])-fixed
        assert not used.intersection(extra)
        used.update(extra)
        options.append((p,sum(cost[q] for q in extra),len(groups[p])))
    assert used==set(cost)
    spare=min(spare,sum(c for _,c,_ in options))
    dp=[(0,0)]*(spare+1)
    for i,(_,c,k) in enumerate(options):
        bit=1<<i
        for t in range(spare,c-1,-1):
            count,mask=dp[t-c]
            if count+k>dp[t][0]:dp[t]=(count+k,mask|bit)
    count=dp[-1][0]
    mask=next(m for n,m in dp if n==count)
    ids=fixed|{p for i,(p,c,k) in enumerate(options) if mask>>i&1}
    selected=[r for r in rows if r['proof'] in ids]
    proofs=needed(selected)
    subtotal=sum(cost[p] for p in proofs)
    assert subtotal<=limit*100 and len(selected)==count+21
    assert sum(r['relation']=='=' for r in selected)==21
    return selected,subtotal,len(proofs)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--seconds',type=int,default=550,help='target for recorded task subtotal, not a time limit')
    parser.add_argument('--jobs',type=int,default=1)
    parser.add_argument('--replay',action='store_true',help='run full geometry for the selected rows')
    parser.add_argument('--timing',type=Path)
    a=parser.parse_args()
    if a.jobs<1 or a.seconds<1:parser.error('Use positive integers.')
    if a.timing and not a.replay:parser.error('--timing needs --replay')
    try:rows,cost,jobs=choose(a.seconds)
    except ValueError as e:parser.error(str(e))
    ns=[r['n'] for r in rows]
    print(f'{len(ns)} strongest rows including all 21 exact, {sum(int(n)<325 for n in ns)} below 325, {jobs} jobs',flush=True)
    print(f'{cost/100:.2f} recorded CPU seconds before setup. Actual cost can vary.',flush=True)
    print('Counts',*ns,flush=True)
    if not a.replay:
        print('Plan only. Add --replay to verify geometry.')
        return
    args=['--replay','best','--whole','--match','--jobs',str(a.jobs),'--case',*ns]
    if a.timing:args+=['--timing',str(a.timing.resolve())]
    subprocess.run([sys.executable,'-Bu',root/'verify.py',*args],cwd=root,check=True)
if __name__=='__main__':main()
