"""Plan independent verification by CPU budget or in independent parts."""
import argparse
from collections import defaultdict
from decimal import Decimal
from pathlib import Path
import subprocess
import sys
from cpu import needed, read

if not __debug__:
    raise SystemExit('Enable Python assertions.')
ROOT = Path(__file__).resolve().parent


def inputs(table='best'):
    rows = read(ROOT/(table+'.csv'))
    filename = 'accelerated.csv' if table=='best' else 'accelerated-standalone.csv'
    timings = read(ROOT/'timings'/filename)
    costs = {r['proof']: int(100 * Decimal(r['cpu_s'])) for r in timings}
    assert len(rows) == len(set(r['n'] for r in rows)) == 817
    assert len(timings) == len(costs) == (310 if table=="best" else 174) and set(costs) == needed(rows)
    assert min(costs.values()) >= 0
    return rows, costs


def blocks(rows, fixed):
    """Connected components of proofs sharing a prerequisite outside fixed."""
    groups = defaultdict(list)
    for row in rows:
        if row['proof'] not in fixed:
            groups[row['proof']].append(row)
    result = []
    for name in sorted(groups):
        block = groups[name]
        jobs = needed(block) - fixed
        for other, deps in result.copy():
            if jobs & deps:
                result.remove((other, deps))
                block = block + other
                jobs |= deps
        result.append((block, jobs))
    seen = set(fixed)
    for items, jobs in result:
        assert jobs == needed(items)-fixed and not (seen & jobs)
        seen |= jobs
    assert seen == needed(rows)
    return result


def weight(jobs, costs):
    return sum(costs[p] for p in jobs)


def budget(rows, costs, seconds):
    """Minimize the cost for each attainable number of rows. Times are centiseconds."""
    fixed = needed([r for r in rows if r['relation']=='='])
    base = [r for r in rows if r['proof'] in fixed]
    assert len(base) == 21
    start = weight(fixed, costs)
    if start > 100*seconds:
        raise ValueError(f'The 21 exact rows alone have {start/100:.2f} recorded CPU seconds.')
    groups = blocks(rows, fixed)
    dp = {len(base): (start,0)}
    for i,(items,jobs) in enumerate(groups):
        amount = weight(jobs, costs)
        for count,(used,mask) in list(dp.items()):
            val = used + amount
            size = count + len(items)
            if val <= 100*seconds and (size not in dp or dp[size][0] > val):
                dp[size] = val, mask | (1 << i)
    n = max(dp)
    subtotal, mask = dp[n]
    pick = base + [r for i,(items,_) in enumerate(groups) if mask >> i & 1 for r in items]
    assert len(pick) == n and weight(needed(pick),costs) == subtotal <= 100*seconds
    return pick


def divide(rows, costs, parts):
    """Keep all dependencies within one part. Greedy balancing is deterministic."""
    groups = blocks(rows, set())
    if not 1 <= parts <= len(groups):
        raise ValueError(f'Choose between 1 and {len(groups)} parts.')
    bins = [[] for _ in range(parts)]
    loads = [0]*parts
    for items,jobs in sorted(groups, key=lambda group: (-weight(group[1],costs),min(group[1]))):
        dest = min(range(parts), key=lambda i: (loads[i],len(bins[i]),i))
        bins[dest].extend(items)
        loads[dest] += weight(jobs,costs)
    assert sorted(r['n'] for b in bins for r in b) == sorted(r['n'] for r in rows)
    checks = [p for b in bins for p in needed(b)]
    assert len(checks) == len(set(checks)) == len(costs) and set(checks) == set(costs)
    assert sum(loads) == sum(costs.values())
    return bins


def assignments():
    """Link the two Windows review plans to every count without splitting dependencies."""
    out = {}
    for table, count in (('best', 32), ('standalone', 16)):
        rows, costs = inputs(table)
        for part, items in enumerate(divide(rows, costs, count), 1):
            subtotal = weight(needed(items), costs)
            for item in items:
                n = int(item['n'])
                line = out.setdefault(n, {'n': n})
                assert table+'_part' not in line
                line[table+'_part'] = part
                line[table+'_proof'] = item['proof']
                line[table+'_individual_cpu_s'] = f'{weight(needed([item]), costs)/100:.2f}'
                line[table+'_part_cpu_s'] = f'{subtotal/100:.2f}'
    assert len(out) == 817 and all(len(r) == 9 for r in out.values())
    return [out[n] for n in sorted(out)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--table',choices=['best','standalone'],default='best')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--seconds',type=int,help='target for recorded proof costs, always including 21 exact improvements')
    mode.add_argument('--parts',type=int,help='divide all 817 rows among this many reviewers or sessions')
    parser.add_argument('--part',type=int,help='select one part, numbered from 1')
    parser.add_argument('--list',action='store_true',help='show included counts')
    parser.add_argument('--replay',action='store_true',help='run the full accelerated checks for the selected rows')
    parser.add_argument('--jobs',type=int,default=1)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error('Use a positive number of jobs.')
    if args.part is not None and (not args.parts or not 1 <= args.part <= args.parts):
        parser.error('--part needs --parts K and an index from 1 through K.')
    if args.replay and args.parts is not None and args.part is None:
        parser.error('Select a part to replay, or omit --parts to check the entire table.')
    rows, costs = inputs(args.table)
    print('Table',args.table)
    try:
        if args.seconds is not None:
            selection = [('Budget',budget(rows,costs,args.seconds))]
        elif args.parts is not None:
            bins = divide(rows,costs,args.parts)
            selection = [(f'Part {i}/{args.parts}',b) for i,b in enumerate(bins,1)
                         if args.part is None or i==args.part]
        else:
            selection = [('Full table',rows)]
    except ValueError as exc:
        parser.error(str(exc))
    print('Recorded CPU time excludes shared setup. Actual times vary.')
    for label, chosen in selection:
        jobs = needed(chosen)
        exact = sum(r['relation']=='=' for r in chosen)
        print(f'{label}   {len(chosen)} rows   {exact} exact   {len(jobs)} proofs   {weight(jobs,costs)/100:.2f} CPU s')
        counts = [str(n) for n in sorted(int(r['n']) for r in chosen)]
        if args.list:
            print('Counts',*counts)
    if not args.replay:
        print('Plan only. No geometry checked.')
        return
    assert len(selection)==1 and counts
    print('Running the selected proofs from scratch.',flush=True)
    subprocess.run([sys.executable,'-B',ROOT/'verify.py','--replay',args.table,'--fast',
                    '--jobs',str(args.jobs),'--case',*counts],cwd=ROOT,check=True)
    if len(counts)<len(rows):
        print('Partial verification covers only the',len(counts),'selected rows.')

if __name__ == '__main__':
    main()
