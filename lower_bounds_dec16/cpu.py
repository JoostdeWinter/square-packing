"""Plan a review without running geometry. CPU figures are machine dependent."""
from pathlib import Path
import argparse, csv
ROOT=Path(__file__).resolve().parent

def read(p):
    with p.open(newline='') as f:
        return list(csv.DictReader(f))

def needed(rows):
    jobs={r['proof'] for r in rows}
    if 'core' in jobs: jobs.add('refit')
    if 'refit' in jobs: jobs.add('fractional')
    if 'fractional' in jobs: jobs.add('exact12-31')
    return jobs

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case',nargs='+',type=int)
    parser.add_argument('--timings',type=Path,default=ROOT/'timings')
    parser.add_argument('--list',action='store_true',help='show the most expensive certificates first')
    args=parser.parse_args()
    seen={}
    chosen=set(args.case or ())
    for table,name in [('economy','fast'),('standalone','standalone'),('best','best')]:
        ledger=read(ROOT/(table+'.csv'))
        ns={int(r['n']) for r in ledger}
        if chosen-ns:parser.error('Outside the improvement tables: '+str(sorted(chosen-ns)))
        rows=[r for r in ledger if not chosen or int(r['n']) in chosen]
        jobs=needed(rows)
        seen[table]=needed(ledger)
        data=read(args.timings/(name+'.csv'))
        cost={r['proof']:float(r['cpu_s']) for r in data}
        assert len(cost)==len(data) and set(cost)<=seen[table]
        measured=jobs&cost.keys()
        total=sum(cost[p] for p in measured)
        print(table,len(rows),'rows,',len(jobs),'distinct proofs including dependencies,',
              round(total,2),'recorded CPU s over',len(measured),'of',len(jobs),'proofs')
        if jobs-measured:print('  Untimed proofs excluded from subtotal:',len(jobs-measured))
        flags=['--compact'] if table=='economy' else ['--whole']
        print('  python3 -B verify.py --replay',table,*flags,'--match',
              *(['--case',*map(str,sorted(chosen))] if chosen else []))
        if table=='best':
            shared=jobs&seen['standalone']
            print('  After standalone,',len(shared),'proofs reusable,',round(sum(cost[j] for j in shared&measured),2),
                  'recorded CPU s before repeated arithmetic.')
        if args.list:
            for p in sorted(measured,key=lambda p:(-cost[p],p)):print(f'  {cost[p]:9.2f}  {p}')
    print('Totals exclude driver setup and shared compilation. Economy assumes prior coverage. No geometry checked here.')
if __name__=='__main__':main()
