"""Check the area certificates for the smaller boards."""
import argparse, csv, os, re, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from fractions import Fraction as Q
import area
from area import M, G, require, ceil

ROOT = Path(__file__).resolve().parent


def read_log(raw, stride, offset, rule):
    records = {}
    lines = raw.splitlines()
    require(lines and lines.pop() == f'END {offset} {stride}', 'missing final marker')
    previous = None
    for line in lines:
        if line.startswith('D '):
            j,x,y,d,x0,y0,x1,y1,h,c = map(int,line.split()[1:])
            require(rule and j == previous and 0 <= x < 32 and 0 <= y < 32, 'invalid bin')
            require(0 < d <= M and 0 <= x0 <= x1 and 0 <= y0 <= y1 and 0 <= h <= c, 'invalid loss')
            require(3*x0//(2*G) <= x <= 3*x1//(2*G) and 3*y0//(2*G) <= y <= 3*y1//(2*G), 'misplaced bin')
            losses = records[j][1]
            require((x,y) not in losses, 'repeated bin')
            losses[x,y] = d
        else:
            j,nodes,leaves,low,splits,depth = map(int,line.split())
            require(0 < leaves <= nodes and low >= 0 and 0 <= splits <= nodes and depth >= 0, 'bad root')
            require(j not in records, 'duplicate root')
            records[j] = (nodes,leaves,low), {}
            previous = j
    require(list(records) == list(range(offset,84,stride)), 'incomplete angular range')
    return records


def charge(records):
    require(sorted(records) == list(range(84)), 'missing root')
    bill = {}
    for (_,_,low),losses in records.values():
        require(low + max(losses.values(),default=0) >= M, 'shortfall omitted')
        for k,d in losses.items():
            bill[k] = max(bill.get(k,0),d)
    return 8*sum(bill.values()),len(bill),sum(v[0][1] for v in records.values())


def inspect(row):
    n = int(row['n'])
    m,L,total,rows = area.grid((ROOT/f'data/{n}.txt').read_bytes())
    require(m==n and 1 <= L <= 33 and L==Q(row['side']) and row['relation']=='>','wrong board')
    require(total < n and total==Q(row['mass']),'bad total')
    require(L**2 - n == Q(row['empty_area']),'bad area')
    require(L-Q(row['previous']) == Q(row['gain']) > 0 and Q(row['previous']) >= Q(row['public']),'comparison error')
    levels,rule = row['levels'],int(row['rule'])
    require(rule == 0 and re.fullmatch('[1-8]{84}',levels),'bad search parameters')
    raw=(ROOT/f'logs/{n}.txt').read_text()
    loss,bins,leaves = charge(read_log(raw,1,0,rule))
    require(loss==0 and bins==0 and loss==int(row['debit_ticks']) and bins==int(row['bins']) and leaves==int(row['leaves']),'receipt mismatch')
    require(n-total-Q(loss,M)==Q(row['margin'])>0,'nonpositive proof margin')
    body=f'0 {ceil(G*L/2)} {levels}' + '\n' + area.geometry(rows)
    return n,L,total,rule,body


def one(args,binary,stride):
    n,L,total,rule,body=args
    def part(i):
        p=subprocess.run([str(binary),str(i),str(stride),str(rule)],input=body,text=True,stdout=subprocess.PIPE,check=True)
        return read_log(p.stdout,stride,i,rule)
    with ThreadPoolExecutor(max_workers=stride) as sub:
        out={}
        for recs in sub.map(part,range(stride)):
            require(out.keys().isdisjoint(recs.keys()),'root repeated')
            out.update(recs)
    loss,bins,leaves=charge(out)
    gap=n-total-Q(loss,M)
    require(gap>0,f'coverage too weak for n={n}')
    print(f'PASS s({n}) > {float(L)}, 84 intervals, {leaves} leaves, {bins} bins charged, margin {float(gap):.9g}',flush=True)


def main():
    if not __debug__: raise SystemExit('Run with assertions enabled.')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--audit',action='store_true',help='check arithmetic and stored receipts only')
    p.add_argument('--n',type=int,nargs='+',help='select area certificates')
    p.add_argument('--jobs',type=int,default=4,choices=range(1,65),metavar='1..64')
    p.add_argument('--cxx',default=os.environ.get('CXX','g++'))
    p.add_argument('--native',action='store_true',help='add -march=native')
    p.add_argument('--sanitize',action='store_true',help='check undefined behavior')
    o=p.parse_args()
    with (ROOT/'bounds.csv').open() as f: table=list(csv.DictReader(f))
    ids=[int(row['n']) for row in table]
    require(ids and ids==sorted(set(ids)), 'bad count list')
    select=set(o.n or ids)
    require(select<=set(ids),'requested count missing')
    runs=[inspect(r) for r in table if int(r['n']) in select]
    print('AUDIT PASS',len(runs),'area certificates',flush=True)
    if runs and not o.audit:
        with tempfile.TemporaryDirectory() as tmp:
            binary=Path(tmp)/('cover.exe' if os.name=='nt' else 'cover')
            flags=['-std=c++17','-O3','-UNDEBUG']
            if o.native:flags+=['-march=native']
            if o.sanitize:flags+=['-fsanitize=undefined','-fno-sanitize-recover=all']
            if os.name=='nt':flags+=['-Wl,--stack,67108864']
            subprocess.run([o.cxx,*flags,str(ROOT/'src/cover.cpp'),'-o',str(binary)],check=True)
            concurrency=min(o.jobs,len(runs))
            with ThreadPoolExecutor(max_workers=concurrency) as pool:
                tasks=[pool.submit(one,a,binary,o.jobs//concurrency) for a in runs]
                for t in tasks:t.result()
    if o.audit:print('No geometry replay requested.')
    else:print('COMPLETE',len(runs),'area proofs.')
if __name__=='__main__':main()
