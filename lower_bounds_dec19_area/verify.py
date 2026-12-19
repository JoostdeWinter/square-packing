"""Verify the area certificates, and optionally the supporting line certificates."""
import argparse, csv, hashlib, os, re, subprocess, sys, tempfile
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
    # First fold centers by reflections only. Per reflected cell, only
    # four tiles are possible. Tilt normalization may swap its indices.
    cells=set(bill) | {(j,i) for i,j in bill}
    debit=4*sum(max(bill.get((i,j),0),bill.get((j,i),0)) for i,j in cells)
    return debit,len(bill),sum(v[0][1] for v in records.values())


def inspect(row):
    n = int(row['n'])
    m,L,total,rows = area.grid((ROOT/f'data/{n}.txt').read_bytes())
    require(m==n and 1 <= L <= 33 and L==Q(row['side']) and row['relation']=='>','wrong board')
    require(total < n and total==Q(row['mass']),'bad total')
    require(L**2 - n == Q(row['empty_area']),'bad area')
    require(L-Q(row['previous']) == Q(row['gain']) > 0 and Q(row['previous']) >= Q(row['public']),'comparison error')
    levels,rule = row['levels'],int(row['rule'])
    require(rule in (0,1,2,3) and re.fullmatch('[1-8]{84}',levels),'bad search parameters')
    raw=(ROOT/f'logs/{n}.txt').read_text()
    loss,bins,leaves = charge(read_log(raw,1,0,rule))
    require(loss==int(row['debit_ticks']) and bins==int(row['bins']) and leaves==int(row['leaves']),'receipt mismatch')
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
    print(f'PASS s({n}) > {L}, 84 intervals, {leaves} leaves, {bins} bins charged, margin {float(gap):.9g}',flush=True)


def check_range(table):
    known={int(r['n']):Q(r['side']) for r in table}
    with (ROOT/'intervals.csv').open() as f: rows=list(csv.DictReader(f))
    last=max(int(r['k']) for r in rows)
    require(last==20 and len(rows)==276, 'range endpoint')
    require([(int(r['k']),int(r['n'])) for r in rows]==[(k,n) for k in range(9,last+1) for n in range(k*k+1,(k+1)**2-6)],'incomplete intervals')
    for r in rows:
        k,n,side=int(r['k']),int(r['n']),Q(r['side'])
        require(side>0 and side**2-n==Q(r['empty_area'])>Q(49,8),'range inequality')
        require(r['relation'] in ('>','>=','='),'invalid comparison')
        if k>=19:
            require(side**2-n>Q('6.12654081') or (side**2-n==Q('6.12654081') and r['relation']=='>'),'two-interval result')
        source=r['source']
        if k<=17:
            require(source=='#1325','missing earlier source')
        elif n==(k+1)**2-7:
            require(side==k+1 and r['relation']=='=' and source=='#1330 and #1331','external equality')
        elif (k+1)**2-n in (8,9) or n==351:
            from lines.verify import audit
            require(r['relation']=='>' and side==audit(ROOT/f'lines/data/{n}')[1] and source=='lines','line mismatch')
        else:
            require(known[n]==side and r['relation']=='>' and source in ('new','previous'),'area mismatch')
    for k in range(18,last+1):
        block=[r for r in rows if int(r['k'])==k]
        a,n=min((Q(r['empty_area']),int(r['n']))for r in block)
        print(f'k={k}   {len(block)} entries   minimum squared endpoint minus n = {a} at {n}',flush=True)
    print(f'ARITHMETIC PASS for {len(rows)} counts. The first 180 use #1325. The seven-deletion equalities at k+1 from 19 onward use #1330 and #1331.',flush=True)


def main():
    if not __debug__: raise SystemExit('Run with assertions enabled.')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--new',action='store_true',help='check only the new area results')
    p.add_argument('--audit',action='store_true',help='check hashes, arithmetic and stored receipts only')
    p.add_argument('--n',type=int,nargs='+',help='select area or line certificates')
    p.add_argument('--jobs',type=int,default=4,choices=range(1,65),metavar='1..64')
    p.add_argument('--cxx',default=os.environ.get('CXX','g++'))
    p.add_argument('--native',action='store_true',help='add -march=native')
    p.add_argument('--sanitize',action='store_true',help='check undefined behavior')
    o=p.parse_args()
    for rec in (ROOT/'SHA256SUMS').read_text().splitlines():
        h,f=rec.split('  ',1)
        require(hashlib.sha256((ROOT/f).read_bytes()).hexdigest()==h,'digest mismatch '+f)
    with (ROOT/'bounds.csv').open() as f: table=list(csv.DictReader(f))
    fresh=[int(row['n']) for row in table]
    require(fresh==sorted(set(fresh)) and len(fresh)>0,'new count list')
    with (ROOT/'prior.csv').open() as f: old=list(csv.DictReader(f))
    require(len(old)==32 and not set(fresh).intersection(int(r['n'])for r in old),'previous count list')
    table=sorted(table+old,key=lambda r:int(r['n']))
    ids=[int(row['n']) for row in table]
    require(ids and ids==sorted(set(ids)), 'bad count list')
    line_ids=sorted(int(a.name) for a in (ROOT/'lines/data').iterdir() if a.is_dir())
    require(not (o.new and o.n),'select --new or --n')
    # A certificate that excludes n tiles also excludes every larger count.
    with (ROOT/'improvements.csv').open() as f: changes=list(csv.DictReader(f))
    lookup={int(row['n']):Q(row['side']) for row in table}
    consequences = {}
    require([int(r['n']) for r in changes if r['method']=='direct']==fresh, 'direct changes')
    for r in changes:
        m,k=int(r['n']),int(r['proof_n'])
        require(k in fresh and m>=k and r['relation']=='>' and lookup[k]==Q(r['side']), 'invalid deduction')
        require(Q(r['side'])-Q(r['previous'])==Q(r['gain'])>0, 'incorrect gain')
        require(Q(r['side'])**2-m==Q(r['empty_area']), 'empty area')
        if m>k:
            require(r['method']=='monotonicity' and m not in lookup and m not in consequences, 'duplicate deduction')
            consequences[m]=k
        else:
            require(r['method']=='direct', 'invalid direct row')
    select=set(fresh if o.new else o.n or ids+line_ids)
    select={consequences.get(n,n) for n in select}
    require(select<=set(ids+line_ids),'requested count missing')
    runs=[inspect(r) for r in table if int(r['n']) in select]
    if not o.n and not o.new: check_range(table)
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
    lines=sorted(select.intersection(line_ids))
    if lines:
        opt=(['--audit'] if o.audit else [])+(['--sanitize'] if o.sanitize else [])+([] if o.native else ['--portable'])
        subprocess.run([sys.executable,'-B',str(ROOT/'lines/verify.py'),'--jobs',str(o.jobs),'--n',*map(str,lines),*opt],
                       env=dict(os.environ,CXX=o.cxx),check=True)
    if not o.audit:
        for m,k in consequences.items():
            if k in select and (not o.n or m in o.n):
                print(f'PASS s({m}) >= s({k}) > {lookup[k]} by deletion.')
    if o.audit:print('No geometry replay requested.')
    else:print('COMPLETE',len(runs),'area proofs and',len(lines),'supporting line proofs.')
if __name__=='__main__':main()
