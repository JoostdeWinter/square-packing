#!/usr/bin/env python3
"""Check the finite ledger, polygon records and four rational exclusions.

Run replay.sh to rederive geometric deletions and the ten SQT1 tree results.
Use --write to regenerate the two CSV indexes. All other use is read-only.
"""
import sys
sys.dont_write_bytecode = True
import argparse
from collections import Counter, defaultdict
import csv
from fractions import Fraction
import io
import json
from pathlib import Path
import re
import struct
from time import process_time

import census
import verify as rational

HERE = Path(__file__).resolve().parent
DATA = HERE / 'data'
K = 192
SCALE = 4_000_000
SIDE = '6.92669309446881'
ALL = (1 << 45) - 1
TREE = struct.Struct('<4sQdi')
HEADER = [struct.Struct('<iii'), struct.Struct('<iiii')]
COORDS = {n: struct.Struct('<%df' % (2*n)) for n in range(3, 17)}


def require(test, error):
    if not test:
        raise ValueError(error)


def records(path):
    lines = path.read_text(encoding='ascii').splitlines()
    require(lines and all(l.strip() for l in lines), f'empty record in {path.name}')
    return [l.split() for l in lines]


def compare(path, other):
    require(path.read_bytes() == other.read_bytes(), 'replay mismatch in '+path.name)


def setup():
    """Check that the census, both C++ engines and rational tests use the same inputs."""
    require(not sys.flags.optimize, 'run Python without -O')
    require((rational.K, rational.M, rational.SIDE) == (K, SCALE, Fraction(SIDE)), 'rational setup')
    compare(HERE/'grid_192_48.h', HERE/'replay/grid_192_48.h')
    replay = (HERE/'replay/eng.h').read_text()
    marks = replay.split('R"MARKS(',1)[1].split(')MARKS"',1)[0].split()
    require(marks == (HERE/'m41.txt').read_text().split(), 'different embedded replay marks')
    require(len(marks)==90 and all((Fraction(x)*SCALE).denominator == 1 for x in marks), 'mark grid')
    with (HERE/'groups.csv').open(newline='') as f:
        rows = list(csv.DictReader(f))
    require(len(rows) == 39, 'hard group list length')
    wanted = {'needs higher-side proof':20, 'open in handoff':8}
    owner = {}
    counts = Counter()
    for r in rows:
        mask = int(r['hard_mask_hex'],16)
        require(0 < mask <= ALL and bin(mask).count('1') == 4, 'four-hole mask')
        orbit = census.mirrors(mask)
        require(int(r['canonical_mask_hex'],16) == min(orbit), 'mask canonicalization')
        if r['status'] in wanted:
            counts[r['status']] += 1
            for m in orbit:
                require(m not in owner, 'duplicate source group')
                owner[m] = r['hard_mask_hex']
    require(counts == wanted and len(owner)==99 and len(set(owner.values()))==28, 'mask census')
    return owner


def read_plan(owner):
    """Cover the Cartesian product of the 99 masks modulo the square symmetries."""
    required = census.wanted()
    entries = []
    used = set()
    for p in records(HERE/'plan'):
        mode,a,b,d = p
        require(mode in ('0','1') and d in ('1','-1'), 'bad plan mode or turn')
        for s in (a,b):
            m = int(s,16)
            require(s == format(m,'x') and m in owner, 'unknown mask '+s)
        tag = (a,b,int(d))
        orbit = census.key(tag)
        require(orbit in required and orbit not in used, 'duplicate/unexpected orbit '+str(tag))
        used.add(orbit)
        entries.append((int(mode),tag,orbit))
    require(len(used)==1268 and used==set(required), 'missing pair orbit')
    require(Counter(mode for mode,_,_ in entries)=={0:1227,1:41}, 'unexpected plan counts')
    return entries


def trace(plan):
    """Parse both depth-first traversals. The second mode omits pruned children."""
    lines = records(HERE/'trace.log')
    pos = 0
    leaves = {}
    counts = Counter()

    def pop():
        nonlocal pos
        require(pos<len(lines), 'truncated trace')
        pos += 1
        return lines[pos-1]

    def tree(stem, tests, depth):
        nonlocal nodes, live
        require(pos<len(lines), 'missing branch '+stem)
        if mode and lines[pos][:2] not in (['split',stem], ['leaf',stem]):
            # joint.cc second::branch logs no node for a failed part/propagate.
            # The final counters check this accounting. Replay tests that failure.
            counts['implicit'] += 1
            return
        p = pop()
        require(p[1]==stem, 'branch out of order at '+stem)
        nodes += 1
        counts[(mode,p[0])] += 1
        if p[0]=='closed':
            require(not mode and tests and len(p)==2, 'unexpected close '+stem)
            return
        if p[0]=='leaf':
            require(len(p)==2+mode and stem not in leaves, 'bad leaf '+stem)
            if not mode:
                require(edges==41, 'nonunique correspondence in '+stem)
            leaves[stem] = (mode,tag,orbit,tests,p[2] if mode else None)
            live += 1
            return
        require(p[0]=='split' and depth>0, 'unexpected node '+stem)
        if mode:
            require(len(p)==5, 'bad split '+stem)
            i,axis,t = map(int,p[2:])
        else:
            require(len(p)==7 and p[2]=='at' and p[5]=='gap', 'bad split '+stem)
            match = re.fullmatch(r'\[(\d+),(\d+)\)',p[4])
            require(match is not None and 3<=int(p[6])<K, 'bad interval '+stem)
            lo,hi = map(int,match.groups())
            require(0<=lo<hi<K, 'bad interval bounds '+stem)
            i,axis,t = int(p[3]),4,1000*lo+hi
        require(0<=i<45 and not (int(a,16)>>i & 1), 'split at absent source '+stem)
        if axis==4:
            lo,hi = divmod(t,1000)
            require(0<=lo<hi<K, 'invalid bin range '+stem)
        else:
            require(mode==1 and axis==5 and 0<=t<45 and not (int(b,16)>>t & 1),
                    'invalid partner split '+stem)
        for side in (0,1):
            tree(stem+str(side),tests+[(i,axis,t,side)],depth-1)

    for mode,tag,orbit in plan:
        a,b,d = tag
        label = [a,b,str(d)]
        nodes = live = edges = 0
        if mode==0:
            p = pop()
            require(len(p)==6 and p[:3]==label, 'mask order in trace '+str(label))
            state = p[3]
            r,edges = map(int,p[4:])
            counts[state] += 1
            if state=='MATCH':
                require(0<=r<=6 and edges==0,'bad matching failure')
            elif state=='EMPTY':
                require(1<=r<=6 and 41<=edges<=41**2,'bad propagation failure')
            else:
                require(state=='OPEN' and r==0 and 41<=edges<=41**2, 'bad pair verdict')
                if edges>41:
                    require(pop()==['ambiguous']+label, 'missing ambiguous record')
                    counts['ambiguous'] += 1
                tree('mix'+'_'.join(label)+'_',[],12)
        else:
            tree('joint'+'_'.join(label)+'_',[],8)
            require(pop()==['final']+label+[str(nodes),str(live)], 'joint counters '+str(label))
        if live:
            counts['with_leaves'] += 1
    require(pos==len(lines), 'trailing trace records')
    require(counts=={'MATCH':360,'EMPTY':805,'OPEN':62,'ambiguous':2,'with_leaves':84,
                     (0,'leaf'):243,(0,'split'):275,(0,'closed'):94,
                     (1,'leaf'):92,(1,'split'):171,'implicit':120}, 'trace counts '+str(counts))
    return leaves


def interval(used):
    """Reproduce the maximal cyclic gap convention, including ties and a full circle."""
    best = at = run = 0
    for u in range(2*K):
        if u%K in used:
            run = 0
        else:
            run += 1
            if best<run<=K:
                best,at = run,u%K
    lo = (at+1)%K
    hi = lo+K-best
    return (lo-K,hi-K) if hi>K and lo+hi>K else (lo,hi)


def convex(z,n):
    """Every directed edge must see all other corners strictly to its left."""
    for k in range(n):
        h = (k+1)%n
        x,y = z[k],z[n+k]
        dx,dy = z[h]-x,z[n+h]-y
        for j in range(n):
            if j!=k and j!=h and dx*(z[n+j]-y) <= dy*(z[j]-x):
                return False
    return True


def geometry(stem, item):
    mode,(a,b,d),orbit,tests,recorded = item
    rows = {}
    for p in records(DATA/(stem+'.txt')):
        require(len(p)==9 and re.fullmatch(r'[0-9]+,',p[8]), 'single partner expected in '+stem)
        i,l,h,u,v,lo,hi,num = map(int,p[:8])
        j = int(p[8][:-1])
        require(0<=i<45 and 0<=j<45 and i not in rows and l<=h and u<=v
                and 0<num<=hi-lo<=K, 'invalid bounds '+stem)
        rows[i] = (j,l,h,u,v,lo,hi,num)
    partners = {r[0] for r in rows.values()}
    require(len(rows)==len(partners)==41 and list(rows)==sorted(rows), 'invalid matching '+stem)
    require(ALL ^ sum(1<<i for i in rows) == int(a,16), 'source mask '+stem)
    require(ALL ^ sum(1<<j for j in partners) == int(b,16), 'target mask '+stem)
    allowed = defaultdict(list)
    for i,axis,t,side in tests:
        if axis==5:
            require((rows[i][0]==t)==(side==0), 'wrong partner branch '+stem)
        else:
            allowed[i].append((*divmod(t,1000),side))
    data = (DATA/(stem+('.remain' if mode else '.zones'))).read_bytes()
    head = HEADER[mode]
    pos = 0
    bins = {i:set() for i in rows}
    extrema = {i:[1<<24,-(1<<24),1<<24,-(1<<24)] for i in rows}
    while pos<len(data):
        fields = head.unpack_from(data,pos)
        pos += head.size
        i,k,n = fields[:3]
        require(i in rows and 0<=k<K and k not in bins[i] and n in COORDS, 'invalid zone '+stem)
        if mode:
            require(fields[3]==rows[i][0], 'binary partner mismatch '+stem)
        bins[i].add(k)
        coords = COORDS[n].unpack_from(data,pos)
        pos += COORDS[n].size
        require(all(x.is_integer() and abs(x)<12_000_000 for x in coords), 'noninteger vertex '+stem)
        # Products of differences of these integer floats are exact in binary64.
        require(convex(coords,n),'nonconvex polygon '+stem)
        xx,yy = coords[:n],coords[n:]
        l,h,u,v = extrema[i]
        extrema[i] = [min(l,min(xx)),max(h,max(xx)),min(u,min(yy)),max(v,max(yy))]
    require(pos==len(data), 'trailing zone bytes '+stem)
    width = 0.0
    num_zones = 0
    for i,(_,l,h,u,v,lo,hi,num) in rows.items():
        used = bins[i]
        require(extrema[i]==[l,h,u,v], 'centre extrema '+stem)
        require(len(used)==num and interval(used)==(lo,hi)
                and all((k-lo)%K<hi-lo for k in used), 'angle extrema '+stem)
        for start,end,side in allowed[i]:
            require(all((start<=k<end)==(side==0) for k in used), 'wrong angle branch '+stem)
        width += (h-l+v-u)/SCALE
        num_zones += num
    if mode:
        require(format(width/82,'.6g')==recorded, 'recorded width '+stem)
    return num_zones, format(width/82,'.10g')


def extensions(leaves):
    """Bind the auxiliary proof records to precise raw leaves and setup values."""
    certs = {p.stem:p for p in (HERE/'certificates').glob('*.sqt')}
    logged = {}
    for p in records(HERE/'replay.log'):
        require(len(p)==5 and p[0]=='PASS' and p[1] not in logged, 'invalid SQT1 log')
        n,visits,laws = map(int,p[2:])
        require(n>0 and visits>0 and laws>=0, 'invalid SQT1 counters')
        logged[p[1]]=n
    require(len(certs)==10 and set(certs)==set(logged)<=set(leaves), 'SQT1 leaf coverage')
    for s,path in certs.items():
        magic,m,side,n = TREE.unpack_from(path.read_bytes())
        mode,(a,_,_),*rest = leaves[s]
        require(mode==1 and magic==b'SQT1' and m==int(a,16)
                and side==float(SIDE) and n==logged[s], 'SQT1 header '+s)
    names = {'mix'+s for s in rational.FILES}
    require(len(names)==4 and names<=set(leaves) and names.isdisjoint(certs), 'rational leaf coverage')
    for s in names:
        mode,(a,_,_),*rest = leaves[s]
        occupied = [i for i in range(45) if not (int(a,16)>>i & 1)]
        require(mode==0 and sorted(rational.P[i] for i in occupied)==list(range(41)),
                'rational labelling '+s)
    proof = json.loads((HERE/'extensions.json').read_text())
    require(set(proof)==set(rational.FILES), 'rational certificate keys')
    return {**dict.fromkeys(certs,'SQT1'),**dict.fromkeys(names,'rational')}


def indexes(plan,owner,leaves,exclusions,generated):
    expected = {stem+suffix for stem,(mode,*_) in leaves.items()
                for suffix in ('.txt','.remain' if mode else '.zones')}
    for path in ([DATA,generated/'data'] if generated else [DATA]):
        require({p.name for p in path.iterdir()}==expected, 'unexpected or missing files in '+str(path))
    if generated:
        for name in ('trace.log','replay.log'):
            compare(HERE/name,generated/name)
        for name in expected:
            compare(DATA/name,generated/'data'/name)
    ledger = defaultdict(Counter)
    fields = ['orbit_first','orbit_second','mode','source_group','target_group',
              'source_mask','target_mask','turn']
    def ids(mode,tag,orbit):
        a,b,d = tag
        return [format(x,'x') for x in orbit]+[mode,owner[int(a,16)],owner[int(b,16)],a,b,d]
    raw = [['leaf','status']+fields+['polygons','mean_coordinate_width','geometry']]
    for stem,item in sorted(leaves.items()):
        mode,tag,orbit = item[:3]
        status = exclusions.get(stem,'open')
        zones,width = geometry(stem,item)
        raw.append([stem,status]+ids(mode,tag,orbit)+[zones,width,'data/'+stem+('.remain' if mode else '.zones')])
        ledger[orbit][status] += 1
    pairs = [fields+['raw_leaves','SQT1_closed','rational_closed','open_leaves']]
    touched = set()
    for mode,tag,orbit in plan:
        count = ledger[orbit]
        if count['open']:
            fields_for_tag = ids(mode,tag,orbit)
            touched.update(fields_for_tag[3:5])
            pairs.append(fields_for_tag+[sum(count.values()),count['SQT1'],count['rational'],count['open']])
    cleared = set(owner.values())-touched
    require(len(raw)==336 and len(pairs)==78 and sum(p[-1] for p in pairs[1:])==321, 'residual totals')
    require(cleared=={'108021000','402080400','a0a0000'}, 'changed group coverage '+str(cleared))
    print('1268 paired orbits. 84 give 335 polygon leaves before extensions.')
    print('10 SQT1 and 4 rational extensions leave 321 unresolved leaves in 77 paired orbits.')
    print('Groups without a surviving partner among these 28:',', '.join(sorted(cleared)))
    return {'open.csv':pairs, 'leaves.csv':raw}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true',help='regenerate the CSV indexes')
    parser.add_argument('--generated',type=Path,help='also compare freshly replayed logs and geometry byte for byte')
    args = parser.parse_args()
    owner = setup()
    plan = read_plan(owner)
    leaves = trace(plan)
    excluded = extensions(leaves)
    report = indexes(plan,owner,leaves,excluded,args.generated)
    rational.main()
    for name,rows in report.items():
        buf = io.StringIO()
        csv.writer(buf,lineterminator='\n').writerows(rows)
        data = buf.getvalue().encode('ascii')
        if args.write:
            (HERE/name).write_bytes(data)
        else:
            require((HERE/name).read_bytes()==data, 'CSV mismatch '+name)
    if args.generated:
        print('PASS. Replayed traces, tree verdicts and all 670 leaf files match byte for byte.')
    else:
        print('PASS. Record consistency and rational proofs. Use replay.sh for geometric and SQT1 replay.')
    print(f'Audit CPU {process_time():.3f} seconds.')


if __name__=='__main__':
    main()
