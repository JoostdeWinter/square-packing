#!/usr/bin/env python3
"""Check archived bookkeeping, without running geometry or certifying a bound."""
import csv, hashlib, itertools, math
from collections import Counter
from fractions import Fraction
from pathlib import Path

def require(test, label):
    if not test:
        raise ValueError(label)

def check_folder(root):
    # Independent enumeration on triples of coordinates, with no mask comparison
    # until we have paired each triple with the reflected triple.
    full = 2**33 - 1
    def occupied(c):
        return full - sum(1 << (3*a+b) for a,b in c)
    fixed = 0
    reps = {}
    for c in itertools.combinations(itertools.product(range(11), range(3)),3):
        other = tuple(sorted((10-x,y) for x,y in c))
        if other < c:
            continue
        key = min(occupied(c),occupied(other))
        require(key not in reps, 'orbit collision')
        cut = -1
        if other == c:
            fixed += 1
            cut = next((j for j in (16,15,17) if key >> j & 1), -1)
        reps[key] = cut
    require(len(reps)==2751 and fixed==46 and 2*len(reps)-fixed==5456,'representatives')
    masks = sorted(reps)
    def read(name):
        with open(root / name, newline='') as f:
            rows = list(csv.DictReader(f))
        data = {int(r['index']):r for r in rows}
        require(len(data)==len(rows) and rows, 'duplicate or missing rows')
        return data
    result = []
    for stem in ('schedule','exact-subset'):
        cases = read(stem+'.csv')
        saved = read(stem+'-counts.csv')
        require(cases.keys()==saved.keys(),stem+' index')
        if stem=='schedule':
            require(set(cases)==set(range(len(masks))),'incomplete')
        for i,r in cases.items():
            require(0<=i<len(masks) and int(r['mask'],16)==masks[i], 'case mask')
            t = saved[i]
            require(t['status']=='PASS' and int(t['mirror'])==reps[masks[i]],'run status or symmetry')
            for k in ('index','mask','bins','child','root','mode','penalty','threshold','gap'):
                require(r[k]==t[k],k)
            require(int(r['bins']) in (48,56,64) and 0<=int(r['gap'])<=500000,'parameter')
            if stem=='exact-subset':
                require(int(r['gap'])==0,'subset margin')
            require(int(t['nodes'])<=min(int(r['limit']),int(t['limit'])),'node budget')
            require(t['failed']==t['stalled']=='0','unfinished search')
            def add(*keys):
                return sum(int(t[k]) for k in keys)
            require(int(t['terminals'])==add('other','central')==
                    1+add('splits','sides','empty_side'), 'tree balance')
            require(int(t['other'])==add('empty','sweep','empty_side','empty_central','empty_binary'),
                    'terminal counts')
            require(float(t['cpu'])==float(r['cost']) and math.isfinite(float(r['cost'])),'timing')
        def total(k):
            return sum(int(t[k]) for t in saved.values())
        cpu = sum(float(t['cpu']) for t in saved.values())
        rss = max(int(t['rss_kib']) for t in saved.values())
        counts = Counter(int(t['bins']) for t in saved.values())
        margins = Counter(int(t['gap']) for t in saved.values())
        modes = Counter(int(t['mode']) for t in saved.values())
        side = Fraction(6000000-2*max(margins),1000000)
        print(stem, len(cases), 'classes. Mesh counts',dict(counts))
        print('  margins',dict(margins),'modes',dict(modes),'target',side)
        print('  nodes',total('nodes'),'terminals',total('terminals'),
              'maximum depth',max(int(t['depth']) for t in saved.values()))
        print('  search CPU %.3f seconds, largest process RSS %d KiB'%(cpu,rss))
        result.append((cases,saved,side))
    queue=read('six-open.csv')
    require(set(queue)==set(result[0][0])-set(result[1][0]),'open queue complement')
    for j,(i,r)in enumerate(queue.items(),1):
        m=masks[i]
        require(int(r['rank'])==j and int(r['mask'],16)==m,'open rank')
        missing=[a for a in range(33)if (m>>a)&1==0]
        require(missing==[int(r['vacancy'+str(a)])for a in (1,2,3)],'vacancies')
    print('Remaining at side 6',len(queue),'including',
          sum(int(x['unfinished_attempts'])==0 for x in queue.values()),'without a recorded trial.')
    return result

if __name__=='__main__':
    here = Path(__file__).resolve().parent
    if (here/'SHA256SUMS').exists():
        for line in (here/'SHA256SUMS').read_text().splitlines():
            h,fn=line.split('  ',1)
            require(hashlib.sha256((here/fn).read_bytes()).hexdigest()==h,fn)
        print('Checksums match.')
    check_folder(here)
    print('Bookkeeping passed. Use verify.py to recompute the geometric exclusions.')
