"""Standard-library audit of the frozen files and their relation to the pinned list."""
from symmetry import parse, transport, st, hist, digest, need, reference, line_for
from pathlib import Path
from collections import Counter
import csv, zipfile, io

def readrows(data,desc):
    lines=data.splitlines()
    result={parse(x) for x in lines}
    need(len(result)==len(lines),desc+' duplicates')
    return result

def pair(k):
    return tuple(map(int,k.split(b'_')))

def compare(path,content):
    need(Path(path).read_bytes()==content.encode(),path)

def audit():
    L,closure=reference('assignments.txt')
    indices={parse(x,True):i for i,x in enumerate(Path('assignments.txt').read_bytes().splitlines(),1)}
    print('Mask pairs',sum(k*n for k,n in hist.items()),'representatives',len(st),'orbits',sorted(hist.items()))
    print('Reference',len(L),'on',len({k[:2] for k in L}),'representatives. Closure',len(closure))
    new='W1a_coverage_check.zip'
    old='W1a-coverage-review.zip'
    need(digest(Path(new).read_bytes())=='0259f6429d0ccd7173de928045474cb3c62b51ec098ff44c2ad1b591e47b68e2','new digest')
    need(digest(Path(old).read_bytes())=='626ca8d57201b67532549e5b8207db73bcee5820265d6b71e1283528dabd8101','prior digest')
    with zipfile.ZipFile(new) as z, zipfile.ZipFile(old) as past:
        def data(f):return z.read('w1a/'+f)
        paths=[i.filename for i in z.infolist() if not i.is_dir()]
        labels=set()
        for filename,n in [('SHA256SUMS',45),('logs/frozen_source_sha256.txt',2)]:
            labels=set()
            for item in data(filename).decode().splitlines():
                h,rel=item.split(maxsplit=1)
                rel=rel.removeprefix('./')
                need(rel not in labels and h==digest(data(rel)),rel)
                labels.add(rel)
            need(len(labels)==n,filename)
            if n==45:need(len(paths)==46 and set(paths)=={'w1a/'+r for r in labels|{filename}},'manifest coverage')
            else:need(labels=={'tests/tests.cpp','src/w1a.cpp'},'source names')
        need(digest(data('brief.txt'))=='ef8296753ee0e550e9668ef58651537a6eed50f044bbc17f6b2637b15b885cef','brief')
        print('Frozen archives, 45 checksums, two source hashes and brief OK')
        need(past.read('W1a-coverage-review/assignments.txt')==Path('assignments.txt').read_bytes(),'prior reference')
        frozen={};prior={};summary={k:[8//len(v)] for k,v in st.items()}
        expected=set(st)
        print('Pass  frozen   prior  shared   direct   outside_L  mask_pairs')
        for s in 'ABCDE':
            U=frozen[s]=readrows(data('results/survivors_'+s+'.txt'),s)
            V=prior[s]=readrows(past.read('W1a-coverage-review/run/'+s.lower()+'.txt'),'prior '+s)
            if s!='A':need(U<=frozen[prev] and V<=prior[prev],s+' inclusion')
            prev=s
            freq=Counter(k[:2] for k in U)
            lines=data('results/counts_'+s+'.txt').splitlines()
            raw={pair(k):int(c) for k,c in (r.split() for r in lines)}
            need(len(raw)==len(lines) and set(raw)==expected and all(raw[k]==freq[k] for k in raw),s+' counts')
            for k in st:summary[k].append(freq[k])
            expected=set(freq)
            print(f' {s}   {len(U):7} {len(V):7} {len(U&V):7} {len(U&L):8} {len(U-L):10} {len(freq):11}')
        lines=data('results/per_representative_counts.txt').splitlines()[1:]
        tab={pair(k):list(map(int,nums)) for k,*nums in (r.split() for r in lines)}
        need(len(lines)==len(tab) and tab==summary,'all counts')
        need(data('results/survivors.txt')==data('results/survivors_E.txt') and digest(data('results/survivors.txt'))=='2d3ec4834d4cebe5d871d22a0c00d873b7ad12a1596085b9194def6b78420b74','final result')
    need(len(U)==403 and len(freq)==328 and len(V)==414 and len(V&U)==401 and U|V<=L,'comparison')
    print('Direct hits',len(U&L),'stabilizer only',len(U&(closure-L)),'uncovered',len(U-closure),'L minus U',len(L-U))
    keys=sorted(U,key=indices.get)
    route=list(csv.DictReader(Path('priority403.csv').read_text().splitlines()))
    need(len(route)==len(keys),'routing length')
    for k,row in zip(keys,route):
        a,b,v=k
        need(indices[k]==int(row['reference_row']) and row['mask_pair']==f'{a}_{b}' and digest(v)[:16]==row['blue_sha256_16'] and row['in_frozen_403']=='1','priority row')
    print('Priority list matches all 403 reference line numbers and assignment identifiers.')
    diff=U^V
    need(diff<=frozen['D']&prior['D'],'both D')
    compare('diff.txt',''.join(map(line_for,sorted(diff))))
    need(readrows(Path('diff-414.txt').read_bytes(),'prior E subset')==V-U,'prior subset replay')
    for name,want,settings in [('diff-403.txt',U-V,'J=18 D=3'),('diff-deeper.txt',set(),'J=24 D=6')]:
        compare(name,''.join(line_for(k).rstrip()+' -> '+('KEEP' if k in want else 'REJECT')+'\n' for k in sorted(diff))+f'pass N=54 S=6 {settings}: input 15, survivors {len(want)}\n')
    print('Only frozen',sorted(map(indices.get,U-V)))
    print('Only prior',sorted(map(indices.get,V-U)))
    print('All 15 differences were in both D outputs. Supplementary deeper run retained zero.')
    pairs=set()
    for k in U:
        a,b,v=k
        for perm in st[a,b]:
            img=(a,b,transport(a,v,perm))
            if img not in U:pairs.add((indices[k],indices.get(img),next(p for p in 'ABCDE' if img not in frozen[p])))
    need(pairs=={(4328,4324,'D'),(6740,6739,'E')} and all(indices[k] not in {4328,6740} for k in diff),'symmetry')
    print('Stabilizer discrepancies (survivor, image, first omitted pass)',sorted(pairs))
    print('PASS for file integrity, counts, inclusion and saved comparisons. Geometry requires separate review.')
if __name__=='__main__':audit()
