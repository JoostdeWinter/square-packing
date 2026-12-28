"""Cross-check this appendix against the three preceding case lists."""
import sys
from geometry import *
FIELDS=('x_min','x_max','y_min','y_max','bin_lo','bin_hi')
def data(f):
    with open(f)as file:return list(csv.DictReader(file))
def row(v):return tuple(int(v[k])for k in FIELDS)
def source(tag,root):
    verify((root/'grid_192_48.h').read_bytes()==(HERE/'grid_192_48.h').read_bytes())
    verify(data(root/'three-unions.csv')==data(HERE/(tag+'.csv')))
    agg={int(v['local_label']):row(v)for v in data(HERE/(tag+'.csv'))if v['stratum']=='UUU'}
    used=None
    if tag=='narrow':
        used={item['leaf']for item in data(root/'open-leaves.csv')}
    groups={}
    for v in data(root/'enclosures.csv'):
        if v['stratum']!='UUU' or used is not None and v['leaf']not in used:continue
        i=int(v['local_label'])
        l,h,b,t,lo,hi=row(v)
        x,y,c,d,a,z=agg[i]
        verify(x<=l<=h<=y and c<=b<=t<=d)
        verify(0<hi-lo<=K and (z-a>=K or (lo-a)%K+hi-lo<=z-a))
        labels=groups.setdefault(v['leaf'],set())
        verify(i not in labels)
        labels.add(i)
    verify(all(sorted(labels)==list(range(41))for labels in groups.values()))
    return set(groups)
def sources(narrow,orbit,twenty):
    leaves={'narrow':source('narrow',narrow),'orbit':source('orbit',orbit)}
    verify((twenty/'grid_192_48.h').read_bytes()==(HERE/'grid_192_48.h').read_bytes())
    all20=set((twenty/'unresolved-leaves.txt').read_text().split())
    with open(HERE/'twenty-map.csv')as f:leaves['twenty']={v[0]for v in csv.reader(f)}
    verify(leaves['twenty']<=all20)
    for k in leaves['twenty']:
        path=Path('domains')/(k+'.txt')
        verify((HERE/path).read_bytes()==(twenty/path).read_bytes())
    verify([len(u)for u in leaves.values()]==[16,62,34] and len(set.union(*leaves.values()))==112)
    return 'source,leaf\n'+''.join(tag+','+k+'\n'for tag,S in leaves.items()for k in sorted(S))
if __name__=='__main__':
    s=sources(*(Path(a) for a in sys.argv[1:]))
    verify(s==(HERE/'covered.csv').read_text())
    print('PASS 112 branches in covered.csv correspond to these stage outputs.')
