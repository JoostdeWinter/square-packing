"""Apply the three UUU certificates directly to the consolidated paired run."""
from supplement import *
import sys

def checked_boxes(folder):
    verify((folder/'grid_192_48.h').read_bytes()==(HERE/'grid_192_48.h').read_bytes())
    original={}
    with open(folder/'leaves.csv')as f:
        for record in csv.DictReader(f):
            key=record['leaf']
            verify(key not in original)
            original[key]=record
    raw={k:v for k,v in original.items()if v['status']=='open'}
    G={int(i):list(map(Q,v)) for i,v in json.loads((HERE/'bounds.json').read_text()).items()}
    verify(sorted(G)==list(range(41)))
    used=set()
    with open(HERE/'paired-map.csv')as f:
        for key,t,*idx in csv.reader(f):
            verify(key in raw and key not in used)
            used.add(key)
            pose=read20(folder/'data',key,int(t),list(map(int,idx)))
            for i,v in pose.items():
                for j in (0,2,4):
                    verify(G[i][j]<=v[j]<v[j+1]<=G[i][j+1],'pose outside envelope '+key)
    verify(len(used)==111)
    def orbits(leaves):
        return {tuple(raw[k][j] for j in ('orbit_first','orbit_second','mode'))for k in leaves}
    remaining=set(raw)-used
    print('Input',len(raw),'open leaves in',len(orbits(raw)),'orbits.')
    print('PASS',len(used),'distinct open leaves are contained in the displayed UUU bounds.')
    return G,len(remaining),len(orbits(remaining))

def main(folder):
    G,n,m=checked_boxes(folder)
    broad_geometry(G)
    print('PASS geometric reduction.')
    for i,g in thirds(G):
        gap,count=check(g,json.loads((HERE/('part%d.json'%i)).read_text()))
        print('PASS interval',i,count,'combinations, final margin at least',int(gap*10**9),'billionths')
    print('After excluding the 111 UUU leaves,',n,'leaves remain in',m,'orbits.')

if __name__=='__main__':main(Path(sys.argv[1]))
