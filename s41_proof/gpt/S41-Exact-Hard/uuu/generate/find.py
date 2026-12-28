"""Optional, floating point guides the choice of exact certificates."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from check import *
from lp import LP,bound
from math import floor,tan,atan
def suggest(G,limit=20):
    bounds=initial(G)
    proof=[]
    for step in range(limit):
        m=Model(bounds)
        box={k:(float(l),float(h)) for k,(l,h)in m.box.items()}
        box['slack']=(-1.,1.)
        rows=[]
        for i,f in enumerate(m.rows):
            row={k:float(v)for k,v in f.items()}
            if i>=m.nlinks:row['slack']=-1.
            rows.append(row)
        p=LP(box,rows)
        def dual():
            return [[i,int(round(-v*SCALE))]for i,v in enumerate(p.w)if v<-1/SCALE]
        val=p.minimize({'slack':1.})
        print('step',step,'candidate margin',round(val,10),flush=True)
        if val>1e-8:
            proof.append({'conclusion':dual()})
            return proof
        bound(p.h,p.idx['slack'],-1,0)
        cuts=[]
        for i in (*IDS,27):
            for k in range(2 if i==27 else 6):
                f=m.variable(i,k)
                s=1 if k%2==0 else -1
                val=s*p.minimize({key:float(v)*s for key,v in f.items()})-s*1e-6
                if k>=4:val=tan(atan(val)/2)
                r=floor(val*GRID*s)*s
                b=Q(r,GRID)
                old=bounds[i][k]
                if k>=4:
                    b=rot(b)
                    diff=b[1]/b[0]-old[1]/old[0]
                else:diff=b-old
                if s*diff>Q('0.00005'):
                    cuts.append([i,k,r,dual()])
                    bounds[i][k]=b
        if not cuts:raise ValueError('no progress')
        proof.append({'cuts':cuts})
    raise ValueError('step cap')
if __name__=='__main__':
    G=inputs()
    proof=suggest(G)
    Path('new-proof.json').write_text(json.dumps(proof,separators=(',',':'))+'\n')
