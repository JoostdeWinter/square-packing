"""Optional, longer diagnostic for the 29,114 accepted leaves.
Integrate rational triangle and chord derivatives at corners and midpoints.
The bounds on the full continuum come from check.py and the written argument.
"""
from tests import exact_turn,lines
from turn import interval,bound,line_upper,density,file,prices,step,need,DEN,D,S,Q
from fractions import Fraction as F
import time
def main():
    start=time.process_time()
    m,bands=density(file)
    g=[0]+m+[D]
    cuts=[(i*(S//12),v-u) for i,(u,v) in enumerate(zip(g,g[1:])) if v!=u]
    rails=[(i*S,x) for i,x in enumerate(bands) if x]
    n=passed=empty=leaves=exclusions=0
    smallest=None
    for j in range(8,204):
        low,high=j*step,(j+1)*step
        near=[(p,d) for p,d in cuts if low-3*S//4<=p<=high+3*S//4]
        stack=[(low,high,0,S//2)]
        cache={}
        while stack:
            l,h,L,H=stack.pop()
            if L*L+2*L*S>Q:
                exclusions+=1
                continue
            n+=1
            ang=interval(L,H)
            if 2*h<ang[6]:
                need(2*h*(Q+L*L)<S*(Q+2*L*S-L*L),'clearance exclusion')
                exclusions+=1
                continue
            val=bound(l,h,ang,near)+line_upper(l,h,ang,rails)
            if 1000*val>prices[j]*DEN*D:
                need(max(H-L,h-l)>1,'failed to resolve box')
                if h-l>=2*(H-L) or H-L==1:
                    b=(l+h)//2;stack.extend([(b,h,L,H),(l,b,L,H)])
                else:
                    b=(L+H)//2;stack.extend([(l,h,b,H),(l,h,L,b)])
                continue
            leaves+=1
            local=0
            cap=F(val,D*DEN)
            for x,p in [(2*l,2*L),(2*h,2*L),(2*l,2*H),(2*h,2*H),(l+h,L+H)]:
                R=2*S
                if p==0 or p*p+2*p*R>R*R or 2*x*(R*R+p*p)<R*(R*R+2*R*p-p*p):continue
                if (x,p) not in cache:
                    v=F(p,R);y=F(x,R)
                    cache[x,p]=exact_turn(v,y,m)+lines(v,y,bands)
                gap=cap-cache[x,p]
                need(gap>=0,'leaf interpolation upper bound failed '+str((j,x,p)))
                if smallest is None or gap<smallest:smallest=gap
                local+=1;passed+=1
            if not local:empty+=1
        if j%32==31: print('through bin',j,leaves,'leaves',passed,'evaluations',flush=True)
    need((n,leaves)==(58260,29114),'unexpected traversal')
    print(f'{n:,} visited, {leaves:,} certified leaves, {exclusions} justified exclusions.')
    print(f'{passed:,} exact comparisons of corners or midpoints, {empty} leaves without an eligible sample.')
    print('Minimum arithmetic gap at tested points',float(smallest))
    print('PASS. Optional diagnostic took %.3f CPU seconds.'%(time.process_time()-start))
if __name__=='__main__':main()
