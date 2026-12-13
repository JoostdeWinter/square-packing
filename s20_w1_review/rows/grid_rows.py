"""Reconstruct the grid inequalities from the four W1 enclosures and the row convention.
The submitted source was consulted for the convention. No submitted modules are loaded.
"""
from pathlib import Path
import sys
import json
from itertools import product, permutations
from math import ceil, floor
from hashlib import sha256
from dataclasses import dataclass
from collections import defaultdict
sys.path.insert(0,str(Path(__file__).resolve().parent))
from poses import domain, extent, F, check

half=F(1,2)
def upper(z):
    return F(ceil(1000*z),1000)

class Geometry:
    def __init__(self,tiles):
        self.box={}
        self.slope={}
        shapes={}
        for tile in tiles:
            b=extent(tile)
            p=tuple(map(floor,b.lo))
            check(all(0<=p[d]<5 and p[d]<b.lo[d]<=b.hi[d]<p[d]+1 for d in (0,1)),p)
            check(p not in self.box,'repeated cell')
            self.box[p]=b
            shapes[p]=tile
            self.slope[p]=max(b.tilt[0] for b in tile)
        absent=sorted(set(product(range(5),repeat=2))-self.box.keys())
        check(all(sorted(p[d] for p in absent)==list(range(5)) for d in [0,1]),'vacancies')
        self.v=[y for x,y in absent]
        E=self.E=upper(max(self.slope.values()))
        check(0<E<=F('.19'),'slope')
        self.m=1+E*E/4
        self.c0=1-E*E/2
        self.gamma=(1-3*E/2-E*E/2)/(2*(1+E*E)**2)
        self.sign={}; self.D={}; self.C={}; self.beta={}
        for p in self.box:
            for d in (0,1):
                hole=next(h[d] for h in absent if h[1-d]==p[1-d])
                s=self.sign[p,d]=1 if hole>p[d] else -1
                def disp(b):
                    edge=(b.hi if s>0 else b.lo)[d]
                    return s*(edge-p[d]-half)
                self.D[p,d]=max(F(0),disp(self.box[p]))
                self.C[p,d]=upper(max([F(0)]+[disp(b)-b.minimum_f for b in shapes[p]]))
        check(max(self.D.values())<F('.4'),'D')
        for p,d in self.D:
            u=max((self.D[r,d] for r in self.behind(p,d)
                   if self.sign[r,d]==self.sign[p,d]),default=0)
            check(4*u*u*(1+E*E)**3<(1-E)**2,'derivative')
            self.beta[p,d]=upper((1+E*E/2)*(u+E/2))
            check(self.beta[p,d]<half,'beta')

    def behind(self,p,d):
        # Earlier sites on the straight perpendicular arm ending at p.
        return [r for r in self.box if r[d]==p[d] and
                self.sign[p,1-d]*(p[1-d]-r[1-d])>0]

    def premises(self):
        for d in (0,1):
            t=1-d
            for y in range(5):
                row=sorted((p for p in self.box if p[t]==y),key=lambda p:p[d])
                w=max(self.box[p].hi[t] for p in row)-min(self.box[p].lo[t] for p in row)
                check(w<min(2*self.gamma,F('.4')),'raw spread')
                for a,b in zip(row,row[1:]):
                    if b[d]-a[d]>1:continue
                    lo=self.box[b].lo[d]-self.box[a].hi[d]
                    hi=self.box[b].hi[d]-self.box[a].lo[d]
                    check(lo>self.E*w and w+self.E*hi<1,'straight step')
            for cut in range(4):
                path=sorted((p for p in self.box if
                             2*p[t]+self.sign[p,t]==2*cut+1),key=lambda p:p[d])
                check([p[d] for p in path]==list(range(5)),'inward path')
                self.positive(path,d)

    def positive(self,path,d):
        # B2. Split the directional estimates and test each matrix via LDL pivots.
        e=list(map(self.slope.get,path))
        base=half/self.m
        K={}; prior={}
        for j,p in enumerate(path):
            for s in (-1,1):
                preds=self.behind(p,d)
                cost=lambda r:self.D[r,d] if self.sign[r,d]==s else 0
                prior[j,s]=max([0]+[cost(r) for r in preds])
                adj=self.D[p,d] if self.sign[p,d]!=s else 0
                K[j,s]=e[j]/2+max([0]+[cost(r)+adj for r in preds])
        for _ in range(6):
            loss=[F(0)]*5
            for (j,s),k in K.items():
                a=base-k
                if j-s not in range(5):
                    check(a>0,'wall coefficient')
                    continue
                b=k*e[j-s]
                candidates=[0,e[j]]
                if a>0 and b<2*a*e[j]: candidates.append(b/(2*a))
                loss[j]=max([loss[j]]+[z*(b-a*z) for z in candidates])
            for (j,s),k in K.items():
                cost=k*e[j]*e[j-s] if j-s in range(5) else F(0)
                offset=sum(x for r,x in enumerate(loss) if s*(j-r)>0)
                estimate=prior[j,s]+offset+cost+e[j]**2*(1+e[j])/4
                K[j,s]=min(k,upper(max(e[j]/2,estimate)))
        for signs in product([-1,1],repeat=5):
            for j,s in enumerate(signs):
                diag=base-K[j,s]
                if j:
                    edge=max(K[j,s] if s==1 else 0,
                             K[j-1,-1] if signs[j-1]==-1 else 0)
                    diag-= (edge*half)**2/pivot
                check(diag>0,('nonpositive pivot',path,signs,j))
                pivot=diag

@dataclass(frozen=True)
class ArmPair:
    k:int
    i:int
    sign:int
    sites:tuple
    outward:tuple

    def successors(self,j):
        if j==self.i or j==self.i+1: return (self.i,self.i+1)
        return (j+1,) if j<self.i else (j-1,)

def cases(g):
    # Enumerate diagonals in lexicographic endpoint order. Both-axis choices
    # are made first, then one single-axis witness per still-uncovered cut.
    dual=[]
    single={(k,i):[] for k in (0,1) for i in range(4)}
    for x,y in sorted(g.box):
        for dy in (-1,1):
            p,q=(x,y),(x+1,y+dy)
            if q not in g.box:continue
            options=[]
            for k in (0,1):
                a,b=(p,q) if p[k]<q[k] else (q,p)
                if (g.sign[a,k],g.sign[b,k])!=(1,-1):continue
                t=1-k
                i=a[k]
                step=b[t]-a[t]
                sites=[]; out=[]
                for j in range(5):
                    u=a[t] if j<=i else b[t]
                    r=(u,j) if k else (j,u)
                    check(r in g.box,'path hits vacancy')
                    sites.append(r)
                    if g.sign[r,t]*step!=(1 if j<=i else -1):out.append(j)
                options.append(ArmPair(k,i,step if k==0 else -step,tuple(sites),tuple(out)))
            if len(options)==2:dual.append(options)
            if len(options)==1:
                c=options[0]
                single[c.k,c.i].append(c)
    for start in product(*dual):
        hit={(c.k,c.i) for c in start}
        for rest in product(*(single[cut] for cut in sorted(single) if cut not in hit)):
            yield start+rest

def walks(edges, starts):
    # Labels are multisets of chain ids. Only pruning compares plain sets.
    labels=defaultdict(list)
    for u,b in starts: labels[u].append((b,))
    for _ in range(20):
        changed=False
        for u,v,fee in edges:
            for path in list(labels[v]):
                candidate=tuple(sorted(path+fee))
                if any(set(old)<=set(candidate) for old in labels[u]):continue
                labels[u]=[old for old in labels[u] if not set(candidate)<=set(old)]
                labels[u].append(candidate)
                changed=True
        if not changed: break
    return labels

def inequalities(g,cs):
    # Accumulate exact linear forms by column. Scale only complete rows.
    def emit(form,strict=False):
        sums=defaultdict(int)
        for col,val in form: sums[col]+=val
        return strict,{col:ceil(10000*v) for col,v in sums.items() if v}
    def X(a,j): return a*7+j
    def B(a): return a*7+5
    def T(a): return a*7+6

    at=defaultdict(list)
    forced=set()
    arcs=[]; starts=[]
    lambdas=[]; caps={}
    for a,c in enumerate(cs):
        h=c.i
        widths=[]
        for arm in (range(h+1),range(h+1,5)):
            disps=[0]
            for j in arm:
                p=c.sites[j]
                disps.append(g.D[p,1-c.k]*(-1 if j in c.outward else 1))
            widths.append(max(disps)-min(disps))
        rate=F(floor(1000*(g.gamma-max(widths)*half-g.E/4)),1000)
        check(rate>0,'lambda')
        lambdas.append(rate)
        for j,p in enumerate(c.sites):
            at[p].append((a,j))
            if j in c.outward: caps[p,1-c.k]=g.C[p,1-c.k]
            if j in (h,h+1):
                col=B(a)
            else:
                r,=c.successors(j)
                col=X(a,r)
                arcs.append(((a,j),(a,r),()))
            yield emit([(col,1),(X(a,j),-1)])
        yield emit([(X(a,h),1),(X(a,h+1),1),(B(a),-1)])
        if set(c.outward).isdisjoint((h,h+1)) and h in (0,3):
            forced.add((c.sites[1 if h==0 else 3],c.k))

    def rates():
        values={}
        for a,c in enumerate(cs):
            h=c.i
            surcharge=g.E*half*sum(i in c.outward for i in (h,h+1))
            for j in range(5):
                first,last=(j,4) if j<=h else (0,j)
                maxima=[0,0]
                for r in c.outward:
                    if first<=r<=last:
                        side=int(r>h)
                        maxima[side]=max(maxima[side],caps[c.sites[r],1-c.k])
                values[a,j]=max(F('.01'),surcharge+sum(maxima))
        return values
    for _ in range(4):
        R=rates()
        caps={(p,k):min([z]+[g.E*R[a,j] for a,j in at[p] if cs[a].k==k])
              for (p,k),z in caps.items()}
    R=rates()
    for same_site in at.values():
        for u,v in permutations(same_site,2):
            a,j=u
            b,r=v
            h=R[b,0]/lambdas[b]
            diag=[(X(a,j),-1)]
            if cs[a].sign==cs[b].sign:
                diag.append((X(b,r),1))
                yield emit(diag+[(T(b),g.E)])
                yield emit(diag+[(B(b),g.m*(h+h*h/4))])
                arcs.append((u,v,(b,)))
            else:
                yield emit(diag+[(T(b),g.E/2)])
                yield emit(diag+[(B(b),g.m*h*h/4)])
                starts.append((u,b))

    paths=walks(arcs,starts)
    for a,c in enumerate(cs):
        base=[(T(a),-lambdas[a])]
        lists=[]
        for j,p in enumerate(c.sites):
            prev=j-1 if j<=c.i else j+1
            if j in c.outward:
                main,back=half,-g.c0
                k=1-c.k
                options=[]
                if (p,k) in forced: options.append([])
                else:
                    for b,r in at[p]:
                        if cs[b].k==k:
                            weight=R[b,r]*g.m/2
                            options.append([(B(a),weight),(B(b),weight)])
                    for choice in product(*(paths[a,t] for t in c.successors(j))):
                        options.append([(T(b),caps[p,k]/2) for walk in choice for b in walk])
                lists.append(options)
            else:
                beta=g.beta[p,c.k]
                main,back=beta-half,-beta
            base.append((X(a,j),main))
            if prev in range(5):base.append((X(a,prev),back))
        for selection in product(*lists):
            yield emit(base+sum(selection,[]),True)

def prove(rows,multipliers,ncols):
    total=[0]*ncols
    prior=-1
    strict=False
    for i,w in multipliers:
        check(type(i) is int and prior<i<len(rows),'index')
        check(type(w) is int and w>0,'weight')
        prior=i
        flag,form=rows[i]
        strict |= flag
        for c,v in form.items():
            check(type(v) is int and 0<=c<ncols,'column')
            total[c]+=v*w
    check(strict and max(total)<=0,'no contradiction')

def main():
    home=Path(__file__).resolve().parent
    fp=sha256()
    n=used=proofs=0
    for label,bins,v,count in [('1608',240,[2,4,0,1,3],64),('2079',240,[2,0,4,1,3],96),
                              ('3353',240,[2,4,1,0,3],48),('6420',120,[1,4,2,0,3],81)]:
        g=Geometry(domain(home/'data'/(label+'.txt'),bins))
        check(g.v==v,'vacancies')
        g.premises()
        choices=list(cases(g))
        cert=json.loads((home.parent/'11-cases'/'grid'/(label+'.json')).read_bytes())
        check(type(cert) is list and len(choices)==len(set(choices))==count==len(cert),'coverage')
        before=n
        for i,(choice,w) in enumerate(zip(choices,cert,strict=True)):
            rows=list(inequalities(g,choice))
            prove(rows,w,7*len(choice))
            if i==0:
                try:prove([(False,a) for s,a in rows],w,7*len(choice))
                except ValueError as ex: check(str(ex)=='no contradiction','negative control failed')
                else: raise ValueError('accepted a combination with no strict inequality')
            n+=len(rows)
            proofs+=1
            used+=len(w)
            fp.update(json.dumps([label,i,rows],sort_keys=True,separators=(',',':')).encode())
        print('PASS',label,'vacancies',v,'matrices',256,'certificates',count,'rows',n-before)
    print('PASS',n,'rows,',used,'multiplier entries,',proofs,'integer certificates, 1024 matrices')
    check((n,proofs,used)==(76606,289,4233),'count mismatch')
    check(fp.hexdigest()=='0877c690033850e8f25dfd6d1f6015f777b64575cdfc368809ae84d59cc50037','row digest')
    print('SHA-256',fp.hexdigest())
    print('PASS rejected one certificate per case with strictness removed')
if __name__=='__main__':main()
