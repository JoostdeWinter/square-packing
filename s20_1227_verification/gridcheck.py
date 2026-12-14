"""Reconstruct the coupled path systems and verify the integer contradictions."""
from endpoints import *
from math import floor,ceil
from itertools import combinations
from collections import defaultdict
import hashlib,json
Q=F(1,2)
def up(x):return F(ceil(x*1000),1000)
def down(x):return F(floor(x*1000),1000)
def pos(x):return 1 if x>0 else -1
def peak(A,B,r):
    # max of Bx - Ax^2
    if A>0 and 0<=B<=2*A*r:return B**2/(4*A)
    return max(0,(B-A*r)*r)
def site(k,i,j):return (i,j) if k==0 else (j,i)
def envelope(n,ts,row):
    cells={}
    for t in ts:
        a=bounds(t)
        p=tuple(floor(x) for x,y in a)
        assert all(0<=j<5 and j<x<=y<j+1 for j,(x,y) in zip(p,a))
        assert p not in cells
        cells[p]=t
    pts=sorted(cells);raw={p:bounds(cells[p]) for p in pts}
    vac=[y for x in range(5) for y in range(5) if (x,y) not in cells]
    assert sorted(vac)==list(range(5)) and vac=={1608:[2,4,0,1,3],2079:[2,0,4,1,3],3353:[2,4,1,0,3],6420:[1,4,2,0,3]}[row]
    sigma={(p,k):pos((vac.index(p[1])-p[0],vac[p[0]]-p[1])[k]) for p in pts for k in range(2)}
    e={p:max(slope(n,j) for j in cells[p]) for p in pts}
    E=up(max(e.values()))
    assert 0<E<=F(19,100)
    m=1+E*E/4; M=1+E*E/2; c0=1-E*E/2;gamma=G(E)/2
    D={};C={};prev={};beta={}
    for p,k in sigma:
        def dev(j):return max(sigma[p,k]*(v-p[k]-Q) for v in cells[p][j][k])
        def margin(j):return min((sum(ray(n,l))-1)/2 for l in (j,j+1))
        D[p,k]=max(0,max(map(dev,cells[p])))
        C[p,k]=up(max(0,max(dev(j)-margin(j) for j in cells[p])))
        assert D[p,k]<F(2,5)
    for p,k in sigma:
        t=1-k
        prev[p,k]=[r for r in pts if p[k]==r[k] and (p[t]-r[t])*sigma[p,t]>0]
        u=max([0]+[D[r,k] for r in prev[p,k] if sigma[r,k]==sigma[p,k]])
        beta[p,k]=up(M*(u+E/2))
        assert beta[p,k]<Q and 4*u*u*(1+E*E)**3<(1-E)**2
    for k,j in product(range(2),range(5)):
        t=1-k
        line=[p for p in pts if p[t]==j]
        width=max(raw[p][t][1] for p in line)-min(raw[p][t][0] for p in line)
        assert len(line)==4 and width<min(F(2,5),2*gamma)
        for a,b in zip(line,line[1:]):
            if b[k]-a[k]==1:
                assert raw[b][k][0]-raw[a][k][1]>E*width
                assert width+E*(raw[b][k][1]-raw[a][k][0])<1
    # Inward paths. Test all signs via rational elimination.
    for k,cut in product(range(2),range(4)):
        t=1-k
        path=sorted([p for p in pts if 2*p[t]+sigma[p,t]==2*cut+1],key=lambda p:p[k])
        assert [p[k] for p in path]==list(range(5))
        cap=[e[p] for p in path]
        K={};R={};nbr={}
        for j,d in product(range(5),(-1,1)):
            p=path[j];a=prev[p,k]
            R[j,d]=max([0]+[D[r,k] for r in a if sigma[r,k]==d])
            K[j,d]=cap[j]/2+max([0]+[D[r,k]*(sigma[r,k]==d)+D[p,k]*(sigma[p,k]!=d) for r in a])
            nbr[j,d]=cap[j-d] if 0<=j-d<5 else 0
        for _ in range(6):
            delta=[max(peak(Q/m-K[j,d],K[j,d]*nbr[j,d],cap[j]) for d in (-1,1)) for j in range(5)]
            for (j,d),v in K.items():
                if not nbr[j,d]:assert Q/m>v
                r=cap[j]
                u=R[j,d]+sum(delta[h] for h in range(5) if (j-h)*d>0)+v*r*nbr[j,d]+r*r*(1+r)/4
                K[j,d]=min(v,up(max(r/2,u)))
        for ds in product((-1,1),repeat=5):
            for j,d in enumerate(ds):
                a=Q/m-K[j,d]
                if j:
                    b=max(K[j,1]*(d==1),K[j-1,-1]*(ds[j-1]==-1))*Q
                    a-=b*b/pivot
                assert a>0,('pivot',k,cut,ds,j)
                pivot=a
    # Determine the diagonal choices and their incidence with every cut.
    single=defaultdict(list);double=[];chains={}
    for p,q in combinations(pts,2):
        if abs(q[0]-p[0])!=1 or abs(q[1]-p[1])!=1:continue
        keys=[]
        for k in (0,1):
            t=1-k;a,b=sorted([p,q],key=lambda r:r[k])
            if (sigma[a,k],sigma[b,k])!=(1,-1):continue
            i=a[k];rise=b[t]-a[t]
            path=[site(k,j,a[t] if j<=i else b[t]) for j in range(5)]
            assert all(r in pts and sigma[r,k]==(1 if j<=i else -1) for j,r in enumerate(path))
            outward=[j for j,r in enumerate(path) if sigma[r,t]!=(rise if j<=i else -rise)]
            spread=F(0)
            for arm in [range(i+1),range(i+1,5)]:
                values=[0]+[D[path[j],t]*(-1 if j in outward else 1) for j in arm]
                spread=max(spread,max(values)-min(values))
            lam=down(gamma-spread*Q-E/4)
            assert lam>0
            key=(k,i,a[t],b[t])
            chains[key]=(k,i,path,(1-2*k)*rise,outward,lam)
            keys.append(key)
        if len(keys)==2:double.append(keys)
        if len(keys)==1:single[keys[0][:2]].append(keys[0])
    def selections():
        for fixed in product(*double):
            left=sorted(set(product(range(2),range(4)))-{x[:2] for x in fixed})
            for add in product(*(single[x] for x in left)):
                yield [chains[x] for x in fixed+add]
    def make(ch):
        rows=[];arcs=[];fees=[];labels=defaultdict(list)
        bysite=defaultdict(list);pins=defaultdict(list);zero=set();caps={}
        def add(*terms,strict=False):
            exact=defaultdict(int)
            for col,num in terms:exact[col]+=num
            rows.append([strict,{c:ceil(10000*v) for c,v in sorted(exact.items()) if v}])
        def X(a,j):return 7*a+j
        def B(a):return X(a,5)
        def T(a):return X(a,6)
        for a,(k,i,path,sign,outward,lam) in enumerate(ch):
            for j,p in enumerate(path):
                bysite[p].append((a,j));pins[p,k].append((a,j))
                if j in outward:caps[p,1-k]=C[p,1-k]
                if j in (i,i+1):add((B(a),1),(X(a,j),-1))
                else:
                    r=j+(1 if j<i else -1)
                    add((X(a,r),1),(X(a,j),-1))
                    arcs.append(((a,j),(a,r),()))
            add((X(a,i),1),(X(a,i+1),1),(B(a),-1))
            if i not in outward and i+1 not in outward and i in (0,3):
                zero.add((path[1 if i==0 else 3],k))
        def rate(a,j):
            k,i,path,sign,outward,lam=ch[a]
            keep=range(j,5) if j<=i else range(j+1)
            u=sum(max([0]+[caps[path[h],1-k] for h in outward if h in keep and (h<=i)==side]) for side in [True,False])
            return max(F(1,100),u+E*len({i,i+1}&set(outward))/2)
        for _ in range(4):caps={key:min([v]+[E*rate(*pin) for pin in pins[key]]) for key,v in caps.items()}
        h=[rate(a,0)/c[-1] for a,c in enumerate(ch)]
        for occ in bysite.values():
            for u,v in product(occ,repeat=2):
                if u==v:continue
                a,j=u;b,r=v
                if ch[a][3]==ch[b][3]:
                    add((X(b,r),1),(T(b),E),(X(a,j),-1))
                    add((X(b,r),1),(B(b),m*(h[b]+h[b]**2/4)),(X(a,j),-1))
                    fees.append((u,v,(b,)))
                else:
                    add((T(b),E/2),(X(a,j),-1))
                    add((B(b),m*h[b]**2/4),(X(a,j),-1))
                    labels[u].append((b,))
        for _ in range(20):
            changed=False
            for u,v,fee in arcs+fees:
                for lab in labels[v]:
                    cand=tuple(sorted(lab+fee));S=set(cand)
                    if any(set(z)<=S for z in labels[u]):continue
                    labels[u]=[z for z in labels[u] if not S<=set(z)]+[cand]
                    changed=True
            if not changed:break
        for a,(k,i,path,sign,outward,lam) in enumerate(ch):
            base=[(T(a),-lam)]
            for j,p in enumerate(path):
                r=j+(-1 if j<=i else 1)
                u,v=(-Q,c0) if j in outward else (Q-beta[p,k],beta[p,k])
                base.append((X(a,j),-u))
                if 0<=r<=4:base.append((X(a,r),-v))
            factors=[]
            for j in outward:
                key=path[j],1-k
                if key in zero:factors.append([[]]);continue
                options=[]
                for b,r in pins[key]:
                    fee=m*rate(b,r)/2
                    options.append([(B(a),fee),(B(b),fee)])
                indices=[i,i+1] if j in (i,i+1) else [j+(1 if j<i else -1)]
                for labs in product(*(labels[a,r] for r in indices)):
                    options.append([(T(b),caps[key]/2) for lab in labs for b in lab])
                factors.append(options)
            for alt in product(*factors):
                add(*(base+sum(alt,[])),strict=True)
        return rows
    return E, ((len(ch),make(ch)) for ch in selections())
def verify_combination(rows,witness,columns):
    strict=False;coeff=[0]*columns
    last=-1
    for idx,weight in witness:
        assert type(idx)==type(weight)==int and last<idx<len(rows) and weight>0
        last=idx
        flag,terms=rows[idx];strict|=flag
        for k,v in terms.items():
            assert 0<=k<columns
            coeff[k]+=v*weight
    assert strict and max(coeff)<=0,('combination',max(coeff),strict)
def check(row,sha):
    event,=parse('out/%d.box'%row)
    tag,n,tiles=event
    assert tag=='Q' and n==(120 if row==6420 else 240)
    if row==1608:assert bounds(tiles[1])[1][0]>=F(27,8)
    E,systems=envelope(n,tiles,row)
    certs=json.loads((Path(__file__).resolve().parent/f'spec/11-cases/grid/{row}.json').read_text())
    total=0;bad=0;used=0
    for i,((nchains,rows),witness) in enumerate(zip(systems,certs,strict=True)):
        total+=len(rows)
        used+=len(witness)
        sha.update(json.dumps([str(row),i,rows],separators=(',',':')).encode())
        try:verify_combination(rows,witness,nchains*7)
        except AssertionError as err:
            if bad<3:print('invalid',row,i,err)
            bad+=1
    print('grid',row,'E',E,'selections',len(certs),'rows',total,'used',used,'bad',bad,flush=True)
    assert not bad
if __name__=='__main__':
    sha=hashlib.sha256()
    for row in map(int,sys.argv[1:] or [1608,2079,3353,6420]):check(row,sha)
    print('digest',sha.hexdigest())
