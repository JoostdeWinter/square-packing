"""Checked extension of the UUU reduction to 34 further branches of the twenty-mask list."""
from check import *
import geometry as geo

def read20(folder,key,T,indices):
    raw={}
    for l in (folder/(key+'.txt')).read_text().splitlines():
        i,x,y,b,a,lo,hi=map(int,l.split()[:7])
        verify(i not in raw)
        raw[i]=(x,y,b,a,lo,hi)
    verify(len(raw)==len(indices)==len(set(indices))==41)
    verify(T in range(8))
    G={}
    for i,k in enumerate(indices):
        x,y,b,a,lo,hi=raw[k]
        verify(0<hi-lo<=K)
        if T&4:x,y=-y,-x;lo,hi=-hi,-lo
        for _ in range(T&3):x,y,b,a=-a,-b,x,y
        while lo+hi>290:lo-=K;hi-=K
        while lo+hi< -94:lo+=K;hi+=K
        if not -K<lo<hi<K:
            # Unused squares may be assigned the full period.
            verify(i in (2,4,35,37,39,40))
            z,r=-Q('0.5'),Q('0.5')
        elif T&4:
            # Reverse the actual endpoints. CUT need not be reflection symmetric.
            z,r=-halfangle(-lo),-halfangle(-hi)
        else:z,r=halfangle(lo),halfangle(hi)
        G[i]=[Q(v,M)for v in [x,y,b,a]]+[z,r]
    return G

def extended(folder=HERE/'domains'):
    extra={}
    with open(HERE/'twenty-map.csv')as f:
        for key,t,*idx in csv.reader(f):
            verify(key not in extra)
            extra[key]=read20(folder,key,int(t),list(map(int,idx)))
    verify(len(extra)==34)
    return hull(inputs(),*extra.values())

def extra_exception(G):
    # Test the two exceptional transverse separator normals between 34 and 38.
    def impossible(v):
        verify(outside_axis(G[34],v,0) and outside_axis(v,G[34],2),'34–38 cross-axis alternatives')
    def split(v,k,r):
        left,right=v.copy(),v.copy()
        verify(v[k]<r<v[k+1])
        left[k+1]=right[k]=r
        return left,right
    a,b=split(G[38],4,Q('.38'))
    impossible(a)
    c,d=split(b,4,Q('.43'))
    y0=Q('1.625')
    stack(G,[11,16,20,24],0,-1,[y0,Q(2)])
    for pose,x,y in [(c,Q('-1.17'),Q('1.55')),(d,Q('-1.231'),Q('1.51'))]:
        miss,v=split(pose,0,x)
        impossible(miss)
        miss,v=split(v,2,y)
        impossible(miss)
        for k in range(4):
            verify(outside_axis(v,G[24],k),'38→24 separator')
            if k!=2:verify(outside_axis(G[24],v,k),'24→38 separator')
        # Last possible direction is the left face normal of 24. A
        # material vertex of 38 lies strictly beyond its extended line.
        ends=[rot(t)for t in abounds(v)]
        verify(all(c>0 and s>0 for c,s in ends))
        X=x+min(c+s for c,s in ends)/2
        Y=y+min(s-c for c,s in ends)/2
        verify(v[3]+max(s-c for c,s in ends)/2<2)
        delta=max(Q(0),y0-Y)
        eps=X-(H-4)
        verify(0<eps<1 and (1-eps)**2+delta*delta<1,'24 stack margin')

def broad_geometry(G):
    for v in G.values():
        verify(v[0]<v[1] and v[2]<v[3] and -1<v[4]<v[5]<1)
    for pair in PAIRS+FIXED:
        i,j,k=pair
        for a,b in [(i,j),(j,i)]:
            for t in range(4):
                if a==i and t==k:continue
                if pair in PAIRS and a==j and t==(k+2)%4:continue
                if (a,b,t) in [(34,38,0),(38,34,2)]:continue
                verify(outside_axis(G[a],G[b],t),str((a,b,t)))
    extra_exception(G)
    projections(G)

def thirds(G):
    a,b=Q('.32'),Q('.40')
    verify(G[38][4]<a<b<G[38][5])
    for i,(l,h)in enumerate([(G[38][4],a),(a,b),(b,G[38][5])]):
        g=hull(G)
        g[38][4:]=[l,h]
        yield i,g

if __name__=='__main__':
    import sys
    G=extended(Path(sys.argv[1])if len(sys.argv)>1 else HERE/'domains')
    broad_geometry(G)
    print('PASS 34 further domains, relabelling and geometric reduction.')
    for i,g in thirds(G):
        gap,n=check(g,json.loads((HERE/('part%d.json'%i)).read_text()))
        print('PASS interval',i,n,'combinations, final margin at least',int(gap*10**9),'billionths')
    print('All UUU boxes covered by these three sets of input data are excluded.')
