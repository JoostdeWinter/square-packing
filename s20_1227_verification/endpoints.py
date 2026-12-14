"""Exact tests on newly derived boxes. Run with Python 3.10+ and assertions."""
import sys
from pathlib import Path
from fractions import Fraction as F
from functools import cache
from itertools import product
if not __debug__:raise RuntimeError("Run with assertions enabled")
U=10**7
def G(e):return (1-3*e/2-e*e/2)/(1+e**2)**2
@cache
def ray(n,k):
    t=F(k,n)
    if n in (120,240,480):
        x=min(t,1-t)
        u=(x+max(0,x-F(1,6))+7*max(0,x-F(1,3)))/4
        t=1-u if t>F(1,2) else u
    return (1-t*t)/(1+t*t),2*t/(1+t*t)
@cache
def slope(n,k):
    c,s=ray(n,k)
    C,S=ray(n,k+1)
    if s>=c:return c/s
    if C>=S:return S/C
    return F(1)
@cache
def radius(n,k):
    c,s=ray(n,k)
    C,S=ray(n,k+1)
    if c>=s and C<=S:return F(2071067,U)
    return min((c+s)/2-c*s,(C+S)/2-C*S)
def bounds(t):
    return tuple((min(b[d][0] for b in t.values()),max(b[d][1] for b in t.values())) for d in (0,1))
def w(a,b):return max(a[1]-b[0],b[1]-a[0])
def check_paths(n,tiles,paths):
    z=[max(slope(n,k) for k in t) for t in tiles]
    b=list(map(bounds,tiles))
    @cache
    def step(i,j,d):
        a=max(z[i],z[j])
        lo=b[j][d][0]-b[i][d][1]
        hi=b[j][d][1]-b[i][d][0]
        width=w(b[i][1-d],b[j][1-d])
        if lo<=a*width:return 0
        return 2 if hi>=a and (width+a*hi)**2<=1+a*a else 1
    def spread(arm,d,e):
        return G(e)>0 and max(b[i][d][1] for i in arm)-min(b[i][d][0] for i in arm)<=G(e)
    @cache
    def guaranteed(j,d):
        t=tiles[j]
        return max(v[d][1]-radius(n,k) for k,v in t.items()),min(v[d][0]+radius(n,k) for k,v in t.items())
    def offset(i,t,sign,d):
        if not d:return True
        def dist(box):
            l,h=box[t]
            return l if sign==1 else 5-h
        def far(box):
            l,h=box[t]
            return h if sign==1 else 5-l
        u=1-t
        def predecessors(seq):
            if len(seq)==d+1:return True
            end=seq[-1]
            for j in range(20):
                if j in seq or (step(j,end,t) if sign==1 else step(end,j,t))!=2:continue
                if w(b[i][u],b[j][u])>F(1,2)-z[i]**2/4:continue
                e=max(z[q] for q in seq+[j])
                if e<=F(44,100) and spread(seq+[j],u,e) and predecessors(seq+[j]):return True
            return False
        for k,box in tiles[i].items():
            if dist(box)>=d+F(1,2)+slope(n,k)**2/4:continue
            cnt=0
            for j in range(20):
                if j==i or far(b[j])+F(208,1000)>dist(box):continue
                a,c=guaranteed(j,u)
                if a<=box[u][0] and box[u][1]<=c:cnt+=1
            if cnt<d:return predecessors([i])
        return True
    switches=[]
    for d,M,sg,r,*seq in paths:
        t=1-d
        assert d in(0,1) and len(seq)==len(set(seq))==5 and all(0<=i<20 for i in seq)
        for j in range(1,5):
            need=1 if len(paths)==2 and r==j else 2
            assert step(seq[j-1],seq[j],d)>=need,('step',d,seq,j)
        if r==0:
            assert len(paths)==1 and M==sg==0 and spread(seq,t,max(z[i] for i in seq))
        else:
            assert 1<=M<=4 and 1<=r<=4 and abs(sg)==1
            for arm,opp in [(seq[:r],seq[r]),(seq[r:],seq[r-1])]:
                assert spread(arm,t,max(z[i] for i in arm+[opp])),('spread',arm)
            for i in seq:
                for s,gap in [(1,M-1),(-1,4-M)]:
                    assert offset(i,t,s,gap),('offset',i,t,s,gap)
            switches.append((d,set(seq[r-1:r+1])))
    if len(paths)==2:
        assert switches[0][0]!=switches[1][0] and switches[0][1]==switches[1][1]
def parse(file):
    it=iter(Path(file).read_text().splitlines())
    for line in it:
        if line=='END':
            assert not list(it);return
        n=int(next(it));assert n in (32,40,64,120,128,240,256,480,512)
        data=[]
        for i in range(20):
            row=list(map(int,next(it).split()))
            assert row.pop()==-1 and len(row)>0 and len(row)%5==0
            a={}
            for j in range(0,len(row),5):
                k,l,r,b,t=row[j:j+5]
                assert k not in a and 0<=k<n and 0<=l<=r<=5*U and 0<=b<=t<=5*U
                a[k]=((F(l,U),F(r,U)),(F(b,U),F(t,U)))
            data.append(a)
        if line=='Q':yield 'Q',n,data
        else:
            flag,c,*params=line.split()
            assert flag=='P' and int(c) in (1,2) and len(params)==9*int(c)
            check_paths(n,data,[list(map(int,params[j:j+9])) for j in range(0,len(params),9)])
            yield 'P',n,data
    raise ValueError('incomplete file')
if __name__=='__main__':
    count=0;bad=0
    for f in Path('out').glob('*.box'):
        try:
            for tag,n,t in parse(f):
                if tag=='P':count+=1
                else:print(f,tag,n)
        except Exception as err:
            print(f,'FAIL',repr(err));bad+=1
    print(count,'path leaves accepted',bad,'failures')
    if bad:sys.exit(1)
