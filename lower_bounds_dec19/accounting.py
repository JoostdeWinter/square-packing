"""Exact shortcuts for the 36 line grids and two area inputs in this edition."""
from fractions import Fraction as Q
from hashlib import sha256
from math import lcm,ceil
import gzip,json

def grid_cost(blob, x, r, g):
    # Compare both reflections before taking advantage of either symmetry.
    rows=blob.splitlines()
    m=len(x)-1
    assert len(rows)==len(x) and rows==rows[::-1]
    widths=[b-a for a,b in zip(x,x[1:])]
    assert widths==widths[::-1] and 0<min(widths)<=max(widths)<=g//r
    width=[d*r for d in widths[:(m+1)//2]]
    regular=width.count(g)==len(width)
    total=0
    for i,raw in enumerate(rows[:m//2+1]):
        tokens=raw.split()
        assert len(tokens)==m and tokens==tokens[::-1]
        weights=list(map(int,tokens[:len(width)]))
        assert 0<=min(weights)<=max(weights)<=g
        # Round each cell outwards before applying its multiplicity.
        pay=weights if regular else [(w*d+g-1)//g for w,d in zip(weights,width)]
        line=2*sum(pay)-(pay[-1] if m%2 else 0)
        total+=line if 2*i==m else 2*line
    return 2*total

def line_data(row,folder):
    k,r,n,d,t=map(int,(row[key] for key in ('board','resolution','n','shorten','threshold')))
    g=10**9 if r<=10 else 997920000
    assert 8<=k<=34 and 8<=r<=20 and r%2==g%r==0
    assert 0<=d<=g//12 and d%40==0 and 1<=n<=k*k and 9*g<=10*t<=11*g
    size=k*g-d
    assert Q(row['side'])==Q(size,g) and int(row['scale'])==g
    m=k*r
    x=[j*(g//r)-(0 if j<m//2 else d//2 if j==m//2 else d) for j in range(m+1)]
    assert x[0]==0 and x[-1]==size and all(a+b==size for a,b in zip(x,x[::-1]))
    parts={}
    for key in ('lines','points','selectors'):
        blob=(folder/(key+'.txt')).read_bytes()
        assert sha256(blob).hexdigest()==row[key+'_sha256']
        parts[key]=blob
    assert parts['selectors'].split()==[b'0'] and list(map(int,parts['points'].split()))==[0,t]
    assert int(row['point_cost'])==int(row['selector_cost'])==0
    cost=grid_cost(parts['lines'],x,r,g)
    assert cost==int(row['line_cost']) and n*t-cost==int(row['margin'])>0
    cuts={g//2,size//2}|{a+s for a in x for s in (-g//2,g//2) if g//2<=a+s<=size//2}
    return cost,0,0,t,n*t-cost,len(cuts)-1

def periodic_data(folder):
    k,r,n,d,t=map(int,(folder/'params').read_bytes().split())
    assert folder.name==str(n) and 6<=k<=34 and 8<=r<=20 and r%2==0
    g=10**9 if r<=10 else 997920000
    assert g%r==d%r==d%40==0 and 0<d<g//r
    x=[i*g+j*((g-d)//r) for i in range(k) for j in range(r+1)]
    assert len(x)<=381 and x[0]==0 and x[-1]==k*g-d
    assert all(a+b==x[-1] for a,b in zip(x,x[::-1]))
    cost=grid_cost((folder/'lines.txt').read_bytes(),x,r,g)
    assert 1<=n<=k*k and 9*g<=10*t<=11*g and n*t>cost
    cuts={g//2,x[-1]//2}|{a+s for a in x for s in (-g//2,g//2) if g//2<=a+s<=x[-1]//2}
    assert 1<len(cuts)<=361
    return (k,r,n,d,t),Q(x[-1],g),cost,7*(len(cuts)-1)**2

def area_input(row,path):
    # Lift the rationals to common integer scales. Mirror order and directed
    # rounding match base/area.py, including coincident rectangles.
    blob=path.read_bytes()
    assert row['kind']=='rectangles' and sha256(blob).hexdigest()==row['sha256']
    a=json.loads(gzip.decompress(blob))
    n=a['n']
    F=Q(a['L'])
    L=Q(row['side'])
    assert type(n) is int and n==int(row['n']) and 1<=n<325 and not a['points']
    assert 2<=L<=F<=18 and F-L<=Q(1,2) and F==Q(row['frame'])
    rects=a['rectangles']
    coords={v:Q(v) for v in {x for r in rects for x in r['rectangle']}}
    masses={r['mass']:Q(r['mass']) for r in rects}
    S=lcm(F.denominator,*(x.denominator for x in coords.values()))
    M=lcm(*(x.denominator for x in masses.values()))
    def lift(x,scale):
        assert scale%x.denominator==0
        return x.numerator*(scale//x.denominator)
    u=lift(F,S)
    coords={k:lift(x,S) for k,x in coords.items()}
    masses={k:lift(x,M) for k,x in masses.items()}
    total=0
    images={}
    for item in rects:
        x,y,X,Y=[coords[z] for z in item['rectangle']]
        w=masses[item['mass']]
        assert 0<=x<X<=u and 0<=y<Y<=u and w>0
        total+=w
        for p,q,P,R in ((x,y,X,Y),(y,x,Y,X)):
            for i,k in ((p,P),(u-P,u-p)):
                for j,l in ((q,R),(u-R,u-q)):
                    key=(i,j,k,l)
                    images[key]=images.get(key,0)+w
    assert 0<total<n*M and Q(total,M)==Q(row['mass']) and sum(images.values())==8*total
    levels=row['depths']
    assert len(levels)==84 and set(levels)<=set('12345678')
    G=1<<30
    lines=[]
    for (x,y,X,Y),w in images.items():
        if 4*x>2*u+3*S or 4*y>2*u+3*S:continue
        ix,iy,iX,iY=(x*G+S-1)//S,(y*G+S-1)//S,X*G//S,Y*G//S
        ox,oy,oX,oY=x*G//S,y*G//S,(X*G+S-1)//S,(Y*G+S-1)//S
        density=((1<<32)*w*S*S)//(8*M*(X-x)*(Y-y))
        assert ix<iX and iy<iY and max(oX,oY)<12*G
        assert 0<density<2**63 and 0<w<32*M and 2*(oX-ox)*(oY-oy)*density<2**126
        lines.append(' '.join(map(str,(ix,iy,iX,iY,ox,oy,oX,oY,density,w*(1<<48)//(8*M)))))
    shift=(G*10**7*(F-L))//2
    return f'{shift} {ceil(G*F/2)} {levels}\n{len(lines)}\n'+'\n'.join(lines)+'\n'
