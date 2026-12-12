"""Recompute the first-contact contraction of SquareMath's public centre-basis input."""
import sys,json,hashlib
from fractions import Fraction as F
from decimal import Decimal as D,getcontext
getcontext().prec=130
def fl(x):return D(x.numerator)/D(x.denominator)
def contraction(Q):
    # For equal unit squares the projection half-width sum is the same on all four face normals.
    # A common contraction factor must be >= that sum / greatest absolute centre projection.
    # 9/10 is below the result for all these inputs. At that factor, a component gap > 2
    # already implies centre distance > sqrt(2), so such a pair cannot be limiting.
    f=F(9,10)
    for i,(x,y,c,s) in enumerate(Q):
        if c*c+s*s!=1: raise ValueError('basis')
        for u,v,a,b in Q[i+1:]:
            dx=u-x
            if abs(dx)>2:continue
            dy=v-y
            if abs(dy)>2:continue
            d=max(abs(c*dx+s*dy),abs(c*dy-s*dx),abs(a*dx+b*dy),abs(a*dy-b*dx))
            f=max(f,(1+abs(c*a+s*b)+abs(c*b-s*a))/(2*d))
    if not F(9,10)<f<=1:raise ValueError('factor')
    h=[(abs(c)+abs(s))/2 for x,y,c,s in Q]
    return f,max(max(q[k]*f+e for q,e in zip(Q,h))-min(q[k]*f-e for q,e in zip(Q,h)) for k in (0,1))
from pathlib import Path
import re
from check import rounded,require
import check,verify_cert

def read_public(path,sha):
    # Read the specific, SHA-256-pinned, centre-basis format in the public input file.
    data=Path(path).read_bytes()
    require(hashlib.sha256(data).hexdigest()==sha,'published file digest')
    text=data.decode('utf-8')
    side=F(re.search(r'^  side: (.+)$',text,re.M)[1].strip("'"))
    coords=text.split('  squares:\n',1)[1].split('  claim:\n',1)[0]
    rows=coords.split('  - id: ')[1:]
    q=[]
    for row in rows:
        vec=[F(v.strip("'")) for v in re.findall(r"^    - (.+)$",row,re.M)]
        require(len(vec)==4 and '    center:' in row and '    basis:' in row,'input coordinates')
        q.append(tuple(vec))
    return side,q

def audit(n,baseline):
    old,Q=read_public('inputs/n%d.yaml'%n,baseline['sha256'])
    require(len(Q)==n and old==F(baseline['side']),'initial side or size')
    factor,first=contraction(Q)
    require(factor==F(baseline['factor']) and first==F(baseline['contracted']),'first contact')
    path='rational/n%d.cert'%n
    m,L,P=verify_cert.parse(path)
    require(n==m and verify_cert.verify(n,L,P,False)[0],'rational witness')
    oldn,prior,_=verify_cert.parse('inputs/previous.cert')
    require(oldn==n and L<prior and L<first<=old,'strict decrease')
    require(L<F('14.971210632446'),'12-place claim')
    print('T-370 side',fl(old))
    print('First-contact side',fl(first))
    print('Previous private side',fl(prior))
    print('New exact rational side',L)
    print('New upper bound rounded upward to 28 places',rounded(L,28,True))
    print('12-place ceilings',rounded(old,12,True),'to',rounded(L,12,True))
    print('Decrease over T-370',f'{fl(old-L):.14E}')
    print('Decrease after first contact',f'{fl(first-L):.14E}')
    print('Decrease over private',f'{fl(prior-L):.14E}')
    if Path('algebraic/n210.json').is_file():
        lo,r=check.run('algebraic/n210.json')
        require(json.load(open('algebraic/n210.json'))['n']==n and lo+r<L,'algebraic check')
    import subprocess
    subprocess.run([sys.executable,'verify_cert2.py',path],check=True)
    print('PASS strictly smaller after first contact and both exact geometry tests')
if __name__=='__main__':
    audit(210,json.load(open('inputs/comparison.json'))['210'])
