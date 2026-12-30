"""Second check of the integer comparisons in ALIGNMENT.md, independent of rectangles.py."""
from pathlib import Path
from fractions import Fraction as Q
import hashlib

if not __debug__: raise SystemExit('Run without -O')
root=Path(__file__).resolve().parent
def tokens(f,hashcode):
    raw=f.read_bytes().replace(b'\r\n',b'\n')
    assert hashlib.sha256(raw).hexdigest()==hashcode
    return iter(raw.decode().split())
def take(it,n):
    return [int(next(it)) for _ in range(n)]
def prefix(grid):
    # Prefix sums on original small mesh. Only coordinates used at unit boundaries are retained later.
    p=[[0]*(len(grid[0])+1)]
    for row in grid:
        s=0
        out=[0]
        for j,z in enumerate(row):
            s+=z
            out.append(p[-1][j+1]+s)
        p.append(out)
    return p

it=tokens(root.parent/'side27.txt','4377dbe0ab417003666fd1c30e2d3ac9feaa6eea3d8fffe5705269c684c38da9')
assert next(it)=='FINITE' and take(it,3)==[27,24,2**32]
partial=[take(it,324) for _ in range(324)]
quarter=[r+r[::-1] for r in partial]
g=prefix(quarter+quarter[::-1])
lines=[take(it,324) for _ in range(13)]
assert not list(it)
v=prefix([r+r[::-1] for r in lines+lines[::-1]])
def small(a,b):
    # Include exactly the first a-1 vertical lines and first b-1 horizontal lines.
    return a*b-Q(g[24*a][24*b]+24*(v[a-1][24*b]+v[b-1][24*a]),2**32*24**2)
assert small(27,27)==Q(22266002779988,2473901162496)
allsmall={(a,b):small(a,b) for a in range(2,28) for b in range(2,28)}
bad={(2,2),(2,3),(2,4),(3,3),(3,2),(4,2)}
assert {k for k,t in allsmall.items() if t<=2}==bad
assert min(allsmall.values())>1
assert min(t for t in allsmall.values() if t>2)==Q(5230119435265,2473901162496)
for d,bound in enumerate((33,106,251,414,545,642,693),3):
    left=max(a*b-d for (a,b),t in allsmall.items() if t<=d)
    assert left==bound
    print('tilt bound',d,left)
print('direct mesh sums: 676 side-27 rectangles, counting both orders')

it=tokens(root/'cover_c9.txt','21221da2e7aa658e97f1c7dca6bc50461cf09bc59fa7f1fcd4bf5d085af5d178')
assert next(it)=='COVER' and take(it,3)==[18,12,2**20]
area,arm={},{}
for i in range(190):
    assert next(it)=='B'
    a,b=take(it,2)
    assert 0<=b<=a<=18 and (a,b) not in area
    m=sum(take(it,144))
    u,vv=sum(take(it,12)),sum(take(it,12))
    assert a!=b or u==vv
    area[a,b]=area[b,a]=m
    arm[a,b]=u
    arm[b,a]=vv
assert not list(it)
def corner(n):
    rows=[[area[min(i,18),min(j,18)] for j in range(n)] for i in range(n)]
    lines=[[arm[min(i,18),min(j,18)] for j in range(n)] for i in range(1,n)]
    A=prefix(rows)
    B=prefix(lines)
    return {(a,b):a*b-Q(A[a][b]+12*(B[a-1][b]+B[b-1][a]),144*2**20)
            for a in range(2,n+1) for b in range(2,n+1)}
c=corner(60)
assert {k for k,v in c.items() if v<=2}==bad
assert min(c.values())>1
assert min(z for z in c.values() if z>2)==Q(314244676,150994944)
assert min(t for (a,b),t in c.items() if 5<=a<=b and b>=28)==Q(607605335,150994944)
for a in range(2,61):
    rate=Q(arm[min(a,18),18],12*2**20)
    assert rate>=0
    assert all(c[a,b]==c[a,18]+(b-18)*rate for b in range(18,61))
for i in range(18):
    assert area[i,18]+12*(arm[18,i]+arm[i+1,18])==144*2**20
assert area[18,18]==144*2**20 and arm[18,18]==0
def expanded(m,n):
    def mult(k):
        return [2]*18+[k-36]
    def lines(k):
        return [0]+[2]*17+[k-35]
    A,B=mult(m),mult(n)
    X,Y=lines(m),lines(n)
    assert sum(A)==m and sum(X)==m-1 and sum(B)==n and sum(Y)==n-1
    mass=sum(A[i]*B[j]*area[i,j]+12*(X[i]*B[j]+Y[i]*A[j])*arm[i,j]
             for i in range(19) for j in range(19))
    return m*n-Q(mass,144*2**20)
for a,b in [(38,38),(77,39),(38,10000),(100000,10000000)]:
    assert expanded(a,b)==Q(1359407904,150994944)
print('C9 corner sums: 3481 sizes through 60 and four extended rectangles')
print('PASS arithmetic. The two geometric covering premises require separate proofs.')
