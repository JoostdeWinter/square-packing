"""Integer comparisons used in ALIGNMENT.md and LONG.md.

Run separately from replay.py. This program checks only the deductions from the
two covering measures, not the continuous geometry of either premise.
"""
from pathlib import Path
import hashlib
from fractions import Fraction as F

if not __debug__: raise SystemExit('Run without -O')
root = Path(__file__).resolve().parent

def read(name, digest):
    b = (root/name).read_bytes().replace(b'\r\n',b'\n')
    assert hashlib.sha256(b).hexdigest()==digest, name+' has changed'
    return b.decode('ascii').splitlines()

# Measure for 27. Make a table of total area and left and lower edge masses for
# each unit cell. Edges on the board boundary have density zero.
table = read('side27.txt','4377dbe0ab417003666fd1c30e2d3ac9feaa6eea3d8fffe5705269c684c38da9')
assert table[0]=='FINITE 27 24 4294967296'
r = [list(map(int,line.split())) for line in table[1:]]
assert len(r)==337 and all(len(row)==324 for row in r)
assert all(r[i][j]==r[j][i] for i in range(324) for j in range(324))
U = 576*2**32
def fold(x):
    return min(x,647-x)
def arm(i,j):
    if i==0: return 0
    return 24*sum(r[323+min(i,27-i)][fold(v)] for v in range(j*24,(j+1)*24))
def cell(i,j):
    area = sum(r[fold(u)][fold(v)] for u in range(24*i,24*i+24) for v in range(24*j,24*j+24))
    return area+arm(i,j)+arm(j,i)
prefix = [[0]*28 for _ in range(28)]
for i in range(27):
    for j in range(27):
        prefix[i+1][j+1]=prefix[i+1][j]+prefix[i][j+1]-prefix[i][j]+cell(i,j)
assert F(prefix[27][27],U)==F(445301986169899,618475290624)
gaps = {(a,b):a*b*U-prefix[a][b] for b in range(2,28) for a in range(2,b+1)}
assert len(gaps)==351
assert min(gaps.values())>U
exceptions = {(2,2),(2,3),(2,4),(3,3)}
assert {k for k,v in gaps.items() if v<=2*U}==exceptions
print('Side 27. Checked all',len(gaps),'ordered sizes a <= b, 2 <= a,b <= 27')
print('Minimum outside the four exceptions',min((v,k) for k,v in gaps.items() if k not in exceptions),'in units of 1/'+str(U))
for d,expect in [(3,33),(4,106),(5,251),(6,414),(7,545),(8,642),(9,693)]:
    cells = [(a*b-d,a,b) for (a,b),deficit in gaps.items() if deficit<=d*U]
    n,a,b = max(cells)
    assert n==expect
    print('d',d,'maximum remaining',n,'at',a,'by',b,'upright at 27 at least',729-d-n)
# asa.jp's C9 pattern. Each block gives 12 area rows, followed by its
# left edge and lower edge. Interchanging coordinates supplies the other half.
s = iter(read('rectangle/cover_c9.txt','21221da2e7aa658e97f1c7dca6bc50461cf09bc59fa7f1fcd4bf5d085af5d178'))
assert next(s)=='COVER 18 12 1048576'
L=18
C=144*1048576
A,V={},{}
def total():
    row=list(map(int,next(s).split()))
    assert len(row)==12 and min(row)>=0
    return sum(row)
for i in range(L+1):
    for j in range(i+1):
        assert next(s)==f'B {i} {j}'
        A[i,j]=A[j,i]=sum(total() for _ in range(12))
        vl,hl=12*total(),12*total()
        if i==j:assert vl==hl
        V[i,j]=vl
        V[j,i]=hl
assert not list(s)
assert all(V[0,j]==0 for j in range(L+1))
assert A[L,L]==C and V[L,L]==0
for j in range(L):
    assert A[L,j]+V[L,j]+V[j+1,L]==C

def corner(a,b):
    return sum(C-A[i,j]-V[i,j]-V[j,i] for i in range(a) for j in range(b))
finite = {(a,b):corner(a,b) for b in range(2,19) for a in range(2,b+1)}
assert len(finite)==153
assert min(finite.values())>C
assert {k for k,v in finite.items() if v<=2*C}==exceptions
assert min(v for v in finite.values() if v>2*C)==314244676
assert min(corner(i,18) for i in range(2,19))==502602727>3*C
assert corner(18,18)==689174352>4*C
assert min(corner(i,18)+10*V[i,L] for i in range(5,19))>4*C
print('C9. Checked all 153 ordered sizes 2 <= a <= b <= 18 and 18 strip identities')
print('Smallest deficit outside the four exceptions',314244676,'/',C)
print('Smallest deficit for b >= 28 and a >= 5 in these units',
      min(corner(i,18)+10*V[i,L] for i in range(5,19)))
# 2/(1+sqrt(2)) > 24/29, using 17^2 > 2*12^2.
assert 17**2>2*12**2
# In the small-sine case the sum loses at most 2/16 and s <= 1/12.
assert F(24,25)-F(1,8)>F(24,29)
assert 2*(3-F(1,8))*F(29,24)==F(667,96)<7
assert all((a-1)*(b-F(1,8))*F(29,24)<a*b-2 for a,b in exceptions-{(2,2)})
assert all(28*(a-(a-1)*F(29,24))>4 for a in (2,3,4))
# For a large rectangle, count block and line classes separately. The
# classes have affine multiplicities in each dimension. Four evaluations
# therefore determine the bilinear deficit polynomial.
def large(a,b):
    def c(u,n):return min(u,n-1-u,18)
    def e(u,n):return min(u,n-u,18)
    return sum(C-A[c(i,a),c(j,b)]-V[e(i,a),c(j,b)]-V[e(j,b),c(i,a)]
               for i in range(a) for j in range(b))
assert all(large(a,b)==1359407904>9*C for a in (38,39) for b in (38,39))
assert 60*F(19,20)**36>9
print('C9 rectangular extension',1359407904,'/',C,'and thin-rectangle bound checked')
print('PASS arithmetic only. Read ALIGNMENT.md for the geometry and dependencies.')
