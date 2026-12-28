"""Four rational inequalities for the three tilted central blocks. Python standard library only."""
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
import struct,json,time,sys
D=4_000_000
U=(Q(63,65),Q(16,65))
H=Q('6.92669309446881')/2
here=Path(__file__).resolve().parent
cuts=list(map(int,(here.parent/'grid_192_48.h').read_text().split('={')[1].split('}')[0].split(',')))
def test(b,*msg):
 if not b:raise ValueError(msg)
test(len(cuts)==193 and cuts[0]==0 and cuts[-1]==4096 and all(0<a-b<=34 for a,b in zip(cuts[1:],cuts)))
def J(n,k=1):
 a,b=n
 return [(a,b),(-b,a),(-a,-b),(b,-a)][k%4]
def dot(n,p):return n[0]*p[0]+n[1]*p[1]
def relative(n,axis):return dot(n,axis),dot(n,J(axis))
@lru_cache(None)
def ray(k):
 q,r=divmod(k,192);c=cuts[r];d=4096
 return J((Q(d*d-c*c,d*d+c*c),Q(2*c*d,d*d+c*c)),q)
def box(z):
 return [min(p[0]for k in z for p in z[k]),max(p[0]for k in z for p in z[k]),min(p[1]for k in z for p in z[k]),max(p[1]for k in z for p in z[k])]
def load(path):
 z=[{}for _ in range(41)]
 lab=[j for j in range(45)if not 0x802080200>>j&1]
 data=path.read_bytes();p=0;seen={}
 while p<len(data):
  j,b,n,l=struct.unpack_from('<iiii',data,p);p+=16
  test(0<=j<45 and 0<=b<192 and 3<=n<=16 and l in lab,'entry')
  xx=struct.unpack_from('<%df'%(2*n),data,p);p+=8*n
  test(all(int(v)==v and abs(v)<14_000_000 for v in xx),'integer coordinate')
  test(seen.setdefault(l,j)==j,'unique partner')
  k=b if b<96 else b-192;i=lab.index(l)
  test(k not in z[i]and -16<=k<59,'bin')
  z[i][k]=[(Q(int(xx[t]),D),Q(int(xx[t+n]),D)) for t in range(n)]
 test(len(seen)==len(set(seen.values()))==41,'numbering')
 return z
def extrema(z,n):
 a=[dot(n,p) for pts in z.values() for p in pts]
 return min(a),max(a)
def radii(z):
 return min((c-abs(s))/2 for k in z for c,s in (ray(k),ray(k+1)))
def angle(z):return ray(min(z)),ray(max(z)+1)
def slopes(z):return [b/a for a,b in angle(z)]
def error_bound():
 # Exact maximum allowed angular bin width is 2*34/4096.
 test(Q(1,2)*(Q(68,4096)**2)/8<=Q('.000018'))
def strip(Z,i,j,k,shift=False):
 # w lies on or inside square j. Check it is forward and transversely interior to i.
 for n0 in angle(Z[i]):
  n=J(n0,k);u=J(n)
  fmax=extrema(Z[i],n)[1];ll,hh=extrema(Z[i],u)
  for b,P in Z[j].items():
   q=Q('.04')if shift and ray(b)[1]>=Q('.12') else 0
   coords=[]
   for m in (ray(b),ray(b+1)):
    a=J(m,k);v=J(a)
    coords.append(((-a[0]-v[0])/2+q*v[0],(-a[1]-v[1])/2+q*v[1]))
   # Interpolate wrt angle, second derivative of either projection has size <= 1.
   rad=Q('.000035')
   test(min(dot(n,p)for p in P)+min(dot(n,w)for w in coords)-rad>fmax,'forward',i,j,b)
   low=min(dot(u,p)for p in P)+min(dot(u,w)for w in coords)-rad-hh
   high=max(dot(u,p)for p in P)+max(dot(u,w)for w in coords)+rad-ll
   test(low>Q('-.5') and high<Q('.5'),'strip',i,j,b,float(low),float(high))
def contact(Z,B,i,j,k,A,R,far=False):
 # Both axial chains end at the same corner. Reflect both coordinates if k=2.
 test(i in (9,16,24,31))
 sign=1 if k==0 else -1
 rr=(Q('.37'),Q('.353')) if far else (Q('.33'),Q('.33'))
 for d,chain in enumerate((A,R)):
  radius=rr[d]
  test(chain[0]==j and len(set(chain))==len(chain))
  a=2-2*d;prev=None
  for h in chain:
   dx=max(B[j][a+1]-B[h][a],B[h][a+1]-B[j][a])if h!=j else 0
   test(radii(Z[h])>dx+radius,'grid radius',i,j,h,float(radii(Z[h])-dx))
   l,u=sorted((B[h][2*d]*sign,B[h][2*d+1]*sign))
   test(prev is None or l-prev>Q('.7'),'order')
   test(max(map(abs,slopes(Z[h])))<Q('.35'),'angle order')
   prev=u
 for r in slopes(Z[i]):
  test(0<r<1,'normal')
  m=rr[0]+rr[1]*r-(1-r)/2
  test(m>=0,'weight ratio',i,float(m))
  if far:
   # The upward shift in the reflected coordinates is used only for sin >= .12.
   test(m*Q('.12')>=Q('.04')*max(0,r-Q('.12')),'edge shift',i,float(m))
 strip(Z,i,j,k,far)
 return (sign*(H-len(A)),sign*(H-len(R)))
def cap(Z,B,i,j,k,chain,xx):
 s=1 if k==1 else -1
 r0,r1=slopes(Z[i]);test(Q('.25')<r0<=r1<Q('.5'),'tilt')
 if xx==H-3:
  # Three full horizontal chords through y=2.642, after half-turn if necessary.
  prev=None
  for h in chain:
   test(max(abs(s*y-Q('2.642'))for y in B[h][2:])<radii(Z[h]),'horizontal chord',h,float(radii(Z[h])),[float(y)for y in B[h][2:]])
   l,u=sorted(s*x for x in B[h][:2])
   test(prev is None or l-prev>Q('.7'),'order')
   test(max(map(abs,slopes(Z[h])))<Q('.35'),'chord angles')
   prev=u
  test(min(s*y for y in B[j][2:])>Q('2.642') and H-Q('.5')-Q('2.642')<Q('.324'))
 for b,P in Z[j].items():
  low=min(s*p[0]for p in P)
  c0,s0=ray(b);c1,s1=ray(b+1)
  if xx==H-3 and s1/c1<=Q('.084'):
   # For negative angles the sine loss at the top wall dominates.
   if s1>0:
    test(s0>=0 and r0*(c1/2-Q('.324'))>=s1/(2*c1),'small positive slope')
   else:test(c0>Q('.99'))
   continue
  for r in [r0,r1]:
   for c,a in ((c0,s0),(c1,s1)):
    # Wall and the leftmost admissible centre x on this bin.
    test(1-c+min(a,0)-r*(low+xx+(c+a)/2)<=0,'diagonal',i,b,float(1-c+min(a,0)-r*(low+xx+(c+a)/2)))
   # Function above is convex for each sign. Bound second derivative below.
   test(min(c0,c1)>Q('.9') and max(abs(s0),abs(s1))<Q('.35'),'convexity')
 strip(Z,i,j,k)
 return (-s*xx,s*(H-1))
def fixed(Z,case):
 B=list(map(box,Z))
 xx=Q('.471')if case in (1,3)else H-3
 return {(9,-3,0):contact(Z,B,9,3,0,[3],[3,4,5],True),
 (16,-10,0):contact(Z,B,16,10,0,[10,4],[10,11]),
 (31,-37,2):contact(Z,B,31,37,2,[37],[37,36,35],True),
 (24,-30,2):contact(Z,B,24,30,2,[30,36],[30,29]),
 (22,-28,1):cap(Z,B,22,28,1,[40,34,28],xx),
 (18,-12,3):cap(Z,B,18,12,3,[0,6,12],xx)}
@lru_cache(None)
def CS(b):
 c,s=relative(ray(b),U)
 test(c>Q('.9'),'reference angle')
 return c,s
def cost(Z,case,proof):
 anchor=fixed(Z,case)
 # Each term is D + h - t*s - d, with nonnegative integer coefficient.
 coeff={}
 gram={}
 def add(i,k,s,d,w):
  key=i,k
  if key not in gram:
   n=J(U,k);v=J(n);PX=[]
   for b,pts in Z[i].items():
    y=[dot(v,p)for p in pts]
    a=min((c-abs(r))/2 for c,r in (CS(b),CS(b+1)))
    PX.append((max(y)-a,min(y)+a))
   gram[key]=(max(u for u,v in PX),min(v for u,v in PX),extrema(Z[i],n))
  h=coeff.setdefault(i,[0,0,0,0,0])
  r=J((1,0),k)
  h[0]+=w*r[0];h[1]+=w*r[1];h[2]-=w*s;h[3]+=w;h[4]-=w*d
  return gram[key]
 for rec in proof:
  test(len(rec)==5 and all(type(t)==int for t in rec),'weight format')
  i,j,k,m,w=rec
  test(0<=i<41 and 0<=k<4 and w>0,'weight')
  if j<0:
   d,s=relative(anchor[i,j,k],J(U,k));test(m==0)
   add(i,k,s,d,w)
  else:
   test(0<=j<41 and j!=i)
   s=Q(m,10**6)
   a,b,di=add(i,k,s,0,w)
   c,d,dj=add(j,(k+2)%4,-s,0,w)
   test(a<s<b and c<-s<d,'chord',i,j,k)
   test(-dj[1]-di[1]>Q('.5'),'order',i,j)
 total=0
 for i,(a,b,c,h,f) in coeff.items():
  values=[]
  for r,pts in Z[i].items():
   u,v=CS(r);l,m=CS(r+1)
   t0=v/u;t1=m/l
   test(t0<t1 and max(abs(t0),abs(t1))<Q('.45'),'chord slope')
   for t,g in ((t0,u),(t1,l)):
    # x + t*y and y - t*x in the common reference frame.
    A=a-b*t;B=b+a*t
    n=(A*U[0]-B*U[1],A*U[1]+B*U[0])
    q=min(dot(n,p)for p in pts)+t*c+f+h*(1/(2*g)-(t1-t0)**2/16)
    values.append(q)
  total+=min(values)
 test(total>0,'nonpositive bound',case,float(total/10**11))
 return total/sum(rec[-1] for rec in proof)
def main(folder=here/'data'):
 error_bound()
 proof=json.loads((here/'weights.json').read_text())
 test(set(proof)=={'1','3','5','6'})
 for i in [1,3,5,6]:
  z=load(folder/f'left{i}.remain')
  value=cost(z,i,proof[str(i)])
  print('PASS case',i,'lower bound in billionths',int(value*10**9),flush=True)
if __name__=='__main__':
 t=time.process_time()
 main(Path(sys.argv[1])if len(sys.argv)>1 else here/'data')
 print('CPU seconds %.3f'%(time.process_time()-t))
