"""Outer union using exact permutation, angle reflection and integer convex hulls."""
import struct,sys,csv,collections
from pathlib import Path
D=Path(__file__).resolve().parent
src=D.parent
A=list(map(int,(src/'grid_192_48.h').read_text().split('{')[1].split('}')[0].strip().rstrip(',').split(',')))
C=4096
def check(b):
 if not b:raise ValueError('bad input')
def too_small(a,b):
 return (C+a)*b<(C-a)*C
rev=[[q for q in range(192) if too_small(A[k],A[q]) and not too_small(A[k+1],A[q+1])]for k in range(192)]
check(all(rev))
def hull(P):
 def lower(pts):
  U=[]
  for x,y in pts:
   while len(U)>=2:
    a,b=U[-2];c,d=U[-1]
    if (c-a)*(y-b)>(d-b)*(x-a):break
    U.pop()
   U.append((x,y))
  return U[:-1]
 v=sorted(set(P))
 return lower(v)+lower(reversed(v))
def compress(P):
 V=hull(P)
 if len(V)>16:
  x,y=zip(*V)
  lo,hi=min(x),max(x);b,t=min(y),max(y)
  l,r=min(x+y for x,y in V),max(x+y for x,y in V)
  f,g=min(x-y for x,y in V),max(x-y for x,y in V)
  V=hull([(lo,l-lo),(l-b,b),(g+b,b),(hi,hi-g),(hi,r-hi),(r-t,t),(f+t,t),(lo,lo-f)])
 check(3<=len(V)<=16)
 return V
def read(key,a,L,store):
 joint=key.startswith('joint')
 dat=(src/'data'/(key+('.remain'if joint else '.zones'))).read_bytes()
 p=0; check(len(set(L))==len(L)==41 and a in range(8))
 seen=set()
 while p<len(dat):
  j,k,n=struct.unpack_from('<iii',dat,p);p+=16 if joint else 12
  v=struct.unpack_from('<%df'%(2*n),dat,p);p+=n*8
  i=L.index(j);seen.add(i)
  check(0<=k<192 and 3<=n<=16 and all(t==int(t) and abs(t)<14000000 for t in v))
  pts=[]
  for x,y in zip(v[:n],v[n:]):
   x,y=int(x),int(y)
   if a&4:x=-x
   for _ in range(a&3):x,y=-y,x
   pts.append((x,y))
  for q in (rev[k] if a&4 else [k]):store[i,q].extend(pts)
 check(len(seen)==41 and p==len(dat))
def make(ids,out):
 store=collections.defaultdict(list)
 for key,typ,a,*L in ids:
  read(key,int(a),list(map(int,L)),store)
 with open(out+'.remain','wb')as f:
  for (i,k),P in sorted(store.items()):
   V=compress(P)
   x,y=zip(*V)
   f.write(struct.pack('<iiii%df'%(2*len(V)),i,k,len(V),i,*x,*y))
 print(out,'encloses',len(ids),'regions in',len(store),'polygons')
def rows():
 with open(D/'mainmap.csv')as f:T=list(csv.reader(f))
 with open(src/'remaining.csv')as f:R=[r['leaf'] for r in csv.DictReader(f)]
 check(len(T)==206 and [r[0]for r in T]==[k for k in R if k!='joint8005100_40020440_-1_01111011'])
 return T
if __name__=='__main__':
 T=rows()
 for s in sys.argv[1:]:
  if s.isdecimal():make([T[int(s)-(int(s)>21)]],'B'+s)
  else:make([r for r in T if s=='all' or s==r[1]],s)
