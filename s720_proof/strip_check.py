"""Alternative exact check of the downstream table, by allocating tiles over strips.
No imports from the main calculation or checker. This is separate from coverage.
"""
from fractions import Fraction
from pathlib import Path
import math
if not __debug__:raise SystemExit('Run without -O')
root=Path(__file__).resolve().parent
a=(root/'side27.txt').read_text(encoding='ascii').splitlines()
k,q,d=map(int,a[0].split()[1:])
assert a[0].split()[0]=='FINITE' and (k,q,d)==(27,24,2**32)
raw=[list(map(int,r.split())) for r in a[1:]]
assert len(raw)==337 and all(len(r)==324 for r in raw)
inv=lambda x:min(x,647-x)
area=sum(raw[inv(i)][inv(j)]for i in range(648)for j in range(648))
K=[[]]
for i in range(1,27):
 row=[raw[323+min(i,27-i)][inv(j)] for j in range(648)]
 K.append(row)
m=Fraction(area+48*sum(map(sum,K)),576*d)
print('mass',m)
assert m==Fraction(445301986169899,618475290624)
def capacity(row):
 # m separated starts j_l, set u_l=j_l-24*l; u is nondecreasing. Maximize over all slack.
 weights=[sum(row[i:i+24]) for i in range(625)]
 res=[0];prev=[0]*625
 for m in range(1,28):
  nxt=[]
  r=0
  for s in range(649-24*m):
   r=max(r,prev[s]+weights[24*(m-1)+s])
   nxt.append(r)
  prev=nxt
  res.append(nxt[-1])
 return res
B=[capacity(row)for row in K[1:]]
assert B==B[::-1]
# Given exactly c_i tiles in one strip, the largest possible flow there is
# the smaller of the two capacity values at its boundaries. Allocate tiles
# to maximize the minimum flow, independently of any cut breakpoint search.
C=[B[0]]+[[min(x,y) for x,y in zip(l,r)] for l,r in zip(B,B[1:])]+[B[-1]]
p=[10**25]
for c in C:
 w=[0]*(len(p)+27)
 for i,b in enumerate(p):
  for j,d0 in enumerate(c):
   w[i+j]=max(w[i+j],min(b,d0))
 p=w
assert len(p)==730 and p==sorted(p)
answers=[]
for count in range(720,730):
 T=math.ceil((count-m)*24*d)
 least=next(i for i,v in enumerate(p) if 2*v>=T)
 both=2000
 for i in range(730):
  if i>both:break
  j=next((a for a,v in enumerate(p) if v+p[i]>=T),3000)
  both=min(both,i+j)
 d0=count-719
 gmin=min(27*d0-u*(d0-u) for u in range(d0+1))
 grid=max(0,both-count,d0-1 if p[-1]<T else 0)
 answers.append([count,gmin,least,both,max(gmin,least),grid])
 print(answers[-1])
rows=[list(map(int,s.strip('|').split('|'))) for s in (root/'CHAINS.md').read_text(encoding='utf-8').splitlines() if s.startswith('| 72')]
assert rows==answers
print('MATCH all 60 table entries')
