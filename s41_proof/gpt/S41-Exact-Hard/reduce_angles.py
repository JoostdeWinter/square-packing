"""Verify slope bounds from the core grid and the stored integer weights."""
import math, json, struct, sys
from pathlib import Path
from fractions import Fraction as Q
D=Path(__file__).resolve().parent
from coregrid import check as core
from endpoint import load,cuts,F,require
M=4000000
H=Q('6.92669309446881')/2
S=10**12
IDs=list(range(26,41))
PAIRS=F+[(34,39,1),(35,40,1),(26,29,2),(32,33,2),(34,35,2),(34,38,1),
         (36,38,3),(35,39,1),(36,39,3),(37,40,3)]
def verify_inputs():
 f=D/'united'/'E.remain'
 require(PAIRS==core.PAIRS and H==core.H and cuts==core.CUT,'common directed pairs, board and angle grid')
 core.main(f)
 return load(f)
def orientation(k):
 u=Q(cuts[k],4096);c=(1-u*u)/(1+u*u);s=2*u/(1+u*u)
 co=(4*c+3*s)/5;si=(4*s-3*c)/5
 require(co>0,'tilted sector')
 return si/co,1/co,(c+s)/2
def uv(x,y):return (4*x+3*y)/5,(-3*x+4*y)/5
def vector(x,y,t):
 X,Y=uv(x,y)
 return (X+t*Y,Y-t*X,-X-t*Y,-Y+t*X),(Y,-X,-Y,X)
def points(bins):
 for k,vertices in bins.items():
  ends=[orientation(j)for j in (k,k+1)]
  l,u=ends[0][0],ends[1][0]
  require(-1<l<u<1,'ordered slopes')
  err=(u-l)**2/16
  for t,s,w in ends:
   if not Q(-1,2)<=l<u<=Q(1,2):w=min(x[2]for x in ends)
   for X,Y in vertices:
    x,y=Q(X,M),Q(Y,M)
    A,T=vector(x,y,t)
    yield k,t,s/2-err,w,(x,y,-x,-y),A,T,(t-1)/(2*s),(t+1)/(2*s)
def unary(case):
 anchors={(26,3):(H-1,1-H),(26,0):(H-1,H-5),(36,0):(H-5,H-1),
          (30,0):(H-3,H-4)}
 W={(28,3):H,(40,2):H,(37,2):H,(27,1):H-4,(31,3):H-1}
 if case[0]=='A':anchors[38,0]=H-4,H-2
 else:W[38,0]=H-4
 for (i,k),(x,y) in anchors.items():
  a,b=vector(x,y,Q(0))
  yield ('C',i,k,a[k],b[k])
 for (i,k),v in W.items():yield ('W',i,k,v)
def one(row,p):
 k,t,h,w,X,A,T,b,u=p
 if row[0]=='C':
  _,i,d,r,s=row
  return A[d]+h-r-s*t
 _,i,d,v=row
 return X[d]+w-v
def filter_start(z,case):
 result={i:dict(v)for i,v in z.items()}
 
 for row in unary(case):
  i=row[1];r=result[i]
  for k in list(r):
   if min(one(row,p)for p in points({k:r[k]}))>0:del r[k]
 return result
def faces(samples,case):
 for i,j,k in PAIRS+[(29,31,2 if case[1]=='A' else 1)]:
  # Lower and upper transverse coordinates on the two facing edges.
  a,b=samples[i],samples[j]
  bi=max(p[6][k]+p[7] for p in a);bj=max(p[6][k]-p[8] for p in b)
  ui=min(p[6][k]+p[8] for p in a);uj=min(p[6][k]-p[7] for p in b)
  C=max(bi,bj);R=min(ui,uj)
  x=min(p[1] for p in a)-max(p[1] for p in b)
  y=max(p[1] for p in a)-min(p[1] for p in b)
  if x>=0:yield ('F',i,j,k,C,0),[]
  elif y<=0:yield ('F',i,j,k,R,0),[]
  elif C>R:
   m=(C*y-R*x)/(y-x)
   yield ('F',i,j,k,m,(R-m)*x),[]
  else:
   levels=sorted({p[1]for p in a+b})
   levels=[levels[0],levels[-1]]
   extra=[]
   for l,u in zip(levels,levels[1:]):
    choices=[('I',i,j,k,l,u,R-C)]
    if C>bi and Q(-1,4)<=levels[0] and levels[-1]<=Q(29,100):
     choices.append(('G',i,j,k,l,u,C-bi,C))
    extra.append(choices)
   yield ('F',i,j,k,C,0),extra
def contribution(row,i,p):
 _,t,h,w,X,A,T,b,u=p
 tag=row[0]
 if tag in ('C','W'):return one(row,p)
 _,a,j,k,*rest=row
 if tag=='F':
  s,c=rest
  return A[k]+h-s*t-c if i==a else -A[k]+h+s*t
 l,r,v=rest[:3]
 clip=max(0,min(t,r)-l)
 if tag=='I':return v*clip*(1 if i==j else -1)
 if tag=='G':
  q=r-l-clip
  return -v*q if i==a else min(v,rest[3]-(T[k]-u))*q
 raise ValueError('unknown row')
class System:
 def __init__(self,z,case,active=None):
  self.z=z;self.case=case
  self.p={i:list(points(z[i]))for i in IDs}
  self.rows=list(unary(case));self.groups=[]
  for row,extra in faces(self.p,case):
   b=len(self.rows);self.rows.append(row)
   for choices in extra:
    q=len(self.rows);self.rows.extend(choices)
    self.groups.append((b,list(range(q,len(self.rows)))))
  self.cols={i:[] for i in IDs}
  for j,row in enumerate(self.rows):
   if active is not None and j not in active:continue
   for i in (row[1:2] if row[0] in ('C','W') else row[1:3]):
    nums=[math.floor(S*contribution(row,i,p))for p in self.p[i]]
    if any(nums):self.cols[i].append((j,nums))
 def certify(self,i,sign,w):
  require(type(i)==int and type(sign)==int,'integer target')
  require(len(w)==len(self.rows) and all(type(m)==int and m>=0 for m in w),'weights')
  require((i==0 and sign==0) or (i in IDs and sign in (-1,1)),'target')
  for b,g in self.groups:
   require(sum(w[j]for j in g)<=w[b],'adjustments')
  lower=0
  for k in IDs:
   val=([math.floor(-sign*p[1]*S*S)for p in self.p[k]] if i==k else [0]*len(self.p[k]))
   for j,nums in self.cols[k]:
    m=w[j]
    if m:val=[v+m*n for v,n in zip(val,nums)]
   lower+=min(val)
  return -Q(lower,S*S)
 def model(self,phase):
  from scipy.sparse import coo_matrix
  import numpy as np
  labels=[];v=[];ii=[];jj=[]
  def add(i,j,x):
   if x:ii.append(i);jj.append(j);v.append(x)
  for i in IDs:
   q=len(labels)
   for j,nums in self.cols[i]:
    for k,n in enumerate(nums):
     if n:add(j,k+q,n/S)
   labels.extend([i]*len(self.p[i]))
  n=len(labels)
  eq=coo_matrix((np.ones(n),([i-26 for i in labels],np.arange(n))),
                 shape=(15,n+len(self.groups)+int(phase)))
  base=set(range(len(self.rows)))
  for k,(b,g) in enumerate(self.groups):
   add(b,n+k,1.)
   for j in g:
    base.discard(j);add(j,n+k,-1.)
  if phase:
   for b in base:add(b,n+len(self.groups),-1.)
  G=coo_matrix((v,(ii,jj)),shape=(len(self.rows),eq.shape[1])).tocsr()
  from scipy.optimize._highspy._core import _Highs, HighsLp, MatrixFormat
  from scipy.sparse import vstack
  self.lp=(G,eq,n)
  self.h=h=_Highs()
  h.setOptionValue("output_flag",False)
  h.setOptionValue("threads",1)
  h.setOptionValue("presolve","off")
  h.setOptionValue("simplex_strategy",4)
  h.setOptionValue("primal_feasibility_tolerance",1e-8)
  h.setOptionValue("dual_feasibility_tolerance",1e-9)
  h.setOptionValue("solver","simplex")
  lp=HighsLp()
  X=vstack([G,eq]).tocsc()
  m,k=X.shape
  lp.num_col_=k;lp.num_row_=m
  lp.col_cost_=np.zeros(k);lp.col_lower_=np.zeros(k);lp.col_upper_=np.full(k,np.inf)
  lp.row_lower_=np.r_[np.full(G.shape[0],-np.inf),np.ones(15)]
  lp.row_upper_=np.r_[np.zeros(G.shape[0]),np.ones(15)]
  lp.a_matrix_.format_=MatrixFormat.kColwise
  lp.a_matrix_.start_=X.indptr;lp.a_matrix_.index_=X.indices
  lp.a_matrix_.value_=X.data
  h.passModel(lp)
 def propose(self,i,sign):
  import numpy as np
  G,eq,n=self.lp
  c=np.zeros(G.shape[1])
  k=sum(len(self.p[j])for j in IDs if j<i)
  c[k:k+len(self.p[i])]=[-sign*float(p[1]) for p in self.p[i]]
  h=self.h
  h.changeColsCost(len(c),np.arange(len(c),dtype=np.int32),c)
  h.setOptionValue("simplex_iteration_limit",2500)
  h.run()
  if h.modelStatusToString(h.getModelStatus())!='Optimal':
   print('skipping',i,sign,flush=True)
   h.clearSolver()
   return [i,sign,[]]

  require(h.modelStatusToString(h.getModelStatus())=='Optimal',str(h.getModelStatus()))
  w=[max(0,int(round(-v*S)))for v in h.getSolution().row_dual[:len(self.rows)]]

  for b,g in self.groups:w[b]=max(w[b],sum(w[j]for j in g))
  return [i,sign,[[j,m] for j,m in enumerate(w) if m]]
 def check(self,terms):
  keep={i:dict(v)for i,v in self.z.items()}
  for i,sign,items in terms:
   w=[0]*len(self.rows)
   for j,m in items:
    require(type(j)==int and 0<=j<len(w) and w[j]==0 and type(m)==int and m>0,'sparse term')
    w[j]=m
   limit=self.certify(i,sign,w)
   if not i:
    require(limit<0,'no contradiction')
    print(self.case,'strict margin',float(-limit))
    return None
   for k in list(keep[i]):
    if min(sign*orientation(b)[0]for b in (k,k+1))>limit:del keep[i][k]
  return keep
def filtered(z,case,make):
 raw=(D/'united'/'E.remain').read_bytes();p=0;out=bytearray()
 while p<len(raw):
  i,k,n,l=struct.unpack_from('<iiii',raw,p)
  q=p+16+8*n
  if i<26 or k in z[i]:out.extend(raw[p:q])
  p=q
 path=D/('p'+case+'1.remain')
 if make:path.write_bytes(out)
 require(path.read_bytes()==out,'wrong retained polygons')

def run(original,case,make=False):
 z=filter_start(original,case)
 name='angular'
 f=D/(name+'-'+case+'.json')
 data=[] if make else json.loads(f.read_text())
 for j in range(3 if make else len(data)):
  require(z and all(z.values()),'no bins')
  sys1=System(z,case,None if make else {k for i,s,L in data[j] for k,v in L})
  if make:
   sys1.model(False)
   terms=[sys1.propose(i,s)for i in IDs for s in (-1,1)]
   data.append(terms)
  z=sys1.check(data[j])
  require(z and all(z.values()),'expected domains')
  print(name,case,j+1,'bounds',len(data[j]),'tilted bins',sum(map(len,z.values())),flush=True)
 if make:f.write_text(json.dumps(data))
 filtered(z,case,make)
if __name__=='__main__':
 z=verify_inputs()
 for case in ('AA','AB'):run(z,case,'--make' in sys.argv)
