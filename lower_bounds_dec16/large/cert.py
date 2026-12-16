"""Exact periodic tensor witnesses. Needs the pinned de Winter replay modules."""
from fractions import Fraction as Q
import hashlib,sys,os,json,math,subprocess,tempfile,time,concurrent.futures as cf
from pathlib import Path
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(Path(os.environ.get('DW1246_ROOT',ROOT.parent/'ref')).resolve()))
import gridverify, replay, geometry as geo
if not __debug__:raise SystemExit('Run without -O')
PAD=Q(1414214,10**6)
assert PAD**2>2
class Witness:
 def __init__(self,path):
  self.path=path=Path(path);self.sha=hashlib.sha256(path.read_bytes()).hexdigest()
  h,z,c=path.read_text().splitlines();self.n,V,N,S,D=map(int,h.split())
  self.V=V;self.N=N;self.S=S;self.D=D
  self.L=L=Q(V,S);self.k0=k0=V//S;self.alpha=L-k0
  self.m=m=(k0-3)//2;assert k0==2*m+3 and 1<=m<=7 and 0<self.alpha<1
  self.Z=Z=list(map(int,z.split()));c=list(map(int,c.split()))
  _,_,self.mass0,_=gridverify.load(path,mass_only=True)
  def pos(i):return min(i,N-1-i)
  def pair(i,j):
   i,j=sorted((pos(i),pos(j)));return c[j*(j+1)//2+i]
  self.a=a=[[pair(i,j) for j in range(N)] for i in range(N)]
  self.start=b=Z.index(m*S);self.step=r=Z.index((m+1)*S)-b
  assert r>0 and Z[N-b]-Z[b]>=3*S
  # The restriction to the central interval repeats with period one in
  # *each* coordinate, also in rows that meet the boundary band.
  for i in range(b,N-b-r+1):
   assert Z[i+r]==Z[i]+S
   if i<N-b-r:assert a[i+r]==a[i]
  self.w=[v-u for u,v in zip(Z,Z[1:])]
  self.trim=False;self.uniform=None
  t={a[i][j] for i in range(b,b+r) for j in range(b,b+r)}
  if len(t)==1 and min(t)>=D:
   self.uniform=Q(min(t),D);self.trim=True
  self.p0=self.integral(0);assert self.p0==self.mass0
  self.c2=(self.integral(2)+self.p0)/2-self.integral(1)
  self.c1=self.integral(1)-self.c2-self.p0
  if self.trim:assert self.c2==self.uniform
 def integral(self,extra):
  b=self.start;r=self.step;u=list(self.w)
  for i in range(b,b+r):u[i]*=1+extra
  return Q(sum(x*sum(y*v for y,v in zip(u,row)) for x,row in zip(u,self.a)),self.D*self.S**2)
 def mass(self,k):
  assert k>=self.k0;h=k-self.k0
  out=self.p0+h*(self.c1+h*self.c2)
  if self.trim:
   core=k+self.alpha-2*(self.m+PAD)
   assert core>0
   out-=core**2*(self.uniform-1)
  return out
 def rows(self):
  # Truncate away unused cells beyond the quadrant and a 3/4 buffer.
  # Coalesce equal densities. Every consumed cell is marked zero once.
  Z,S,D=self.Z,self.S,self.D
  q=sum(4*z<=2*self.V+3*S for z in Z[:-1]);c=[row[:q] for row in self.a[:q]]
  out=[];whole=0
  for i in range(q):
   for j in range(q):
    v=c[i][j]
    if v==0:continue
    def allowed(t,u):return (Z[t]-Z[i])*(Z[u]-Z[j])*v<4*D*S*S
    h=i+1;k=j+1
    while k<q and c[i][k]==v and allowed(h,k+1):k+=1
    while h<q and all(x==v for x in c[h][j:k]) and allowed(h+1,k):h+=1
    assert allowed(h,k)
    for u in range(i,h):
     for t in range(j,k):assert c[u][t]==v;c[u][t]=0
    mass=v*(Z[h]-Z[i])*(Z[k]-Z[j]);whole+=mass
    out.append(((Q(Z[i],S),Q(Z[j],S),Q(Z[h],S),Q(Z[k],S)),Q(mass,D*S*S)))
  assert whole==sum(self.w[i]*sum(self.w[j]*self.a[i][j] for j in range(q)) for i in range(q))
  return out

def prove(path,binary,workers=1,hints=None,verbose=False,cap=30000000,selected=None,unmerged=False):
 w=Witness(path);hi=math.ceil(geo.G*w.L/2)
 def box(low,p,q):return math.floor(low),math.floor(low),hi,hi
 rows=w.rows() if not unmerged else gridverify.load(path)[3]
 js=[0,1,83,10,26,52,75]+[i for i in range(84) if i not in (0,1,83,10,26,52,75)]
 if selected is not None:js=list(selected)
 assert (2*83+1+400)**2>=2*400**2 and workers>=1
 with tempfile.TemporaryDirectory() as work:
  work=Path(work);grid=work/'grid';geo.write_grid(grid,rows)
  def run(j):
   for d in range((hints or {}).get(j,4),9):
    assert 1<=d<=8
    filename=work/str(j)
    geo.angle_tree(j,d,box,filename)
    r=subprocess.run([binary,grid,filename,str(cap)],capture_output=True,text=True)
    words=r.stdout.split()
    if verbose:print(j,d,r.stdout.strip(),r.stderr.strip(),flush=True)
    if r.returncode==0 and len(words)==7 and words[0]=='PASS':
     nodes,leaves,clips,depth,least,splits=map(int,words[1:]);assert nodes>=leaves>0 and least>=geo.M
     return [j,d,nodes,leaves,least]
    if r.returncode!=1 or not words or words[0]!='UNDECIDED' or d==8 or int(words[1])>=cap:raise RuntimeError((j,d,r.stdout,r.stderr))
   raise RuntimeError(j)
  if workers==1:bins=[run(j) for j in js]
  else:
   with cf.ThreadPoolExecutor(workers) as p:bins=list(p.map(run,js))
  bins.sort()
  if selected is None:assert [x[0] for x in bins]==list(range(84))
  return dict(sha256=w.sha,k0=w.k0,alpha=str(w.alpha),mass0=str(w.mass0),c1=str(w.c1),c2=str(w.c2),trim=w.trim,bins=bins)
def save(path,data):
 path=Path(path);tmp=path.with_suffix('.tmp')
 tmp.write_text(json.dumps(data,indent=1)+'\n');tmp.replace(path)
if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser()
 p.add_argument('paths',nargs='+',type=Path);p.add_argument('--workers',type=int,default=1);p.add_argument('--audit',action='store_true')
 p.add_argument('--unmerged',action='store_true');p.add_argument('--sanitize',action='store_true')
 args=p.parse_args()
 with tempfile.TemporaryDirectory() as tmp:
  if not args.audit:binary=replay.build(Path(tmp),sanitize=args.sanitize)
  for path in args.paths:
   w=Witness(path);data=json.loads(path.with_suffix('.json').read_text())
   assert data['sha256']==w.sha and w.mass0==Q(data['mass0']) and Q(data['c1'])==w.c1 and Q(data['c2'])==w.c2 and data['trim']==w.trim
   assert [j for j,*_ in data['bins']]==list(range(84))
   for j,d,num,lv,t in data['bins']:assert 1<=d<=8 and num>=lv>0 and t>=geo.M
   if not args.audit:
    got=prove(path,binary,args.workers,hints={j:d for j,d,*_ in data['bins']},unmerged=args.unmerged)
    print('PASS geometry',path,sum(x[2] for x in got['bins']),min(x[4] for x in got['bins']),flush=True)
   else:print('PASS arithmetic and receipt only',path,flush=True)
