"""Rebuild the staircase, change the end contacts and enforce central symmetry."""
from pathlib import Path
import os,sys,hashlib,json,io
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
import exact,engine,numerical
from numerical import turn,qp_step,read,write

def digest(a,L):
    stream=io.StringIO()
    print(L,file=stream)
    for row in a: print(*row,file=stream)
    return hashlib.sha256(stream.getvalue().encode('ascii')).hexdigest()

def checked(a,L,tag,expected):
    h=digest(a,L)
    print(tag,L,h,flush=True)
    if h!=expected:raise RuntimeError('changed numerical trajectory at '+tag)
    return a,L

def expand(a):
    return np.vstack([a+[3.,0.,0.],[[x+.5,y+.5,0.]for x in range(3)for y in range(30)]])

def settle(a,H,R,reg,count):
    y=np.array(a,float);H=float(H)
    for k in range(count):
        x,_,_=qp_step(y,H,R,reg=reg,ax=False,swap=0)
        y+=x[:-1].reshape(-1,3);H+=x[-1]
        g=engine.geom(y,H)[0].min()
        md=max(abs(x))
        if k and np.linalg.norm(x[2::3])>1.e-9:
            m=float(old[2::3]@x[2::3])/(np.linalg.norm(old[2::3])*np.linalg.norm(x[2::3])+1.e-27)
            if m<-.32:reg=min(.44,reg*(2.03 if m<-.8 else 1.26));R*=.7
            if m>.85 and md<R*.8:reg=max(.00008,reg*.72)
        old=x
        R=max(5e-9,min(.01,R*1.1,1.35*md),abs(g)*4.)
    y[abs(y[:,2])<1.e-11,2]=0
    return engine.correct(np.array(y,np.longdouble),np.longdouble(H),max(abs(g)*16,2.e-10),{})

import scipy.sparse as sp, clarabel as cl
class Reduced:
 def __init__(self,a,H):
  self.H=H;self.n=n=len(a);self.a=a
  w=a[:,:2]-.5;lo=abs(w-np.rint(w))<2.e-10;hi=abs(w-H-np.rint(w-H))<2.e-10
  rot=abs(a[:,2])>1.e-9
  ids=np.flatnonzero(np.c_[~(hi|lo)|rot[:,None],rot].ravel());m=len(ids)
  turn=np.flatnonzero(np.c_[hi&~rot[:,None],np.zeros(n,bool)].ravel())
  self.T=sp.csc_matrix((np.ones(len(ids)+len(turn)+1),(np.r_[ids,turn,3*n],np.r_[np.arange(m),np.full(len(turn)+1,m)])),shape=(3*n+1,m+1))
  self.I=sp.eye(m+1,format='csc');self.obj=np.zeros(m+1);self.obj[-1]=1.
  self.s=s=cl.DefaultSettings();s.max_iter=53;s.max_threads=1;s.verbose=False;s.tol_feas=s.tol_gap_abs=s.tol_gap_rel=6.e-10
  self.bounds=np.ones(2*(m+1))
 def data(self,a,L,R):
  f,c,j=engine.geom(a,L)
  ids=f<4.3*R+1.e-11
  A=sp.csr_matrix((j[ids].ravel(),(np.repeat(np.arange(sum(ids)),6),c[ids].ravel())),shape=(sum(ids),3*self.n+1))@self.T
  A.eliminate_zeros();k=A.indptr[1:]>A.indptr[:-1];cc=c[ids][k]
  return A[k],f[ids][k]/R,cc[:,0]//3,cc[:,3]//3
 def solve(self,a,H,R,reg=.02,drop=-1,raw=None):
  A,g,left,right=self.data(a,H,R)if raw is None else raw
  if drop>=0:
   ix=(left!=drop)&(right!=drop)
   A=A[ix];g=g[ix]
  M=sp.vstack((A,self.I,-self.I),format='csc')
  sol=cl.DefaultSolver(self.I*(reg*R),self.obj,M,np.r_[g,self.bounds],[cl.NonnegativeConeT(M.shape[0])],self.s).solve()
  if sol.status not in (cl.SolverStatus.Solved,cl.SolverStatus.AlmostSolved,cl.SolverStatus.InsufficientProgress):return
  x=R*(self.T@sol.x)
  return a+x[:-1].reshape(-1,3),H+x[-1],float(np.max(abs(x)))
 def relax(self,a,H,r=.002,tol=1.e-9,reg=.037,verbose=False):
  for j in range(17):
   q=self.solve(a,H,r,reg=reg)
   if not q:return
   b,V,d=q
   g=engine.geom(b,V)[0].min()
   if verbose:print('step',j,r,V-self.H,g,d)
   if j>=3 and V-self.H>2.e-8 and V-H>-.05*(V-self.H):return
   if j>=2 and abs(V-H)<5.e-12 and g>-1.e-11:break
   if j>=5 and V>=self.H-1.e-11 and abs(V-H)<1.e-10 and g>-1.e-9:return
   if j>=4:reg=max(.034,reg)
   r=max(2.e-8,min(.12,1.1*r,d*1.25),-g*5)
   if j>=11:r*=.54
   a,H=b,V
  if V<=self.H-tol and g>-1e-6:return b,V,g
def correction(b,H):
    g = engine.geom(b,H)[0].min()
    R = max(2e-7,20*abs(g))
    b[abs(b[:,2])<1.e-11,2] = 0
    return engine.correct(np.array(b,np.longdouble),np.longdouble(H),R,{})


PIVOTS = [(['a', 607, 620, 2, 0.0014610349476624762, 0.0014610349476624762, 0.014033539494874112, 8.226463521113982e-06], [0.25, 0.0004, True, True]), (['a', 578, 593, 2, 0.002023127655094603, 0.002023127655094603, 0.02483086465427655, 1.8233344839057503e-05], [0.25, 0.0004, True, True]), (['a', 81, 689, 1, 0.0011735037922941949, 0.0011735037922941949, 0.01578985847258503, 1.1638765020968431e-05], [0.45, 9e-05, True, False])]

def close(b,H,g):
    q=turn(b,H,max(3.e-7,abs(g)*11),.012,0,False,16,False)
    if q is None:q=b,H
    return correction(*q)
def rect_geom(a, L, mode=0, override=None):
    n = len(a)
    i, j = cKDTree(np.array(a[:, :2], float)).query_pairs(1.75, output_type="ndarray").T
    t = a[:, 2]
    c = np.cos(t)
    s = np.sin(t)
    dx = a[j, 0] - a[i, 0]
    dy = a[j, 1] - a[i, 1]
    ux = np.stack((c[i], -s[i], c[j], -s[j]))
    uy = np.stack((s[i], c[i], s[j], c[j]))
    proj = dx * ux + dy * uy
    k = np.argmax(abs(proj) + mode * np.random.rand(*proj.shape), axis=0)
    z = np.arange(len(i))
    if override:
        for (p, q), ac in override.items():
            k[(i == p) & (j == q)] = ac
    x = ux[k, z] * np.sign(proj[k, z])
    y = uy[k, z] * np.sign(proj[k, z])
    # A directed axis belongs to i or j. h = .5 + .5(|cos| + |sin|)
    q = t[j] - t[i]
    C = np.cos(q)
    S = np.sin(q)
    fs = []
    Cs = []
    Js = []

    def add(f, cols, vals):
        fs.append(f)
        Cs.append(np.stack(np.broadcast_arrays(*cols), axis=1))
        Js.append(np.stack(np.broadcast_arrays(*vals), axis=1))

    k0 = k.copy()
    for sig in [1, -1]:
        k = k0.copy()
        r = -dx * y + dy * x
        if sig == -1:
            r = r0
        else:
            r0 = r
        rel = np.where(S < 0, -1, 1) * sig
        swap = (abs(S) < 1e-8) & (
            ((rel * r > 0) & (k < 2)) | ((rel * r < 0) & (k >= 2))
        )
        k[swap] = (k[swap] + 2) % 4
        x = ux[k, z] * np.sign(proj[k, z])
        y = uy[k, z] * np.sign(proj[k, z])
        mask = (sig == 1) | (np.minimum(abs(S), abs(C)) < 0.32)
        cs = np.where(abs(C) >= abs(S), np.sign(C), np.sign(C) * sig)
        ss = np.where(abs(S) > abs(C), np.sign(S), np.sign(S) * sig)
        ss[S == 0] = sig
        cs[C == 0] = sig
        gap = dx * x + dy * y - (1 + cs * C + ss * S) * 0.5
        gq = (-cs * S + ss * C) * 0.5
        grot = -dx * y + dy * x
        add(
            gap,
            [3 * i, 3 * i + 1, 3 * i + 2, 3 * j, 3 * j + 1, 3 * j + 2],
            [x, y, -gq - grot * (k < 2), -x, -y, gq - grot * (k >= 2)],
        )
    i = np.arange(n)
    for sg in (1, -1):
        H = 0.5 * (c + s * sg)
        D = 0.5 * (-s + c * sg)
        for d in [0, 1]:
            for k in (0, 1):
                r = 2 * k - 1
                add(
                    k * L - r * a[:, d] - H,
                    [3 * i + d, 3 * i + 2, 3 * n, 3 * n, 3 * n, 3 * n],
                    [r, D, -k, 0, 0, 0],
                )
    return np.concatenate(fs), np.vstack(Cs), np.vstack(Js)



def geom(a,L,p,q,mode=0,override=None):
    f,c,j=rect_geom(a,q+L,mode=mode,override=override)
    xmax=(c[:,3]==3*len(a))&(c[:,0]%3==0)&(j[:,0]>0)
    f[xmax]+=p-q
    return f,c,j

def invert(a,p,q,d):
 r=a.copy();r[:,:2]=[p+d,q+d]-a[:,:2]
 return np.vstack([a,r])
import clarabel as cl
import scipy.sparse as sp
def clsolve(C,obj,rhs,R,pen):
 A=C.shape[1]
 I=sp.eye(A,format='csc')
 M=sp.vstack([C,I,-I],format='csc')
 y=np.r_[rhs,np.ones(2*A)]
 t=cl.DefaultSettings();t.verbose=False;t.max_threads=1;t.max_iter=45
 t.tol_feas=1.e-10;t.tol_gap_abs=1.e-10;t.tol_gap_rel=1.e-10
 s=cl.DefaultSolver(I*float(max(.000006,pen)*R),obj,M,y,[cl.NonnegativeConeT(len(y))],t)
 z=s.solve()
 if z.status not in (cl.SolverStatus.Solved,cl.SolverStatus.AlmostSolved,cl.SolverStatus.InsufficientProgress):return None
 clsolve.dual=np.asarray(z.z[:len(rhs)])
 return np.array(z.x)
class Mod:
 def __init__(self,a,p,q,d,mode=0):
  self.p=p;self.q=q;self.n=n=len(a);self.a=a.copy();self.h=d
  i=np.arange(3*n).reshape(-1,3)
  if mode&1:i[abs(a[:,2])<1.e-12,2]=-1
  if mode&2:
   ids=np.where(abs(a[:,2])>=1.e-12)[0]
   _,ix=np.unique(np.round(a[ids,2],9),return_inverse=True)
   i[ids,2]=3*n+ix
  mask=i>=0
  m,ix=np.unique(i[mask],return_inverse=True);M=len(m);self.M=M
  j=np.full(i.shape,M,int);j[mask]=ix
  self.keys=np.r_[j.ravel(),j.ravel(),M]
  self.scale=np.r_[mask.astype(float).ravel(),(mask*[-1.,-1.,1.]).ravel(),1.]
  self.shift=np.r_[np.zeros(3*n),np.tile([1.,1.,0.],n),0.]
 def full(self):return invert(self.a,self.p,self.q,self.h)
 def solve(self,R=.02,pen=0.,maxit=9,verbose=0,early=1.,epsilon=1e-14,jitter=0.,force=None):
  n=self.n;M=self.M;A=M+1
  for it in range(maxit):
   f,c,j=geom(self.full(),self.h,self.p,self.q,mode=jitter if not it else 0.,override=force if not it else None)
   ids=(c[:,0]<3*n)&(f<4*R)
   f,c,j=f[ids],c[ids],np.asarray(j[ids],float)
   m=len(f);I=np.repeat(np.arange(m),6);J=c.ravel();V=j.ravel()
   col=self.keys[J];val=self.scale[J]*V
   B=(j*self.shift[c]).sum(axis=1)
   C=coo_matrix((np.r_[val,B],(np.r_[I,np.arange(m)],np.r_[col,np.full(m,M)])),shape=(m,A)).tocsr();C.eliminate_zeros()
   obj=np.zeros(A);obj[-1]=1.
   z=clsolve(C,obj,np.array(f/R,float),R,pen)
   if z is None:
    R*=1.45
    if R>.275:break
    continue
   self.dual=(c,clsolve.dual)
   self.a+=(R*z[self.keys[:3*n]]*self.scale[:3*n]).reshape(-1,3);self.h+=R*z[-1]
   g=geom(self.full(),self.h,self.p,self.q)[0].min()
   if verbose:print(it,float(self.h),float(g),'R',float(R),'g',float(z[-1]),flush=True)
   if self.h>early or g>-epsilon and abs(z[-1])<.97:break
   R=max(R*min(.35,max(.0005,2*abs(z[-1]))),min(.105,abs(g)*7.),epsilon/3)
  b=self.full()
  return b,self.h,geom(b,self.h,self.p,self.q)[0].min()

def symmetric(a,L):
    a=a[:406].copy();a[:,0]-=3;L-=30
    u=Mod(a,27,30,L,mode=0)
    old=None;pen=.0001;r=.00007
    for step in range(109):
        pre=u.a.copy()
        _,L,g=u.solve(R=r,maxit=1,pen=pen)
        dx=u.a-pre;d=dx[:,2];mag=np.max(abs(dx))
        z=0. if old is None else (d@old)/max(np.linalg.norm(d)*np.linalg.norm(old),1.e-27)
        if z<-.32:pen=min(.4,pen*(1.81 if z<-.75 else 1.33));r*=.77
        if z>.68:pen=max(.00000075,pen*.61)
        old=d
        r=max(2.e-8,min(.003,r*1.18,mag*1.25),-7*g)
    t=Mod(u.a,27,30,L,mode=0)
    y,h,v=t.solve(R=max(7.e-8,-g*10),pen=.035,maxit=14,epsilon=4.e-16)
    return y,h

def from_rectangle(src):
    a,L=read(src)
    checked(a,L,'Initial rectangle','aae26b9bf29823fb9440131a2b8cba1d6d0754b638a35fe89246ec93fa990c2c')
    a,L=expand(a),L+30
    a,L=checked(*settle(a,L,.00083,.022,43),'Pass A','f195400137f2a98efb950361bbe5b4fc2c4b6f6c655e35bfdb9d461041c8ed0e')
    a,L=checked(*settle(a,L,.000041,.00015,29),'Pass B','cd6c97a59215dcb087df412ce58158ff5c2f740a102837743ec6d3aab92a73dd')
    return checked(*settle(a,L,.00012,.000004,19),'Pass C','1f766e628b728103b8fc90b5b49857b4129280921e1ae77d2edb7f03911e4ffc')

def change(a,L):
    # Replay two local branches. The selected moves were obtained by
    # clipping the feasible polygons for single centres at fixed angles.
    a=np.array(a,float);L=float(L)
    red=Reduced(a,L)
    b,H,_=red.solve(a,L,.0011,reg=.001,drop=88)
    b[88]=[23.86796788210299,5.6509300333133,.3293033842495659]
    m=Reduced(b,H);m.H=L
    u=close(*m.relax(b,H,.0011*1.1,tol=2.e-12,reg=.003))
    checked(*u,'Contact A','557cde3970f412c2054dc618b0c900a32f9d423d73320a3741c7ec85f2861214')
    c=a.copy();c[88]=[23.867438409420586,5.651510670173441,.36884264858752863]
    m=Reduced(c,L)
    b,H,_=m.solve(c,L,.000065,reg=.00055)
    c,V=checked(*close(*m.relax(b,H,.00025,tol=2.e-11,reg=.0005)),'Contact B','40f886077eb7538548d52a39b0f3cdaf6d8970c912b012d0dbd52266c12cf5b2')
    c=np.array(c,float);V=float(V)
    c[811]=[13.41751703094196,28.52975462420379,.3797709789841677]
    c[801]=[14.424009109806406,27.8096045413263,.3806517902962252]
    m=Reduced(c,V)
    b,H,_=m.solve(c,V,.00022,reg=.00055)
    v=close(*m.relax(b,H,.00044,tol=2.e-11,reg=.0005))
    checked(*v,'Contact C','b52ecb0652f6ace41ecb3132af8ae96bf4241bafd5eb6239ca1f0bb80dbf5761')
    return join(a,L,u[0],v[0])

def join(a,L,U,V):
    # Keep changed rows from the first half of one branch and the
    # reflected second half of the other. Restore central symmetry.
    y=a.copy()
    for k,M in [(0,U),(406,V)]:
        b=np.array(M[k:k+406],float)
        ids=np.where(np.linalg.norm(b-a[k:k+406],axis=1)>.001)[0]
        z=b[ids].copy()
        if k:z[:,:2]=[3+L,L]-z[:,:2]
        y[ids]=z
    y[406:812,:2]=[3+L,L]-y[:406,:2]
    y[406:812,2]=y[:406,2]
    return checked(*close(*Reduced(y,L).relax(y,L,.004,tol=3.e-11,reg=.0029)),'Both ends','c68ef85b1e585807514942bdaced1394d661bf5b18bfd53da7b32ed62ec584f3')

def certify(a,L,path):
    checked(a,L,'Final rectangle','ac546fe93f3ed42255273a0015d6c3fac9b7f6c83bd28c8c393459632ec16b9b')
    n,h,d,r=engine.pack(expand(a))
    exact.check(n,h,d,r)
    s=(f"{n} {h} {d}\n"+''.join(f"{x} {y} {t}\n"for x,y,t in r)).encode('ascii')
    digest=hashlib.sha256(s).hexdigest()
    if digest!='8af059b94cde1055634334688854ca6e6f9fc20af7715ece7c2608b8892d7731':raise RuntimeError(digest)
    path.write_bytes(s)
    print('PASS',digest,flush=True)

def main(src,dest):
    a,L=from_rectangle(src)
    a,L=change(a,L)
    certify(*symmetric(a,L),dest)
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
