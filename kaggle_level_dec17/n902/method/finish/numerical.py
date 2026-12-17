"""Numerical branch decisions for n = 902. The independent integer test is authoritative."""
from __future__ import annotations
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ[key]="1"
import warnings
warnings.filterwarnings("ignore")
from dataclasses import dataclass
from functools import lru_cache
import numpy as np
from scipy.spatial import cKDTree
import scipy.sparse as sp
import clarabel as cl
import engine
T={902:30.514078774062906}
def read(p):
    return np.loadtxt(p, skiprows=1, dtype=np.longdouble), np.longdouble(
        open(p).readline().strip()
    )

def write(p, a, L):
    with open(p, "w") as f:
        print(L, file=f)
        for q in a:
            print(*q, file=f)
def gen(a,L,R=3e-7,sup=1e-10):
 f,c,j=engine.geom(a,L)
 m=f<5*R
 b,H,r,o=engine.solve(a,L,R,0,freeze=True)
 h=-o.ineqlin.marginals
 idx=np.flatnonzero(m)[h>sup];h=h[h>sup]
 return sorted([(float(x),q) for x,q in zip(h,idx)]),f,c,j
def pressure(a,L):
 n=len(a)
 active,f,c,j=gen(a,L)
 w={}
 for h,q in active:
  i,k=int(c[q,0]//3),int(c[q,3]//3)
  if k==n:k=-1-(c[q,0]%3*2+int(j[q,0]>0))
  w[i,k]=w.get((i,k),0)+h
 return w

class Patch:

    def __init__(self, a, L, w, moved, top=1.94):
        self.a = a.copy()
        self.L = L
        self.w = w
        self.n = n = len(a)
        self.idx = idx = np.array(sorted(set(moved)), int)
        self.where = u = np.full(n, -1, dtype=int)
        u[idx] = np.arange(len(idx))
        e = cKDTree(a[:, :2]).query_pairs(top, output_type='ndarray')
        e = e[(u[e[:, 0]] >= 0) | (u[e[:, 1]] >= 0)]
        i, k = self.i, self.k = e.T
        self.dx = np.array([(int(p), int(q)) for p, q in e])
        self.pairmap = {tuple(pair): j for j, pair in enumerate(e)}
        walls = []
        for p in idx:
            for q in range(4):
                if (L - a[p, q // 2] if q % 2 else a[p, q // 2]) < 1.17:
                    walls.append((p, -1 - q))
        self.walls = walls
        wt = np.array([w.get(tuple(pair), 0) for pair in [*e, *walls]])
        self.wt = wt
        self.keep = keep = np.flatnonzero(wt > 1e-10)
        self.N = len(idx) * 3
        self.obj = np.r_[np.zeros(self.N), -wt[keep] * 10000.0]
        self.aux = np.full(len(wt), -1, dtype=int)
        self.aux[keep] = np.arange(len(keep)) + self.N
        self.lo = np.r_[-np.ones(self.N), np.zeros(len(keep))]
        self.hi = np.r_[np.ones(self.N), np.full(len(keep), 1e+16)]
        self.lo[3 * np.flatnonzero(abs(a[idx, 2]) < 1e-11) + 2] = 0
        self.hi[3 * np.flatnonzero(abs(a[idx, 2]) < 1e-11) + 2] = 0

    def geom(self, a, op={}, signed=False):
        i, k = (self.i, self.k)
        t = a[:, 2]
        c = np.cos(t)
        s = np.sin(t)
        dx, dy = (a[k, :2] - a[i, :2]).T
        ux = np.array([c[i], -s[i], c[k], -s[k]])
        uy = np.array([s[i], c[i], s[k], c[k]])
        p = ux * dx + uy * dy
        idx = np.arange(len(i))
        best = np.argmax(abs(p), axis=0)
        lock = np.zeros(len(i), bool)
        for key, face in op.items():
            r = self.pairmap[key]
            best[r] = face
            lock[r] = True
        q = t[k] - t[i]
        C = np.cos(q)
        S = np.sin(q)
        rr = (-dx * uy[best, idx] + dy * ux[best, idx]) * np.sign(p[best, idx])
        G = []
        J = []
        for sig in (1, -1):
            axis = best.copy()
            sign = np.where(S < 0, -1, 1) * sig
            swap = (abs(S) < (0.08 if signed else 1e-09)) & ~lock & ((sign * rr > 0) & (best < 2) | (sign * rr < 0) & (best >= 2))
            axis[swap] = (axis[swap] + 2) % 4
            f = p[axis, idx]
            x = ux[axis, idx] * np.sign(f)
            y = uy[axis, idx] * np.sign(f)
            cs = np.where(abs(C) >= abs(S), np.sign(C), np.sign(C) * sig)
            ss = np.where(abs(S) > abs(C), np.sign(S), np.sign(S) * sig)
            ss[S == 0] = sig
            cs[C == 0] = sig
            g = abs(f) - 0.5 * (1 + cs * C + ss * S)
            dq = (-cs * S + ss * C) * 0.5
            r = -dx * y + dy * x
            J.append(np.array([x, y, -dq - r * (axis < 2), -x, -y, dq - r * (axis >= 2)]).T)
            G.append(g)
        col = np.hstack([3 * self.where[i, None] + np.arange(3)[None, :], 3 * self.where[k, None] + np.arange(3)[None, :]])
        if self.walls:
            B = np.zeros((len(self.walls), 6), int) - 1
            wg = np.zeros((2, len(self.walls)), np.longdouble)
            wj = np.zeros((2, len(self.walls), 6), np.longdouble)
            for r, (v, h) in enumerate(self.walls):
                d = -1 - h
                B[r, 0] = self.where[v] * 3 + d // 2
                B[r, 1] = self.where[v] * 3 + 2
                for z, b in enumerate((1, -1)):
                    wg[z, r] = (self.L - a[v, d // 2] if d % 2 else a[v, d // 2]) - 0.5 * (c[v] + b * s[v])
                    wj[z, r, 0] = 1 if d % 2 else -1
                    wj[z, r, 1] = 0.5 * (b * c[v] - s[v])
            G = np.hstack([np.array(G), wg])
            J = np.concatenate([np.array(J), wj], axis=1)
            col = np.vstack([col, B])
        return (np.array(G), np.array(J), col)

    def score(self, a):
        g = self.geom(a)[0].min(axis=0)
        return (float(g.min()), float(g @ self.wt))
@lru_cache(maxsize=64)
def identity(N):
 return sp.eye(N,format="csc")

class PressPatch(Patch):

    def step_qp(self, a, R, op={}, signed=False, reg=0.005, ax=False, att=1, mu=3.0):
        G, J, col = self.geom(a, op, signed)
        sel = (G - G.min(axis=0) < 5 * R) & ((G < 6 * R) | (self.aux >= 0))
        rows = np.nonzero(sel)[1]
        b = G[sel] / R
        M = len(b)
        N = len(self.obj) + 1
        C = np.column_stack([col[rows], self.aux[rows], np.full(M, N - 1)])
        vals = np.column_stack([J[sel], np.ones(M), -np.ones(M)])
        I = np.repeat(np.arange(M), 8)
        V = vals.ravel().astype(float)
        Z = C.ravel()
        mask = (Z >= 0) & (abs(V) > 1.01e-12)
        A = sp.csc_matrix((V[mask], (I[mask], Z[mask])), shape=(M, N))
        lo = np.r_[self.lo, 0.0]
        hi = np.r_[self.hi, 3.0]
        if ax:
            lo[2:self.N:3] = -1
            hi[2:self.N:3] = 1
        lo[2:self.N:3] *= att
        hi[2:self.N:3] *= att
        hi[self.N:-1] = 10
        q = np.r_[self.obj * 0.0001, mu * max(1.0, sum(self.wt))]
        ii = identity(N)
        B = sp.vstack([A, ii, -ii], format='csc')
        rhs = np.r_[b, hi, -lo].astype(float)
        diag = np.r_[np.full(self.N, reg * R), np.zeros(N - self.N)]
        settings = cl.DefaultSettings()
        settings.verbose = False
        settings.max_threads = 1
        settings.max_iter = 42
        settings.tol_feas = 1e-10
        settings.tol_gap_abs = 1e-10
        settings.tol_gap_rel = 1e-10
        r = cl.DefaultSolver(sp.diags(diag, format='csc'), q, B, rhs, [cl.NonnegativeConeT(B.shape[0])], settings).solve()
        if r.status not in (cl.SolverStatus.Solved, cl.SolverStatus.AlmostSolved, cl.SolverStatus.InsufficientProgress):
            return None
        x = np.array(r.x)
        p = a.copy()
        p[self.idx] += R * x[:self.N].reshape(-1, 3)
        return (p, -float(q @ x) * R, x[-1] * R, R * max(abs(x[:self.N])))

def near(tree,a,ids,r):
 return sorted({int(k)for i in ids for k in tree.query_ball_point(a[i,:2],r)})
def refine(patch,b,R,op,ax=False,att=1,signed=True,reg=.005,debug=False):
 best=(-1.e6,None,0,0);prev=1.e6
 for k in range(14):
  mu=7. if k<4 else 200.
  z=patch.step_qp(b,R,op if k==0 else {},signed,reg,ax,att,mu)
  if not z:break
  b,p,t,dx=z
  mg,sc=patch.score(b)
  merit=sc+max(.1,sum(patch.wt))*min(0,mg)*2
  if debug:print('step',k,'R %.4g dx %.4g t %.4g pred %.5g mg %.5g sc %.5g'%(R,dx,t,p,mg,sc),flush=True)
  if mg>-1.e-7 and merit>best[0]:best=(merit,b,mg,sc)
  if k>=2 and t>1e-5 and (dx<min(.001,R*.1) or t>prev*.98):break
  if k>=5 and t>1e-7 and dx<.01:break
  if k>=2 and mg>-1.e-12 and dx<1.e-6:break
  prev=t
  R=max(1e-8,min(.17,1.4*dx),min(.18,abs(mg)*3))
  if k>=5:R*=.5
 return best
def getmatrix(a,L,R,swap,force=None):
 assert swap == 0
 g=engine.geom
 f,c,j=g(a,L,override=force)
 idx=np.flatnonzero(f<4.6*R)
 cc=c[idx];ii=np.repeat(np.arange(len(idx)),6)
 data=np.array(j[idx].ravel(),float)
 n=len(a)
 A=sp.csc_matrix((data,(ii,cc.ravel())),shape=(len(idx),3*n+1));A.eliminate_zeros()
 return A,np.asarray(f[idx]/R,float),cc

def qp_step(a,L,R,reg=.005,ax=False,att=1.,swap=0,force=None,fixed={},press=0,obj=None,box=None,extra=None):
 n=len(a);N=3*n+1
 A,b,cc=getmatrix(a,L,R,swap,force)
 if extra is not None:
  u,h=extra
  A=sp.vstack([A,sp.csc_matrix(u[None,:])],format='csc')
  b=np.r_[b,h/R]
 q=np.zeros(N);q[-1]=1.
 if obj is not None:q+=obj
 lo,hi=-np.ones(N),np.ones(N)
 lo[2::3]=-att;hi[2::3]=att
 if not ax:
  ids=np.flatnonzero(abs(a[:,2])<1e-10)*3+2
  lo[ids]=0;hi[ids]=0
 if box is not None:
  lo=np.maximum(lo,-box);hi=np.minimum(hi,box)
 for i,t in fixed.items():
  lo[3*i+2]=hi[3*i+2]=(t-a[i,2])/R
 regv=np.full(N,reg,dtype=float)
 if press:
  w=pressure(a,L)
  wt=np.zeros(n)
  for (i,k),t in w.items():
   wt[i]+=t
   if k>=0:wt[k]+=t
  regv[:-1]+=press*wt.repeat(3)
 keep=np.flatnonzero((lo!=0)|(hi!=0))
 m=len(keep);M=len(b)
 I=identity(m)
 B=sp.vstack([A[:,keep],I,-I],format='csc')
 settings=cl.DefaultSettings();settings.verbose=False;settings.max_threads=1
 settings.max_iter=47;settings.tol_feas=1.e-10;settings.tol_gap_abs=1.e-10;settings.tol_gap_rel=1.e-10
 h=cl.DefaultSolver(sp.diags(regv[keep]*R,format='csc'),q[keep],B,np.r_[b,hi[keep],-lo[keep]],[cl.NonnegativeConeT(B.shape[0])],settings)
 v=h.solve()
 if v.status not in (cl.SolverStatus.Solved,cl.SolverStatus.AlmostSolved,cl.SolverStatus.InsufficientProgress):return
 x=np.zeros(N);x[keep]=np.array(v.x)*R
 return x,np.array(v.z[:M]),cc

def turn(a,L,R=.002,reg=.0004,swap=.04,ax=False,steps=12,verbose=False,init=None,fixed={},press=0,att=1.,early=1e-5,cap=None):
 n=len(a);a=np.array(a,float).copy();L=float(L)
 orig=L if cap is None else cap;val=L
 opts={}
 for k in range(steps):
  if k==0 and init:opts=dict(init)
  else:opts={}
  t=qp_step(a,L,R,reg=reg,swap=swap,ax=ax,fixed=fixed,press=press if k==0 and not fixed else 0,att=att,**opts)
  if t is None:return
  x,h,cc=t;dx=max(abs(x))
  a+=x[:-1].reshape(-1,3);L+=x[-1]
  minv=engine.geom(a,L)[0].min()
  if verbose:
   idx=np.argsort(-abs(x[2::3]))[:4]
   print('t',k,'R %.5g dx %.4g min %.3g delta %.6g gap %.8g'%(R,dx,minv,x[-1],L-float(T[n])),*[f'{i}:{x[3*i+2]:.4g}'for i in idx],flush=True)
  if k>=2 and L-orig>early and x[-1]>-.03*(L-orig):return
  if k>=2 and dx<1e-7 and minv>-1.e-11:break
  if k>=2 and abs(x[-1])<2e-13 and minv>-1.e-12:break
  R=max(1e-8,min(max(1.e-8,R*1.35),1.25*dx),min(4*abs(minv),.13))
  if k>=4 and abs(x[-1])<1.e-9:R*=.5
  if k>=steps-3:R*=.3
 return np.array(a,np.longdouble),np.longdouble(L)
@dataclass(frozen=True)
class Move:
 kind:str
 i:int
 j:int
 z:int
 scale:float
 dist:float
 pressure:float
 cost:float
 @property
 def rec(self):return (self.kind,self.i,self.j,self.z,self.scale,self.dist,self.pressure,self.cost)
 @property
 def name(self):return f'{self.kind}_{self.i}_{self.j}_{self.z}'

def proj(a,i,j,z):
 d=a[j,:2]-a[i,:2];h=i if z<2 else j
 t=a[h,2];e=np.array([np.cos(t),np.sin(t)])
 if z%2:e=np.array([-e[1],e[0]])
 e*=np.sign(e@d)
 g=e@d;r=e[0]*d[1]-e[1]*d[0]
 c=np.zeros(3*len(a)+1)
 c[3*i:3*i+2]=e;c[3*j:3*j+2]=-e;c[3*h+2]=-r
 return g,c

def row(a,v,beta):
 i,j,z=v.i,v.j,v.z
 if v.kind=='p':
  arr=[proj(a,i,j,k)for k in range(4)]
  k=max(range(4),key=lambda k:(arr[k][0],-k))
  if k==z or arr[k][0]-arr[z][0]<1e-14:return {},None
  g0,c0=arr[k];g1,c1=arr[z]
  return {(i,j):z},(c1-c0,g1-g0-v.scale*beta)
 elif v.kind in ['a','w']:
  e=np.zeros(3*len(a)+1)
  t=a[i,2]-(a[j,2]if j>=0 else 0)
  e[3*i+2]=np.sign(t)
  if j>=0:e[3*j+2]=-np.sign(t)
  return ({(i,j):z}if j>=0 else {}),(e,-abs(t)-v.scale*beta)

def runone(a,L,v,beta=0.,reg=.008,lim=.0001,ax=False,force=True,verbose=False):
 n=len(a);gap=L-float(T[n])
 op,extra=row(a,v,beta)
 if extra is None:return
 R=min(.24,max(.001,1.68*v.dist,abs(extra[1])*1.34))
 t=qp_step(a,L,R,reg=reg,swap=0,ax=ax,force=op if force else {},extra=extra)
 if t is None:return
 x,h,cc=t;dx=max(abs(x))
 b=a+x[:-1].reshape(-1,3)
 H=L+x[-1]
 g=engine.geom(b,H)[0].min()
 cost=reg*np.dot(x,x)*.5
 if verbose:print('step',v.name,round(beta,3),'dL %.7g reg %.5g dx %.4g min %.4g'%(x[-1],cost,dx,g),flush=True)
 if x[-1]>lim:return
 best=H
 for k in range(13):
  r=max(1e-7,min(.13,min(R,max(dx*1.12,-6*g))))
  if k>=8:r*=.7
  rho=max(.014,reg)if k>=2 else reg
  t=qp_step(b,H,r,reg=rho,ax=ax,swap=0)
  if t is None:return
  x,h,cc=t
  dx=max(abs(x));H+=x[-1]
  b+=x[:-1].reshape(-1,3)
  g=engine.geom(b,H)[0].min()
  best=min(best,H)
  if verbose:print('sub',v.name,k,'R %.5g dx %.4g dL %.6g min %.4g gap %.8g'%(r,dx,x[-1],g,H-float(T[n])),flush=True)
  if k>=1 and H-L>max(3e-7,min(lim,1.e-5)) and x[-1]>-.03*(H-L):return
  if k>=3 and H-L>min(lim,3e-6) and x[-1]>-.06*(H-L):return
  if k>=3 and abs(x[-1])<2e-12 and g>-1e-11:break
  if k>=4 and H-L>-2e-11 and abs(x[-1])<5e-11 and g>-1e-9:return
  if k>=5 and abs(x[-1])<1.e-9:R*=.5
  if k>=8:R*=.7
 if H>L-2e-12:return
 return b,H

