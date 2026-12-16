import os,sys,time,csv
import numpy as np
from scipy.spatial import cKDTree
import scipy.sparse as sp,clarabel
from functools import lru_cache
def pairs(p,D):
 i,j=cKDTree(p[:,:2]).query_pairs(D,output_type='ndarray').T
 c=np.cos(p[:,2]);s=np.sin(p[:,2]);a=np.c_[c[i],-s[i],c[j],-s[j]];b=np.c_[s[i],c[i],s[j],c[j]]
 x,y=(p[j,:2]-p[i,:2]).T
 o=a*x[:,None]+b*y[:,None]; sign=np.where(o<0,-1.,1.)
 a*=sign;b*=sign
 h=c[j]*c[i]+s[j]*s[i];g=s[j]*c[i]-c[j]*s[i]
 return i,j,a,b,abs(o)-(1+abs(g)+abs(h))[:,None]*.5,h,g
def score(p,L=None):
 i,j,a,b,v,h,g=pairs(p,1.51);h=(abs(np.cos(p[:,2]))+abs(np.sin(p[:,2])))*.5
 w=np.min(p[:,:2]-h[:,None],axis=0);u=np.max(p[:,:2]+h[:,None],axis=0)
 return np.max(u-w),np.min(v.max(axis=1)),min(w.min(),L-u.max()) if L else None
def system(p,L,r,force={},bias=None,ignore=None,returnID=False,Nfree=None):
 n=len(p);m=n*3;T=4.5*r+1e-10
 i,j,a,b,v,C,S=pairs(p,min(1.42+3*r,2.4));W=np.arange(len(i))
 if bias is None:k=np.argmax(v,axis=1)
 else:
  d=bias[j,:2]-bias[i,:2];dd=(p[j,:2]-p[i,:2])+d
  z=v+a*d[:,0,None]+b*d[:,1,None]+(a*dd[:,1,None]-b*dd[:,0,None])*np.repeat(np.c_[bias[i,2],bias[j,2]],2,axis=1)
  k=np.argmax(z,axis=1)
 if force:
  for t in range(len(i)):
   u=force.get((i[t],j[t]))
   if u is not None:k[t]=u
 g=v[W,k];mask=g<T
 if Nfree is not None:mask&=(i<Nfree)
 if ignore:
  for t in np.flatnonzero(mask):
   if (i[t],j[t]) in ignore:mask[t]=False
 Q=W[mask]
 # each pair uses one supporting axis and a vertex on the other square (both choices near ties)
 H=np.r_[Q,Q[np.abs(C[Q])<T],Q[np.abs(S[Q])<T]];Z=len(Q);Y=Z+np.sum(abs(C[Q])<T)
 ca=np.where(C[H]>=0,1.,-1.);sa=np.where(S[H]>=0,1.,-1.)
 ca[Z:Y]*=-1;sa[Y:]*=-1
 rhs=g[H].copy();rhs[Z:Y]+=abs(C[H[Z:Y]]);rhs[Y:]+=abs(S[H[Y:]])
 dh=.5*(sa*C[H]-ca*S[H])
 u=k[H].copy();I=i[H];J=j[H]
 x,y=(p[J,:2]-p[I,:2]).T
 aa=u%2;bb=aa+2
 cc=a[H,aa]+a[H,bb];ss=b[H,aa]+b[H,bb]
 dy=cc*y-ss*x
 alt=np.where(dy*sa>0,bb,aa)
 ok=(C[H]>.96)&(abs(S[H])<T)&(abs(dy)<1.94)&(cc*cc+ss*ss>3.7)
 rhs[ok]+=(v[H,alt]-v[H,u])[ok];u[ok]=alt[ok]
 ax=a[H,u];ay=b[H,u];dv=ax*y-ay*x
 val=np.c_[ax,ay,-dh-dv*(u<2),-ax,-ay,dh-dv*(u>=2)].ravel()
 col=np.c_[I*3,I*3+1,I*3+2,J*3,J*3+1,J*3+2].ravel()
 row=np.repeat(np.arange(len(H)),6)
 # wall inequalities
 pc=np.cos(p[:,2]);ps=np.sin(p[:,2]);c=abs(pc);s=abs(ps);w=np.c_[p[:,:2],L-p[:,:2]]-.5*(c+s)[:,None]
 ii,jj=np.where(w[:Nfree]<T);mp=s[ii]<T;mp2=c[ii]<T
 wi=np.r_[ii,ii[mp],ii[mp2]];wj=np.r_[jj,jj[mp],jj[mp2]];hh=np.r_[w[ii,jj],(w[ii,jj]+s[ii])[mp],(w[ii,jj]+c[ii])[mp2]]
 df=np.where(ps[wi]>=0,1.,-1.)*pc[wi];de=np.where(pc[wi]>=0,1.,-1.)*ps[wi];df[len(ii):len(ii)+sum(mp)]*=-1;de[len(ii)+sum(mp):]*=-1
 Wv=np.c_[np.sign(wj-1.5),.5*(df-de),-(wj>1).astype(float)].ravel()
 Wc=np.c_[wi*3+(wj%2),wi*3+2,np.full(len(wi),m)].ravel();Wr=np.repeat(len(H)+np.arange(len(wi)),3)
 A=sp.csc_matrix((np.r_[val,Wv],(np.r_[row,Wr],np.r_[col,Wc])),shape=(len(H)+len(wi),m+1))
 if returnID:return A,np.r_[rhs,hh],(I,J,u,wi,wj)
 return A,np.r_[rhs,hh]
@lru_cache(maxsize=250)
def eye(n):return sp.eye(n,format='csc')
def solve(p,L,r,reg=.02,q=None,debug=False,soft=0.,proj=None,**kwargs):
 n=len(p);m=n*3+1
 mat=system(p,L,r,returnID=debug,**kwargs);A,b=mat[:2]
 if proj is not None:
  A=A@proj;m=A.shape[1];A.eliminate_zeros()
  mask=np.diff(A.tocsr().indptr)>0
  if np.min(b[~mask],initial=0.)<-1.e-9:return None
  A=A[mask];b=b[mask]
 if q is None:q=np.zeros(m);q[-1]=1.
 if soft:
  v=np.flatnonzero(b<-1e-7)
  R=sp.csc_matrix((-np.ones(len(v)),(v,np.arange(len(v)))),shape=(A.shape[0],len(v)))
  A=sp.hstack([A,R],format='csc');q=np.r_[q,np.zeros(len(v))]
  diag=np.r_[np.full(m,reg*r),np.full(len(v),soft*r)]
 else:diag=np.full(m,reg*r)
 N=len(q);I=eye(m);D=sp.csc_matrix((m,N-m));B=sp.vstack([A,sp.hstack([I,D]),sp.hstack([-I,D])],format='csc')
 settings=clarabel.DefaultSettings()
 settings.verbose=False; settings.max_iter=55;settings.max_threads=1
 settings.tol_gap_abs=1.e-9;settings.tol_feas=1.e-9;settings.tol_gap_rel=1.e-9
 prob=clarabel.DefaultSolver(sp.diags(diag,format='csc'),q,B,np.r_[b/r,np.ones(2*m)], [clarabel.NonnegativeConeT(B.shape[0])],settings)
 sol=prob.solve()
 if debug:
  return mat,sol
 if sol.status not in (clarabel.SolverStatus.Solved,clarabel.SolverStatus.AlmostSolved,clarabel.SolverStatus.InsufficientProgress):return None
 a=np.array(sol.x[:m])*r
 return a if proj is None else proj@a
def opt(p,L,r=.03,reg=.025,steps=17,verbose=False,early=None,perma={},**kwargs):
 p=p.copy()
 for it in range(steps):
  a=solve(p,L,r,reg,**perma,**(kwargs if it==0 else {}))
  if a is None:return p,L,False
  p+=a[:-1].reshape(-1,3);L+=a[-1]
  if verbose:print(it,'%.15f'%L,abs(a).max(),score(p,L))
  if early is not None and it>=2 and L>early+.000001 and a[-1]>=-1e-6:return p,L,False
  if it and abs(a[-1])<1e-12 and max(abs(a))<.000005:break
  if it and abs(a[-1])<1e-9:r=min(r,max(1e-6,1.6*max(abs(a))))*.25
  if it>steps-7:r*=.7
 return p,L,True
