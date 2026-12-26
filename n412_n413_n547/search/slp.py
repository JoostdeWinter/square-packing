# Step 3a. Shrink the side with a sequence of linear programs (numpy, scipy).
import sys,numpy as np,time
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from scipy.spatial import cKDTree
def load(f): return np.array([list(map(float,l.split())) for l in open(f)])
CX=np.array([.5,-.5,-.5,.5]);CY=np.array([.5,.5,-.5,-.5])
def corners(X):
    c,s=np.cos(X[:,2])[:,None],np.sin(X[:,2])[:,None]
    return X[:,0:1]+CX*c-CY*s, X[:,1:2]+CX*s+CY*c
def side(X):
    x,y=corners(X);return max(x.max()-x.min(),y.max()-y.min())
def pairs(X,r=1.6):
    return cKDTree(X[:,:2]).query_pairs(r,output_type='ndarray')
def gaps(X,P):
    # best separating face: returns gap, owner, other, axis index
    px,py=corners(X);best=np.full(len(P),-9.);ow=np.zeros(len(P),int);ot=ow.copy();ax=ow.copy()
    for (o,t) in ((P[:,0],P[:,1]),(P[:,1],P[:,0])):
        for k in range(4):
            a=X[o,2]+k*np.pi/2;ux,uy=np.cos(a),np.sin(a)
            g=((px[t]-X[o,0][:,None])*ux[:,None]+(py[t]-X[o,1][:,None])*uy[:,None]).min(1)-.5
            m=g>best;best[m]=g[m];ow[m]=o[m];ot[m]=t[m];ax[m]=k
    return best,ow,ot,ax
def maxviol(X):
    P=pairs(X);return -min(0,gaps(X,P)[0].min())
def step(X,tr,near=.12):
    n=len(X);P=pairs(X);g,o,t,k=gaps(X,P);m=g<near;o,t,k=o[m],t[m],k[m]
    px,py=corners(X);a=X[o,2]+k*np.pi/2;ux,uy=np.cos(a),np.sin(a);R=[];C=[];V=[];b=[];r0=0
    for c in range(4):
        rx=px[t,c]-X[t,0];ry=py[t,c]-X[t,1];dx=px[t,c]-X[o,0];dy=py[t,c]-X[o,1];h=dx*ux+dy*uy-.5
        w=h<near*2.5;q=np.nonzero(w)[0];N=len(q);row=r0+np.arange(N);uq,vq=ux[q],uy[q]
        # -(h+dh)<=0
        for col,val in ((3*t[q],-uq),(3*t[q]+1,-vq),(3*o[q],uq),(3*o[q]+1,vq),(3*t[q]+2,-(-ry[q]*uq+rx[q]*vq)),(3*o[q]+2,-(-dx[q]*vq+dy[q]*uq))):
            R.append(row);C.append(col);V.append(val)
        b.append(h[q]);r0+=N
    L=n*3
    for (p,off,sg) in ((px,0,-1),(py,1,-1),(px,0,1),(py,1,1)):
        for c in range(4):
            v=p[:,c];lim=side(X);w=np.nonzero((v<near*2) if sg<0 else (v>lim-near*2))[0];N=len(w);row=r0+np.arange(N)
            d=(-(py[w,c]-X[w,1]) if off==0 else (px[w,c]-X[w,0]))
            R+= [row,row];C+=[3*w+off,3*w+2];V+=[sg*np.ones(N),sg*d]
            if sg<0: b.append(v[w])
            else: R.append(row);C.append(np.full(N,L));V.append(-np.ones(N));b.append(-v[w])
            r0+=N
    A=coo_matrix((np.concatenate(V),(np.concatenate(R),np.concatenate(C))),shape=(r0,L+1)).tocsr();b=np.concatenate(b)
    cost=np.zeros(L+1);cost[L]=1;bd=[(-tr,tr)]*L+[(0,None)]
    r=linprog(cost,A_ub=A,b_ub=b,bounds=bd,method='highs-ipm' if n>250 else 'highs')
    if r.x is None: return None,None
    return X+r.x[:L].reshape(-1,3),r.x[L]
def run(X,it=40,tr=.02,verbose=False,T=1e9):
    x,y=corners(X);X=X.copy();X[:,0]-=x.min();X[:,1]-=y.min();best=None;t0=time.time();last=side(X)+maxviol(X)*80
    for i in range(it):
        Y,L=step(X,tr)
        if Y is None: tr*=.5;continue
        mv=maxviol(Y);s=side(Y)
        if verbose: print(i,'L %.9f side %.9f viol %.2e tr %.1e'%(L,s,mv,tr),'%.1fs'%(time.time()-t0),flush=True)
        f=s+80*mv
        if f<last+1e-12:
            if last-f<1e-11 and tr<1e-4: X=Y;break
            X=Y;last=f;tr*=1.3
        else: tr*=.3
        if tr<1e-9 or time.time()-t0>T:break
    x,y=corners(X);X[:,0]-=x.min();X[:,1]-=y.min()
    return X
if __name__=='__main__':
    for f in sys.argv[1:]:
        X=load(f);print(f,len(X),'start side %.8f viol %.2e'%(side(X),maxviol(X)));Y=run(X,verbose='V' in __import__('os').environ,T=100)
        print('  end side %.10f viol %.2e'%(side(Y),maxviol(Y)));np.savetxt(f.replace('.txt','_slp.txt'),Y,fmt='%.17g')
