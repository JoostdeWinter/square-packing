// Numerical L-BFGS relaxation for unit squares. Inputs are triples of
// centered x, y and angle in radians. A zero pressure fixes the box side.
// The energy sums squared penetration penalties for walls and nearby pairs.
// The strongest separating axis determines each pair's penalty. A second
// term adds a penalty near parallel edges. This is a search heuristic.
// The first na squares move. The remaining squares are fixed neighbors.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <vector>
#include <cstring>
using namespace std;
constexpr int MAX=400, D=MAX*3+8;
inline double sq(double x){return x*x;}
inline double dot(int d,double* __restrict__ a,double* __restrict__ b){
 double ans=0; for(int i=0;i<d;i++) ans+=a[i]*b[i]; return ans;
}
inline void axpy(int d,double* __restrict__ a,double* __restrict__ b,double k){
 for(int i=0;i<d;i++) a[i]+=k*b[i];
}
struct E{
 int n, np=0, neval=0, nupd=0;
 int ii[MAX*MAX/2],jj[MAX*MAX/2];
 double off=0.; int na=0;
 double p,L0,sideWeight,tWeight,ww=1.0,sp;
 double x0[MAX],y0[MAX],ct[MAX],st[MAX];
 double loss=0,mx=0;
 void update(double*x){
   np=0;nupd++;
   for(int i=0;i<n;i++){
     double u=x0[i]=x[3*i], v=y0[i]=x[3*i+1];
     for(int j=0;j<i&&j<na;j++){
       if(sq(x0[j]-u)+sq(y0[j]-v)<sq(M_SQRT2+.16)){
         ii[np]=i;jj[np]=j;np++;
       }
     }
   }
 }
 double operator()(double*x, double*g) {
  neval++;
  int d=3*n; std::fill(g,g+d+1,0.);
  double L=L0+sideWeight*x[d], lm=0,loss=0,mxd=0;
  bool renew=!np;
  double bx=0;
  if(np>0)for(int i=0;i<n;i++)
       bx=max(bx,sq(x[3*i]-x0[i])+sq(x[3*i+1]-y0[i]));
  if(renew||bx>.0064)update(x);
  for(int i=0;i<n;i++){
     int k=3*i;
     double t=x[k+2]*tWeight,c=ct[i]=cos(t),s=st[i]=sin(t), a=abs(c),b=abs(s),sg=c*s>0?.5:-.5;
     if(i>=na)continue;double h=.5*(a+b-L),h2=.5*(abs(a-b)-L);
     double dh=sg*(a-b),dh2=sg*(a+b)*(a>=b?-1:1);
     for(int j=0;j<2;j++) {
        double u=x[k+j], z=abs(u)+h-(j?off:0.);
        if(z<=0)continue;
        double q=max(0.,abs(u)+h2-(j?off:0.));
        loss+=ww*(z*z+q*q);
        lm+=ww*(z+q);
        g[k+j]=copysign(ww*(z+q),u);
        g[k+2]+=ww*(z*dh+q*dh2);
        mxd=max(mxd,z);
     }
  }
  for(int a=0;a<np;a++){
    int i=ii[a],j=jj[a], k=3*i,l=3*j;
    double u=x[k]-x[l],v=x[k+1]-x[l+1];
    double c=ct[i],s=st[i],f=ct[j],r=st[j],
        cs=c*f+s*r,sn=s*f-c*r;
    double ac=abs(cs),as=abs(sn), z=.5*(1+ac+as);
    double e=u*c+v*s,b=-u*s+v*c;
    double m=max(abs(e),abs(b));
    if(m>=z)continue;
    double e2=u*f+v*r,b2=-u*r+v*f,m2=max(abs(e2),abs(b2));
    if(m2>=z)continue;
    bool use=m>m2;
    if(!use){e=e2;b=b2;m=m2;c=f;s=r;}
    double w=z-m,q=max(0.,.5*(1+abs(ac-as))-m);
    double wt=w+q, sg=cs*sn>0?.5:-.5;
    double dt=sg*((ac-as)*w+(ac>=as?-1:1)*(ac+as)*q);
    double dr;
    if(abs(e)>=abs(b)){
       wt=-copysign(wt,e);
       dr=b*wt;
    }else{
       wt=-copysign(wt,b);
       dr=-e*wt;
       double tmp=c; c=-s;s=tmp;
    }
    loss+=w*w+q*q;mxd=max(mxd,w);
    g[k]+=wt*c;g[k+1]+=wt*s;g[l]-=wt*c;g[l+1]-=wt*s;
    g[k+2]+=dt+(use?dr:0.);
    g[l+2]+=-dt+(use?0.:dr);
  }
  for(int i=0;i<n;i++)g[3*i+2]*=tWeight;
  for(int i=3*na;i<3*n;i++)g[i]=0.;g[d]=sideWeight*(p-.5*lm);
  this->loss=.5*loss;this->mx=mxd;
  return .5*loss+p*x[d]*sideWeight;
 }
};
struct LBFGS{
  static constexpr int K=12;
  double S[K][D],Y[K][D],rho[K],alpha[K],w[D],g[D],g1[D],x1[D];
  int iter=0; double gnorm;
  void solve(int d,E &F,double*x,double tol,int steps){
   double val=F(x,g), gamma=.40;
   int size=0,i0=0;
   for(iter=0;iter<steps;iter++){
     double gg=dot(d,g,g);gnorm=sqrt(gg);
     if(gg<tol*tol)break;
     for(int i=0;i<d;i++)w[i]=-g[i];
     for(int t=0;t<size;t++){
        int id=(i0-1-t+K)%K;
        alpha[id]=dot(d,S[id],w)*rho[id];axpy(d,w,Y[id],-alpha[id]);
     }
     for(int i=0;i<d;i++)w[i]*=gamma;
     for(int t=size-1;t>=0;t--){
        int id=(i0-1-t+K)%K;
        double b=dot(d,Y[id],w)*rho[id];axpy(d,w,S[id],alpha[id]-b);
     }
     double dg=dot(d,w,g);
     if(dg>=0){for(int i=0;i<d;i++)w[i]=-.3*g[i];dg=-.3*gg;size=0;gamma=.3;}
     double fac=1, fv=0;
     for(int l=0;;l++){
       for(int i=0;i<d;i++)x1[i]=x[i]+fac*w[i];
       fv=F(x1,g1);
       if(fv<=val+1e-4*dg*fac)break;
       if(l>15){if(size==0){F(x,g);return;}size=0;gamma=.30;fv=val;fac=0;break;}
       fac*=max(.10,-.5*dg*fac/(fv-val-dg*fac));
     }
     if(fac==0)continue;
     double *ss=S[i0],*yy=Y[i0];
     for(int i=0;i<d;i++)ss[i]=fac*w[i],yy[i]=g1[i]-g[i];
     double sy=dot(d,ss,yy),yy2=dot(d,yy,yy);
     if(sy>1e-12*yy2&&yy2>1e-40){
       rho[i0]=1/sy;gamma=min(1.,sy/yy2);
       i0=(i0+1)%K;size=min(size+1,K);
     }else size=max(0,size-1);
     val=fv;
     memcpy(g,g1,d*sizeof(double));memcpy(x,x1,d*sizeof(double));
   }
  }
};
extern "C" int opt(int n,double*x,double L0,double p,int niter,double tol,double wt,double ww,double dh,int na,double*out){
 E f;LBFGS b;f.n=n;f.p=p;f.L0=L0;f.sideWeight=p>0?1.0/sqrt(sqrt(double(n))):0.;
 f.tWeight=wt; f.ww=ww;f.off=dh*.5;f.na=na;
 int d=3*n; double v[D];
 memcpy(v,x,d*sizeof(double));v[d]=0;
 for(int i=0;i<n;i++)v[i*3+2]/=wt;
 b.solve(d+1,f,v,tol,niter);
 for(int i=0;i<n;i++)v[i*3+2]*=wt;
 memcpy(x,v,d*sizeof(double));
 out[0]=L0+v[d]*f.sideWeight;out[1]=f.loss;out[2]=f.mx;out[3]=b.gnorm;out[4]=f.neval;out[5]=f.nupd;
 return b.iter;
}
