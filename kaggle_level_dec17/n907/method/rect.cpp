#include <bits/stdc++.h>
using namespace std;
using V=vector<double>;
constexpr int M=1100;
using Pt=array<double,3>;
struct Eval{
 int n,groups=0,mode;
 int grp[M],cnt[M];
 double R,Ry,eps,base[M],pos[M][2],weights[M],cosine[M],sine[M],ang[M],anchor[M][2],kreg=0,gmix=1;
 V xinit;
 vector<pair<int,int>> pairs;
 int neval=0;
 void init(int nn,double* x,int* g,double s,double e,double reg){
   n=nn;R=s*.5;eps=e;kreg=reg; xinit.resize(2*n);
   memset(cnt,0,sizeof(cnt));
   for(int i=0;i<n;++i){
    xinit[2*i]=anchor[i][0]=x[3*i];
    xinit[2*i+1]=anchor[i][1]=x[3*i+1];
    grp[i]=g[i];base[i]=x[3*i+2];
    if(g[i]>=0){cnt[g[i]]++;groups=max(groups,g[i]+1);}
   }
   for(int i=0;i<groups;i++)weights[i]=1.4/sqrt(max(1,cnt[i]));
   xinit.resize(2*n+groups,0.0);
 }
 void build(const double*x){
  pairs.clear();
  for(int i=0;i<n;i++){
   pos[i][0]=x[2*i];pos[i][1]=x[2*i+1];
   for(int j=0;j<i;j++){
    double dx=x[2*i]-x[2*j],dy=x[2*i+1]-x[2*j+1];
    if(dx*dx+dy*dy<3.0)pairs.emplace_back(j,i);
   }
  }
 }
 inline double evaluate(const double*x,double*g){
   neval++;
   double val=0,md=0;
   fill(g+2*n,g+2*n+groups,0);
   for(int i=0;i<n;i++){
     double dx=x[2*i]-pos[i][0],dy=x[2*i+1]-pos[i][1];md=max(md,dx*dx+dy*dy);
     double t=ang[i]=(grp[i]<0?base[i]:base[i]+weights[grp[i]]*x[2*n+grp[i]]);
     double c=cosine[i]=cos(t),s=sine[i]=sin(t);
     double h=.5*(abs(c)+abs(s)),dh=.5*(copysign(1.,s)*c-copysign(1.,c)*s);
     if(eps>0 && abs(s)<8*eps){
       double z=sqrt(s*s+eps*eps);
       h=.5*(abs(c)+z);dh=.5*(s*c/z-copysign(1.,c)*s);
     }
     double dg=0;
     for(int k=0;k<2;k++){
       double a=x[2*i+k],a0=a-anchor[i][k],pen=max(0.,abs(a)+h-(k?Ry:R));
       val+=pen*pen+kreg*a0*a0;
       g[2*i+k]=copysign(pen,a)+kreg*a0;dg+=dh*pen;
     }
     if(grp[i]>=0)g[2*n+grp[i]]+=weights[grp[i]]*dg;
   }
   if(md>0.022||pairs.empty())build(x);
   for(auto [i,j]:pairs){
     double dx=x[2*j]-x[2*i],dy=x[2*j+1]-x[2*i+1];
     if(dx*dx+dy*dy>2.00001)continue;
     double c=cosine[i],s=sine[i],C=cosine[j],S=sine[j];
     double ct=c*C+s*S,st=S*c-C*s;
     double h=.5*(1+abs(ct)+abs(st));
     double ai=c*dx+s*dy,bi=-s*dx+c*dy,aj=C*dx+S*dy,bj=-S*dx+C*dy;
     int k=(abs(ai)>abs(bi)?0:1); double mi=(k?abs(bi):abs(ai));
     int l=(abs(aj)>abs(bj)?0:1); double mj=(l?abs(bj):abs(aj));
     double pen=h-max(mi,mj);
     if(pen<=0 && !(eps>0 && pen> -eps && abs(st)<8*eps))continue;
     double ag=0,bg=0;
     double ri=(k?copysign(1.,bi):copysign(1.,ai)),rj=(l?copysign(1.,bj):copysign(1.,aj));
     double ti=(k?-ai:bi)*ri,tj=(l?-aj:bj)*rj;
     double fi=(mi>=mj),fj=1-fi;
     double dh=.5*(copysign(1.,st)*ct-copysign(1.,ct)*st);
     if(eps>0 && abs(st)<8*eps && k==l){
       double z=sqrt(st*st+eps*eps);
       double su=abs(ti+tj)*.5;
       double a=1-0.125*abs(st)/eps;
       a=a*a*(3-2*a);
       // Smooth projection envelope with local tangential speed
       double zz=(z-abs(st))*(1-su)*.5;
       pen+=zz*a;
       if(pen<=0)continue;
       double sign=(st<0?-1:st>0?1:0);
       dh=a*.5*(st*ct/z-copysign(1.,ct)*st)+(1-a)*dh;
       fi=fi*(1-a)+a*.5*(1-(ti>=0?1:-1)*st/z);
       fj=1-fi;
     }
     double ux=fi*(k?-s:c)*ri+fj*(l?-S:C)*rj;
     double uy=fi*(k?c:s)*ri+fj*(l?C:S)*rj;
     val+=pen*pen;
     g[2*i]+=pen*ux;g[2*i+1]+=pen*uy;g[2*j]-=pen*ux;g[2*j+1]-=pen*uy;
     if(grp[i]>=0)g[2*n+grp[i]]+=weights[grp[i]]*pen*(-dh-fi*ti);
     if(grp[j]>=0)g[2*n+grp[j]]+=weights[grp[j]]*pen*( dh-fj*tj);
   }
   for(int i=0;i<n;++i)if(grp[i]==-2)g[2*i]=g[2*i+1]=0;
   return .5*val;
 }
 void save(const V&x,double*out){
  for(int i=0;i<n;i++){out[3*i]=x[2*i];out[3*i+1]=x[2*i+1];out[3*i+2]=base[i]+(grp[i]<0?0:x[2*n+grp[i]]*weights[grp[i]]);}
 }
};
static inline double dot(const V&a,const V&b){return inner_product(a.begin(),a.end(),b.begin(),0.);}
static inline void add(V&a,const V&b,double c){for(int i=0;i<(int)a.size();i++)a[i]+=b[i]*c;}
double opt(Eval& e,V&x,int itmax,double tol){
 const int m=10;
 int n=x.size();V s[m],y[m];double a[m],r[m];
 for(int i=0;i<m;i++)s[i].resize(n),y[i].resize(n);
 V g(n),d(n),u(n),h(n);
 double f=e.evaluate(x.data(),g.data()),gamma=.4,prev=f;
 int cnt=0,tail=0;
 for(int it=0;it<itmax;it++){
   if(f<tol)break;
   d=g;
   for(int k=1;k<=cnt;k++){int t=(tail+m-k)%m;a[t]=r[t]*dot(s[t],d);add(d,y[t],-a[t]);}
   for(auto&v:d)v*=gamma;
   for(int k=cnt;k>0;k--){int t=(tail+m-k)%m;double b=r[t]*dot(y[t],d);add(d,s[t],a[t]-b);}
   double gd=dot(g,d),alpha=1,q;
   for(int j=0;;j++){
    for(int i=0;i<n;i++)u[i]=x[i]-alpha*d[i];
    q=e.evaluate(u.data(),h.data());
    if(q<=f-1.e-4*alpha*gd)break;
    if(j>=12)break;
    double op=.5*alpha*gd/((q-f)+alpha*gd);alpha*=max(.08,min(.5,op));
   }
   if(q>=f){
     if(!cnt)break;cnt=0;gamma=.2;continue;
   }
   for(int i=0;i<n;i++)s[tail][i]=u[i]-x[i],y[tail][i]=h[i]-g[i];
   double sy=dot(s[tail],y[tail]),yy=dot(y[tail],y[tail]);
   if(sy>yy*1e-8 && sy>1e-35){
    gamma=min(3.,sy/yy);r[tail]=1./sy;tail=(tail+1)%m;cnt=min(cnt+1,m);
   }
   x.swap(u);g.swap(h);f=q;
   if(it%50==49){
    if(f>prev*(1.-1.e-7))break;
    prev=f;
   }
 }
 return f;
}
extern "C" double minimize(int n,double*x,int*g,double L,double H,double eps,double reg,int itmax,double tol){
  Eval e;e.Ry=.5*H;e.init(n,x,g,L,eps,reg);V q=e.xinit;double f=opt(e,q,itmax,tol);e.save(q,x);return f;
}
