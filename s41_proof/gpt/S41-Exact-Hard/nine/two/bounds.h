#pragma once
// Independent SQT1 range and multiplier checker for this data set.
// This implementation checks no Q leaves or SQT2 envelopes.
#include "eng.h"
#include <stdexcept>
struct Row{int a,b,k,p;};
struct Env{int a,j,k;};
struct Law{vector<Row> r;vector<long long> m;vector<Env> e;vector<long long> em;};
static double S0=6.92669309446881;
static constexpr int NP=4100;
static void checkBound(bool ok){if(!ok)throw runtime_error("invalid interval operation");}
namespace certified {
inline double down(double x){return nextafter(x,-INFINITY);}
inline double up(double x){return nextafter(x,INFINITY);}
struct Iv {
 double l,h;
 Iv():l(0),h(0){}
 Iv(double x):l(x),h(x){}
 Iv(double a,double b):l(a),h(b){checkBound(a<=b && a>=-1e100 && b<=1e100);}
 double mag()const{return max(abs(l),abs(h));}
};
inline Iv operator-(Iv a){return {-a.h,-a.l};}
inline Iv operator+(Iv a,Iv b){return {down(a.l+b.l),up(a.h+b.h)};}
inline Iv operator-(Iv a,Iv b){return a+(-b);}
inline Iv operator*(Iv a,Iv b){
 double x=a.l*b.l,y=a.l*b.h,z=a.h*b.l,w=a.h*b.h;
 return {down(min(min(x,y),min(z,w))),up(max(max(x,y),max(z,w)))};
}
inline Iv operator/(Iv a,Iv b){
 checkBound(b.l>0||b.h<0);
 return a*Iv(down(1/b.h),up(1/b.l));
}
const Iv quarter(1.5707963267948965,1.5707963267948968);
Iv angles[K+1];
// atan(t) = 2 atan(t/(1+sqrt(1+t^2))). The new argument is in [0,.415].
void init(){
 static bool ready=false;
 if(ready)return;
 for(int k=0;k<=K;k++){
  double t=double(CUT[k])/4096;
  checkBound(t>=0&&t<=1&&Q==4096);
  double v=sqrt(1+t*t);
  Iv x=Iv(t)/(Iv(1)+Iv(down(v),up(v))),y=x*x;
  checkBound(x.mag()<.415);
  Iv r;
  for(int m=39;m>=1;m-=2)r=Iv(1)/m-y*r;
  angles[k]=4*(x*r+Iv(-1e-16,1e-16)); // .415^41/41 < 1e-16
 }
 ready=true;
}
struct Vec{Iv x,y;};
inline Vec J(Vec a){return {-a.y,a.x};}
inline Vec turn(Vec a,int k){for(int i=0;i<k;i++)a=J(a);return a;}
inline Vec operator-(Vec a,Vec b){return {a.x-b.x,a.y-b.y};}
inline Iv dot(Vec a,Vec b){return a.x*b.x+a.y*b.y;}
Vec dir(double a){
 checkBound(abs(a)<4);
 int k=lround(a/1.57);
 Iv x=Iv(a)-quarter*k,y=x*x;
 checkBound(x.mag()<=.8);
 Iv c=1,s=1;
 for(int m=20;m>=2;m-=2){c=Iv(1)-c*y/(m*(m-1));s=Iv(1)-s*y/(m*(m+1));}
 Iv e(-1e-20,1e-20); // .8^21/21! < 1e-20
 return turn({c+e,x*s+e},(k+4)%4);
}
void enclose(double l,double u,double& c,double& h){
 checkBound(l<=u);c=(l+u)/2;h=up(max(u-c,c-l));
 checkBound(abs(c)<4&&h>0&&h<4);
}
}
using certified::Iv;
using certified::Vec;
struct Area{
 int id[41],n=0;
 double x[41],y[41],a[41],hx[41],hy[41],ha[41];
 Vec axis[41];
 unsigned char allowed[41][41];
 Area(){memset(allowed,255,sizeof allowed);}
};
static double&half(Area&A,int j){
 int k=j/3;return j%3==0?A.hx[k]:j%3==1?A.hy[k]:A.ha[k];
}
static void setRange(Area&A,int j,double l,double u){
 int k=j/3;
 double&c=j%3==0?A.x[k]:j%3==1?A.y[k]:A.a[k];
 certified::enclose((Iv(c)+l).l,(Iv(c)+u).h,c,half(A,j));
 if(j%3==2)A.axis[k]=certified::dir(c);
}
static Area areaOf(U S,const Board&s){
 using namespace certified;
 init();Area A;
 for(U u=S;u;u&=u-1){
  int i=__builtin_ctzll(u),k=A.n++;
  checkBound(k<41);A.id[k]=i;
  const Sq&o=s[i];
  enclose(down(o.lx/ONE),up(o.hx/ONE),A.x[k],A.hx[k]);
  enclose(down(o.ly/ONE),up(o.hy/ONE),A.y[k],A.hy[k]);
  bool used[K]={};for(auto&z:o.z)used[z.bin]=true;
  int best=0,start=0,n=0;
  for(int b=0;b<2*K;b++){
   if(used[b%K])n=0;else if(++n>best){best=n;start=(b+1)%K;}
  }
  checkBound(best<K);
  int end=start+K-best;
  for(int b=0;b<K;b++)if(used[b])checkBound((b+K-start)%K<end-start);
  Iv right=end<=K?angles[end]:quarter+angles[end-K];
  enclose(angles[start].l,right.h,A.a[k],A.ha[k]);A.axis[k]=dir(A.a[k]);
 }
 return A;
}
// Used only to propose the division point. The two ranges share that point.
static double offs(const Area&A,int k,double c,double s){
 const double d=atan2(s,c)-A.a[k];return d-1.5707963267948966*round(d/1.5707963267948966);
}
static bool meet(Area&A,const Area&B){
 using namespace certified;checkBound(A.n==B.n);
 for(int i=0;i<A.n;i++){
  checkBound(A.id[i]==B.id[i]);
  for(int j=0;j<3;j++){
   double c=j==0?A.x[i]:j==1?A.y[i]:A.a[i];
   double d=j==0?B.x[i]:j==1?B.y[i]:B.a[i];
   double h=half(A,3*i+j),e=j==0?B.hx[i]:j==1?B.hy[i]:B.ha[i];
   Iv delta=Iv(d)-c;
   if(j==2){
    if(h+e>=.7)continue;
    int m=lround((d-c)/1.5707963267948966);
    delta=delta-quarter*m;
    if(delta.mag()>.8)continue;
   }
   Iv range=delta+Iv(-e,e);
   double l=max(-h,range.l),r=min(h,range.h);
   if(l>r)return false;
   if(l>-h||r<h)setRange(A,3*i+j,l,r);
  }
 }
 return true;
}
static bool cutDown(const Area&A,Board&s){
 using namespace certified;
 for(int k=0;k<A.n;k++){
  Sq&o=s[A.id[k]];
  Iv x=Iv(A.x[k])+Iv(-A.hx[k],A.hx[k]),y=Iv(A.y[k])+Iv(-A.hy[k],A.hy[k]);
  double l[4]={x.l,x.h,y.l,y.h};
  bool cut=o.lx/ONE<l[0]-1e-4||o.hx/ONE>l[1]+1e-4||o.ly/ONE<l[2]-1e-4||o.hy/ONE>l[3]+1e-4;
  bool bad[K]={},ang=false;
  checkBound(abs(A.a[k])<4);
  if(A.ha[k]<.6)for(auto&z:o.z){
   Iv arc(angles[z.bin].l,angles[z.bin+1].h);
   int m=lround((A.a[k]-(arc.l+arc.h)/2)/1.5707963267948966);
   Iv delta=arc+quarter*m-A.a[k];
   if(delta.mag()<.90&&(delta.l>A.ha[k]||delta.h<-A.ha[k]))ang=bad[z.bin]=true;
  }
  if(!cut&&!ang)continue;
  double a0=total(o);auto&O=o.z.mut();size_t m=0;
  for(size_t i=0;i<O.size();i++){
   if(bad[O[i].bin])continue;
   bool keep=true;
   if(cut)for(int q=0;q<4&&keep;q++){
    Rule r;for(int e=0;e<8;e++){r.dx[e]=r.dy[e]=0;r.t[e]=INF;}
    double g=q&1?-1:1;(q<2?r.dx:r.dy)[0]=g;
    r.t[0]=floor((Iv(l[q])*g*ONE).l-1);
    bool dn=false;keep=cut8(O[i],r,1e-3,dn)!=2;
   }
   if(keep){if(m!=i)O[m]=O[i];m++;}
  }
  O.resize(m);if(o.z.empty())return false;box(o);o.news+=(a0-total(o))/a0;
 }
 return true;
}
namespace certified {
// Any actual point on the edge may be used. The four corners have exact offsets.
Vec edgePoint(Vec n,int p){
 double X,Y;
 checkBound(p>=0&&p<4028);
 if(p<4){
  X=p==1||p==2?.5:-.5;Y=p>=2?.5:-.5;
 }else if(p<24){
  double t=((p-4)%5-2)/5.;
  switch((p-4)/5){
   case 0:X=t;Y=-.5;break;case 1:X=t;Y=.5;break;
   case 2:X=-.5;Y=t;break;default:X=.5;Y=t;
  }
 }else{
  int b=p-24,q=b/1001;double t=(b%1001-500)/1000.;
  X=q==0?t:q==1?.5:q==2?-t:-.5;Y=q==0?-.5:q==1?t:q==2?.5:-t;
 }
 checkBound(abs(X)<=.5&&abs(Y)<=.5);
 return {n.x*X-n.y*Y,n.x*Y+n.y*X};
}
struct Form{
 Vec n,t;
 Iv nd,td,ne,gb,ga,np,tp,alpha,beta,d,v;
 Form(const Area&A,int a,int b,int k,Vec w){
  n=turn(A.axis[a],k);t=J(n);
  Vec r{Iv(A.x[b])-A.x[a],Iv(A.y[b])-A.y[a]};
  nd=dot(n,r);td=dot(t,r);ne=dot(n,w);gb=dot(n,J(w));ga=td-gb;
  Iv dx=Iv(A.hx[a])+A.hx[b],dy=Iv(A.hy[a])+A.hy[b];
  np=n.x.mag()*dx+n.y.mag()*dy;tp=t.x.mag()*dx+t.y.mag()*dy;
  alpha=A.ha[a];beta=A.ha[b];d=alpha+beta;v=nd+ne-.5;
 }
 bool possible()const{
  Iv x=alpha,x2=x*x,d2=d*d;
  Iv u=v+np+x*ga.mag()+beta*gb.mag()+x2/2*(max(0.,-nd.l)+np)
       +x2*x/6*td.mag()+x*tp+d2/2*max(0.,-ne.l)+d2*d/6*gb.mag();
  return u.h>=0;
 }
 Iv rhs()const{
  Iv x=alpha,x2=x*x,d2=d*d;
  return v+x2/2*np+x2*x/6*(td.mag()+tp)+x2*x2/24*(nd.mag()+np)
         +d2*d/6*gb.mag()+d2*d2/24*ne.mag();
 }
};
}
static int maskOf(const Area&A,int a,int b){
 using namespace certified;
 int mask=A.allowed[a][b];
 for(int i=0;i<8;i++)if(mask&(1<<i)){
  int u=i>=4?b:a,w=i>=4?a:b;
  for(int p=0;p<4;p++)if(!Form(A,u,w,i%4,edgePoint(A.axis[w],p)).possible()){
   mask&=~(1<<i);break;
  }
 }
 return mask;
}
static void allow(Area&A,int a,int b,int m){A.allowed[a][b]&=m;}
static bool inPack(const Area&,int,const vector<Law>&){return false;}
static int narrow(Area&A,const Law&law){
 using namespace certified;
 checkBound(law.e.empty()&&law.r.size()==law.m.size()&&A.n==41);
 Iv G[123],Z[41][123],R;
 auto quad=[&](int a,int j,Iv val){
  if(j%3==2&&a<j/3){int b=j/3;j=3*a+2;a=b;}
  Z[a][j]=Z[a][j]+val;
 };
 for(size_t j=0;j<law.r.size();j++){
  auto [a,b,k,p]=law.r[j];
  checkBound(law.m[j]>0&&law.m[j]<=10100000000LL);
  Iv m=double(law.m[j]);
  auto term=[&](int i,Iv v){G[i]=G[i]+m*v;};
  int u=3*a;
  if(b<0){
   Vec w=edgePoint(A.axis[a],p);
   Iv s=k&1?-1:1;
   Iv z=k<2?A.x[a]:A.y[a],e=k<2?w.x:w.y,t=k<2?-w.y:w.x;
   Iv d=A.ha[a],d2=d*d;
   term(u+k/2,s);term(u+2,s*t);quad(a,u+2,-m*s*e/2);
   R=R+m*(Iv(S0)/2-s*(z+e)+d*d2/6*t.mag()+d2*d2/24*e.mag());
  }else{
   Vec w=edgePoint(A.axis[b],p);
   for(int k2=0;k2<4;k2++)if(k2!=k&&Form(A,a,b,k2,w).possible()){
    if(p>=4||maskOf(A,max(a,b),min(a,b))!=(1<<(k+(a>b?0:4))))return 0;
    break;
   }
   Form f(A,a,b,k,w);
   int v=3*b;
   term(u,f.n.x);term(u+1,f.n.y);term(u+2,-f.ga);
   term(v,-f.n.x);term(v+1,-f.n.y);term(v+2,-f.gb);
   quad(a,u+2,m*(f.nd+f.ne)/2);quad(b,v+2,m*f.ne/2);quad(a,v+2,-m*f.ne);
   quad(a,u,m*f.t.x);quad(a,u+1,m*f.t.y);quad(a,v,-m*f.t.x);quad(a,v+1,-m*f.t.y);
   R=R+m*f.rhs();
  }
 }
 // Bound -G.z minus all quadratic terms. Shared products were combined above.
 Iv T;double Tj[123];
 for(int j=0;j<123;j++){
  Tj[j]=(Iv(G[j].mag())*half(A,j)).h;
  T=T+Tj[j];
  for(int a=0;a<41;a++){
   Iv z=Z[a][j];
   double v=j==3*a+2?max(0.,-z.l):z.mag();
   if(v>0)T=T+Iv(v)*A.ha[a]*half(A,j);
  }
 }
 Iv limit=R+T;
 if(limit.h<0)return 1;
 Area B=A;
 for(int j=0;j<123;j++){
  if(G[j].l<=0&&G[j].h>=0)continue;
  double h=half(A,j);
  Iv c=G[j].l>0?G[j]:-G[j];
  if(c.l<1e-10)continue;
  Iv rest=limit-Tj[j];
  double b=(rest/c).h;
  if(b>=h*.999)continue;
  if(b < -h)return 1;
  if(G[j].l>0)setRange(B,j,-h,b);else setRange(B,j,-b,h);
 }
 A=B;
 return 0;
}
static double halfOf(Area&A,int j){return half(A,j);}
