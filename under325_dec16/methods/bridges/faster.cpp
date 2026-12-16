#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>
#include <array>
using namespace std;
struct pair2{int i,j;};
inline double dot(int n,const double* __restrict__ a,const double* __restrict__ b){
 double q=0; for(int i=0;i<n;++i)q+=a[i]*b[i];return q;
}
inline void sub(int n,double* __restrict__ a,const double* __restrict__ b,double z){
 for(int i=0;i<n;i++)a[i]-=z*b[i];
}
struct XY {double x,y;};
struct Solver{
 int n,na,m,k,aw,ah,mask;
 vector<double> cur,g,prior,co,si,rad,dr,lock;
 vector<pair2> pairs;
 double eps,alpha,maxgap,fcur;
 bool fixs;
 double val(double*x,double*y){
  double S=x[m-1];
  double f=alpha*S,mx=0,ds=alpha;
  double e=eps*eps;
  for(int i=0;i<n;++i){
   double w=S+(i<na?aw:k-aw),h=S+(i<na?ah:k-ah);
   double* u=x+3*i,*v=y+3*i;
   double s=sin(u[2]),c=cos(u[2]);
   si[i]=s;co[i]=c;
   double ca=sqrt(c*c+e),sa=sqrt(s*s+e);
   double r=0.5*(ca+sa),d=0.5*c*s*(1/sa-1/ca);
   rad[i]=r;dr[i]=d;
   double wx=max(0.,r-u[0]),wy=max(0.,r-u[1]),vx=max(0.,r+u[0]-w),vy=max(0.,r+u[1]-h);
   v[0]=vx-wx;v[1]=vy-wy;v[2]=(vx+wx+vy+wy)*d;
   ds-=vx+vy;
   f+=0.5*(wx*wx+wy*wy+vx*vx+vy*vy);
   mx=max(mx,max(max(wx,vx),max(wy,vy)));
  }
  bool update=pairs.empty()||fabs(S-prior[m-1])>.10;
  if(!update)for(int i=0;i<n;++i)if(fabs(x[3*i]-prior[3*i])>.105||fabs(x[3*i+1]-prior[3*i+1])>.105){update=true;break;}
  if(update){
   memcpy(prior.data(),x,sizeof(double)*m);
   pairs.clear();
   for(int i=0;i<n;++i){
    for(int j=i+1;j<n;++j){
     bool cross=i<na&&j>=na;
     double dx=(cross?k+S-x[3*j]:x[3*j])-x[3*i];
     double dy=(cross?k+S-x[3*j+1]:x[3*j+1])-x[3*i+1];
     if(dx*dx+dy*dy<3.51)pairs.push_back({i,j});
    }
   }
  }
  for(const auto &ij:pairs){
   int i=ij.i,j=ij.j;
   bool cross=i<na&&j>=na;
   double dx=(cross?k+S-x[3*j]:x[3*j])-x[3*i];
   double dy=(cross?k+S-x[3*j+1]:x[3*j+1])-x[3*i+1];
   if(dx*dx+dy*dy>2.01)continue;
   double a=co[i],b=si[i],c=co[j],d=si[j];
   double u=dx*a+dy*b,v=dy*a-dx*b,p=dx*c+dy*d,q=dy*c-dx*d;
   double su=max(abs(u),abs(v)),sp=max(abs(p),abs(q)),z=max(su,sp);
   double cv=c*a+d*b,sv=d*a-b*c;
   double ca=sqrt(cv*cv+e),sa=sqrt(sv*sv+e);
   double o=.5*(1+ca+sa)-z;
   if(o<=0)continue;
   double nz,ex,ey;
   if(su>=sp){
    if(abs(u)>=abs(v)){nz=copysign(o,u);ex=a*nz;ey=b*nz;}
    else {nz=copysign(o,v);ex=-b*nz;ey=a*nz;}
    y[3*i+2]+=dy*(-ex)+dx*ey;
   } else{
    if(abs(p)>=abs(q)){nz=copysign(o,p);ex=c*nz;ey=d*nz;}
    else {nz=copysign(o,q);ex=-d*nz;ey=c*nz;}
    y[3*j+2]+=dy*(-ex)+dx*ey;
   }
   double dd=o*.5*cv*sv*(1/sa-1/ca);
   y[3*i+2]-=dd;y[3*j+2]+=dd;
   y[3*i]+=ex;y[3*i+1]+=ey;
   if(cross){y[3*j]+=ex;y[3*j+1]+=ey;ds-=(ex+ey);}
   else{y[3*j]-=ex;y[3*j+1]-=ey;}
   f+=.5*o*o;mx=max(mx,o);
  }
  for(int i=0;i<n;i++)if(lock[i])y[3*i+2]=0;
  y[m-1]=fixs?0.:ds;
  maxgap=mx;
  return f;
 }
 int minimize(int iters,double tol,int H=12){
  vector<double> s(H*m),y(H*m),r(H),a(H),p(m),trial(m),gt(m);
  int h=0,tail=0,count=0;
  double f=val(cur.data(),g.data()),gamma=0.25;
  double minchange=tol*tol;
  int stall=0;
  for(int iter=0;iter<iters;++iter){
   if(dot(m,g.data(),g.data())<minchange)break;
   count++;
   p=g;
   for(int j=0;j<h;++j){
    int i=(tail-1-j+H)%H;
    a[i]=r[i]*dot(m,p.data(),s.data()+i*m);
    sub(m,p.data(),y.data()+i*m,a[i]);
   }
   for(double &u:p)u*=gamma;
   for(int j=h-1;j>=0;--j){
    int i=(tail-1-j+H)%H;
    double beta=r[i]*dot(m,p.data(),y.data()+i*m);
    sub(m,p.data(),s.data()+i*m,beta-a[i]);
   }
   double slope=dot(m,p.data(),g.data()),beta=1,fn;
   for(int b=0;b<18;++b){
    for(int i=0;i<m;i++)trial[i]=cur[i]-beta*p[i];
    fn=val(trial.data(),gt.data());
    if(fn<=f-1e-4*beta*slope)break;
    double scale=.5*beta*slope/(fn-f+beta*slope);
    beta*=max(.10,min(.50,scale));
   }
   if(fn>f){h=0;gamma=.18;if(++stall>=3)break;continue;}
   if(f-fn<minchange*.04){if(++stall>=5)break;}else stall=0;
   double *sx=s.data()+m*tail,*yx=y.data()+m*tail;
   for(int i=0;i<m;i++){sx[i]=trial[i]-cur[i];yx[i]=gt[i]-g[i];}
   double sy=dot(m,sx,yx),yy=dot(m,yx,yx);
   if(sy>1e-20&&sy>1e-10*yy){
    gamma=min(2.,sy/yy);r[tail]=1./sy;
    tail=(tail+1)%H;h=min(H,h+1);
   }else if(h==H)--h;
   f=fn;cur.swap(trial);g.swap(gt);
  }
  fcur=f;
  return count;
 }
};
extern "C" int run(double*x,int n,int na,int k,int aw,int ah,int lock,int fixs,double*steps,int nsteps,double*res){
 Solver s;s.n=n;s.na=na;s.k=k;s.aw=aw;s.ah=ah;s.m=3*n+1;s.fixs=fixs;
 s.cur.assign(x,x+s.m);s.g.resize(s.m);s.prior.resize(s.m);
 s.co.resize(n);s.si.resize(n);s.rad.resize(n);s.dr.resize(n);s.lock.resize(n);
 for(int i=0;i<n;i++){
  if(lock==2|| (lock==1&&fabs(x[3*i+2])<1e-6)){s.lock[i]=1;if(lock==1)s.cur[3*i+2]=0;}
 }
 int count=0;
 for(int k=0;k<nsteps;++k){
  s.alpha=steps[4*k];s.eps=steps[4*k+1];
  int iter=s.minimize((int)steps[4*k+2],steps[4*k+3]);
  count+=iter;
  res[4*k]=s.cur[s.m-1];res[4*k+1]=s.fcur-s.alpha*s.cur[s.m-1];res[4*k+2]=s.maxgap;res[4*k+3]=iter;
 }
 memcpy(x,s.cur.data(),s.m*sizeof(double));return count;
}
