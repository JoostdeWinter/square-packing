#include "opt.cpp"
using std::min;using std::max;
struct Layout{
 int m=0,gx=0,gy=0,n=0;
 double x0,y0,left,r,t,c,s;
 Pt tile[M];
 int g[M];
 int cols[4][35],q[4][35],w[4],h[4];
 bool read(const char*line,double S){
  istringstream f(line);double av,deg;
  if(!(f>>n>>av>>gx>>gy>>deg>>x0>>y0))return false;
  t=deg*M_PI/180;c=cos(t);s=sin(t);r=S*.5;
  for(int j=0;j<4;j++){
   string a;f>>a;int i=a.find(':');if(i<=0||i>32||(int)a.size()-i-1>33)return false;
   w[j]=i;h[j]=int(a.length())-i-1;
   for(int k=0;k<w[j];k++)cols[j][k]=a[k]-'A';
   for(int k=0;k<h[j];k++)q[j][k]=a[k+1+i]-'A';
  }
  return true;
 }
 void add(double x,double y,int id,int j,bool centered=false){
  while(j-->0){swap(x,y);x=-x;}
  if(centered){x+=x0;y+=y0;}
  if(m>=M){m=M;return;}tile[m]={x,y,id<0?0:-t};
  g[m++]=id;
 }
 void construct(){
  for(int i=0;i<gx;i++)for(int j=0;j<gy;j++){
   double u=i-.5*(gx-1),v=j-.5*(gy-1);
   add(c*u+s*v,c*v-s*u,0,0,true);
  }
  double px=x0,py=y0;
  for(int j=0;j<4;j++){
   for(int i=0;i<w[j];i++)for(int k=0;k<cols[j][i];k++)add(r-i-.5,r-k-.5,-1,j);
   int P=j%2?gy:gx,Q=j%2?gx:gy,L=(j+3)%4;
   for(int i=0;i<h[j];i++){
    int len=q[j][i];if(len<=0)continue;
    double u=.5*(P+1)+i;
    double d=.5*(1+c+s)-.025;
    double hi=(r-px-(d-.5)-u*c)/s,lo=-100.;
    auto bound=[&](double X,double Y,bool top){
     X-=px;Y-=py;
     double ur=X*c-Y*s,vr=X*s+Y*c;
     if(abs(ur-u)>=d)return;
     double a=max({vr-d,(X-d-u*c)/s,(Y-d+u*s)/c});
     double b=min({vr+d,(X+d-u*c)/s,(Y+d+u*s)/c});
     if(a>=b)return;
     if(top)hi=min(hi,a);else lo=max(lo,b);
    };
    for(int col=0;col<w[j];col++)for(int row=0;row<cols[j][col];row++)bound(r-col-.5,r-row-.5,true);
    for(int col=0;col<w[L];col++)for(int row=0;row<cols[L][col];row++)bound(r-row-.5,col+.5-r,false);
    lo=max(lo,-(Q-1)*.5-.75);hi=min(hi,(Q-1)*.5+1.15+i*.55)-len+1;
    double start=.5*(lo+hi);
    if(lo<=hi)start=i>0?lo+.02*(hi-lo):min(hi,max(lo,1-u));
    for(int k=0;k<len;k++){
     double v=start+k;
     add(c*u+s*v,c*v-s*u,i+1,j,true);
    }
   }
   swap(px,py);py=-py;
  }
 }
 double stage(double S,double*out,int level){
  if(m!=n)return 1e4;
  int grp[M];double p[M*3];
  memcpy(p,tile,sizeof(double)*3*n);
  fill(grp,grp+n,-1);
  double f=minimize(n,p,grp,S,0,0,0,0);
  if(level==0&&f>.4)return f;
  if(level>=0){
    minimize(n,p,grp,S,0,0,level==0?32:75,0);
    for(int i=0;i<n;i++)if(g[i]>=0)grp[i]=0;
    f=minimize(n,p,grp,S,0,0,level==0?62:205,0);
  }
  if(level>=1){
   for(int i=0;i<n;i++)if(g[i]>=0)grp[i]=i;
   f=minimize(n,p,grp,S,.0006,0,165,0);
  }
  if(level>=2){
   for(int i=0;i<n;i++)grp[i]=i;
   f=minimize(n,p,grp,S,.00009,0,510,0);
   f=minimize(n,p,grp,S,.000009,0,740,0);
  }
  if(level>=1)f=minimize(n,p,grp,S,0,0,0,0);
  for(int i=0;i<3*n;i++)out[i]=p[i]+(i%3==2?0:r);
  return f;
 }
};
extern "C" double fit(const char*line,double L,double*out,int level){
 Layout q;
 if(!q.read(line,L))return 1e6;
 q.construct();return q.stage(L,out,level);
}
