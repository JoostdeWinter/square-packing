#include <bits/stdc++.h>
using namespace std;
struct Pt {double x,y,t;};
using Vec=vector<Pt>;
struct Rot {double t,c,s,r;Rot(double a=0):t(a),c(cos(a)),s(sin(a)),r((c+abs(s))/2){}};
constexpr int MAXA=23,MAXW=11,MAXT=42,MAXK=110;
constexpr double DEG=M_PI/180,INF=1e6;
struct Row{
 double x,y,c,s,t,step;
 int m; Row*pred;
 void collect(Vec &a,bool horiz)const{
  for(const Row*p=this;p;p=p->pred)for(int j=0;j<p->m;++j){
   double X=p->x+j*p->step*p->c,Y=p->y+j*p->step*p->s;
   a.push_back(horiz?Pt{Y,X,-p->t}:Pt{X,Y,p->t});
  }
 }
};
struct Geometry{
 int m;
 Rot r;
 double x,l,u;
};
struct St{double value=-INF;Row best{};};
struct Solver{
 double L,step,eps,grid,cap;
 int wid,nt;
 vector<pair<double,double>> top,bot;
 vector<Rot> angles,term;
 St dp[MAXK][MAXA],finals[MAXK][MAXT];
 int nG=0,steps=0;
 void profile(int k,double l,double d,double e,double g,double xcap, int w,int n,int na,double*ang,int nq,double*query,const Vec&obst,int nbot,bool horiz){
  L=l;step=d;eps=e;grid=g;cap=xcap;wid=w;nt=n;
  map<double,double> lower,upper;
  int i=0;
  for(auto p:obst){
   if(horiz)swap(p.x,p.y);
   if(i++<nbot)lower[p.x]=max(lower[p.x],p.y);
   else {double &a=upper[p.x];a=a<1e-6?p.y:min(a,p.y);}
  }
  top=vector<pair<double,double>>(upper.begin(),upper.end());
  bot=vector<pair<double,double>>(lower.begin(),lower.end());
  for(int j=0;j<na;j++)angles.emplace_back(ang[j]*DEG);
  for(int j=0;j<nq;j++)term.emplace_back((horiz?90-query[j]:query[j])*DEG);
 }
 bool bound(const Rot&r,int m,double x,double&lo,double&hi){
  double c=r.c,s=r.s,R=.5+r.r-eps,len=(m-1)*step,tx=len*c,ty=len*s;
  double wall=r.r-.36*eps;
  if(x+tx>L-wall+1e-8||x<wall-1e-8)return false;
  lo=wall-min(0.,ty);hi=L-wall-max(0.,ty);
  for(auto [X,Y]:top){
   double a=x-X;
   if(a<=-R-tx+1e-8||a>=R-1e-8)continue;
   double v=max(-R-max(0.,ty),(a*s-R)/c);
   if(s>1e-8)v=max(v,(-R-len-c*a)/s);
   else if(s<-1e-8)v=max(v,(R-c*a)/s);
   hi=min(hi,Y+v);
  }
  for(auto [X,Y]:bot){
   double a=x-X;
   if(a<=-R-tx+1e-8||a>=R-1e-8)continue;
   double v=min(R-min(0.,ty),(a*s+R)/c);
   if(s>1e-8)v=min(v,(R-c*a)/s);
   else if(s<-1e-8)v=min(v,(-R-len-c*a)/s);
   lo=max(lo,Y+v);
  }
  return lo<=hi+1e-8;
 }
 void run(const double*anchor){
  int A=angles.size(),Z=term.size();
  for(int j=0;j<A;j++)dp[0][j].value=anchor[j];
  for(int k=0;k<=nt;k++)for(int j=0;j<Z;j++)finals[k][j].value=-INF;
  vector<Geometry> choices;
  for(auto &r:angles){
   for(int m=wid;m>0;--m){
    double R=.5+r.r-eps,len=(m-1)*step,tx=len*r.c,wall=r.r-.36*eps;
    double x1=min(L-wall-tx,cap-tx);
    vector<double> px{wall,x1};
    for(auto [X,Y]:top){px.push_back(X-R-tx);px.push_back(X+R);}
    for(auto [X,Y]:bot){px.push_back(X-R-tx);px.push_back(X+R);}
    for(double x=wall+grid;x<x1;x+=grid)px.push_back(x);
    sort(px.begin(),px.end());px.erase(unique(px.begin(),px.end(),[](double a,double b){return abs(a-b)<1.e-6;}),px.end());
    for(double x:px){
     double lo,hi;
     if(x<=x1+1e-8&&bound(r,m,x,lo,hi))choices.push_back({m,r,x,lo,hi});
    }
   }
  }
  nG=int(choices.size());
  struct Opt{
   double high[MAXA],low[MAXA],edge[MAXT],proj[MAXA];
   int m;
  };
  vector<Opt> opts(choices.size());
  for(int i=0;i<nG;i++){
   auto &o=opts[i];auto &row=choices[i];o.m=row.m;
   auto coeff=[&](Rot a,bool up){
    auto r=row.r;double dc=r.c*a.c+r.s*a.s,ds=r.s*a.c-r.c*a.s;
    return a.s*row.x + (up?-.5:.5)*step*(abs(dc)+abs(ds)) - (row.m-1)*step*(up?max(ds,0.):min(ds,0.));
   };
   for(int j=0;j<A;j++)o.high[j]=coeff(angles[j],true),o.low[j]=coeff(angles[j],false);
   for(int j=0;j<Z;j++)o.edge[j]=coeff(term[j],false);
  }
  for(int count=0;count<=nt;count++){
   for(int i=0;i<nG;i++){
    auto &o=opts[i];int K=count+o.m;
    if(K>nt)continue;
    auto &row=choices[i];
    double y=-INF;int u=0;
    for(int j=0;j<A;j++){
     double q=(dp[count][j].value+o.high[j])/angles[j].c;
     if(q>y){y=q;u=j;}
    }
    if(y<row.l-1.e-9)continue;
    y=min(y,row.u);steps++;
    Row save{row.x,y,row.r.c,row.r.s,row.r.t,step,row.m,count?&dp[count][u].best:nullptr};
    for(int j=0;j<A;j++){
     double q=angles[j].c*y-o.low[j];auto &dst=dp[K][j];
     if(q>dst.value){dst.value=q;dst.best=save;}
    }
    if(K<nt/5)continue;
    for(int j=0;j<Z;j++){
     double q=term[j].c*y-o.edge[j];auto&dst=finals[K][j];
     if(q>dst.value){dst.value=q;dst.best=save;}
    }
   }
  }
 }
};
struct Pick{double gap,actual,loss;int k,j;};
double realgap(const Vec&a,const Vec&b,double&loss){
 double best=INF;loss=0;
 for(auto &p:a){Rot r(p.t);for(auto&q:b){
 double x=p.x-q.x,y=p.y-q.y;
 if(x*x+y*y>4.5)continue;
 Rot z(q.t);double g=max({abs(r.c*x+r.s*y),abs(r.c*y-r.s*x),abs(z.c*x+z.s*y),abs(z.c*y-z.s*x)})-.5*(1+abs(r.c*z.c+r.s*z.s)+abs(r.c*z.s-r.s*z.c));
 best=min(best,g);if(g<0)loss+=g*g;
 }}
 return best;
}
extern "C" int run(double L,double step,double eps,double grid,double*cap,int*wid,int n,int na1,double*a1,int na2,double*a2,int nq,double*query,int nobs,int nbot,double*p,double*meta,int keep,double*out,double*upperA,double*upperB,double*coef){
 auto A=make_unique<Solver>();auto B=make_unique<Solver>();Vec axis;
 for(int i=0;i<nobs;i++)axis.push_back({p[3*i],p[3*i+1],0});
 A->profile(0,L,step,eps,grid,cap[0],wid[0],n,na1,a1,nq,query,axis,nbot,false);
 B->profile(0,L,step,eps,grid,cap[1],wid[1],n,na2,a2,nq,query,axis,nbot,true);
 A->run(upperA);B->run(upperB);
 meta[0]=A->nG;meta[1]=B->nG;meta[2]=A->steps;meta[3]=B->steps;
 vector<Pick> ans;
 for(int i=1;i<n;i++)for(int j=0;j<nq;j++){
  St &x=A->finals[i][j],&y=B->finals[n-i][j];
  double gap=x.value+y.value;
  if(gap<-400||i<coef[0]||i>coef[1])continue;
  Vec a,b;x.best.collect(a,false);y.best.collect(b,true);
  double loss=0,z=realgap(a,b,loss);
  ans.push_back({gap,z,loss,i,j});
 }
 sort(ans.begin(),ans.end(),[](auto&a,auto&b){return a.loss==b.loss?a.gap>b.gap:a.loss<b.loss;});
 int count=0;
 for(int q=0;q<int(ans.size())&&count<keep;q++){
  auto &z=ans[q];
  int i=z.k,j=z.j;
  bool dupe=false;
  for(int u=0;u<q;u++)if(ans[u].k==i&&abs(ans[u].loss-z.loss)<1.e-8){dupe=true;break;}
  if(dupe)continue;
  Vec a;A->finals[i][j].best.collect(a,false);B->finals[n-i][j].best.collect(a,true);
  meta[4+count*5]=z.gap;meta[5+count*5]=z.actual;meta[6+count*5]=z.loss;meta[7+count*5]=i;meta[8+count*5]=query[j];
  for(auto p:a){*out++=p.x;*out++=p.y;*out++=p.t;}count++;
 }
 return count;
}
