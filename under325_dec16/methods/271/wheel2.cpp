#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <utility>
#include <algorithm>
#include <vector>
#include <string>
#include <unordered_map>
#include <array>
#include <random>
#include <ctime>
using namespace std;
constexpr int mx=20,ma=10,ms=120;
int K,N,gx,gy,wmin,wmax,hmin,hmax,debug;
double L,R,t,c,s,x,y,slack=.025,cut=.23;
struct F{int n=0,w=0,h=0;unsigned char z[mx]={};};
vector<F> profiles;
void gen(F f,int w){
 if(f.w<0||f.w>=mx)return;
 if(f.w==w){profiles.push_back(f);return;}
 int k=f.w;
 f.w++;
 int hi=k?f.z[k-1]:hmax;
 int lo=k?max({hi-1-(k+1==w),f.h-5,3,w-3}):hmin;
 if(k==1&&K>=14&&f.h>K/2-1)hi--;
 for(int h=lo;h<=hi;h++){
  f.z[k]=h;if(!k)f.h=h;
  if(k>0&&(k+1.0<h*-1+f.h||f.h-h<.24*k-.55))continue;
  f.n+=h;gen(f,w);f.n-=h;
 }
}
struct Flt{
 double v[ma];
 void fill(double x){std::fill(v,v+ma,x);}
 void maxv(const Flt&z){for(int i=0;i<ma;i++)v[i]=max(v[i],z.v[i]);}
 void minv(const Flt&z){for(int i=0;i<ma;i++)v[i]=min(v[i],z.v[i]);}
};
struct State{int w;Flt lo;};
struct Candidate{int idx,st;Flt hi;double cost;};
struct Table{
 double px,py;
 int m,n,k;
 Flt ub,lb,wall,hi[mx][mx],lo[mx][mx],tail[mx][mx],tail2[mx][mx];
 int hlim[mx];
 double err[mx][mx];
 vector<State> state;
 vector<Candidate> cand;
 double proj(double u,double X,double Y,bool high){
  X-=px;Y-=py;
  double d=.5*(1+c+s)-slack;
  double p=X*c-Y*s,q=X*s+Y*c;
  double out=high?100:-100;
  if(abs(p-u)>=d)return out;
  double l=max({q-d,(X-d-u*c)/s,(Y-d+u*s)/c});
  double h=min({q+d,(X+d-u*c)/s,(Y+d+u*s)/c});
  if(l>=h)return out;
  return high?l:h;
 }
 void setup(int j){
  m=(j%2?gy:gx);n=(j%2?gx:gy);
  px=x;py=y;
  for(int z=0;z<j;z++){swap(px,py);py=-py;}
  k=min(ma,(K-m+2)/2);
  ub.fill(100);lb.fill(-100);wall.fill(100);
  for(int i=0;i<k;i++){
   double u=.5*(m+1)+i;
   wall.v[i]=(R-px-.5*(c+s)+slack-u*c)/s;
   ub.v[i]=min(wall.v[i],n*.5+.52+i*.72);
   lb.v[i]=-n*.5+.02;
  }
  for(int a=0;a<wmax;a++){
   hlim[a]=0;err[a][0]=0;
   hi[a][0].fill(100);lo[a][0].fill(-100);
   for(int b=0;b<hmax;b++){
    double X=R-a-.5,Y=R-b-.5;
    double U=(X-px)*c-(Y-py)*s,V=(X-px)*s+(Y-py)*c;
    double core=min({(m+c+s)*.5-abs(U),(n+c+s)*.5-abs(V),.5*(m*c+n*s+1)-abs(X-px),.5*(m*s+n*c+1)-abs(Y-py)});
    if(core>.14)hlim[a]=min(hlim[a],b);
    if(core<=.14&&hlim[a]==b)hlim[a]=b+1;
    err[a][b+1]=err[a][b]+pow(max(0.,core-.015),2);
    hi[a][b+1]=hi[a][b];lo[a][b+1]=lo[a][b];
    for(int i=0;i<k;i++){
     double u=.5*(m+1)+i;
     hi[a][b+1].v[i]=min(hi[a][b+1].v[i],proj(u,X,Y,true));
     lo[a][b+1].v[i]=max(lo[a][b+1].v[i],proj(u,Y,-X,false));
    }
   }
  }
  for(int w=wmin;w<=wmax;w++){
   tail[w][0].fill(-100);tail2[w][0].fill(-100);
   for(int z=0;z<K-1-w-hmin;z++){
    tail[w][z+1]=tail[w][z];tail2[w][z+1]=tail2[w][z];
    for(int i=0;i<k;i++)tail2[w][z+1].v[i]=max(tail2[w][z].v[i],proj(.5*(m+1)+i,R-1.5,-R+w+z+.5,false));
    for(int i=0;i<k;i++)tail[w][z+1].v[i]=max(tail[w][z].v[i],proj(.5*(m+1)+i,R-.5,-R+w+z+.5,false));
   }
  }
 }
 void filter(const Table &next){
  state.clear();cand.clear();
  unordered_map<unsigned long long,int> states;
  for(int z=0;z<(int)profiles.size();z++){
   auto &f=profiles[z];
   Flt h=ub,l=next.lb;double penalty=0;
   bool ok=true;
   for(int a=f.w-1;a>=0;a--){
    int b=f.z[a];
    if(b>hlim[a]){ok=false;break;}
    penalty+=err[a][b];h.minv(hi[a][b]);l.maxv(next.lo[a][b]);
   }
   if(!ok)continue;
   unsigned long long key=f.w;
   for(int i=0;i<next.k;i++)key=key*1000003u+(int)round(1e4*l.v[i]);
   auto p=states.emplace(key,(int)state.size());int st=p.first->second;
   if(p.second)state.push_back({f.w,l});
   cand.push_back({z,st,h,penalty});
  }
  if(state.size()>ms){fprintf(stderr,"excess %ld\n",state.size());exit(1);}
 }
} A[4];
struct Link{
 float score;
 int prof,nt,du,num;
 unsigned char q[ma];
};
Link E[4][ms][ms];
void calc(int j){
 auto &b=A[j],&a=A[(j+3)%4];
 for(int i=0;i<(int)a.state.size();i++){
  for(int r=0;r<(int)b.state.size();r++)E[j][i][r].score=-1e9;
  auto &u=a.state[i];int w=u.w;
  Flt low[mx];
  for(int v=0;v<=K-1-w-hmin;v++){low[v]=u.lo;low[v].maxv(b.tail[w][v]);}
  for(auto &d:b.cand){
   auto &f=profiles[d.idx];
   int z=K-1-w-f.h;
   if(z<0||z>4)continue;
   for(int du=0;du<=z;du++){
   Flt lo=low[z];lo.maxv(b.tail2[w][du]);auto &hi=d.hi;
   int count=f.n+z+du;double cost=2*d.cost;
   Link l;
   for(int k=0;k<b.k;k++){
    double wv=hi.v[k]-lo.v[k]+1;
    int q=wv<.5?0:min(b.n+1+(k>0),int(wv+cut-.035));
    l.q[k]=q;
    if(q>0){
     count+=q;
     double e=max(q+.04-wv,0.);
     cost+=e*e;
     if(!k){
      double u=max({0.,q-1+lo.v[k]-(b.n-1)*.5,q-1-hi.v[k]-(b.n-1)*.5});
      cost+=.002*u*u;
     }
    }
   }
   float score=count-cost/(cut*cut);
   auto &v=E[j][i][d.st];
   if(score>v.score){l.score=score;l.prof=d.idx;l.nt=z;l.du=du;l.num=count;v=l;}
   }
  }
 }
}
struct Cycle{
 double theta,dx,dy;
 float score;int m,n,count;
 Link p[4];
 string code;
 void record(int*a,float f){
  count=gx*gy;theta=t;dx=x;dy=y;m=gx;n=gy;score=f;code="";
  string fs[4];
  for(int j=0;j<4;j++){
   p[j]=E[j][a[j]][a[(j+1)%4]];
   count+=p[j].num;
  }
  for(int j=0;j<4;j++){
   auto &v=p[j];auto &F=profiles[v.prof];
   for(int i=0;i<F.w;i++)fs[j]+=char('A'+F.z[i]);
   fs[j]+=string(p[(j+1)%4].du,'C');fs[j]+=string(p[(j+1)%4].nt-p[(j+1)%4].du,'B');fs[j]+=':';
   for(int k=0;k<A[j].k;k++)fs[j]+=char('A'+v.q[k]);
   fs[j]+=' ';
  }
  for(int j=0;j<4;j++){
   string c=to_string(j%2?n:m)+" "+to_string(j%2?m:n)+" ";
   for(int k=0;k<4;k++)c+=fs[(k+j)%4];
   if(!j||c<code)code=c;
  }
 }
 void print(){
  printf("%d %.6f %d %d %.5f %.6f %.6f ",count,score,m,n,theta,dx,dy);
  for(int j=0;j<4;j++){
   auto &v=p[j];auto &f=profiles[v.prof];
   for(int i=0;i<f.w;i++)putchar('A'+f.z[i]);
   for(int i=0;i<p[(j+1)%4].nt;i++)putchar(i<p[(j+1)%4].du?'C':'B');
   putchar(':');
   int k=min(ma,(K-(j%2?n:m)+2)/2);
   for(int i=0;i<k;i++)putchar('A'+v.q[i]);
   putchar(' ');
  }putchar('\n');
 }
};
unordered_map<string,Cycle> best;
void solve(){
 c=cos(t*M_PI/180);s=sin(t*M_PI/180);
 for(int j=0;j<4;j++)A[j].setup(j);
 for(int j=0;j<4;j++)A[j].filter(A[(j+1)%4]);
 for(int j=0;j<4;j++)calc(j);
 if(debug)for(int j=0;j<4;j++)fprintf(stderr,"%d %ld profiles %ld states\n",j,A[j].cand.size(),A[j].state.size());
 int m=A[3].state.size(),n=A[0].state.size(),p=A[1].state.size(),q=A[2].state.size();
 float fx[ms][ms];int fw[ms][ms];
 for(int k=0;k<p;k++)for(int i=0;i<m;i++){
  float val=-1e12;int r=-1;
  for(int l=0;l<q;l++){
   float w=E[2][k][l].score+E[3][l][i].score;
   if(w>val){val=w;r=l;}
  }
  fx[k][i]=val;fw[k][i]=r;
 }
 for(int i=0;i<m;i++){
  for(int k=0;k<p;k++){
   float val=-1e12;int r=-1;
   for(int j=0;j<n;j++){
    float w=E[0][i][j].score+E[1][j][k].score;
    if(w>val){val=w;r=j;}
   }
   val+=gx*gy+fx[k][i];
   if(val<N-1.2&&!debug)continue;
   if(val<N-6)continue;
   int st[4]={i,r,k,fw[k][i]};Cycle h;h.record(st,val);
   if(h.count!=N&&!debug)continue;
   auto a=best.find(h.code);
   if(a==best.end()||a->second.score<val)best[h.code]=h;
  }
 }
}
int main(int argc,char**argv){
 N=atoi(argv[1]);L=atof(argv[2]);K=round(L);R=L*.5;
 wmin=max(2,K/2-5);wmax=K/2-1;hmin=K/2-1;hmax=min(K-3,K/2+2);
 for(int w=wmin;w<=wmax;w++)gen(F{},w);
 fprintf(stderr,"%ld profiles\n",profiles.size());
 int tries=atoi(argv[3]);mt19937_64 gen(atoi(argv[4]));
 auto uni=[&](double l,double h){return uniform_real_distribution<double>(l,h)(gen);};
 if(!tries){
  gx=gy=7;t=19.85;x=-.546;y=-.522;debug=1;solve();
 }else for(int r=0;r<tries;r++){
  gx=uniform_int_distribution<int>(max(2,K/2-5),K/2)(gen);gy=max(2,gx-uniform_int_distribution<int>(0,2)(gen));
  t=uni(13.,29.);x=uni(-.95,.95);y=uni(-.95,.95);
  if(r%5!=0){
    int u=r%4;gx=uniform_int_distribution<int>(max(2,K/2-5),K/2-1)(gen);gy=(r%5==1?gx-1:gx);
    double B=K>=17?.52:.49;
    x=uni(-.155,.155)-(u%2?B:0.);y=uni(-.155,.155)-(u/2?B:0.);
    if(r%3==0)t=(K>=17?19.9:25.6)+uni(-1.5,1.5);
    if(r%3==1)t=(K>=17?24.7:23.)+uni(-1.8,1.8);
  }
  if(argc>5&&atoi(argv[5])==1){
   t=uni(15.5,26.8);gx=gy=uniform_int_distribution<int>(5,7)(gen);
   x=uni(-.68,-.34);y=uni(-.68,-.34);
  }
  if(gx==gy){x=-abs(x);y=-abs(y);}
  cut=uni(.12,.235);slack=uni(.005,.031);
  solve();
  if((r+1)%1000==0)fprintf(stderr,"%d %.4g seconds %ld cycles\n",r+1,double(clock())/CLOCKS_PER_SEC,best.size());
 }
 vector<Cycle> out;
 for(auto &q:best)out.push_back(q.second);
 sort(out.begin(),out.end(),[](auto&a,auto&b){return a.score>b.score;});
 for(auto &r:out)r.print();
}
