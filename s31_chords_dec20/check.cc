// A new checker for the 33-mark reduction. No search program or verdict rows are linked.
#include <algorithm>
#include <array>
#if defined(__linux__)
#include <sys/resource.h>
#endif
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <cstdint>
#include <ctime>
#include <fstream>
#include <iostream>
#include <vector>
#include <string>
#include <stdexcept>
#include <numeric>
#include <memory>
#include <iomanip>
#include <sstream>
#include <set>
#include <utility>
using namespace std;
using ll=long long;
using bits=uint64_t;
using wide=__int128;
constexpr int U=6000000,D=1000000,N=33;
#ifndef BINS
#define BINS 64
#endif
constexpr int B=BINS,R=4*B,step=64/B;
static_assert(B==64);
constexpr ll INF=1LL<<56;
#define each(j,b) for(bits loop_##j=(b),j;loop_##j&&((j=__builtin_ctzll(loop_##j)),true);loop_##j&=loop_##j-1)
constexpr bits bit(int i){return bits(1)<<i;}
struct Pt{int x,y; bool operator<(Pt b)const{return x==b.x?y<b.y:x<b.x;} bool operator==(Pt b)const{return x==b.x&&y==b.y;}};
ll det(Pt a,Pt b){return ll(a.x)*b.y-ll(a.y)*b.x;}
Pt operator-(Pt a,Pt b){return {a.x-b.x,a.y-b.y};}
ll dot(Pt a,Pt b){return ll(a.x)*b.x+ll(a.y)*b.y;}
using Poly=vector<Pt>;
struct HP{Pt a;ll c;};
struct Box{int x0,x1,y0,y1;};
Box bbox(const Poly&p){
 int l=U+1,r=-1,b=U+1,t=-1;
 for(Pt v:p){l=min(l,v.x);r=max(r,v.x);b=min(b,v.y);t=max(t,v.y);}
 return {l,r,b,t};
}
void hull(Poly& p,Poly& q){
 sort(q.begin(),q.end());q.erase(unique(q.begin(),q.end()),q.end());
 if(q.size()<3){p.assign(q.begin(),q.end());return;}
 p.clear();
 auto put=[&](Pt x,int at){int n=p.size();while(n>at&&det(p[n-1]-p[n-2],x-p[n-1])<=0)--n;
 p.resize(n);p.push_back(x);};
 for(Pt v:q)put(v,1);
 int s=p.size();
 for(int j=int(q.size())-2;j>=0;j--)put(q[j],s);
 p.pop_back();
}
Poly tmp;
void crossing(Pt a,Pt b,ll u,ll v){
 // Outward enclosure of the crossing a + u/v (b-a).
 auto part=[&](int x,int y){
  wide num=wide(y-x)*u;
  int off=int(num/v); ll rem=ll(num%v);
  return pair<int,int>{x+off-(rem<0),x+off+(rem>0)};
 };
 auto [x,X]=part(a.x,b.x);auto [y,Y]=part(a.y,b.y);
 tmp.push_back({x,y});if(x<X)tmp.push_back({X,y});
 if(y<Y){tmp.push_back({x,Y});if(x<X)tmp.push_back({X,Y});}
}
bool crop(Poly&p,int a,int val) {
 auto f=[&](Pt x){int c=(a&2)?x.y:x.x; return (a&1)?val-c:c-val;};
 if(p.empty()||none_of(p.begin(),p.end(),[&](Pt x){return f(x)>0;}))return false;
 tmp.clear();Pt z=p.back();int v=f(z);
 for(Pt q:p){
  int w=f(q);if(w<=0)tmp.push_back(q);
  if(w>0&&v<0)crossing(q,z,w,w-v);
  if(w<0&&v>0)crossing(z,q,v,v-w);
  v=w;z=q;
 }
 hull(p,tmp);return true;
}
Pt norm[R],mark[N];alignas(64) ll nx[R],ny[R];int h[B],radiusMin[B];
ll lam[B][R],mid[B][2];
bits nearBy[N];
struct Frame{Pt v;int den;};
Frame frame(int k,int g){return {{g*g-k*k,2*k*g},g*g+k*k};}
// Exact supports and chord depths. All divisions here have nonnegative numerators.
void geom(){
 for(int i=0;i<B;i++){
  auto [z,d]=frame(i,B);
  for(int j=i;j<R;j+=B){norm[j]=z;nx[j]=z.x;ny[j]=z.y;z={-z.y,z.x};}
 }
 for(int k=0;k<B;k++){
  auto m=frame(2*k+1,2*B);
  auto l=frame(k,B),r=frame(k+1,B);
  auto depth=[](Frame a){ll w=a.v.x+a.v.y,b=a.den;return int((b*b+w*b-w*w)*D/(2*b*b));};
  h[k]=min(depth(l),depth(r));
  if((B+k)*(B+k)<=2*B*B&&(B+k+1)*(B+k+1)>=2*B*B)h[k]=207106;
  for(int d=0;d<R;d++){
   auto support=[&](Frame a){return (D/2)*(abs(dot(a.v,norm[d]))+abs(det(a.v,norm[d])))/a.den;};
   lam[k][d]=min(support(l),support(r));
  }
  radiusMin[k]=lam[k][0]/(B*B);
  for(int j=0;j<2;j++)mid[k][j]=dot(m.v,norm[k+j])*(D/2)/m.den;
 }
}
struct Tile{
 bits live=0;
 array<Poly,B> p;
 Box bounds[B],total;
 int l[2],r[2];
 void refresh(){
  live=0;total={U+1,-1,U+1,-1};
  l[0]=l[1]=-U;r[0]=r[1]=2*U;
  for(int k=0;k<B;k++)if(!p[k].empty()){
   live|=bit(k);auto q=bounds[k]=bbox(p[k]);
   total.x0=min(total.x0,q.x0);total.x1=max(total.x1,q.x1);
   total.y0=min(total.y0,q.y0);total.y1=max(total.y1,q.y1);
   l[0]=max(l[0],q.x1-h[k]);r[0]=min(r[0],q.x0+h[k]);
   l[1]=max(l[1],q.y1-h[k]);r[1]=min(r[1],q.y0+h[k]);
  }
 }
};
using State=array<Tile*,N>;
Tile initial[N];
void init(){
 geom();ifstream f("initial-64");
 auto read=[&](){int i;if(!(f>>i))throw runtime_error("truncated");return i;};
 auto poly=[&](){Poly v;int n=read();for(int j=0;j<n;j++)v.push_back({read(),read()});return v;};
 if(read()!=U||read()!=D||read()!=64||read()!=N)throw runtime_error("header");
 for(int i=0;i<N;i++){mark[i]=poly().at(0);}
 for(int k=0;k<64;k++){
  for(int i=0;i<12;i++){ll ignore; f>>ignore;}
  poly();
  for(Tile& t:initial){
    auto q=poly();auto &p=t.p[k/step];
    p.insert(p.end(),q.begin(),q.end());
  }
 }
 for(Tile& t:initial){
  for(int k=0;k<B;k++){
   auto& p=t.p[k];tmp=p;hull(p,tmp);
   int a=radiusMin[k];
   crop(p,0,U-a);crop(p,1,a);crop(p,2,U-a);crop(p,3,a);
  }
  t.refresh();
 }
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)if(i!=j){
  auto d=mark[i]-mark[j]; if(dot(d,d)<=ll(2350000)*2350000)nearBy[i]|=bit(j);
 }
}

ll sources=0,updates=0,pairsN=0,changes=0,shavings=0,bands=0,emptyN=0,nodes=0,failed=0,leaves=0;
// Forbidden region is the OPEN intersection dot(a,p) < c.
// Vertices on the boundary survive. For a crossing edge use its first exit.
struct Ban{
 HP f[R];int n;ll lim[4];
 bool possible(Box t)const{
  return ll(t.x0)*B*B<lim[0]&&ll(-t.x1)*B*B<lim[2]&&ll(t.y0)*B*B<lim[1]&&ll(-t.y1)*B*B<lim[3];
 }
 bool remove(const Poly&p,Poly &out)const{
  int cnt=p.size();if(cnt>2048)throw runtime_error("polygon limit");
  bool bad[2048];int ng=0;const HP *last=f;
  for(int i=0;i<cnt;i++){
   bool b=true;auto v=p[i];
   if(dot(last->a,v)>=last->c)b=false;
   else for(int j=0;j<n;j++)if(dot(f[j].a,v)>=f[j].c){last=f+j;b=false;break;}
   bad[i]=b;ng+=b;
  }
  if(!ng)return false;
  if(ng==cnt){out.clear();return true;}
  tmp.clear();
  for(int j=cnt-1,i=0;i<cnt;j=i++){
   if(!bad[i])tmp.push_back(p[i]);
   if(bad[i]!=bad[j]){
    Pt a=p[i],b=p[j];if(bad[j])swap(a,b);
    ll u=1,v=1;
    for(int q=0;q<n;q++){
     auto e=f[q];ll w=dot(e.a,b)-e.c;if(w<=0)continue;
     ll z=e.c-dot(e.a,a);
     if(wide(z)*v<wide(u)*(w+z)){u=z;v=w+z;}
    }
    if(u<v)crossing(a,b,u,v);
   }
  }
  hull(out,tmp);return true;
 }
};
// R4. A and T are lower bounds over all live bins of the source.
// C is the additional bound when source and target share a bin.
struct Arcs{
 Ban bans[B];bits ready;
 const Tile *source;
 alignas(64) ll A[R],T[R];
 ll C[B][8];
 bits active[B][4];
 void coarse() {
  // Remove redundant T planes in angular order. Restore directions at seams.
  int stack[R],sz=0;
  bits keep[4]={};
  for(int k=0;k<B;k++)for(int a=0;a<4;a++)active[k][a]=bit(k)|bit((k+1)%B);
  for(int c=0;c<R;c++)if(T[c]<INF){
   while(sz>=2){
    int a=stack[sz-2],b=stack[sz-1];
    if(c-a>=B)break;
    ll delta=det(norm[a],norm[c]);
    if(wide(delta)*(T[b]-1)<wide(det(norm[a],norm[b]))*T[c]+wide(det(norm[b],norm[c]))*T[a])break;
    --sz;
    for(int z=a;z<c;z++)active[z%B][b/B]|=bit(b%B);
   }
   stack[sz++]=c;
  }
  for(int i=0;i<sz;i++){int d=stack[i];keep[d/B]|=bit(d%B);}
  for(int k=0;k<B;k++)for(int a=0;a<4;a++)active[k][a]|=keep[a];
 }

 void start(const Tile& t){
  source=&t;ready=0;sources++;
  fill_n(A,R,INF);fill_n(T,R,INF);
  each(u,t.live){
   const auto& p=t.p[u];
   alignas(64) ll m[R];fill_n(m,R,INF);
   for(auto z:p){
    #pragma GCC ivdep
    for(int d=0;d<R;d++)m[d]=min(m[d],nx[d]*z.x+ny[d]*z.y);
   }
   for(int d=0;d<R;d++)A[d]=min(A[d],m[d]+lam[u][d]);
   for(int a=0;a<8;a++){
    int d=(u+(a&1)+(a/2)*B)%R;
    ll y=mid[u][a&1];T[d]=min(T[d],m[d]+y);C[u][a]=m[d]+2*y;
   }
  }
 }
 void make(int k){
  auto& v=bans[k];v.n=0;ready|=bit(k);
  ll lim[R];for(int d=0;d<R;d++)lim[d]=T[d]+lam[k][d];
  for(int a=0;a<8;a++){
   int d=(k+(a&1)+(a/2)*B)%R;
   lim[d]=min(lim[d],A[d]+mid[k][a&1]);
   if(source->live&bit(k))lim[d]=min(lim[d],C[k][a]);
  }
  for(int a=0;a<4;a++)v.lim[a]=lim[a*B];
  #ifdef PLAIN
  for(int d=0;d<R;d++)if(lim[d]<INF)v.f[v.n++]={norm[d],lim[d]};
  #else
  for(int a=0;a<4;a++)each(i,active[k][a]){
   int d=a*B+i;
   v.f[v.n++]={norm[d],lim[d]};
  }
  #endif
 }
} arcs;
struct Cut{int j,a,v;};
// Descendants copy a tile before the first write. The parent stays valid.
struct Layer{
 State t;Tile storage[N];bits changed;
 void start(State base){t=base;changed=0;}
 Tile& edit(int i){if(!(changed&bit(i))){storage[i]=*t[i];t[i]=&storage[i];changed|=bit(i);}return *t[i];}
 bool cut(Cut c,int b){
  auto [i,a,v]=c;Tile &w=edit(i); bool diff=false;
  each(k,w.live){
   if(a<4){if(crop(w.p[k],a+b,v))diff=true;}
   else if(b==0?int(k)*step>=v:(int(k)+1)*step<=v){w.p[k].clear();diff=true;}
  }
  w.refresh();return diff;
 }
};
Layer space[100];bits mask;

// Sweep open intervals. Ends sort before starts at a tie. A five-fold
// overlap forbids the corresponding open strip for any sixth square.
bool cap5(Layer&s,bits&todo){
 for(int axis=0;axis<2;axis++){
  int ev[66],n=0;
  each(i,mask){
   Tile &t=*s.t[i];if(t.l[axis]<t.r[axis]){
    ev[n++]=2*t.l[axis]+1;ev[n++]=2*t.r[axis];
   }
  }
  if(n<10)continue;
  sort(ev,ev+n);int count=0;
  for(int z=0;z<n;z++){
   if(!(ev[z]&1)){count--;continue;}
   if(++count>=6){bands++;return true;}
   if(count!=5||z+1==n)continue;
   int lo=(ev[z]-1)/2,hi=ev[z+1]/2;
   if(hi<=lo)continue;
   each(i,mask){
    auto&t=*s.t[i];
    if(t.l[axis]<=lo&&t.r[axis]>=hi)continue;
    int a=2*axis;
    if((axis?t.total.y1:t.total.x1)<=lo-D/2||(axis?t.total.y0:t.total.x0)>=hi+D/2)continue;
    bool diff=false;
    each(k,t.live){
     auto r=t.bounds[k];int low=axis?r.y0:r.x0,high=axis?r.y1:r.x1;
     int c=lo-h[k],d=hi+h[k];
     if(low>=d||high<=c)continue;
     if(low>c&&high<d){s.edit(i).p[k].clear();diff=true;}
     else if(low>c){crop(s.edit(i).p[k],a+1,d);diff=true;}
     else if(high<d){crop(s.edit(i).p[k],a,c);diff=true;}
    }
    if(diff){
     Tile&r=*s.t[i];r.refresh();todo|=bit(i);shavings++;
     if(!r.live){emptyN++;return true;}
    }
   }
  }
 }
 return false;
}
int rounds=4,rootRounds=16;
int searchMode=0;
int passThreshold=3000;
inline bool big(Box a,Box b,int tol){
 return b.x0-a.x0>=tol||b.y0-a.y0>=tol||a.x1-b.x1>=tol||a.y1-b.y1>=tol;
}

bool normal(Layer& s,bits todo,int runs){
 if(cap5(s,todo))return true;
 static Poly out;
 for(int k=0;k<runs&&todo;k++){
  bits next=0;
  int tol=(passThreshold&&runs==rootRounds)?350:passThreshold;
  for( ;todo; ){
   int j=__builtin_ctzll(todo);todo&=todo-1;
   Tile& from=*s.t[j];
   arcs.start(from);
   #ifndef PLAIN
   arcs.coarse();
   #endif
   each(i,nearBy[j]&mask){
    auto&t=*s.t[i];auto bb=t.total,ff=from.total;
    if(bb.x0>=ff.x1+1414214||bb.x1<=ff.x0-1414214||bb.y0>=ff.y1+1414214||bb.y1<=ff.y0-1414214)continue;
    bool diff=false,major=false;
    pairsN++;
    each(u,t.live){
     if(!(arcs.ready&bit(u))){arcs.make(u);}
     auto &ban=arcs.bans[u];
     if(!ban.possible(t.bounds[u]))continue;
     updates++;
     if(ban.remove(t.p[u],out)&&out!=t.p[u]){
      if(!major&&(out.empty()||big(t.bounds[u],bbox(out),tol)))major=true;
      s.edit(i).p[u].swap(out);diff=true;
     }
    }
    if(diff){
     auto&newt=*s.t[i];newt.refresh();changes++;
     if(!newt.live){emptyN++;return true;}
     if((major||passThreshold==0)&&!(todo&bit(i))){next|=bit(i);}
    }
   }
  }
  todo=next;
  if(cap5(s,todo))return true;
 }
 return false;
}

bool reduce(Layer& s,bits todo,int runs){
 if(runs==rootRounds||!(searchMode&1024))return normal(s,todo,runs);
 ll weight[N]={};
 if(cap5(s,todo))return true;
 static Poly out;
 each(i,todo)weight[i]=200000;
 for(int k=0;k<runs*7&&todo;k++){
   int j=__builtin_ctzll(todo);
   each(i,todo)if(weight[i]>weight[j])j=i;
   todo^=bit(j);weight[j]=0;
   Tile& from=*s.t[j];
   arcs.start(from);
   #ifndef PLAIN
   arcs.coarse();
   #endif
   each(i,nearBy[j]&mask){
    auto&t=*s.t[i];auto bb=t.total,ff=from.total;
    if(bb.x0>=ff.x1+1414214||bb.x1<=ff.x0-1414214||bb.y0>=ff.y1+1414214||bb.y1<=ff.y0-1414214)continue;
    bool diff=false;ll score=0;
    pairsN++;
    each(u,t.live){
     if(!(arcs.ready&bit(u))){arcs.make(u);}
     auto &ban=arcs.bans[u];
     if(!ban.possible(t.bounds[u]))continue;
     updates++;
     if(ban.remove(t.p[u],out)&&out!=t.p[u]){
      if(out.empty())score+=60000;
      else{
       auto b=bbox(out),a=t.bounds[u];
       score+=b.x0-a.x0+a.x1-b.x1+b.y0-a.y0+a.y1-b.y1;
      }
      s.edit(i).p[u].swap(out);diff=true;
     }
    }
    if(diff){
     auto&newt=*s.t[i];newt.refresh();changes++;
     if(!newt.live){emptyN++;return true;}
     int extra=__builtin_popcountll(newt.live);
     weight[i]+=score/max(1,extra);
     if(weight[i]>=passThreshold)todo|=bit(i);
    }
   }

   if((k%5==4||!todo)&&cap5(s,todo))return true;
 }
 return cap5(s,todo);
}
ll bisections=0,emptySide=0,centralEmpty=0,instant=0,lines=0;
int stop=1000000000;
double penalty=.10;

long long full=0,stalled=0,sides=0,peakd=0;
struct Need{
  double val;
  int i;
};
struct Target{
  Need rank[6]{};int axis=-1,v=0;double loss=1e6;
};
// Floating point scores choose the line and six distinct tiles only.
// The partition, forced intervals and final six-tile test use integers.
Target linePick(const Layer&s){
 Target best;
 for(int ax=0;ax<2;ax++){
  int xl[N],xr[N];double weight[N][B],total[N];
  each(i,mask){
   auto&t=*s.t[i];auto r=t.total;
   xl[i]=(ax?r.y0:r.x0)-D/2;xr[i]=(ax?r.y1:r.x1)+D/2;
   double m=0;
   each(k,t.live){
    auto r=t.bounds[k];double a=(r.x1-r.x0+1000.)*(r.y1-r.y0+1000.);
    weight[i][k]=(searchMode&1)?1:a;
    m+=weight[i][k];
   }
   total[i]=1./m;
  }
  auto test=[&](int v){
   if(v<=0||v>=U)return;
   Need q[6];for(auto&c:q)c={2.,-1};
   each(i,mask){
    if(xl[i]>=v||xr[i]<=v)continue;
    auto&t=*s.t[i];double cost=0;
    if(t.l[ax]>=v||t.r[ax]<=v){
     bool hasLeft=false,hasRight=false;
     each(k,t.live){
      auto r=t.bounds[k];
      int l=ax?r.y0:r.x0,u=ax?r.y1:r.x1;
      hasLeft|=u>v-h[k]+1;hasRight|=l<v+h[k]-1;
      int gaps=max(0,v-h[k]+1-l)+max(0,u-v-h[k]+1);
      cost+=weight[i][k]*min(1.,double(gaps)/(u-l+1));
     }
     cost*=total[i];
     if(searchMode&2048){if(!hasLeft||!hasRight||cost>.97)continue;}
     if(searchMode&32){
       double gap=double(max(0,t.l[ax]+1-v)+max(0,v+1-t.r[ax]))/D;
       cost=.35*cost+.65*gap;
     }
     if(searchMode&64){
       double excess=max(0,t.l[ax]+1-v)+max(0,v+1-t.r[ax]);
       double span=(ax?t.total.y1-t.total.y0:t.total.x1-t.total.x0);
       cost=.3*cost+.7*min(1.0,excess/(span+5000));
     }
     cost+=penalty;
    }
    if(cost<q[5].val){
      int a=5;while(a&&cost<q[a-1].val){q[a]=q[a-1];--a;}
      q[a]={cost,int(i)};
    }
   }
   if(q[5].i<0)return;
   double loss=0;for(auto&r:q)loss+=r.val;
   if(searchMode&128)loss+=q[5].val;
   if(loss<best.loss&&q[5].val<.99+penalty){
    best.axis=ax;best.v=v;best.loss=loss;copy_n(q,6,best.rank);
   }
  };
  for(int z=5;z<=55;z++)test(z*100000);
  each(i,mask){test(s.t[i]->l[ax]+1);test(s.t[i]->r[ax]-1);}
  if(best.axis==ax){
   int v=best.v;for(int z=-8;z<=8;z++)test(v+z*8000);
   v=best.v;for(int z=-4;z<=4;z++)test(v+z*1000);
  }
 }
 return best;
}
// Per bin we cover the whole coordinate axis by three closed intervals.
// side = -1, 0, +1 selects low, central, high. Adjacent endpoints overlap.
bool bandCut(Layer& ch,int i,int axis,int v,int side){
 auto&t=ch.edit(i);
 bool changed=false;
 each(k,t.live){
  int a=v-h[k]+1,b=v+h[k]-1;
  if(side<=0)changed|=crop(t.p[k],axis*2+(side==0),a);
  if(side>=0)changed|=crop(t.p[k],axis*2+(side==1),b);
 }
 t.refresh();return changed;
}
void search(int d){
 if(nodes>=stop){stalled++;return;}
 auto& par=space[d];nodes++;peakd=max(peakd,ll(d));
 if(d>=48){failed++;leaves++;return;}
 if(d>0&&(searchMode&16)&&(d%3==0)){
  if(reduce(par,mask,5)){leaves++;return;}
 }
 Target tar=linePick(par);
 if(tar.axis<0||tar.loss>((searchMode&1024)?1.90:1.45)){
  if(reduce(par,mask,6)){leaves++;return;}
  tar=linePick(par);
 }
 if(d>=7&&(searchMode&256)){
  if(reduce(par,mask,12)){leaves++;return;}
  tar=linePick(par);
 }
 if((searchMode&512)&&(d>=10||tar.axis<0||tar.loss>2.45)){
  double highest=0;int best=-1,kind=-1,v=0;
  each(i,mask){
    auto&t=*par.t[i];
    for(int ax=0;ax<2;ax++){
     int l=ax?t.total.y0:t.total.x0,u=ax?t.total.y1:t.total.x1;
     double score=(u-l);
     if(score>highest){highest=score;best=i;kind=ax*2;v=(l+u)/2;}
    }
  }
  if(best>=0&&highest>1000){
   bisections++;
   for(int b=0;b<2;b++){
    auto&ch=space[d+1];ch.start(par.t);ch.cut({best,kind,v},b);
    if(!ch.t[best]->live){instant++;leaves++;continue;}
    if(reduce(ch,bit(best),rounds)){leaves++;continue;}
    search(d+1);
   }
   return;
  }
 }
 if(tar.axis<0||tar.loss>4.0){
  failed++;leaves++;return;
 }
 // Branch on the first exception. All previous ones must stay central.
 lines++;
 bits touched=0;
 for(int c=0;c<6;c++){
   int i=tar.rank[(searchMode&4)?5-c:c].i;
   if(tar.rank[(searchMode&4)?5-c:c].val==0){
    if(!(par.t[i]->l[tar.axis]<tar.v&&tar.v<par.t[i]->r[tar.axis]))throw runtime_error("unforced tile");
    continue;
   }
   for(int side:{-1,1}){
    auto&ch=space[d+1];ch.start(par.t);
    bool changed=bandCut(ch,i,tar.axis,tar.v,side);
    if(!ch.t[i]->live){emptySide++;leaves++;continue;}
    sides++;
    if(reduce(ch,touched|bit(i),rounds)){leaves++;continue;}
    if(!changed&&!touched){failed++;leaves++;continue;}
    search(d+1);
   }
   if(bandCut(par,i,tar.axis,tar.v,0))touched|=bit(i);
   if(!par.t[i]->live){centralEmpty++;leaves++;return;}
   if((searchMode&8)&&touched){
    if(reduce(par,touched,2)){leaves++;return;}
    touched=0;
   }
 }
 bits group=0;
 for(auto r:tar.rank){
  if(r.i<0||!(mask&bit(r.i))||(group&bit(r.i)))throw runtime_error("invalid band group");
  group|=bit(r.i);
  const Tile&t=*par.t[r.i];
  if(!t.live||t.l[tar.axis]>=tar.v||t.r[tar.axis]<=tar.v)throw runtime_error("invalid band");
 }
 full++;
}

vector<bits> masks(){
 set<bits> all;
 for(int a=0;a<N;a++){
  Pt p=mark[a]; if(p.x!=500000*(1+a/3)||p.y!=875000+850000*(2*(a%3)+1-(a/3)%2))throw runtime_error("mark");
  for(int b=a+1;b<N;b++){
    int c=3*(10-a/3)+a%3,d=3*(10-b/3)+b%3;
    if(make_pair(a,b)<=make_pair(min(c,d),max(c,d)))all.insert((bit(N)-1)^bit(a)^bit(b));
  }
 }
 if(all.size()!=273)throw runtime_error("mirror count");
 return {all.begin(),all.end()};
}
int symmetry(){
 for(int i=0;i<N;i++)if(bool(mask&bit(i))!=bool(mask&bit(3*(10-i/3)+i%3)))return -1;
 for(int i:{16,15,17})if(mask&bit(i))return i;
 throw runtime_error("axis");
}
int main(int argc,char**argv){
 if(argc<2||argc>8)return 2;
 init();int idx=stoi(argv[1]);
 if(argc>2)rounds=stoi(argv[2]);if(argc>3)rootRounds=stoi(argv[3]);
 if(argc>4)stop=stoi(argv[4]);if(argc>5)searchMode=stoi(argv[5]);if(argc>6)penalty=stoi(argv[6])/1000.;
 if(argc>7)passThreshold=stoi(argv[7]);
 if(penalty<=0||penalty>.5||passThreshold<0||rounds<1||rounds>100||rootRounds<1||rootRounds>100)throw runtime_error("settings");
 mask=masks().at(idx);int cut=symmetry();
 State initialSet;for(int i=0;i<N;i++)initialSet[i]=&initial[i];
 auto&s=space[0];s.start(initialSet);if(cut>=0)s.cut({cut,0,3000000},0);
 auto st=clock();
 bool done=reduce(s,mask,rootRounds);double sec0=double(clock()-st)/CLOCKS_PER_SEC;
 if(!done)search(0);else leaves++;
 double sec=double(clock()-st)/CLOCKS_PER_SEC;
 bool success=!failed&&!stalled;
 // An exception split has a central child plus every tested side child.
 // Every terminal state must have a reason and each tree must balance.
 if(success && (leaves+full!=1+bisections+sides+emptySide ||
                 leaves!=emptyN+bands+centralEmpty+instant+emptySide))
    throw runtime_error("unbalanced proof tree");
 long peakKB=0;
 #if defined(__linux__)
 struct rusage usage{};
 if(!getrusage(RUSAGE_SELF,&usage))peakKB=usage.ru_maxrss;
 #endif
 cout<<(success?"PASS":"INCOMPLETE")<<" "<<idx<<" "<<hex<<mask<<dec<<" "<<cut<<" "<<rounds<<" "<<rootRounds<<" "<<searchMode<<" "<<lround(penalty*1000)<<" "<<nodes<<" "<<full<<" "<<sides<<" "<<leaves<<" "<<emptyN<<" "<<bands<<" "<<peakd<<" "<<stalled<<" "<<failed<<" "<<fixed<<setprecision(6)<<sec<<" "<<sec0<<" "<<sources<<" "<<passThreshold
     <<" "<<lines<<" "<<bisections<<" "<<emptySide<<" "<<centralEmpty<<" "<<instant<<" "<<peakKB<<endl;
 return success?0:1;
}
