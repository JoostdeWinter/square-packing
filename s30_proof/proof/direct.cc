// Fast version of original/check.cc. MIT, see original/SOURCES.md.
// Packed hull sort, small crossing quotients and versioned no-change cache
// adapted from the later S30-Progress implementation. See README.md.
// Independent three-vacancy enumeration. No verdict rows are input.

#include <algorithm>
#include <array>
#if defined(__AVX2__) || defined(__AVX512F__)
#include <immintrin.h>
#endif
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
constexpr int B=BINS,R=4*B,G=256;
static_assert(B==48||B==56||B==64);
int cut[B+1],gap=0;
void knots(){
 int j=0;
 auto add=[&](int a,int b,int z){for(int i=a;i<b;i+=z)cut[j++]=i;};
 #if BINS==48
 add(0,8,1);add(8,24,4);add(24,232,8);add(232,240,4);add(240,256,2);
 #elif BINS==56
 add(0,8,1);add(8,16,2);add(16,24,4);add(24,184,8);add(184,240,4);add(240,256,2);
 #else
 add(0,8,1);add(8,24,2);add(24,168,8);add(168,224,4);add(224,256,2);
 #endif
 if(j!=B)throw runtime_error("knots");
 cut[B]=G;
 if(cut[0])throw runtime_error("first endpoint");
 for(int k=0;k<B;k++)if(cut[k+1]<=cut[k])throw runtime_error("bin order");
}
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
void large_hull(Poly&p, Poly&q);
void hull(Poly&p,Poly&q){
 #ifdef SCALAR
 large_hull(p,q);
 return;
 #endif
 if(q.size()>32){large_hull(p,q);return;}
 // Construction in packed coordinates x first, then y. A local array holds
 // the coordinates, so the same source can be read even if reallocation follows.
 bits a[32];int m=0;
 for(Pt v:q){
  if(unsigned(v.x)>U||unsigned(v.y)>U)throw runtime_error("point outside board");
  bits w=(bits(v.x)<<32)|unsigned(v.y);int j=m;
  while(j>0&&w<a[j-1]){a[j]=a[j-1];--j;}
  a[j]=w;m++;
 }
 // Consecutive duplicates in the sorted list are popped by the
 // non-left-turn test. Handle the all-equal case after the return pass.
 Pt s[65];int n=0;
 auto push=[&](bits b,int at){
  Pt v={int(b>>32),int(b&0xffffffff)};
  while(n>at&&det(s[n-1]-s[n-2],v-s[n-1])<=0)--n;
  s[n++]=v;
 };
 for(int j=0;j<m;j++)push(a[j],1);
 int st=n;
 for(int j=m-2;j>=0;j--)push(a[j],st);
 if(n>=2)--n;
 if(n==2&&s[0]==s[1])--n;
 if(n>m)throw runtime_error("short hull");
 p.assign(s,s+n);
}
void large_hull(Poly&p,Poly&q){
 if(q.size()<2){p.assign(q.begin(),q.end());return;}
 static vector<bits> xy;
 xy.resize(q.size());
 int m=0;
 for(Pt v:q){
  if(v.x<0||v.x>U||v.y<0||v.y>U)throw runtime_error("point outside board");
  xy[m++]=(bits(v.x)<<32)|unsigned(v.y);
 }
 if(m>48)sort(xy.begin(),xy.end());
 else for(int j=1;j<m;j++){
  bits w=xy[j];int i=j;
  while(i>0&&w<xy[i-1]){xy[i]=xy[i-1];--i;}
  xy[i]=w;
 }
 m=unique(xy.begin(),xy.end())-xy.begin();
 auto pt=[](bits a){return Pt{int(a>>32),int(a&0xffffffff)};};
 if(m<=2){p.clear();for(int j=0;j<m;j++)p.push_back(pt(xy[j]));return;}
 p.clear();if(p.capacity()<q.size()+1)p.reserve(q.size()+1);
 auto put=[&](Pt x,int at){int n=p.size();while(n>at&&det(p[n-1]-p[n-2],x-p[n-1])<=0){--n;p.pop_back();}p.push_back(x);};
 for(int j=0;j<m;j++)put(pt(xy[j]),1);
 int st=p.size();
 for(int j=m-2;j>=0;j--)put(pt(xy[j]),st);
 p.pop_back();
}
Poly tmp;
void crossing(Pt a,Pt b,ll u,ll v){
 // Outward enclosure of the crossing a + u/v (b-a).
 auto part=[&](int x,int y){
  int delta=abs(y-x);
  if(!delta)return pair<int,int>{x,x};
  ll t;
  if(u<(1LL<<40)&&delta<=U){
   t=ll(delta)*u;
   ll m=t/v;
   int l=int(m),h=l+(m*v!=t);
   if(y>x)return pair<int,int>{x+l,x+h};
   return pair<int,int>{x-h,x-l};
  }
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
ll lam[B][R],mid[B][2],minLam[R],maxLam[R];
bits nearBy[N];
struct Frame{Pt v;int den;};
Frame frame(int k,int g){return {{g*g-k*k,2*k*g},g*g+k*k};}
// Exact supports and chord depths. All divisions here have nonnegative numerators.
void geom(){knots();
 for(int i=0;i<B;i++){
  auto [z,d]=frame(cut[i],G);
  for(int j=i;j<R;j+=B){norm[j]=z;nx[j]=z.x;ny[j]=z.y;z={-z.y,z.x};}
 }
 for(int k=0;k<B;k++){
  auto m=frame(cut[k]+cut[k+1],2*G);
  auto l=frame(cut[k],G),r=frame(cut[k+1],G);
  auto depth=[](Frame a){ll w=a.v.x+a.v.y,b=a.den;return int((b*b+w*b-w*w)*D/(2*b*b));};
  h[k]=min(depth(l),depth(r));
  if((G+cut[k])*(G+cut[k])<=2*G*G&&(G+cut[k+1])*(G+cut[k+1])>=2*G*G)h[k]=207106;
  for(int d=0;d<R;d++){
   auto support=[&](Frame a){return (D/2)*(abs(dot(a.v,norm[d]))+abs(det(a.v,norm[d])))/a.den;};
   lam[k][d]=min(support(l),support(r));
  }
  radiusMin[k]=lam[k][0]/(G*G);
  for(int j=0;j<2;j++)mid[k][j]=dot(m.v,norm[k+j])*(D/2)/m.den;
 }
 for(int d=0;d<R;d++){
  minLam[d]=INF;maxLam[d]=0;
  for(int k=0;k<B;k++){
   minLam[d]=min(minLam[d],lam[k][d]);maxLam[d]=max(maxLam[d],lam[k][d]);
  }
 }
}
namespace markband{bool enabled=false;}
#include "deepmark.h"
ll version=0;
struct Tile{
 ll id=0;
 bits live=0;
 array<Poly,B> p;
 Box bounds[B],total;
 int l[2],r[2],lm[2],rm[2],neg[2][B],pos[2][B];
 void refresh(){
  id=++version;
  live=0;total={U+1,-1,U+1,-1};
  l[0]=l[1]=lm[0]=lm[1]=-U;r[0]=r[1]=rm[0]=rm[1]=2*U;
  for(int k=0;k<B;k++)if(!p[k].empty()){
   live|=bit(k);auto q=bounds[k]=bbox(p[k]);
   total.x0=min(total.x0,q.x0);total.x1=max(total.x1,q.x1);
   total.y0=min(total.y0,q.y0);total.y1=max(total.y1,q.y1);
   l[0]=max(l[0],q.x1-h[k]);r[0]=min(r[0],q.x0+h[k]);
   l[1]=max(l[1],q.y1-h[k]);r[1]=min(r[1],q.y0+h[k]);
   if(markband::enabled){
   pos[0][k]=markband::radius(k,q.y0,q.y1);
   neg[0][k]=markband::radius(k,U-q.y1,U-q.y0);
   pos[1][k]=markband::radius(k,U-q.x1,U-q.x0);
   neg[1][k]=markband::radius(k,q.x0,q.x1);
   }else pos[0][k]=pos[1][k]=neg[0][k]=neg[1][k]=h[k];
   lm[0]=max(lm[0],q.x1-neg[0][k]);rm[0]=min(rm[0],q.x0+pos[0][k]);
   lm[1]=max(lm[1],q.y1-neg[1][k]);rm[1]=min(rm[1],q.y0+pos[1][k]);
  }
 }
};
using State=array<Tile*,N>;
Tile initial[N];
void init(){
 geom();markband::init();ifstream f("data/initial-64");
 auto read=[&](){int i;if(!(f>>i))throw runtime_error("truncated");return i;};
 auto poly=[&](){Poly v;int n=read();for(int j=0;j<n;j++)v.push_back({read(),read()});return v;};
 if(read()!=U||read()!=D||read()!=64||read()!=N)throw runtime_error("header");
 for(int i=0;i<N;i++){mark[i]=poly().at(0);}
 for(int k=0;k<64;k++){
  for(int i=0;i<12;i++){ll ignore; f>>ignore;}
  poly();
  for(Tile& t:initial){
    auto q=poly();
    for(int z=0;z<B;z++)if(cut[z]*64<(k+1)*G && cut[z+1]*64>k*G){auto &p=t.p[z];p.insert(p.end(),q.begin(),q.end());}
  }
 }
 for(Tile& t:initial){
  for(int k=0;k<B;k++){
   auto& p=t.p[k];tmp=p;hull(p,tmp);
   int a=radiusMin[k]+gap;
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
 HP f[R];int n;
 bool remove(const Poly&p,Poly &out,Box b={})const{
  return apply(p,out,f,n);
 }
 static bool apply(const Poly&p,Poly &out,const HP*f,int n){
  int cnt=p.size();if(cnt>2048)throw runtime_error("polygon limit");
  bool bad[2048];int ng=0;
  #if defined(__AVX2__) && !defined(SCALAR)
  if(cnt>0&&cnt<=12&&n>=5){
   // On AVX2 x86, little-endian pairs of two 32-bit coordinates are
   // already packed as consecutive 64-bit lanes, x low and y high.
   // Each dot product and subtraction is exact signed 64-bit arithmetic.
   // A negative sign bit after bitwise AND means every open inequality
   // holds. Mask away the padded lanes before counting the interior points.
   static_assert(sizeof(Pt)==8&&sizeof(int)==4);
   auto simd=[&](auto width){
    constexpr int L=decltype(width)::value;
    __m256i X[L],Y[L],mask[L]; 
    for(int i=0;i<L;i++){
     if(4*i+4<=cnt)X[i]=_mm256_loadu_si256((const __m256i*)(p.data()+4*i));
     else X[i]=_mm256_maskload_epi64((const long long*)(p.data()+4*i),
        _mm256_cmpgt_epi64(_mm256_set1_epi64x(cnt-4*i),_mm256_set_epi64x(3,2,1,0)));
     Y[i]=_mm256_srli_epi64(X[i],32);mask[i]=_mm256_set1_epi64x(-1);
    }
    for(int j=0;j<n;j++){
     __m256i ax=_mm256_set1_epi64x(f[j].a.x),ay=_mm256_set1_epi64x(f[j].a.y),c=_mm256_set1_epi64x(f[j].c);
     for(int i=0;i<L;i++){
      __m256i z=_mm256_add_epi64(_mm256_mul_epi32(X[i],ax),_mm256_mul_epi32(Y[i],ay));
      mask[i]=_mm256_and_si256(mask[i],_mm256_sub_epi64(z,c));
     }
    }
    int bits=0;for(int i=0;i<L;i++)bits|=_mm256_movemask_pd(_mm256_castsi256_pd(mask[i]))<<(4*i);
    return bits;
   };
   int bb=cnt<=4?simd(integral_constant<int,1>{}):cnt<=8?simd(integral_constant<int,2>{}):simd(integral_constant<int,3>{});
   ng=__builtin_popcount(bb&((1<<cnt)-1));
   for(int i=0;i<cnt;i++)bad[i]=(bb>>i)&1;
  }else
  #endif
  {
   const HP *last=f;
   for(int i=0;i<cnt;i++){
    bool b=true;auto v=p[i];
    if(dot(last->a,v)>=last->c)b=false;
    else for(int j=0;j<n;j++)if(dot(f[j].a,v)>=f[j].c){last=f+j;b=false;break;}
    bad[i]=b;ng+=b;
   }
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
 // Separate the eight per-bin seam planes from the other active planes.
 struct Slice {
  ll lim[4],rhs[8];
  bits extra[4];
  int k;
  const ll* t;
  bool possible(Box b)const{
   return ll(b.x0)*G*G<lim[0]&&ll(-b.x1)*G*G<lim[2]&&ll(b.y0)*G*G<lim[1]&&ll(-b.y1)*G*G<lim[3];
  }
  bool remove(const Poly&p,Poly&out,Box b,const bits* mask=nullptr)const{
   // A linear form takes its minimum and maximum at opposite box corners.
   // If the min is >= c, every point survives. If the max is < c, this
   // half-plane contains the whole polygon strictly and is redundant here.
   HP subset[R]; int m=0;
   for(int a=0;a<4;a++){
    Pt hi={(a==1||a==2)?b.x0:b.x1,a>=2?b.y0:b.y1};
    Pt lo={(a==1||a==2)?b.x1:b.x0,a>=2?b.y1:b.y0};
    for(int e=0;e<2;e++){
     int d=k+e+a*B;
     Pt n=norm[d==R?0:d];
     ll c=rhs[a*2+e];
     if(dot(n,hi)>=c){
      if(dot(n,lo)>=c)return false;
      subset[m++]={n,c};
     }
    }
    each(d0,extra[a]&(mask?mask[a]:~bits(0))){
     int d=a*B+d0;
     Pt n=norm[d];ll c=t[d]+lam[k][d];
     if(dot(n,hi)>=c){
      if(dot(n,lo)>=c)return false;
      subset[m++]={n,c};
     }
    }
   }
   if(!m){out.clear();return true;}
   return Ban::apply(p,out,subset,m);
  }
 };
 Slice bans[B];bits ready; ll stamp=0; bits live=0,sourceDir=0;

 alignas(64) ll A[R],T[R];
 ll C[B][8];
 bits active[B][4],kept[4];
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
  for(int a=0;a<4;a++)kept[a]=keep[a];
  for(int k=0;k<B;k++)for(int a=0;a<4;a++)active[k][a]|=keep[a];
 }

 void start(const Tile& t){
  ready=0;live=t.live;stamp=t.id;sourceDir=live|(live<<1)|(live>>(B-1));
  #if BINS<64
  sourceDir&=bit(B)-1;
  #endif
  fill_n(A,R,INF);fill_n(T,R,INF);
  each(u,t.live){
   const auto& p=t.p[u];
   alignas(64) ll m[R];
   // Opposite normals negate each projection. For one half turn find both
   // extrema of every dot product using signed 32 x 32 -> 64 bit products.
   #if defined(__AVX512F__) && !defined(SCALAR)
   for(int d=0;d<R/2;d+=8){
    auto x=_mm512_load_si512(nx+d),y=_mm512_load_si512(ny+d);
    auto lo=_mm512_set1_epi64(INF),hi=_mm512_set1_epi64(-INF);
    for(Pt v:p){
     auto z=_mm512_add_epi64(_mm512_mul_epi32(x,_mm512_set1_epi64(v.x)),_mm512_mul_epi32(y,_mm512_set1_epi64(v.y)));
     lo=_mm512_min_epi64(lo,z);hi=_mm512_max_epi64(hi,z);
    }
    _mm512_store_si512(m+d,lo);
    _mm512_store_si512(m+d+R/2,_mm512_sub_epi64(_mm512_setzero_si512(),hi));
   }
   #elif defined(__AVX2__) && !defined(SCALAR)
   for(int d=0;d<R/2;d+=4){
    auto x=_mm256_load_si256((const __m256i*)(nx+d)),y=_mm256_load_si256((const __m256i*)(ny+d));
    auto lo=_mm256_set1_epi64x(INF),hi=_mm256_set1_epi64x(-INF);
    for(Pt v:p){
     auto z=_mm256_add_epi64(_mm256_mul_epi32(x,_mm256_set1_epi64x(v.x)),_mm256_mul_epi32(y,_mm256_set1_epi64x(v.y)));
     lo=_mm256_blendv_epi8(lo,z,_mm256_cmpgt_epi64(lo,z));
     hi=_mm256_blendv_epi8(hi,z,_mm256_cmpgt_epi64(z,hi));
    }
    _mm256_store_si256((__m256i*)(m+d),lo);
    _mm256_store_si256((__m256i*)(m+d+R/2),_mm256_sub_epi64(_mm256_setzero_si256(),hi));
   }
   #else
   fill_n(m,R,INF);
   for(auto z:p){
    #pragma GCC ivdep
    for(int d=0;d<R;d++)m[d]=min(m[d],nx[d]*z.x+ny[d]*z.y);
   }
   #endif
   for(int d=0;d<R;d++)A[d]=min(A[d],m[d]+lam[u][d]);
   for(int a=0;a<8;a++){
    int d=(u+(a&1)+(a/2)*B)%R;
    ll y=mid[u][a&1];T[d]=min(T[d],m[d]+y);C[u][a]=m[d]+2*y;
   }
  }
 }
 // Project one box enclosing the entire target tile against all
 // source directions. A common separating direction excludes all cuts.
 // For an extra direction the threshold is exactly T[d]+lam[k][d].
 // If even the maximum projection is below its smallest possible value,
 // this direction is unnecessary for every bin. The 8 seam tests remain.
 bool envelope(Box b,bits mask[4])const{
  for(int a=0;a<4;a++){
   Pt hi={(a==1||a==2)?b.x0:b.x1,a>=2?b.y0:b.y1};
   Pt lo={(a==1||a==2)?b.x1:b.x0,a>=2?b.y1:b.y0};
   bits cand=0;
   #if defined(__AVX512F__) && !defined(SCALAR)
   auto hx=_mm512_set1_epi64(hi.x),hy=_mm512_set1_epi64(hi.y);
   for(int d=a*B;d<(a+1)*B;d+=8){
    auto v=_mm512_add_epi64(_mm512_mul_epi32(_mm512_load_si512(nx+d),hx),_mm512_mul_epi32(_mm512_load_si512(ny+d),hy));
    auto c=_mm512_add_epi64(_mm512_load_si512(T+d),_mm512_loadu_si512(minLam+d));
    cand|=bits(_mm512_cmpge_epi64_mask(v,c))<<(d-a*B);
   }
   #elif defined(__AVX2__) && !defined(SCALAR)
   auto hx=_mm256_set1_epi64x(hi.x),hy=_mm256_set1_epi64x(hi.y);
   for(int d=a*B;d<(a+1)*B;d+=4){
    auto v=_mm256_add_epi64(_mm256_mul_epi32(_mm256_load_si256((const __m256i*)(nx+d)),hx),
                            _mm256_mul_epi32(_mm256_load_si256((const __m256i*)(ny+d)),hy));
    auto c=_mm256_add_epi64(_mm256_load_si256((const __m256i*)(T+d)),_mm256_loadu_si256((const __m256i*)(minLam+d)));
    auto below=_mm256_cmpgt_epi64(c,v);
    unsigned mask4=unsigned(_mm256_movemask_pd(_mm256_castsi256_pd(below)))^15u;
    cand|=bits(mask4)<<(d-a*B);
   }
   #else
   bits all=sourceDir;
   each(i,all){
    int d=a*B+i;
    if(dot(norm[d],hi)>=T[d]+minLam[d])cand|=bit(i);
   }
   #endif
   each(i,cand&kept[a]){
    int d=a*B+i;
    if(dot(norm[d],lo)>=T[d]+maxLam[d])return false;
   }
   mask[a]=cand;
  }
  return true;
 }
 bool possible(int k,Box b)const{
  return ll(b.x0)*G*G<T[0]+lam[k][0]&&ll(-b.x1)*G*G<T[2*B]+lam[k][2*B]&&
         ll(b.y0)*G*G<T[B]+lam[k][B]&&ll(-b.y1)*G*G<T[3*B]+lam[k][3*B];
 }
 void make(int k){
  auto& v=bans[k];ready|=bit(k);v.k=k;v.t=T;
  for(int a=0;a<4;a++){
   int d=a*B;v.lim[a]=T[d]+lam[k][d];
   v.extra[a]=active[k][a]&~(bit(k)|bit((k+1)%B));
  }
  for(int a=0;a<8;a++){
   int d=(k+(a&1)+(a/2)*B)%R;
   ll c=min(T[d]+lam[k][d],A[d]+mid[k][a&1]);
   if(live&bit(k))c=min(c,C[k][a]);
   v.rhs[a]=c;
   if(d%B==0)v.lim[d/B]=c;
  }
 }
} arcs;
Arcs tables[N];
struct History{ll from,to;};
History noop[N][N];
struct Cut{int j,a,v;};
// Descendants copy a tile before the first write. The parent stays valid.
struct Layer{
 State t;Tile storage[N];bits changed;
 bits denied[2][N]{};int nsplit=0;
 void inherit(const Layer& par){memcpy(denied,par.denied,sizeof(denied));nsplit=par.nsplit;}
 void start(State base){t=base;changed=0;}
 Tile& edit(int i){if(!(changed&bit(i))){storage[i]=*t[i];t[i]=&storage[i];changed|=bit(i);}return *t[i];}
 bool cut(Cut c,int b){
  auto [i,a,v]=c;Tile &w=edit(i); bool diff=false;
  each(k,w.live){
   if(a<4){if(crop(w.p[k],a+b,v))diff=true;}
   else throw runtime_error("bad axis");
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
   Tile &t=*s.t[i];if(t.lm[axis]<t.rm[axis]){
    ev[n++]=2*t.lm[axis]+1;ev[n++]=2*t.rm[axis];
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
    if(t.lm[axis]<=lo&&t.rm[axis]>=hi)continue;
    int a=2*axis;
    if((axis?t.total.y1:t.total.x1)<=lo-D/2||(axis?t.total.y0:t.total.x0)>=hi+D/2)continue;
    bool diff=false;
    each(k,t.live){
     auto r=t.bounds[k];int low=axis?r.y0:r.x0,high=axis?r.y1:r.x1;
     int c=lo-t.pos[axis][k],d=hi+t.neg[axis][k];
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

bool marks(Layer&s){
 static Poly out;
 each(i,mask){
  Tile&t=s.edit(i);
  each(k,t.live){
   auto&p=t.p[k]; Box b=t.bounds[k];
   each(j,nearBy[i]&mask){
    Pt q=mark[j];
    if(q.x+707107<b.x0||q.y+707107<b.y0||q.x-707107>b.x1||q.y-707107>b.y1)continue;
    Ban ban;ban.n=8;
    for(int a=0;a<8;a++){
     int d=(k+(a&1)+(a/2)*B)%R;
     ban.f[a]={norm[d],dot(norm[d],q)+mid[k][a&1]};
    }
    if(ban.remove(p,out)){p.swap(out);if(p.empty())break;}
   }
  }
  t.refresh();if(!t.live){emptyN++;return true;}
 }
 return false;
}
bool normal(Layer& s,bits todo,int runs){
 if(cap5(s,todo))return true;
 static Poly out;
 for(int k=0;k<runs&&todo;k++){
  bits next=0;
  int tol=(passThreshold&&runs==rootRounds)?1500:passThreshold;
  for( ;todo; ){
   int j=__builtin_ctzll(todo);todo&=todo-1;
   Tile& from=*s.t[j];
   auto& arcs=tables[j]; // One entry per source, invalidated on every refresh.
   sources++; // Count scheduled visits just as in the original checker.
   bool prepared=false;
   each(i,nearBy[j]&mask){
    auto&t=*s.t[i];auto bb=t.total,ff=from.total;
    if(bb.x0>=ff.x1+1414214||bb.x1<=ff.x0-1414214||bb.y0>=ff.y1+1414214||bb.y1<=ff.y0-1414214)continue;
    bool diff=false,major=false;
    pairsN++;
    if(noop[j][i].from==from.id&&noop[j][i].to==t.id)continue;
    if(!prepared){
     if(!from.id||arcs.stamp!=from.id){arcs.start(from);arcs.coarse();}
     prepared=true;
    }
    bits env[4];const bits *filter=nullptr;
    if(__builtin_popcountll(t.live)>6){
     if(!arcs.envelope(bb,env))continue;
     filter=env;
    }
    each(u,t.live){
     if(!(arcs.ready&bit(u))){if(!arcs.possible(u,t.bounds[u]))continue;arcs.make(u);}
     auto &ban=arcs.bans[u];
     if(!ban.possible(t.bounds[u]))continue;
     updates++;
     if(ban.remove(t.p[u],out,t.bounds[u],filter)&&out!=t.p[u]){
      if(!major&&(out.empty()||big(t.bounds[u],bbox(out),tol)))major=true;
      s.edit(i).p[u].swap(out);diff=true;
     }
    }
    if(!diff&&from.id&&t.id)noop[j][i]={from.id,t.id};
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
 for(int k=0;k<runs*6&&todo;k++){
   int j=__builtin_ctzll(todo);
   each(i,todo)if(weight[i]>weight[j])j=i;
   todo^=bit(j);weight[j]=0;
   Tile& from=*s.t[j];
   auto& arcs=tables[j]; // One entry per source, invalidated on every refresh.
   sources++; // Count scheduled visits just as in the original checker.
   bool prepared=false;
   each(i,nearBy[j]&mask){
    auto&t=*s.t[i];auto bb=t.total,ff=from.total;
    if(bb.x0>=ff.x1+1414214||bb.x1<=ff.x0-1414214||bb.y0>=ff.y1+1414214||bb.y1<=ff.y0-1414214)continue;
    bool diff=false;ll score=0;
    pairsN++;
    if(noop[j][i].from==from.id&&noop[j][i].to==t.id)continue;
    if(!prepared){
     if(!from.id||arcs.stamp!=from.id){arcs.start(from);arcs.coarse();}
     prepared=true;
    }
    bits env[4];const bits *filter=nullptr;
    if(__builtin_popcountll(t.live)>6){
     if(!arcs.envelope(bb,env))continue;
     filter=env;
    }
    each(u,t.live){
     if(!(arcs.ready&bit(u))){if(!arcs.possible(u,t.bounds[u]))continue;arcs.make(u);}
     auto &ban=arcs.bans[u];
     if(!ban.possible(t.bounds[u]))continue;
     updates++;
     if(ban.remove(t.p[u],out,t.bounds[u],filter)&&out!=t.p[u]){
      if(out.empty())score+=60000;
      else{
       auto b=bbox(out),a=t.bounds[u];
       score+=b.x0-a.x0+a.x1-b.x1+b.y0-a.y0+a.y1-b.y1;
      }
      s.edit(i).p[u].swap(out);diff=true;
     }
    }
    if(!diff&&from.id&&t.id)noop[j][i]={from.id,t.id};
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
    if(t.lm[ax]>=v||t.rm[ax]<=v){
     bool hasLeft=false,hasRight=false;
     each(k,t.live){
      auto r=t.bounds[k];
      int l=ax?r.y0:r.x0,u=ax?r.y1:r.x1;
      hasLeft|=u>v-t.pos[ax][k]+1;hasRight|=l<v+t.neg[ax][k]-1;
      int gaps=max(0,v-t.pos[ax][k]+1-l)+max(0,u-v-t.neg[ax][k]+1);
      cost+=weight[i][k]*min(1.,double(gaps)/(u-l+1));
     }
     cost*=total[i];
     if(searchMode&2048){if(!hasLeft||!hasRight||cost>.97)continue;}
     if(searchMode&32){
       double gap=double(max(0,t.lm[ax]+1-v)+max(0,v+1-t.rm[ax]))/D;
       cost=.35*cost+.65*gap;
     }
     if(searchMode&64){
       double excess=max(0,t.lm[ax]+1-v)+max(0,v+1-t.rm[ax]);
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
  each(i,mask){test(s.t[i]->lm[ax]+1);test(s.t[i]->rm[ax]-1);}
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
  int a=v-t.pos[axis][k]+1,b=v+t.neg[axis][k]-1;
  if(side<=0)changed|=crop(t.p[k],axis*2+(side==0),a);
  if(side>=0)changed|=crop(t.p[k],axis*2+(side==1),b);
 }
 t.refresh();return changed;
}
// Subdivide angular intervals only for tiles with few surviving bins.
namespace fine{
constexpr int F=4, H=F*G, M=32, RMAX=8*F*M;
int parts(int b){return B==64&&!(searchMode&65536)?min(F,max(1,(cut[b+1]-cut[b])/2)):4;}
struct Arc {
 int g,b; Frame e[2]; ll w[2]; int radius; Poly p;
 void init(int coarse, int part, const Poly& base){
  b=coarse; g=b*F+part;
  int zlen=(cut[b+1]-cut[b])*F/parts(b);
  if(zlen*parts(b)!=(cut[b+1]-cut[b])*F)throw runtime_error("fine mesh");
  int a=cut[b]*F+part*zlen,r=a+zlen;
  Frame m=frame(a+r,2*H);
  e[0]=frame(a,H);e[1]=frame(r,H);radius=D;
  for(int j:{0,1}){
   Frame z=e[j];
   w[j]=ll(wide(dot(m.v,z.v))*(D/2)/m.den);
   radius=min(radius,int(ll(z.v.x+z.v.y)*(D/2)/z.den));
  }
  p=base;int d=radius+gap;
  crop(p,0,U-d);crop(p,1,d);crop(p,2,U-d);crop(p,3,d);
 }
};
ll supp(Pt a,Frame f){
 return ll(wide(abs(dot(a,f.v))+abs(det(a,f.v)))*(D/2)/f.den);
}
static ll supportTab[2*B*F][B*F];
ll val(int j,const Arc&z,Pt a){
 auto&ans=supportTab[j][z.g];
 if(!ans)ans=min(supp(a,z.e[0]),supp(a,z.e[1]));
 #ifdef PLAIN
 if(ans!=min(supp(a,z.e[0]),supp(a,z.e[1])))throw runtime_error("cache disagreement");
 #endif
 return ans;
}
Pt rot(Pt n){return {-n.y,n.x};}
using List=vector<Arc>;
List grid[N];
ll small(Pt n,const Arc& z){
 ll x=INF; for(auto v:z.p)x=min(x,dot(v,n));return x;
}
// Extrema in two orthogonal directions also give those in the
// opposite two directions by changing signs.
inline void fourMin(Pt n,const Arc&z,ll v[4]){
 ll x=INF,y=INF,X=-INF,Y=-INF;
 for(Pt p:z.p){
  ll r=dot(n,p),s=det(n,p);
  x=min(x,r);X=max(X,r);y=min(y,s);Y=max(Y,s);
 }
 v[0]=x;v[1]=y;v[2]=-X;v[3]=-Y;
}
bool use(const List&src,List&tgt,int& score){
 struct Family {Pt n;ll c[4];int id;};
 Family fam[RMAX/4];
 int sz=0;
 for(auto&z:src)if(!z.p.empty()){
  for(int j:{0,1}){
   if(sz>=RMAX/4)throw runtime_error("fine source");
   auto &v=fam[sz++];v.n=z.e[j].v;v.id=2*z.g+j;
   fourMin(v.n,z,v.c);
   for(ll&c:v.c)c+=z.w[j];
  }
 }
 if(!sz)throw runtime_error("fine source");
 static Poly out;
 bool alive=false;
 for(auto&z:tgt)if(!z.p.empty()){
  auto t=bbox(z.p);
  HP h[8+RMAX];int count=0;
  auto keep=[&](Pt a,ll c){
   if(dot(a,{a.x>0?t.x1:t.x0,a.y>0?t.y1:t.y0})<c)return true;
   if(dot(a,{a.x>0?t.x0:t.x1,a.y>0?t.y0:t.y1})>=c)return false;
   h[count++]={a,c};return true;
  };
  auto collect=[&](){
   for(int k=0;k<sz;k++){
    auto &v=fam[k];
    Pt n=v.n;ll lambda=val(v.id,z,n);
    for(int a=0;a<4;a++,n=rot(n))if(!keep(n,v.c[a]+lambda))return false;
   }
   for(int j:{0,1}){
    Pt n=z.e[j].v;
    ll c[4]={INF,INF,INF,INF};
    for(auto &s:src)if(!s.p.empty()){
     ll b[4];fourMin(n,s,b);
     ll add=z.w[j]+(s.g==z.g?z.w[j]:val(2*z.g+j,s,n));
     for(int a=0;a<4;a++)c[a]=min(c[a],b[a]+add);
    }
    for(int a=0;a<4;a++,n=rot(n))if(!keep(n,c[a]))return false;
   }
   return true;
  };
  if(!collect()){alive=true;continue;}
  if(!count){z.p.clear();score+=40000;}
  else if(Ban::apply(z.p,out,h,count)&&out!=z.p){
   z.p.swap(out);
   if(z.p.empty())score+=40000;
   else{
    auto b=bbox(z.p);score+=max(0,b.x0-t.x0+t.x1-b.x1+b.y0-t.y0+t.y1-b.y1);
   }
  }
  if(!z.p.empty())alive=true;
 }
 return alive;
}
ll calls=0,kills=0;
bool tighten(Layer&s,int maxBin=8,int iters=5){
 bits active=0;
 each(i,mask)if(__builtin_popcountll(s.t[i]->live)<=maxBin)active|=bit(i);
 if(maxBin>M)throw runtime_error("bins");
 if(__builtin_popcountll(active)<4)return false;
 ++calls;
 each(i,active){
  auto&v=grid[i];auto&t=*s.t[i];
  v.clear();v.reserve(F*__builtin_popcountll(t.live));
  each(k,t.live)for(int j=0;j<parts(k);j++){
   v.emplace_back();auto&z=v.back();
   z.init(k,j,t.p[k]);
   if(z.p.empty())v.pop_back();
  }
  if(v.empty()){kills++;return true;}
 }
 bits todo=active;
 for(int r=0;r<iters&&todo;r++){
  bits next=0;
  while(todo){
   int i=__builtin_ctzll(todo);todo^=bit(i);
   each(j,nearBy[i]&active){
    auto a=s.t[i]->total,b=s.t[j]->total;
    auto dx=max(0,max(a.x0-b.x1,b.x0-a.x1)),dy=max(0,max(a.y0-b.y1,b.y0-a.y1));
    if(ll(dx)*dx+ll(dy)*dy>2LL*D*D)continue;
    int score=0;
    if(!use(grid[i],grid[j],score)){kills++;return true;}
    if(!(bit(j)&todo)&&score>50*(int)grid[j].size())next|=bit(j);
   }
  }
  todo=next;
 }
 each(i,active){
  Tile&t=s.edit(i);auto&v=grid[i];size_t j=0;
  each(k,t.live){
   tmp.clear();
   while(j<v.size()&&v[j].b==int(k)){
    auto&p=v[j++].p;tmp.insert(tmp.end(),p.begin(),p.end());
   }
   hull(t.p[k],tmp);
  }
  t.refresh();if(!t.live){kills++;return true;}
 }
 return false;
}
}

// Use a line displaced toward the target's extreme vertex.
int armSlope[B],armCos[B],armDen[B];
void armInit(){
 for(int k=0;k<B;k++){
   auto l=frame(cut[k],G),r=frame(cut[k+1],G);
   if(ll(l.v.x+l.v.y)*r.den>ll(r.v.x+r.v.y)*l.den)swap(l,r);
   armCos[k]=max(l.v.x,l.v.y);armSlope[k]=min(l.v.x,l.v.y);armDen[k]=l.den;
 }
}
int reach(int k,int T){
 return min(radiusMin[k],int((ll(D/2)*armDen[k]+ll(armSlope[k])*T)/armCos[k]));
}
int lo(Box b,int axis){return axis?b.y0:b.x0;}
int hi(Box b,int axis){return axis?b.y1:b.x1;}
bool armPass(Layer &s,bits&todo){
 for(int ax=0;ax<2;ax++){
  int tr=ax^1;
  bits possible=0;
  each(j,mask)if(s.t[j]->l[tr]<s.t[j]->r[tr])possible|=bit(j);
  if(!possible)continue;
  each(i,mask){
   auto&t=*s.t[i];
   int m=0,L[N],R[N],left[N],right[N];
   each(j,possible&~bit(i)){
    auto&o=*s.t[j];
    if(o.l[tr]>hi(t.total,tr)||o.r[tr]<lo(t.total,tr))continue;
    L[m]=o.l[tr];R[m]=o.r[tr];
    left[m]=hi(o.total,ax)-290000;right[m]=lo(o.total,ax)+290000;m++;
   }
   if(!m)continue;
   bool diff=false;
   each(k,t.live){
    auto b=t.bounds[k];int c=lo(b,ax),d=hi(b,ax);
    int l=0,r=0,T=D/2,V=D/2;
    for(int q=0;q<m;q++){
     int u=min(lo(b,tr)-L[q],R[q]-hi(b,tr));
     if(u<0)continue;
     if(c>=left[q]){l++;T=min(T,u);}
     if(d<=right[q]){r++;V=min(V,u);}
    }
    if(l+r>=5){s.edit(i).p[k].clear();diff=true;continue;}
    if(l){
     int x=gap+l*D+reach(k,T);
     if(c<x){crop(s.edit(i).p[k],2*ax+1,x);diff=true;}
    }
    if(r){
     int x=U-gap-r*D-reach(k,V);
     if(d>x){crop(s.edit(i).p[k],2*ax,x);diff=true;}
    }
   }
   if(diff){
    auto&u=*s.t[i];u.refresh();todo|=bit(i);
    if(!u.live)return true;
   }
  }
 }
 return false;
}
// The last forced chord along any line in the slab covers [a,b].
// The identity of the last chord may vary from line to line.
namespace slabs {
int rad[B];
void init(){
 for(int k=0;k<B;k++){
  auto x=frame(cut[k],G),y=frame(cut[k+1],G);
  auto r=[](Frame z){return int((ll(z.v.x+z.v.y)*(D/2)+z.den-1)/z.den);};
  rad[k]=(x.v.x>=x.v.y&&y.v.x<=y.v.y)?707107:max(r(x),r(y));
 }
}
bool draw(Layer&s,bits own,Box q,bits&todo){
 static Poly out;
 static HP bans[B][12];bits ready=0;
 auto overlap=[&](Box a,int r){return a.x0<=q.x1+r&&a.x1>=q.x0-r&&a.y0<=q.y1+r&&a.y1>=q.y0-r;};
 each(i,mask&~own){
  auto&t=*s.t[i]; if(!overlap(t.total,707107))continue;
  bool diff=false;
  each(k,t.live){
   Box b=t.bounds[k];if(!overlap(b,rad[k]))continue;
   auto f=bans[k];
   if(!(ready&bit(k))){
    ready|=bit(k);
    auto point=[&](int d,ll r){
      Pt a=norm[d];
      return HP{a,dot(a,Pt{a.x>0?q.x1:q.x0,a.y>0?q.y1:q.y0})+r};
    };
    for(int j=0;j<4;j++)f[j]=point(j*B,lam[k][j*B]);
    for(int j=0;j<8;j++)f[j+4]=point((k+j%2+j/2*B)%R,mid[k][j%2]);
   }
   if(ll(b.x0)*G*G>=f[0].c||ll(-b.x1)*G*G>=f[2].c||ll(b.y0)*G*G>=f[1].c||ll(-b.y1)*G*G>=f[3].c)continue;
   if(Ban::apply(t.p[k],out,f,12)&&out!=t.p[k]){s.edit(i).p[k].swap(out);diff=true;}
  }
  if(diff){
   auto&u=*s.t[i];u.refresh();todo|=bit(i);
   if(!u.live)return true;
  }
 }
 return false;
}
struct Info{int L,R,l,a,id;};
bool sweep(Layer&s,int ax,int rev,bits&todo){
 Info v[N];int n=0,tr=1-ax;
 each(i,mask){
  auto&t=*s.t[i];if(t.l[tr]>=t.r[tr])continue;
  int l=U,a=-U;
  each(k,t.live){
   auto b=t.bounds[k];
   l=min(l,(rev?U-hi(b,ax):lo(b,ax))-rad[k]);
   a=max(a,(rev?U-lo(b,ax):hi(b,ax))+rad[k]-D);
  }
  v[n++]={t.l[tr],t.r[tr],max(gap,l),a,int(i)};
 }
 if(n<2)return false;
 sort(v,v+n,[](Info x,Info y){return x.a<y.a||(x.a==y.a&&x.id<y.id);});
 for(int j=0;j<n;j++){
  int x=v[j].L,y=U;bits own=0;
  int z[6],len=0;
  for(int m=0;m<n;m++){
   auto t=v[m];
   if(t.L>x||t.R<x)continue;
   if(t.L==x&&j>m)continue;
   y=min(y,t.R);own|=bit(t.id);
   int pos=len++;
   if(len>=6)return true;
   while(pos&&z[pos-1]>t.l){z[pos]=z[pos-1];--pos;}
   z[pos]=t.l;
   if(len<2||j>m)continue;
   int b=0;
   for(int k=0;k<len;k++)b=max(b,z[k]+(len-k)*D);
   if(b>=U-gap)return true;
   if(t.a>=b)continue;
   int p=rev?U-b:t.a,r=rev?U-t.a:b;
   if(draw(s,own,ax?Box{x,y,p,r}:Box{p,r,x,y},todo))return true;
  }
 }
 return false;
}
bool visit(Layer&s,bits&todo){
 for(int ax:{0,1})for(int rev:{0,1})if(sweep(s,ax,rev,todo))return true;
 return false;
}
}


// A longitudinal chain with prescribed possible signs.
// The two-wall sum is integrated over levels of the interleaved
// tile slopes and separating normal slopes. See PROOF.md.
namespace signpath {
int lowSlope[B],slope[B],sg[B],rate[1001];
ll direct=0,paired=0,excursion=0,attempt=0;
void init(){
 for(int e=0;e<=1000;e++){
  ll s=1000000+ll(e)*e;
  rate[e]=int(wide(D)*(1000-e)*1000000000/(wide(s)*s));
 }
 for(int k=0;k<B;k++){
  auto l=frame(cut[k],G),r=frame(cut[k+1],G);
  auto absSlope=[](Frame a){
    int c=max(a.v.x,a.v.y),s=min(a.v.x,a.v.y);
    return (s*1000+c-1)/c;
  };
  slope[k]=max(absSlope(l),absSlope(r));
  sg[k]=(l.v.x>l.v.y?1:0)|(r.v.x<r.v.y?2:0);
  if(sg[k]==3)slope[k]=1000;
  auto absLo=[](Frame a){return 1000*min(a.v.x,a.v.y)/max(a.v.x,a.v.y);};
  lowSlope[k]=min(absLo(l),absLo(r));
 }
}
struct Check{
 int E[N],signs[N],seq[6],ax,budget,Y[N],Z[N];
 Box b[N];bits live[N],edge[N],forced[N],pending[N]{};
 // Require the sum of incoming and outgoing rate bounds at both
 // ends of each possible excursion to absorb its transverse rise.

 // Credit the positive part of the integrated width on a mandatory
 // initial interval of levels. The excess at n=0 can be negative.
 bool mandatory(int m,int e){
  int i=seq[m-1],j=seq[m];
  int X=hi(b[j],ax)-lo(b[i],ax);
  if(X>=D)return false;
  int Y0=max(hi(b[j],1-ax)-lo(b[i],1-ax),hi(b[i],1-ax)-lo(b[j],1-ax));
  int a=e+1;
  each(k,live[i]|live[j]){
   if(1000LL*X+ll(slope[k])*Y0<=1000LL*D)continue;
   a=min(a,lowSlope[k]);
  }
  if(a>e)return true; // No separator can fit.
  if(!Y0)return true;
  a=max(a,int(1000LL*(D-X)/Y0));
  if(!a)return false;
  int A[5]={-D,-D,-D,-D,-D};
  for(int p=0;p<m;p++)for(int q=m;q<6;q++){
   int u=seq[p],v=seq[q],n=q-p-1;
   A[n]=max(A[n],max(Z[v]-Y[u],Z[u]-Y[v])-D);
  }
  auto segment=[&](int start,int width,bool optional){
   ll sum=0;
   for(int k=0;k<=10;k++){
    int loss=A[0];
    for(int n=1;n<5;n++)loss=max(loss,A[n]-94*n*(10*start+width*k));
    if(optional)loss=max(0,loss);
    sum+=((k==0||k==10)?1:2)*loss;
   }
   return ll(width)*sum;
  };
  return segment(0,a,false)+segment(a,e-a,true)<=40000LL*gap;
 }
 bool twoarm(){
  int low=U,high=0;
  for(int m=0;m<6;m++){
   int u=seq[m];if(E[u]>440)return false;
   low=min(low,Y[u]);high=max(high,Z[u]);
  }
  if(high-low>D&&(!(searchMode&131072)||(gap==0&&!(searchMode&524288))))return false;
  auto good=[&](int a,int b0,int e){
   int l=U,r=0;
   for(int m=a;m<=b0;m++){
    int u=seq[m];
    e=max(e,E[u]);
    l=min(l,lo(b[u],ax^1));r=max(r,hi(b[u],ax^1));
   }
   ll c=1000000+ll(e)*e;
   return wide(2)*c*c*(r-l)<=wide(D)*1000000*(2000000-3000*e-e*e);
  };
  for(int m=1;m<=5;m++){
   if(!good(0,m-1,E[seq[m]])||!good(m,5,E[seq[m-1]]))continue;
   if(high-low<=D)return true;
   // Over the split, each slope level used by the middle separator
   // persists through the intervening tiles of the monotone paths.
   // Their quadratic width costs improve the excursion inequality.
   int e=max(E[seq[m-1]],E[seq[m]]);
   if(ll(high-low-D)*e<=2000LL*gap){excursion++;return true;}
   ++attempt;
   if((searchMode&524288)&&mandatory(m,e)){++excursion;return true;}
   int A[5]={};
   for(int i=0;i<m;i++)for(int j=m;j<6;j++){
    int u=seq[i],v=seq[j],n=j-i-1;
    A[n]=max(A[n],max(Z[v]-Y[u],Z[u]-Y[v])-D);
   }
   if(ll(A[0])*e>2000LL*gap)continue;
   // Ten trapezoids over [0,e/1000] majorize a maximum of affine functions.
   ll sum=0;
   for(int q=0;q<=10;q++){
    int loss=A[0];
    for(int n=1;n<5;n++)loss=max(loss,A[n]-94*n*e*q);
    sum+=((q==0||q==10)?1:2)*loss;
   }
   if(sum*e<=40000LL*gap){++excursion;return true;}
  }
  return false;
 }
 bool blocked(){
  int K[6],L[6],R[6];
  for(int m=0;m<6;m++){
   int u=seq[m];
   int e=E[u];
   if(m)e=max(e,E[seq[m-1]]);
   if(m<5)e=max(e,E[seq[m+1]]);
   L[m]=lo(b[u],ax^1);R[m]=hi(b[u],ax^1);K[m]=rate[e];
   if(searchMode&262144)K[m]=int(2000LL*D*(1000-e)/(2000000+e*e)+1000LL*D*e/(4000000+e*e));
  }
  for(int i=0;i<5;i++){
   int live=3;
   for(int j=i+1;j<6&&live;j++){
    if((live&(1<<ax)) && 2*(R[j]-L[i])>K[i]+K[j])return false;
    if((live&(2>>ax)) && 2*(R[i]-L[j])>K[i]+K[j])return false;
    live&=signs[seq[j]];
   }
  }
  return true;
 }
 bool visit(int n,int sw){
  if(n==6){
   if(!blocked()&&(!(searchMode&32768)||!twoarm()))return false;
   if(sw<0){direct++;return true;}
   int i=seq[sw-1],j=seq[sw];
   if(ax&&((pending[i]&bit(j))||(pending[j]&bit(i)))){paired++;return true;}
   if(!ax)pending[i]|=bit(j);
   return false;
  }
  int i=seq[n-1];
  each(j,sw<0?edge[i]:forced[i]){
   if(--budget<=0)return false;
   seq[n]=int(j);
   if(visit(n+1,(forced[i]&bit(j))?sw:n))return true;
  }
  return false;
 }
 bool check(const Layer&s){
  bits active=0;
  each(i,mask){
   auto&t=*s.t[i];b[i]=t.total;live[i]=t.live;
   E[i]=0;signs[i]=0;
   each(k,t.live){E[i]=max(E[i],slope[k]);signs[i]|=sg[k];}
   if(E[i]<=620)active|=bit(i);
  }
  if(__builtin_popcountll(active)<6)return false;
  for(ax=0;ax<2;ax++){
   budget=12000;
   if(searchMode&32768)each(i,active){
    int u=0,v=0;
    each(j,mask&~bit(i)){
     auto&o=*s.t[j];
     if(o.l[ax]>lo(b[i],ax)||o.r[ax]<hi(b[i],ax)||o.l[ax]>=o.r[ax])continue;
     u+=hi(b[j],ax^1)<lo(b[i],ax^1);
     v+=lo(b[j],ax^1)>hi(b[i],ax^1);
    }
    int t=(E[i]*E[i]+3)/4;
    Y[i]=max(gap+u*D+D/2,lo(b[i],ax^1)-t);
    Z[i]=min(U-gap-v*D-D/2,hi(b[i],ax^1)+t);
    if(Y[i]>Z[i])return true;
   }

   each(i,active){
    edge[i]=forced[i]=0;
    each(j,active&~bit(i)){
     int e=max(E[i],E[j]);
     int x=lo(b[j],ax)-hi(b[i],ax);
     int X=hi(b[j],ax)-lo(b[i],ax);
     if(x<=0||x>2*D||X<400000)continue;
     int y=max(hi(b[j],1-ax)-lo(b[i],1-ax),hi(b[i],1-ax)-lo(b[j],1-ax));
     if((y>D&&!(searchMode&32768))||1000LL*x<=ll(e)*y)continue;
     edge[i]|=bit(j);
     ll z=1000LL*y+ll(e)*X;
     if(X>=1000*e&&wide(z)*z<=wide(1000000+e*e)*D*D)forced[i]|=bit(j);
    }
   }
   each(i,active){
    seq[0]=int(i);
    if(budget>0&&visit(1,-1))return true;
   }
  }
  return false;
 }
};
}

#include "hall.h"
#include "axis.h"
#include "choice.h"
#ifdef RANK_SPAN
#include "rankcut.h"
#endif
void search(int d){
 if(nodes>=stop||failed){stalled++;return;}
 auto& par=space[d];nodes++;peakd=max(peakd,ll(d));
 if(d>=((searchMode&131072)?88:B==48?55:(B==56?48:((searchMode&8192)?56:42)))){failed++;leaves++;return;}
 if(d>0&&(searchMode&16)&&(d%3==0)){
  if(reduce(par,mask,4)){leaves++;return;}
 }
 if(B==64&&d>=3){
  bits todo=0;
  #ifdef RANK_SPAN
  if((searchMode&8388608)&&rankcut::visit(par,todo)){bands++;leaves++;return;}
  #endif
  if(armPass(par,todo)||((searchMode&8192)&&slabs::visit(par,todo))){emptyN++;leaves++;return;}
  if((searchMode&2097152)&&(markband::hall(par,0,todo)||markband::hall(par,1,todo))){
     markband::ended++;bands++;leaves++;return;
  }
  if(todo&&reduce(par,todo,2)){leaves++;return;}
 }
 if((searchMode&16384)&&d>=3&&signpath::Check{}.check(par)){bands++;leaves++;return;}
 static bends::Solver jobs[100]; auto&solver=jobs[d];solver=bends::Solver{};
 if(d>=3){
    bits todo=0;
    if(solver.check(par,todo)){bends::ended++;bands++;leaves++;return;}
    if(todo&&reduce(par,todo,3)){leaves++;return;}
 }
 Target tar=linePick(par);
 if(tar.axis<0||tar.loss>((searchMode&1024)?2.17:1.75)){
  if(reduce(par,mask,B==48?6:5)){leaves++;return;}
  tar=linePick(par);
 }
 bool refine=B==48?(d>=7&&(d%3==1||d>=17||tar.axis<0||tar.loss>2.65)):
                       (d>=5&&(d%3==2||d>=(B==56?13:14)||tar.axis<0||tar.loss>2.55));
 if(refine&&(searchMode&256)){
  int maxBins=B==48?(d>=16?14:7):B==56?(d>=11?15:9):(d>=11?31:14);
  int iters=B==48?(d>=16?9:5):(d>=11?(B==56?8:7):4);
  if(fine::tighten(par,maxBins,iters)){emptyN++;leaves++;return;}
  if(reduce(par,mask,6)){leaves++;return;}
  tar=linePick(par);
 }
 if((searchMode&512)&&(d>=(B==48?12:14)||tar.axis<0||tar.loss>2.45)){
  if(d>=5&&par.nsplit<8&&(searchMode&1048576)){
    int i=-1,j=-1;
    if(solver.choose(i,j)){
      bisections++;axischoice::branches++;
      for(int a:{0,1}){if(failed||stalled)return;
        auto&ch=space[d+1];ch.start(par.t);ch.inherit(par);
        ch.denied[1-a][i]|=bit(j);ch.denied[1-a][j]|=bit(i);ch.nsplit++;
        bits todo=0;
        if(axischoice::trim(ch,i,j,a,todo)||axischoice::trim(ch,j,i,a,todo)){
           axischoice::now++;instant++;leaves++;continue;
        }
        if(reduce(ch,todo|bit(i)|bit(j),rounds)){leaves++;continue;}
        search(d+1);
      }
      return;
    }
  }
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
   for(int b=0;b<2;b++){if(failed||stalled)return;
    auto&ch=space[d+1];ch.start(par.t);ch.inherit(par);ch.cut({best,kind,v},b);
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
    if(!(par.t[i]->lm[tar.axis]<tar.v&&tar.v<par.t[i]->rm[tar.axis]))throw runtime_error("unforced tile");
    continue;
   }
   for(int side:{-1,1}){if(failed||stalled)return;
    auto&ch=space[d+1];ch.start(par.t);ch.inherit(par);
    bool changed=bandCut(ch,i,tar.axis,tar.v,side);
    if(!ch.t[i]->live){emptySide++;leaves++;continue;}
    sides++;
    if(reduce(ch,touched|bit(i),rounds)){leaves++;continue;}
    if(!changed&&!touched&&!(searchMode&8)){failed++;leaves++;continue;}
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
  if(!t.live||t.lm[tar.axis]>=tar.v||t.rm[tar.axis]<=tar.v)throw runtime_error("invalid band");
 }
 full++;
}

vector<bits> masks(){
 set<bits> all;
 for(int a=0;a<N;a++){
  Pt p=mark[a]; if(p.x!=500000*(1+a/3)||p.y!=875000+850000*(2*(a%3)+1-(a/3)%2))throw runtime_error("mark");
  for(int b=a+1;b<N;b++){
    for(int e=b+1;e<N;e++){
     bits v=bit(a)|bit(b)|bit(e),w=0;
     each(i,v)w|=bit(3*(10-i/3)+i%3);
     if(v>=w)all.insert((bit(N)-1)^v);
    }
  }
 }
 if(all.size()!=2751)throw runtime_error("mirror count");
 return {all.begin(),all.end()};
}
int symmetry(){
 for(int i=0;i<N;i++)if(bool(mask&bit(i))!=bool(mask&bit(3*(10-i/3)+i%3)))return -1;
 for(int i:{16,15,17})if(mask&bit(i))return i;
 return -1;
}
int main(int argc,char**argv){
 if(argc!=9)return 2;
 gap=stoi(argv[8]);
 if(gap<0||gap>500000)throw runtime_error("wall");
 markband::enabled=stoi(argv[5])&2097152;
 init();armInit();slabs::init();signpath::init();bends::setup();axischoice::init();markband::prep();int idx=stoi(argv[1]);
 if(argc>2)rounds=stoi(argv[2]);if(argc>3)rootRounds=stoi(argv[3]);
 if(argc>4)stop=stoi(argv[4]);if(argc>5)searchMode=stoi(argv[5]);if(argc>6)penalty=stoi(argv[6])/1000.;
 if(argc>7)passThreshold=stoi(argv[7]);
 if(stop<0||passThreshold>1000000||penalty<=0||penalty>.5||passThreshold<0||rounds<1||rounds>100||rootRounds<1||rootRounds>100)throw runtime_error("settings");
 mask=masks().at(idx);int cut=symmetry();
 State initialSet;for(int i=0;i<N;i++)initialSet[i]=&initial[i];
 auto&s=space[0];s.start(initialSet);if(cut>=0)s.cut({cut,0,3000000},0);
 auto st=clock();
 bool done=marks(s)||reduce(s,mask,rootRounds);double sec0=double(clock()-st)/CLOCKS_PER_SEC;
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
     <<" "<<lines<<" "<<bisections<<" "<<emptySide<<" "<<centralEmpty<<" "<<instant<<" "<<peakKB<<" "<<gap<<" "<<fine::calls<<" "<<fine::kills<<endl;
 if(getenv("COUNTS"))cerr<<"direct paired excursion costly "<<signpath::direct<<" "<<signpath::paired<<" "<<signpath::excursion<<" "<<signpath::attempt<<endl;
 #ifdef RANK_SPAN
 cerr<<"RANK "<<rankcut::calls<<" "<<rankcut::ended<<" "<<rankcut::trims<<endl;
 #endif
 cerr<<"HALL "<<markband::calls<<" "<<markband::hits<<" "<<markband::trims<<" "<<markband::ended<<endl;
 cerr<<"AXIS "<<axischoice::branches<<" "<<axischoice::now<<" "<<axischoice::trims<<endl;
 cerr<<"Bends "<<bends::attempts<<" "<<bends::ended<<" "<<bends::rejected<<" "<<bends::pruned<<" "<<bends::trimmed<<endl;
 return success?0:1;
}
