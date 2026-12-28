// Single-file zero-dependency exact verifier for s(41)
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <vector>
#include <immintrin.h>

static const int Q=4096, K=192, KC=48, M=K/KC, J=4*KC, JF=4*K;
static const int CUT[K+1]={0,17,34,50,67,84,101,117,134,151,168,184,201,218,235,252,268,285,302,319,336,353,370,387,403,420,437,454,471,488,505,522,539,556,573,590,608,625,642,659,676,693,711,728,745,763,780,797,815,832,850,867,885,902,920,937,955,973,990,1008,1026,1044,1062,1080,1098,1115,1134,1152,1170,1188,1206,1224,1243,1261,1279,1298,1316,1335,1353,1372,1390,1409,1428,1447,1466,1485,1503,1523,1542,1561,1580,1599,1619,1638,1657,1677,1697,1716,1736,1756,1776,1796,1816,1836,1856,1876,1896,1917,1937,1958,1978,1999,2020,2041,2062,2083,2104,2125,2146,2168,2189,2211,2233,2254,2276,2298,2320,2343,2365,2387,2410,2432,2455,2478,2501,2524,2547,2570,2594,2617,2641,2665,2689,2713,2737,2761,2786,2810,2835,2860,2885,2910,2935,2961,2986,3012,3038,3064,3090,3116,3143,3170,3197,3224,3251,3278,3306,3334,3362,3390,3418,3446,3475,3504,3533,3563,3592,3622,3652,3682,3712,3743,3774,3805,3836,3868,3900,3932,3964,3997,4030,4063,4096};

// Engine: positions of the centres of unit squares, cut by their neighbours, for all angles at once.
// All coordinates are whole numbers (4,000,000 = one unit) held in doubles; every product and sum used in a test is a whole number
// below 2^53 and therefore exact. The only rounded step is the crossing point of a cut, which is rounded outward (see cross()).
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <memory>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
#include <immintrin.h>
using namespace std; typedef double D; typedef long long I; typedef unsigned long long U;

#ifdef __AVX512F__
struct V{__m512d a;}; static inline V ld(const D*p){return{_mm512_loadu_pd(p)};} static inline V s1(D x){return{_mm512_set1_pd(x)};} static inline void sto(D*p,V v){_mm512_storeu_pd(p,v.a);}
static inline V operator+(V x,V y){return{_mm512_add_pd(x.a,y.a)};} static inline V operator-(V x,V y){return{_mm512_sub_pd(x.a,y.a)};} static inline V operator*(V x,V y){return{_mm512_mul_pd(x.a,y.a)};} static inline V operator/(V x,V y){return{_mm512_div_pd(x.a,y.a)};}
static inline V fma_(V x,V y,V z){return{_mm512_fmadd_pd(x.a,y.a,z.a)};}
static inline V vmin(V x,V y){return{_mm512_min_pd(x.a,y.a)};} static inline V vmax(V x,V y){return{_mm512_max_pd(x.a,y.a)};} static inline unsigned ge(V x,V y){return _mm512_cmp_pd_mask(x.a,y.a,_CMP_GE_OQ);}
static inline V sel(unsigned m,V x,V y){return{_mm512_mask_blend_pd((__mmask8)m,y.a,x.a)};}
#else
struct V{__m256d a,b;}; static inline V ld(const D*p){return{_mm256_loadu_pd(p),_mm256_loadu_pd(p+4)};} static inline V s1(D x){__m256d v=_mm256_set1_pd(x);return{v,v};} static inline void sto(D*p,V v){_mm256_storeu_pd(p,v.a);_mm256_storeu_pd(p+4,v.b);}
static inline V operator+(V x,V y){return{_mm256_add_pd(x.a,y.a),_mm256_add_pd(x.b,y.b)};} static inline V operator-(V x,V y){return{_mm256_sub_pd(x.a,y.a),_mm256_sub_pd(x.b,y.b)};} static inline V operator*(V x,V y){return{_mm256_mul_pd(x.a,y.a),_mm256_mul_pd(x.b,y.b)};} static inline V operator/(V x,V y){return{_mm256_div_pd(x.a,y.a),_mm256_div_pd(x.b,y.b)};}
static inline V fma_(V x,V y,V z){return{_mm256_fmadd_pd(x.a,y.a,z.a),_mm256_fmadd_pd(x.b,y.b,z.b)};}
static inline V vmin(V x,V y){return{_mm256_min_pd(x.a,y.a),_mm256_min_pd(x.b,y.b)};} static inline V vmax(V x,V y){return{_mm256_max_pd(x.a,y.a),_mm256_max_pd(x.b,y.b)};} static inline unsigned ge(V x,V y){return _mm256_movemask_pd(_mm256_cmp_pd(x.a,y.a,_CMP_GE_OQ))|_mm256_movemask_pd(_mm256_cmp_pd(x.b,y.b,_CMP_GE_OQ))<<4;}
static inline V sel(unsigned m,V x,V y){static const long long B[16][4]={{0,0,0,0},{-1,0,0,0},{0,-1,0,0},{-1,-1,0,0},{0,0,-1,0},{-1,0,-1,0},{0,-1,-1,0},{-1,-1,-1,0},{0,0,0,-1},{-1,0,0,-1},{0,-1,0,-1},{-1,-1,0,-1},{0,0,-1,-1},{-1,0,-1,-1},{0,-1,-1,-1},{-1,-1,-1,-1}};return{_mm256_blendv_pd(y.a,x.a,_mm256_castsi256_pd(_mm256_loadu_si256((const __m256i*)B[m&15]))),_mm256_blendv_pd(y.b,x.b,_mm256_castsi256_pd(_mm256_loadu_si256((const __m256i*)B[m>>4&15])))};}
#endif
static inline D rmin(V v){D t[8];sto(t,v);D m=t[0];for(int i=1;i<8;i++)m=min(m,t[i]);return m;}

const D ONE=4000000,H=2000000,INF=1e300; const int VM=16,B=J/8,PAD=16;
int N; D MX[64],MY[64]; D WALL,OWN,INIT; vector<int> NEAR[64]; D WALLK[K+1];
// fine directions: the angle cuts and their quarter turns; coarse directions: every M-th of them
D FX[JF+2*PAD],FY[JF+2*PAD],FL[JF+2*PAD],RX[J+PAD],RY[J+PAD],LEN[J+PAD];
D WC[K][J];            // half width of a square of angle range a in coarse direction l (times its length), smallest over the range
D WMIN[J];D WF[K][JF+2*PAD];             // smallest of these over all ranges
D SX[K][4][8],SY[K][4][8],SW[K][4][8]; // fine directions of the coarse gap that contains side k of range a, and the half widths there
D OX[K][8],OY[K][8],OL[K][8];          // the eight side directions of range a (4 sides, both ends) and 
unsigned char MR[K][B],ML[K][B];       // coarse directions whose right/left gap contains a side of range a
D AL[M+1],BE[M+1];                     // filled per gap below
D GA[KC][M+1],GB[KC][M+1],GK[KC];      // fine direction s of gap q = GA*left + GB*right
struct Rule{D dx[8],dy[8],t[8];}; struct Rules{vector<Rule> r;vector<int> peer;vector<char> ban;D lx,ly,hx,hy;}; Rules RU[64][K];
static inline D flh(D a,D b){__int128 x=(__int128)(I)a*(I)H,y=(I)b;return (D)(I)(x>=0?x/y:-((-x+y-1)/y));} // floor(H*a/b)
// corners are whole numbers below 2^24, so single precision holds them exactly
struct alignas(32) Zone{float x[VM],y[VM];D ar,sqar;int n,bin;unsigned live;int fresh;const Rules*b;};
// thread-local intrusive copy-on-write pool for Zone arrays (zero heap contention, zero atomic refcounts)
struct ZBuf{int ref;int sz;Zone d[K];};
struct ZPool{
  vector<ZBuf*> fl;
  vector<unique_ptr<ZBuf[]>> slabs;
  ZBuf* alloc(){
    if(fl.empty()){
      const int NS=128;
      auto s=make_unique<ZBuf[]>(NS);
      for(int i=0;i<NS;i++)fl.push_back(&s[i]);
      slabs.push_back(move(s));
    }
    ZBuf* b=fl.back();fl.pop_back();b->ref=1;b->sz=0;return b;
  }
  void rel(ZBuf* b){if(b&&--b->ref==0)fl.push_back(b);}
};
static thread_local ZPool ZP;
struct ZV{
  ZBuf* p=nullptr;
  ZV()=default;
  ZV(const ZV& o):p(o.p){if(p)p->ref++;}
  ZV(ZV&& o)noexcept:p(o.p){o.p=nullptr;}
  ZV& operator=(const ZV& o){if(this!=&o){if(o.p)o.p->ref++;ZP.rel(p);p=o.p;}return *this;}
  ZV& operator=(ZV&& o)noexcept{if(this!=&o){ZP.rel(p);p=o.p;o.p=nullptr;}return *this;}
  ~ZV(){ZP.rel(p);}
  size_t size()const{return p?(size_t)p->sz:0;}
  bool empty()const{return !p||p->sz==0;}
  const Zone* begin()const{return p?p->d:nullptr;}
  const Zone* end()const{return p?p->d+p->sz:nullptr;}
  const Zone& operator[](size_t i)const{return p->d[i];}
  ZBuf* mut_buf(){
    if(!p){p=ZP.alloc();}
    else if(p->ref>1){ZBuf* nb=ZP.alloc();nb->sz=p->sz;memcpy(nb->d,p->d,p->sz*sizeof(Zone));p->ref--;p=nb;}
    return p;
  }
  void adopt(ZBuf* nb){ZP.rel(p);p=nb;}
  void push_back(const Zone& z){ZBuf* b=mut_buf();b->d[b->sz++]=z;}
};
struct Sq{ZV z;D lx,ly,hx,hy,news=0,min_ar=INF,tot_ar=0;D g[J];short hint[K];};
struct BoardBuf{Sq s[64];};
struct BPool{
  vector<BoardBuf*> fl;
  vector<unique_ptr<BoardBuf[]>> slabs;
  BoardBuf* alloc(){
    if(fl.empty()){
      const int NS=32;
      auto s=make_unique<BoardBuf[]>(NS);
      for(int i=0;i<NS;i++)fl.push_back(&s[i]);
      slabs.push_back(move(s));
    }
    BoardBuf* b=fl.back();fl.pop_back();return b;
  }
  void rel(BoardBuf* b){
    if(!b)return;
    for(int i=0;i<N;i++){ZP.rel(b->s[i].z.p);b->s[i].z.p=nullptr;}
    fl.push_back(b);
  }
};
static thread_local BPool BP;
struct Board{
  BoardBuf* b=nullptr;
  Board()=default;
  Board(const Board& o){if(o.b){b=BP.alloc();for(int i=0;i<N;i++)b->s[i]=o.b->s[i];}}
  Board(Board&& o)noexcept:b(o.b){o.b=nullptr;}
  Board& operator=(const Board& o){
    if(this!=&o){
      if(!o.b){BP.rel(b);b=nullptr;}
      else{if(!b)b=BP.alloc();for(int i=0;i<N;i++)b->s[i]=o.b->s[i];}
    }
    return *this;
  }
  Board& operator=(Board&& o)noexcept{if(this!=&o){BP.rel(b);b=o.b;o.b=nullptr;}return *this;}
  ~Board(){BP.rel(b);}
  void ensure(){if(!b)b=BP.alloc();}
  Sq& operator[](int i){return b->s[i];}
  const Sq& operator[](int i)const{return b->s[i];}
};
D ACC=1e-3,TOL=3e-3,MINNEWS=2e-2;int ROUNDS=330;
static void rot4(int k,D x,D y,D&u,D&v){if(k==0){u=x;v=y;}else if(k==1){u=-y;v=x;}else if(k==2){u=-x;v=-y;}else{u=y;v=-x;}}
bool setupFromMarks(const vector<array<D,2>>& marks,D side,D own){N=(int)marks.size();if(N<=0||N>64)return false;for(int i=0;i<N;i++){MX[i]=(D)llround(marks[i][0]*4e6);MY[i]=(D)llround(marks[i][1]*4e6);}WALL=llround(side*2e6);OWN=llround(own*4e6);INIT=ceil(OWN*1.41422);
  for(int j=0;j<JF+2*PAD;j++){int q=j%JF,c=CUT[q%K];rot4(q/K,(D)Q*Q-(D)c*c,2.0*Q*c,FX[j],FY[j]);FL[j]=(D)Q*Q+(D)c*c;}
  for(int l=0;l<J+PAD;l++){int j=(l%J)*M;RX[l]=FX[j];RY[l]=FY[j];LEN[l]=FL[j];}
  for(int k=0;k<=K;k++){D c=CUT[k],a=(D)Q*Q-c*c,b=2.0*Q*c;WALLK[k]=WALL-flh(a+b,(D)Q*Q+c*c);}
  auto ax=[&](int a,D rx,D ry){D w=INF;for(int e=0;e<2;e++){D c=CUT[a+e],u=(D)Q*Q-c*c,v=2.0*Q*c;w=min(w,flh(fabs(u*rx+v*ry)+fabs(u*ry-v*rx),(D)Q*Q+c*c));}return w;};
  auto inc=[&](int a,D len){I d=CUT[a+1]-CUT[a];return (D)(I)(((__int128)(I)H*(I)len*(2LL*Q*Q-d*d))/(2LL*Q*Q));};
  for(int l=0;l<J;l++)WMIN[l]=INF;memset(MR,0,sizeof MR);memset(ML,0,sizeof ML);
  for(int a=0;a<K;a++){for(int l=0;l<J;l++){WC[a][l]=ax(a,RX[l],RY[l]);WMIN[l]=min(WMIN[l],WC[a][l]);}
    for(int j=0;j<JF+2*PAD;j++){int q=j%JF%K;WF[a][j]=(q==a||q==(a+1)%K)?inc(a,FL[j%JF]):ax(a,FX[j%JF],FY[j%JF]);}
    for(int k=0;k<4;k++){int l=a/M+k*KC;MR[a][l/8]|=1<<(l%8);int r=(l+1)%J;ML[a][r/8]|=1<<(r%8);for(int e=0;e<2;e++){int j=(a+e+k*K)%JF;OX[a][2*k+e]=FX[j];OY[a][2*k+e]=FY[j];OL[a][2*k+e]=FL[j];}
      static_assert(M<=7,"gap");for(int s=0;s<8;s++){int t=min(s,M),j=(l*M+t)%JF;SX[a][k][s]=FX[j];SY[a][k][s]=FY[j];int fb=a%M;SW[a][k][s]=(t==fb||t==fb+1)?inc(a,FL[j]):ax(a,FX[j],FY[j]);}}}
  for(int q=0;q<KC;q++){D x0=FX[q*M],y0=FY[q*M],x1=FX[q*M+M],y1=FY[q*M+M],de=x0*y1-y0*x1;D mn=INF;for(int s=0;s<=M;s++){D x=FX[q*M+s],y=FY[q*M+s];GA[q][s]=(x*y1-y*x1)/de;GB[q][s]=(x0*y-y0*x)/de;if(s==0){GA[q][s]=1;GB[q][s]=0;}if(s==M){GA[q][s]=0;GB[q][s]=1;}mn=min(mn,GA[q][s]+GB[q][s]);}GK[q]=1/mn*(1+1e-9);}
  auto d2=[&](int i,int j){return (MX[i]-MX[j])*(MX[i]-MX[j])+(MY[i]-MY[j])*(MY[i]-MY[j]);};
  for(int i=0;i<N;i++){NEAR[i].clear();for(int j=0;j<N;j++)if(j!=i&&d2(i,j)<=8*ONE*ONE)NEAR[i].push_back(j);sort(NEAR[i].begin(),NEAR[i].end(),[&](int a,int b){return d2(i,a)!=d2(i,b)?d2(i,a)<d2(i,b):a<b;});
   for(int a=0;a<K;a++){Rules&T=RU[i][a];T=Rules();D w=max(WALLK[a],WALLK[a+1]);T.lx=max(-w,MX[i]-INIT);T.hx=min(w,MX[i]+INIT);T.ly=max(-w,MY[i]-INIT);T.hy=min(w,MY[i]+INIT);Rule R;int n;auto clr=[&]{n=0;for(int k=0;k<8;k++){R.dx[k]=R.dy[k]=0;R.t[k]=INF;}};auto put=[&](D x,D y,D t){R.dx[n]=x;R.dy[n]=y;R.t[n++]=t;};auto done=[&](int p,char ban){T.r.push_back(R);T.peer.push_back(p);T.ban.push_back(ban);};auto ray=[&](int k,int e){return (a+e+k*K)%JF;};
     for(int k=0;k<4;k++){clr();for(int e=0;e<2;e++){int j=ray(k,e);put(FX[j],FY[j],FX[j]*MX[i]+FY[j]*MY[i]-OWN*FL[j]);}done(-1,0);}
     for(int j:NEAR[i])if(d2(i,j)<=2*ONE*ONE){clr();for(int k=0;k<4;k++)for(int e=0;e<2;e++){int r=ray(k,e);put(FX[r],FY[r],FX[r]*MX[j]+FY[r]*MY[j]+inc(a,FL[r]));}done(j,1);
       for(int k=0;k<4;k++){bool ok=true;for(int e=0;e<2;e++){int r=ray(k,e);ok&=FX[r]*(MX[i]-MX[j])+FY[r]*(MY[i]-MY[j])>0;}if(!ok)continue;clr();for(int e=0;e<2;e++){int r=ray(k,e);for(int b=1;b<4;b++){D u,v;rot4(b,FX[r],FY[r],u,v);put(FX[r]-u,FY[r]-v,FX[r]*MX[i]+FY[r]*MY[i]-u*MX[j]-v*MY[j]);}}done(j,0);}}
     if(T.r.size()>32){puts("too many rules");return false;}}}return true;}
template<class T> static inline D area(const T*x,const T*y,int n){D t=0;for(int i=0;i<n;i++){int k=i+1==n?0:i+1;t+=(D)x[i]*(D)y[k]-(D)y[i]*(D)x[k];}return t;}
// crossing point a+f(b-a): the true point lies in the cell [px,qx]x[py,qy]. f and the point carry a rounding error below 1e-6, the margin is 1e-4.
struct Quick{D x0=0,y0=0,x=0,y=0,a=0;bool any=false;void add(D u,D v){if(!any){x0=x=u;y0=y=v;any=true;return;}a+=x*v-y*u;x=u;y=v;}D area(){return a+x*y0-y*x0;}};
static inline void cross(Quick&Z,D*cx,D*cy,int&m,D ax,D ay,D bx,D by,D f){D X=ax+f*(bx-ax),Y=ay+f*(by-ay);Z.add(X,Y);D px=floor(X-1e-4),py=floor(Y-1e-4),qx=floor(X+1e-4)+1,qy=floor(Y+1e-4)+1;cx[m]=px;cy[m++]=py;cx[m]=qx;cy[m++]=py;cx[m]=qx;cy[m++]=qy;cx[m]=px;cy[m++]=qy;}
// new polygon = convex hull of the kept corners and the cells; taken only if it is clearly smaller
static bool rebuild(Zone&s,D*cx,D*cy,int m,D acc){int o[160];for(int i=0;i<m;i++){int k=i;while(k&&(cx[o[k-1]]>cx[i]||(cx[o[k-1]]==cx[i]&&cy[o[k-1]]>cy[i]))){o[k]=o[k-1];k--;}o[k]=i;}D sx[160],sy[160];int n=0;for(int p=0;p<2;p++){int b0=n;for(int i=0;i<m;i++){int q=p?o[m-1-i]:o[i];while(n>=b0+2&&(sx[n-1]-sx[n-2])*(cy[q]-sy[n-2])-(sy[n-1]-sy[n-2])*(cx[q]-sx[n-2])<=0)n--;sx[n]=cx[q];sy[n]=cy[q];n++;}n--;}
  if(n<3)return false;D A=area(s.x,s.y,s.n),B=area(sx,sy,n);if(!(B<A*(1-acc)))return false;if(n>VM){D lx=INF,ly=INF,hx=-INF,hy=-INF;for(int i=0;i<n;i++){lx=min(lx,sx[i]);ly=min(ly,sy[i]);hx=max(hx,sx[i]);hy=max(hy,sy[i]);}if((hx-lx)*(hy-ly)*2>=A)return false;sx[0]=lx;sy[0]=ly;sx[1]=hx;sy[1]=ly;sx[2]=hx;sy[2]=hy;sx[3]=lx;sy[3]=hy;n=4;}for(int i=0;i<n;i++){if(abs(sx[i])>=14000000||abs(sy[i])>=14000000)abort();s.x[i]=sx[i];s.y[i]=sy[i];}s.n=n;s.ar=n==4?area(sx,sy,n):B;s.sqar=sqrt(s.ar);return true;}
// cut by one rule (the centre lies in at least one of up to 8 half planes): 0 same, 1 smaller, 2 empty
static int cut8(Zone&s,const Rule&r,D acc,bool&done){V X=ld(r.dx),Y=ld(r.dy),T=ld(r.t),z0=s1(0);D g[VM][8];unsigned all=255;bool h[VM];int nh=0;for(int i=0;i<s.n;i++){V v=fma_(X,s1(s.x[i]),Y*s1(s.y[i]))-T;sto(g[i],v);unsigned k=ge(v,z0);all&=k;h[i]=k;nh+=h[i];}if(all){done=true;return 0;}if(nh==s.n)return 0;if(!nh)return 2;D cx[160],cy[160];int m=0;Quick Z;for(int i=0;i<s.n;i++){int k=i+1==s.n?0:i+1;if(h[i]){Z.add(s.x[i],s.y[i]);cx[m]=s.x[i];cy[m++]=s.y[i];}if(h[i]!=h[k]){int a=h[i]?k:i,b=h[i]?i:k;D f=1;for(int q=0;q<8;q++)if(g[b][q]>=0)f=min(f,-g[a][q]/(g[b][q]-g[a][q]));cross(Z,cx,cy,m,s.x[a],s.y[a],s.x[b],s.y[b],f);}}return Z.area()<s.ar*(1-acc)&&rebuild(s,cx,cy,m,acc);}
static bool stat(Zone&s,int n){while(n--){bool ch=false;for(unsigned l=s.live;l;l&=l-1){int k=__builtin_ctz(l);bool done=false;int c=cut8(s,s.b->r[k],1e-3,done);if(done)s.live&=~(1u<<k);if(c==2)return false;ch|=c==1;}if(!ch)break;}return true;}
static void box(Sq&o){D lx=INF,ly=INF,hx=-INF,hy=-INF,mn=INF,tot=0;for(auto&z:o.z){mn=min(mn,z.ar);tot+=z.ar;for(int i=0;i<z.n;i++){D X=z.x[i],Y=z.y[i];lx=min(lx,X);hx=max(hx,X);ly=min(ly,Y);hy=max(hy,Y);}}o.lx=lx;o.hx=hx;o.ly=ly;o.hy=hy;o.min_ar=mn;o.tot_ar=tot;}

static thread_local long ncap=0,nsend=0,nreal=0; static thread_local long USE[64];
struct Cap{D F[JF+PAD],O[JF+2*PAD];D T[J+PAD];unsigned char hasO[J];}; // F: reach in every fine direction; T: reach over the own sides, in coarse directions
// The corners are stored counter-clockwise and strictly convex, so while the direction turns, the corner of smallest reach only moves forward.
static void cap(Sq&s,Cap&C){alignas(64) D FR[J+PAD],Fl[J+PAD],o[JF+PAD];for(int l=0;l<J;l++)FR[l]=Fl[l]=s.g[l]=INF;for(int j=0;j<JF+PAD;j++){C.F[j]=INF;o[j]=INF;}const V inf=s1(INF);
  for(auto&z:s.z){const int a=z.bin;const D*w=WC[a];const int n=z.n;int c=0;for(int i=1;i<n;i++){D u=RX[0]*z.x[i]+RY[0]*z.y[i],v=RX[0]*z.x[c]+RY[0]*z.y[c];if(u<v)c=i;}{int p=c?c-1:n-1;if(RX[0]*z.x[p]+RY[0]*z.y[p]==RX[0]*z.x[c]+RY[0]*z.y[c])c=p;}
    for(int l=0;l<J;l+=8){V X=ld(RX+l),Y=ld(RY+l),m=fma_(X,s1(z.x[c]),Y*s1(z.y[c]));D lx=RX[l+7],ly=RY[l+7],cur=lx*z.x[c]+ly*z.y[c];for(int k=0;k<n;k++){int q=c+1==n?0:c+1;D nx=lx*z.x[q]+ly*z.y[q];if(nx>cur)break;c=q;cur=nx;m=vmin(m,fma_(X,s1(z.x[c]),Y*s1(z.y[c])));}V ww=ld(w+l);sto(s.g+l,vmin(m-ww,ld(s.g+l)));m=m+ww;sto(FR+l,vmin(ld(FR+l),sel(MR[a][l/8],inf,m)));sto(Fl+l,vmin(ld(Fl+l),sel(ML[a][l/8],inf,m)));}
    // the gaps that contain the sides of this range: exact values at the fine directions
    for(int k=0;k<4;k++){V X=ld(SX[a][k]),Y=ld(SY[a][k]),m=fma_(X,s1(z.x[0]),Y*s1(z.y[0]));for(int i=1;i<n;i++)m=vmin(m,fma_(X,s1(z.x[i]),Y*s1(z.y[i])));D t[8];sto(t,m+ld(SW[a][k]));int j0=(a/M+k*KC)*M;for(int e=0;e<=M;e++){int j=(j0+e)%JF;C.F[j]=min(C.F[j],t[e]);}int fb=a%M;for(int e=fb;e<=fb+1;e++){int j=(j0+e)%JF;o[j]=min(o[j],t[e]);}}}
  Fl[J]=Fl[0];
  // reach in the fine directions from the two coarse neighbours (rounded down), together with the exact values
  for(int l=0;l<J;l++){int q=l%KC;D a=FR[l],b=Fl[l+1];if(a<1e299&&b<1e299)for(int s=0;s<=M;s++){int j=(l*M+s)%JF;C.F[j]=min(C.F[j],floor(GA[q][s]*a+GB[q][s]*b)-8);}}
  // own sides: a straight lower bound over each coarse gap
  for(int l=0;l<J+PAD;l++)C.T[l]=INF;
  for(int l=0;l<J;l++){int q=l%KC,s0=-1,s1_=-1;for(int s=0;s<=M;s++)if(o[(l*M+s)%JF]<1e299){if(s0<0)s0=s;s1_=s;}C.hasO[l]=(s0>=0);if(s0<0||s0==s1_)continue; // a gap holds a side only if two neighbouring fine directions have a value
    bool pair=false;for(int s=s0;s<s1_;s++)pair|=o[(l*M+s)%JF]<1e299&&o[(l*M+s+1)%JF]<1e299;if(!pair)continue;D g0,g1;{D a=GA[q][s0],b=GB[q][s0],c=GA[q][s1_],d=GB[q][s1_],u=o[(l*M+s0)%JF],v=o[(l*M+s1_)%JF],de=a*d-b*c;g0=(u*d-v*b)/de;g1=(a*v-c*u)/de;}
    D d=0;for(int s=s0;s<=s1_;s++){D v=o[(l*M+s)%JF];if(v<1e299)d=min(d,v-GA[q][s]*g0-GB[q][s]*g1);}g0=floor(g0+d*GK[q])-64;g1=floor(g1+d*GK[q])-64;C.T[l]=min(C.T[l],g0);int r=(l+1)%J;C.T[r]=min(C.T[r],g1);}
  // fine own-side values are needed too, near the sides of the other square
  for(int j=0;j<PAD;j++)C.F[JF+j]=C.F[j];for(int l=0;l<PAD;l++)C.T[J+l]=C.T[l];memcpy(C.O,o,JF*sizeof(D));for(int j=0;j<2*PAD;j++)C.O[JF+j]=C.O[j];}
// square t must keep clear of the square with cap C; true if t became smaller
static bool send(const Cap&C,Sq&t){V tl=s1(TOL*sqrt(t.min_ar)*0.7);for(int l=0;l<J;l+=8)if(ge(ld(t.g+l)+tl*ld(LEN+l),ld(C.T+l)))return false;
 nreal++;D ex[4]={t.lx,t.hx,t.hx,t.lx},ey[4]={t.ly,t.ly,t.hy,t.hy};int ub[B],nb=0;D best=-INF;int bb=0;for(int b=0;b<B;b++){int l=8*b;V X=ld(RX+l),Y=ld(RY+l),m=X*s1(ex[0])+Y*s1(ey[0]);for(int e=1;e<4;e++)m=vmax(m,X*s1(ex[e])+Y*s1(ey[e]));V df=m-ld(C.T+l)-ld(WMIN+l);if(ge(df,s1(0))){D v=-rmin(s1(0)-df);if(v>best){best=v;bb=nb;}ub[nb++]=b;}}
  bool ch=false;size_t k=0;D QT[J+8],AT[8];
  const size_t nz=t.z.size();const Zone*zs=t.z.begin();
  const bool uniq=(t.z.p->ref==1);
  ZBuf* nb_=nullptr;Zone* dst=nullptr;
  auto emit=[&](const Zone& zz){dst[k++]=zz;};
  auto start_ch=[&](size_t i){ch=true;if(uniq){dst=t.z.p->d;k=i;}else{nb_=ZP.alloc();dst=nb_->d;if(i)memcpy(dst,zs,i*sizeof(Zone));k=i;}};
  int prev_hj=-1;
  for(size_t i=0;i<nz;i++){
    const Zone&z=zs[i];const int a=z.bin;const D*wf=WF[a];
    int hj=prev_hj>=0?prev_hj:t.hint[a];
    V tol=s1(TOL*z.sqar*0.7);
    unsigned rem=(1u<<z.n)-1;
    // Fast path 1: check cached fine direction hj across all vertices before loading AT/QT/sp
    if(hj>=0){
      V fx=ld(FX+hj),fy=ld(FY+hj),rhs=ld(C.O+hj)+ld(wf+hj),tfl=tol*ld(FL+hj);
      rem=0;
      for(int v=0;v<z.n;v++)if(!ge(fma_(fx,s1(z.x[v]),fy*s1(z.y[v]))+tfl,rhs))rem|=1u<<v;
      if(!rem){t.hint[a]=hj;prev_hj=hj;if(ch)emit(z);continue;}
    }
    const D*w=WC[a];
    for(int k2=0;k2<4;k2++){int f0=a+k2*K,s0=a%M;AT[2*k2]=C.F[f0]+SW[a][k2][s0];AT[2*k2+1]=C.F[f0+1]+SW[a][k2][s0+1];}
    V ox=ld(OX[a]),oy=ld(OY[a]),ol=ld(OL[a]),at=ld(AT);
    // Fast path 2: check own-side directions OX/AT only on vertices that failed hj
    {
      V tol_ol=tol*ol;
      unsigned r2=0;
      for(unsigned u=rem;u;u&=u-1){int v=__builtin_ctz(u);if(!ge(fma_(ox,s1(z.x[v]),oy*s1(z.y[v]))+tol_ol,at))r2|=1u<<v;}
      rem=r2;
      if(!rem){if(ch)emit(z);continue;}
    }
    bool qt_ready=false;int sp[4],ns=-1;
    auto ensure_qt=[&]{if(!qt_ready){qt_ready=true;for(int b=0;b<nb;b++)sto(QT+8*b,ld(C.T+8*ub[b])+ld(w+8*ub[b]));}};
    auto ensure_sp=[&]{if(ns<0){ns=0;int base=a/M;for(int k2=0;k2<4;k2++){int l=base+k2*KC;if(C.hasO[l])sp[ns++]=l*M;}}};
    auto fine=[&](int j,V px,V py,V tl2){return ge(fma_(ld(FX+j),px,ld(FY+j)*py)+tl2*ld(FL+j),ld(C.O+j)+ld(wf+j))!=0;};
    auto hits_slow=[&](int v,V tl2){
      V px=s1(z.x[v]),py=s1(z.y[v]);
      ensure_qt();
      for(int e=0,lo=bb,hi=bb+1;e<nb;e++){
        int b=(e&1)?(hi<nb?hi++:lo--):(lo>=0?lo--:hi++),l0=8*ub[b];
        V m=fma_(ld(RX+l0),px,ld(RY+l0)*py)+tl2*ld(LEN+l0)-ld(QT+8*b);
        unsigned q=ge(m,s1(0));if(!q)continue;
        if(!(q&(q-1))){int c=__builtin_ctz(q);int j=((l0+c)*M-M+1+JF)%JF;if(fine(j,px,py,tl2)){hj=j;return true;}}
        else{D mm[8];sto(mm,m);while(q){int c=__builtin_ctz(q);for(unsigned u=q;u;u&=u-1){int d=__builtin_ctz(u);if(mm[d]>mm[c])c=d;}q&=~(1u<<c);int j=((l0+c)*M-M+1+JF)%JF;if(fine(j,px,py,tl2)){hj=j;return true;}}}
      }
      ensure_sp();
      for(int e=0;e<ns;e++)if(fine(sp[e],px,py,tl2)){hj=sp[e];return true;}
      return false;
    };
    auto hits=[&](int v,V tl2){
      V px=s1(z.x[v]),py=s1(z.y[v]);
      if(hj>=0&&fine(hj,px,py,tl2))return true;
      if(ge(fma_(ox,px,oy*py)+tl2*ol,at))return true;
      return hits_slow(v,tl2);
    };
    bool keep=true;unsigned miss=0;int fail_v=-1;
    int old_hj=hj;
    for(unsigned u=rem;u;u&=u-1){
      int v=__builtin_ctz(u);
      bool ok=(hj!=old_hj && hj>=0 && fine(hj,s1(z.x[v]),s1(z.y[v]),tol)) || hits_slow(v,tol);
      if(!ok){fail_v=v;break;}
    }
    if(fail_v>=0){
      miss|=1u<<fail_v;
      for(int v=0;v<z.n;v++)if(v!=fail_v&&!hits(v,s1(0)))miss|=1u<<v;
    }
    t.hint[a]=hj;if(hj>=0)prev_hj=hj;bool same=true;Zone nw;
    if(miss){
      if(miss==(1u<<z.n)-1){keep=false;same=false;}
      else{
        ensure_qt();ensure_sp();
        D cx[160],cy[160];int m=0;Quick Z;
        for(int a0=0;a0<z.n;a0++){
          int b0=a0+1==z.n?0:a0+1;bool h0=!(miss>>a0&1),h1=!(miss>>b0&1);
          if(h0){Z.add(z.x[a0],z.y[a0]);cx[m]=z.x[a0];cy[m++]=z.y[a0];}
          if(h0!=h1){
            int p=h0?b0:a0,b=h0?a0:b0;V px=s1(z.x[p]),py=s1(z.y[p]),bx=s1(z.x[b]),by=s1(z.y[b]);D best=1;
            auto cut=[&](V x,V y,V t0){
              V gb=fma_(x,bx,y*by)-t0;unsigned q=ge(gb,s1(0));if(!q)return;
              V ga=fma_(x,px,y*py)-t0;
              unsigned qq=q;
              best=min(best,rmin(sel(qq,ga/(ga-gb),s1(1))));
            };
            cut(ox,oy,at);
            for(int e=0;e<ns;e++)cut(ld(FX+sp[e]),ld(FY+sp[e]),ld(C.O+sp[e])+ld(wf+sp[e]));
            if(hj>=0)cut(ld(FX+hj),ld(FY+hj),ld(C.O+hj)+ld(wf+hj));
// Check all neighbouring fine rays of each coarse ray passing at b.
        // The provisional crossing can have a different passing coarse ray.
        static_assert(M>0 && 2*M-1<=8,"vector must span both adjacent coarse intervals");
        for(int q=0;q<nb&&best>0;q++){
          int l0=8*ub[q];
          V gb=fma_(ld(RX+l0),bx,ld(RY+l0)*by)-ld(QT+8*q);
          for(unsigned mask=ge(gb,s1(0));mask;mask&=mask-1){
            int c=__builtin_ctz(mask);
            int j=((l0+c)*M-M+1+JF)%JF;
            if(j!=hj)cut(ld(FX+j),ld(FY+j),ld(C.O+j)+ld(wf+j));
          }
        }
            cross(Z,cx,cy,m,z.x[p],z.y[p],z.x[b],z.y[b],best);
          }
        }
        if(Z.area()<z.ar*(1-ACC)){nw=z;if(rebuild(nw,cx,cy,m,ACC)){same=false;nw.fresh=1;}}
      }
    }
    if(!same&&!ch)start_ch(i);
    if(ch&&keep)emit(same?z:nw);
  }
  if(ch){if(uniq)t.z.p->sz=(int)k;else{nb_->sz=(int)k;t.z.adopt(nb_);}}
  return ch;}
static bool apart(const Sq&u,const Sq&v){return v.hx+1.5*ONE<u.lx||u.hx+1.5*ONE<v.lx||v.hy+1.5*ONE<u.ly||u.hy+1.5*ONE<v.ly;}
// false: some square has no place left. The square with the most news (share of its area lost since it last told its neighbours) goes first.
static inline D total(const Sq&o){return o.tot_ar;}
static bool prop(U S,Board&s,int left){static thread_local Cap C;while(left-->0){int j=-1;D m=MINNEWS;for(U u=S;u;u&=u-1){int i=__builtin_ctzll(u);if(s[i].news>m){m=s[i].news;j=i;}}if(j<0)break;ncap++;{Sq&q=s[j];bool fr=false;for(auto&z:q.z)fr|=z.fresh;if(fr){ZBuf*Q_=q.z.mut_buf();int k=0;bool ch=false;for(int i=0;i<Q_->sz;i++){Zone&z=Q_->d[i];bool keep=true;if(z.fresh){D a=z.ar;keep=stat(z,1);z.fresh=0;ch|=!keep||z.ar<a;}if(keep){if(k!=i)Q_->d[k]=z;k++;}}Q_->sz=k;if(!k)return false;if(ch)box(q);}}cap(s[j],C);s[j].news=0;for(int i:NEAR[j])if(S>>i&1){if(apart(s[i],s[j]))continue;nsend++;D a=total(s[i]);if(send(C,s[i])){USE[j]++;if(s[i].z.empty())return false;box(s[i]);s[i].news+=(a-total(s[i]))/a;}}}return true;}
static bool start(U S,Board&s){s.ensure();for(int i=0;i<N;i++){Sq&o=s[i];o.z=ZV();o.news=0;o.min_ar=INF;o.tot_ar=0;for(int j=0;j<J;j++)o.g[j]=-INF;for(int a=0;a<K;a++)o.hint[a]=-1;}for(U u=S;u;u&=u-1){int i=__builtin_ctzll(u);ZBuf* zb=ZP.alloc();for(int a=0;a<K;a++){const Rules&B=RU[i][a];if(B.lx>B.hx||B.ly>B.hy)continue;Zone z{};z.bin=a;z.b=&B;z.live=0;z.fresh=0;for(size_t k=0;k<B.r.size();k++)if(B.peer[k]<0||(bool)(S>>B.peer[k]&1)==(bool)B.ban[k])z.live|=1u<<k;z.n=4;z.x[0]=z.x[3]=B.lx;z.x[1]=z.x[2]=B.hx;z.y[0]=z.y[1]=B.ly;z.y[2]=z.y[3]=B.hy;z.ar=(B.hx-B.lx)*(B.hy-B.ly)*2;z.sqar=sqrt(z.ar);if(stat(z,3))zb->d[zb->sz++]=z;}s[i].z.adopt(zb);if(s[i].z.empty())return false;box(s[i]);s[i].news=1;}return true;}
// split: axis 0..3 = x, y, x+y, x-y at t (side 0: >= t, side 1: <= t); axis 4 = angle ranges t/1000 .. t%1000 (side 0 inside, side 1 outside)
struct Split{int i,ax;I t;}; static const D AX[4]={1,0,1,1},AY[4]={0,1,1,-1};
static bool part(const Split&p,int side,Board&s){Sq&o=s[p.i];ZBuf*O=o.z.mut_buf();int k=0;if(p.ax==4){int a=p.t/1000,b=p.t%1000;for(int i=0;i<O->sz;i++)if((O->d[i].bin>=a&&O->d[i].bin<b)==(side==0)){if(k!=i)O->d[k]=O->d[i];k++;}}
  else{Rule r;for(int q=0;q<8;q++){r.dx[q]=r.dy[q]=0;r.t[q]=INF;}D g=side?-1:1;r.dx[0]=g*AX[p.ax];r.dy[0]=g*AY[p.ax];r.t[0]=g*(D)p.t;for(int i=0;i<O->sz;i++){bool dn=false;int c=cut8(O->d[i],r,1e-3,dn);bool keep=c!=2;if(c==1)keep=stat(O->d[i],2);if(keep){if(k!=i)O->d[k]=O->d[i];k++;}}}O->sz=k;if(o.z.empty())return false;box(o);o.news=1;return true;}

// farkas_check.h - Exact outward-rounded interval arithmetic, Farkas LP certificate verifier,
// exact Krawczyk algebraic root verifier for s(41), and exact Contraction Theorem verifier.
// Zero external dependencies; requires -ffp-contract=off.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <vector>

namespace exact {

using D = double;

// IEEE binary64 intervals with outward nextafter.
struct Iv {
  D l, h;
  Iv() : l(0), h(0) {}
  Iv(D x) : l(x), h(x) {}
  Iv(D lo,D hi):l(lo),h(hi){if(!(lo<=hi&&lo>=-1e100&&hi<=1e100))abort();}
};

static inline D dn(D x) { return nextafter(x,-INFINITY); }
static inline D up(D x) { return nextafter(x,INFINITY); }
static inline Iv widen(D l, D h) { return {dn(l), up(h)}; }
static inline Iv operator+(Iv a, Iv b) { return widen(a.l + b.l, a.h + b.h); }
static inline Iv operator-(Iv a, Iv b) { return widen(a.l - b.h, a.h - b.l); }
static inline Iv operator-(Iv a) { return {-a.h, -a.l}; }
static inline Iv operator*(Iv a, Iv b) {
  D p0 = a.l * b.l, p1 = a.l * b.h, p2 = a.h * b.l, p3 = a.h * b.h;
  return widen(std::min({p0, p1, p2, p3}), std::max({p0, p1, p2, p3}));
}
static inline Iv inv(Iv b) {
  if(!(b.l>0||b.h<0))abort();
  return widen(1.0 / b.h, 1.0 / b.l);
}
static inline Iv operator/(Iv a, Iv b) { return a * inv(b); }
static inline Iv abs_iv(Iv a) {
  if (a.l >= 0) return a;
  if (a.h <= 0) return {-a.h, -a.l};
  return {0.0, std::max(-a.l, a.h)};
}
static inline D mag(Iv a) { return std::max(std::fabs(a.l), std::fabs(a.h)); }
static inline Iv hull(Iv a, Iv b) { return {std::min(a.l, b.l), std::max(a.h, b.h)}; }

// Trigonometric enclosures using interval Horner evaluation and Taylor remainders.
static Iv cos_iv(Iv x){
 if(mag(x)>7)abort();
 Iv r(1),y=x*x;
 for(int k=64;k>=2;k-=2)r=Iv(1)-r*y/Iv(k*(k-1));
 return r+Iv(-1e-25,1e-25);
}
static Iv sin_iv(Iv x){
 if(mag(x)>7)abort();
 Iv r(1),y=x*x;
 for(int k=64;k>=2;k-=2)r=Iv(1)-r*y/Iv(k*(k+1));
 return x*r+Iv(-1e-25,1e-25);
}
static Iv cos_pt(D x){return cos_iv(Iv(x));}
static Iv sin_pt(D x){return sin_iv(Iv(x));}
static Iv atan_pt(D u){
 if (!(u>=0&&u<=1))abort();
 D s=sqrt(1+u*u); // u=CUT/4096, so both operations before sqrt are exact.
 Iv x=Iv(u)/(Iv(1)+Iv(dn(s),up(s))),y=x*x,r;
 if(mag(x)>.415)abort();
 for(int m=39;m>=1;m-=2)r=Iv(1)/Iv(m)-y*r;
 return Iv(2)*(x*r+Iv(-1e-16,1e-16));
}
// Exact outward-rounded angle interval for bin range [lo, hi] (possibly negative lo for wrap-around)
// Given rational cuts CUT[0..K] and Q: angle = 2 * atan(CUT[b] / Q).
static inline Iv angle_from_cut(int cut_lo, int cut_hi, int Q_den, bool wrap_lo) {
  const Iv PI_2 = {1.5707963267948965, 1.5707963267948968};
  Iv tl = Iv(2.0) * atan_pt((D)cut_lo / (D)Q_den);
  Iv th = Iv(2.0) * atan_pt((D)cut_hi / (D)Q_den);
  if (wrap_lo) tl = tl - PI_2;
  return {tl.l, th.h};
}

// ---------- Exact Farkas verifier for a small box leaf (Task 2) ----------
// Box for n=41 squares: center c[q][0..2] (x, y, theta), half-width h[q][0..2] (>= 0).
// Every valid packing in the box with side L <= L_hi satisfies |delta[3*q + j]| <= h[q][j] and dL = L - L_hi <= 0.
// Row types in a Farkas certificate:
//   type 0 (Wall):  q, px, py (in {-0.5, 0.5}), ax (0=x,1=y), sg (-1 or +1)
//   type 1 (Sep1):  a, b, px, py (in [-0.5, 0.5]), k (0..3) - first-order linearized separation
//   type 2 (Sep2):  a, b, px, py (in [-0.5, 0.5]), k (0..3) - second-order Taylor with McCormick monomials
//   type 3 (McSq):  var i, f in {-1, -0.5, 0, 0.5, 1} (or f=99 for upper bound m <= hi^2)
//   type 4 (McPr):  var i, var j, kind (0..3 for the 4 McCormick envelope facets of delta_i * delta_j)
struct FarkasRow {
  int type;
  int a, b, k, sg;
  D px, py;
  D lam; // >= 0
};

struct BoxState {
  int n;
  D c[48][3];
  D h[48][3];
};

// Verify that for box B and side upper bound L_hi, the Farkas rows prove infeasibility for all L <= L_hi.
static bool verifyFarkasBox(const BoxState& B, D L_hi, const std::vector<FarkasRow>& rows) {
  const int n = B.n;
  const int NL = 3 * n;
  // Map monomials (min(i,j), max(i,j)) -> column index >= NL
  std::vector<std::pair<int, int>> mons;
  auto getMon = [&](int i, int j) -> int {
    if (i > j) std::swap(i, j);
    for (size_t idx = 0; idx < mons.size(); idx++)
      if (mons[idx].first == i && mons[idx].second == j) return NL + (int)idx;
    mons.push_back({i, j});
    return NL + (int)mons.size() - 1;
  };
  // Accumulators for weighted sum of rows: sum_r lam_r * (A_r * x) <= sum_r lam_r * b_r
  std::vector<Iv> col(NL, Iv(0.0));
  Iv rhs(0.0);
  auto addCol = [&](int idx, Iv v) {
    if (idx >= (int)col.size()) col.resize(idx + 1, Iv(0.0));
    col[idx] = col[idx] + v;
  };

  for (const auto& r : rows) {
    if (r.type == -1) {
      // Single-point direct contradiction: all 4 sides of square a have sup(g_kk) < 0 for point (px,py) of square b!
      int a = r.a, b = r.b;
      if (a < 0 || a >= n || b < 0 || b >= n || a == b) return false;
      if (std::fabs(r.px) > 0.5 || std::fabs(r.py) > 0.5) return false;
      Iv dx = Iv(B.c[b][0]) - Iv(B.c[a][0]), dy = Iv(B.c[b][1]) - Iv(B.c[a][1]);
      Iv cb = cos_pt(B.c[b][2]), sb = sin_pt(B.c[b][2]);
      Iv Ex = cb * Iv(r.px) - sb * Iv(r.py), Ey = sb * Iv(r.px) + cb * Iv(r.py);
      Iv JEx = -Ey, JEy = Ex, wx = dx + Ex, wy = dy + Ey;
      Iv pix = Iv(B.h[a][0]) + Iv(B.h[b][0]), piy = Iv(B.h[a][1]) + Iv(B.h[b][1]);
      Iv al(B.h[a][2]), be(B.h[b][2]), de = al + be;
      Iv al2 = al * al, al3 = al2 * al, al4 = al2 * al2, de2 = de * de, de3 = de2 * de, de4 = de2 * de2;
      const Iv PI_2(1.5707963267948965,1.5707963267948968);
      bool all_neg = true;
      for (int kk = 0; kk < 4; kk++) {
        Iv tk = Iv(B.c[a][2]) + Iv(kk)*PI_2;
        Iv n0x = cos_iv(tk), n0y = sin_iv(tk), t0x = -n0y, t0y = n0x;
        Iv v = wx * n0x + wy * n0y - Iv(0.5);
        Iv ga = wx * t0x + wy * t0y, gb = JEx * n0x + JEy * n0y;
        Iv dn_ = dx * n0x + dy * n0y, en_ = Ex * n0x + Ey * n0y, dt_ = dx * t0x + dy * t0y;
        Iv n_pi = abs_iv(n0x) * pix + abs_iv(n0y) * piy, t_pi = abs_iv(t0x) * pix + abs_iv(t0y) * piy;
        Iv first = n_pi + abs_iv(ga) * al + abs_iv(gb) * be;
        Iv quadr = al * t_pi + al2 * Iv(0.5) * Iv(std::max(0.0, (-dn_).h)) + de2 * Iv(0.5) * Iv(std::max(0.0, (-en_).h));
        Iv cub = al2 * Iv(0.5) * n_pi + al3 * (Iv(1)/Iv(6)) * (abs_iv(dt_) + t_pi) + de3 * (Iv(1)/Iv(6)) * abs_iv(gb) + al4 * (Iv(1)/Iv(24)) * abs_iv(dn_) + de4 * (Iv(1)/Iv(24)) * abs_iv(en_);
        if (!((v + first + quadr + cub).h < 0.0)) { all_neg = false; break; }
      }
      if (all_neg) return true;
      return false;
    }
    if (!(r.lam >= 0.0) || !std::isfinite(r.lam)) return false;
    if (r.lam == 0.0) continue;
    Iv lam(r.lam);

    if (r.type == 0) {
      // Wall: sg * (x_q + E_ax) <= L/2 <= L_hi/2
      int q = r.a, ax = r.k, sg = r.sg;
      if (q < 0 || q >= n || (ax != 0 && ax != 1) || (sg != 1 && sg != -1)) return false;
      if (std::fabs(r.px) > 0.5 || std::fabs(r.py) > 0.5) return false;
      Iv ct = cos_pt(B.c[q][2]), st = sin_pt(B.c[q][2]);
      Iv Ex = ct * Iv(r.px) - st * Iv(r.py);
      Iv Ey = st * Iv(r.px) + ct * Iv(r.py);
      Iv E_ax = (ax == 0) ? Ex : Ey;
      Iv JE_ax = (ax == 0) ? (-Ey) : Ex;
      Iv sgI((D)sg);
      Iv gap = Iv(L_hi) * Iv(0.5) - sgI * (Iv(B.c[q][ax]) + E_ax);
      Iv t(B.h[q][2]);
      Iv t2 = t * t, t3 = t2 * t;
      // Exact remainder: sg*(cos(a)-1)*E_ax + sg*(sin(a)-a)*JE_ax
      // cos(a)-1 in [-t^2/2, 0] => sg*(cos(a)-1)*E_ax <= max(0, -sg*E_ax)? Wait:
      // In wall inequality: sg*(c + d + E*cos(a) + JE*sin(a)) <= L/2
      // => sg*d + sg*JE*a <= L/2 - sg*(c+E) - sg*(cos(a)-1)*E - sg*(sin(a)-a)*JE
      // Note -(cos(a)-1) in [0, t^2/2], so -sg*(cos(a)-1)*E <= max(0, sg*E) * t^2/2!
      D pos_sgE = std::max(0.0, (sgI * E_ax).h);
      Iv rem = Iv(pos_sgE) * t2 * Iv(0.5) + abs_iv(JE_ax) * t3 * (Iv(1)/Iv(6));
      addCol(3 * q + ax, lam * sgI);
      addCol(3 * q + 2, lam * sgI * JE_ax);
      rhs = rhs + lam * (gap + rem);
    } else if (r.type == 1 || r.type == 2) {
      // Separation of point (px, py) of square b from square a along side k of square a
      int a = r.a, b = r.b, k = r.k;
      if (a < 0 || a >= n || b < 0 || b >= n || a == b || k < 0 || k > 3) return false;
      if (std::fabs(r.px) > 0.5 || std::fabs(r.py) > 0.5) return false;
      Iv dx = Iv(B.c[b][0]) - Iv(B.c[a][0]);
      Iv dy = Iv(B.c[b][1]) - Iv(B.c[a][1]);
      Iv cb = cos_pt(B.c[b][2]), sb = sin_pt(B.c[b][2]);
      Iv Ex = cb * Iv(r.px) - sb * Iv(r.py);
      Iv Ey = sb * Iv(r.px) + cb * Iv(r.py);
      Iv JEx = -Ey, JEy = Ex;
      Iv wx = dx + Ex, wy = dy + Ey;
      Iv pix = Iv(B.h[a][0]) + Iv(B.h[b][0]);
      Iv piy = Iv(B.h[a][1]) + Iv(B.h[b][1]);
      Iv al(B.h[a][2]), be(B.h[b][2]), de = al + be;
      Iv al2 = al * al, al3 = al2 * al, al4 = al2 * al2;
      Iv de2 = de * de, de3 = de2 * de, de4 = de2 * de2;
      const Iv PI_2(1.5707963267948965,1.5707963267948968);

      // Step 1: Strictly prove the 3 OTHER sides k' != k have sup(g_{k'}) < 0 over the entire box!
      for (int kk = 0; kk < 4; kk++) {
        if (kk == k) continue;
        Iv tk = Iv(B.c[a][2]) + Iv(kk)*PI_2;
        Iv n0x = cos_iv(tk), n0y = sin_iv(tk);
        Iv t0x = -n0y, t0y = n0x;
        Iv v = wx * n0x + wy * n0y - Iv(0.5);
        Iv ga = wx * t0x + wy * t0y;
        Iv gb = JEx * n0x + JEy * n0y;
        Iv dn_ = dx * n0x + dy * n0y;
        Iv en_ = Ex * n0x + Ey * n0y;
        Iv dt_ = dx * t0x + dy * t0y;
        Iv n_pi = abs_iv(n0x) * pix + abs_iv(n0y) * piy;
        Iv t_pi = abs_iv(t0x) * pix + abs_iv(t0y) * piy;
        Iv first = n_pi + abs_iv(ga) * al + abs_iv(gb) * be;
        D neg_dn = std::max(0.0, (-dn_).h);
        D neg_en = std::max(0.0, (-en_).h);
        Iv quadr = al * t_pi + al2 * Iv(0.5) * Iv(neg_dn) + de2 * Iv(0.5) * Iv(neg_en);
        Iv cub = al2 * Iv(0.5) * n_pi + al3 * (Iv(1)/Iv(6)) * (abs_iv(dt_) + t_pi) + de3 * (Iv(1)/Iv(6)) * abs_iv(gb) + al4 * (Iv(1)/Iv(24)) * abs_iv(dn_) + de4 * (Iv(1)/Iv(24)) * abs_iv(en_);
        Iv U_kk = v + first + quadr + cub;
        if (!(U_kk.h < 0.0)) return false; // NOT rigorously eliminated!
      }

      // Step 2: Build rigorous inequality -g_k(delta) <= 0 for side k
      Iv tk = Iv(B.c[a][2]) + Iv(k)*PI_2;
      Iv n0x = cos_iv(tk), n0y = sin_iv(tk);
      Iv t0x = -n0y, t0y = n0x;
      Iv v = wx * n0x + wy * n0y - Iv(0.5);
      Iv ga = wx * t0x + wy * t0y;
      Iv gb = JEx * n0x + JEy * n0y;
      Iv dn_ = dx * n0x + dy * n0y;
      Iv en_ = Ex * n0x + Ey * n0y;
      Iv dt_ = dx * t0x + dy * t0y;
      Iv n_pi = abs_iv(n0x) * pix + abs_iv(n0y) * piy;
      Iv t_pi = abs_iv(t0x) * pix + abs_iv(t0y) * piy;
      Iv cub = al2 * Iv(0.5) * n_pi + al3 * (Iv(1)/Iv(6)) * (abs_iv(dt_) + t_pi) + de3 * (Iv(1)/Iv(6)) * abs_iv(gb) + al4 * (Iv(1)/Iv(24)) * abs_iv(dn_) + de4 * (Iv(1)/Iv(24)) * abs_iv(en_);

      addCol(3 * b,     lam * (-n0x));
      addCol(3 * b + 1, lam * (-n0y));
      addCol(3 * a,     lam * n0x);
      addCol(3 * a + 1, lam * n0y);
      addCol(3 * a + 2, lam * (-ga));
      addCol(3 * b + 2, lam * (-gb));

      if (r.type == 1) {
        D neg_dn = std::max(0.0, (-dn_).h);
        D neg_en = std::max(0.0, (-en_).h);
        Iv quadr = al * t_pi + al2 * Iv(0.5) * Iv(neg_dn) + de2 * Iv(0.5) * Iv(neg_en);
        rhs = rhs + lam * (v + quadr + cub);
      } else {
        int A_ = 3 * a + 2, B_ = 3 * b + 2;
        addCol(getMon(A_, A_),       lam * (dn_ * Iv(0.5) + en_ * Iv(0.5)));
        addCol(getMon(B_, B_),       lam * (en_ * Iv(0.5)));
        addCol(getMon(A_, B_),       lam * (-en_));
        addCol(getMon(A_, 3 * b),    lam * (-t0x));
        addCol(getMon(A_, 3 * b + 1),lam * (-t0y));
        addCol(getMon(A_, 3 * a),    lam * t0x);
        addCol(getMon(A_, 3 * a + 1),lam * t0y);
        rhs = rhs + lam * (v + cub);
      }
    } else if (r.type == 3) {
      // McCormick for m = x_i^2 on [-hi, hi]
      int i = r.a;
      if (i < 0 || i >= NL) return false;
      int mcol = getMon(i, i);
      Iv hi(B.h[i / 3][i % 3]);
      if (r.k == 99) {
        // m <= hi^2
        addCol(mcol, lam);
        rhs = rhs + lam * (hi * hi);
      } else {
        // -m + 2*c*x_i <= c^2 for any c (r.px = c)
        Iv c(r.px);
        addCol(mcol, -lam);
        addCol(i, lam * Iv(2.0) * c);
        rhs = rhs + lam * (c * c);
      }
    } else if (r.type == 4) {
      // McCormick for m = x_i * x_j on [-hi, hi] x [-hj, hj]
      int i = r.a, j = r.b, kind = r.k;
      if (i < 0 || i >= NL || j < 0 || j >= NL || i == j || kind < 0 || kind > 3) return false;
      int mcol = getMon(i, j);
      Iv hi(B.h[i / 3][i % 3]), hj(B.h[j / 3][j % 3]);
      Iv prod = hi * hj;
      if (kind == 0) { addCol(mcol, -lam); addCol(i, lam * (-hj)); addCol(j, lam * (-hi)); rhs = rhs + lam * prod; }
      else if (kind == 1) { addCol(mcol, -lam); addCol(i, lam * hj); addCol(j, lam * hi); rhs = rhs + lam * prod; }
      else if (kind == 2) { addCol(mcol, lam); addCol(i, lam * (-hj)); addCol(j, lam * hi); rhs = rhs + lam * prod; }
      else { addCol(mcol, lam); addCol(i, lam * hj); addCol(j, lam * (-hi)); rhs = rhs + lam * prod; }
    } else {
      return false;
    }
  }

  // Now check: min_{x in box} (col . x) > rhs.h  <=>  rhs.h + sum_j mag(col[j]) * bound_j < 0!
  Iv bound = rhs;
  for (int j = 0; j < NL; j++) {
    D hj = B.h[j / 3][j % 3];
    bound = bound + Iv(mag(col[j])) * Iv(hj);
  }
  for (size_t idx = 0; idx < mons.size(); idx++) {
    int i = mons[idx].first, j = mons[idx].second;
    Iv hi(B.h[i / 3][i % 3]), hj(B.h[j / 3][j % 3]);
    // For i==j, m in [0, hi^2]; for i!=j, m in [-hi*hj, hi*hj]
    Iv c_m = col[NL + idx];
    if (i == j) {
      // min_{m in [0, hi^2]} c_m * m >= min(0, c_m.l) * hi^2  =>  -min = max(0, -c_m.l) * hi^2
      D neg = std::max(0.0, -c_m.l);
      bound = bound + Iv(neg) * (hi * hi);
    } else {
      bound = bound + Iv(mag(c_m)) * (hi * hj);
    }
  }
  return bound.h < 0.0;
}

} // namespace exact

struct HStep { int i, ax; I t; long box_id; };
struct HardCaseData {
  U R;
  vector<HStep> steps;
  unordered_map<long, vector<exact::FarkasRow>> fcerts;
};

static size_t skipHS(const vector<HStep>& c, size_t p) {
  int need = 1;
  while (need) { need += (c[p].i < 0) ? -1 : 1; p++; }
  return p;
}

static exact::Iv sqAngleIvCheck(const Sq& o) {
  int lo = K, hi = -1;
  for (auto& z : o.z) { lo = min(lo, z.bin); hi = max(hi, z.bin); }
  bool wrap = false;
  if (hi - lo + 1 > K / 2) {
    int l2 = K, h2 = -K;
    for (auto& z : o.z) { int b = (z.bin >= K / 2) ? z.bin - K : z.bin; l2 = min(l2, b); h2 = max(h2, b); }
    lo = l2 + K; hi = h2; wrap = true;
  }
  return exact::angle_from_cut(CUT[lo], CUT[hi + 1], Q, wrap);
}

static exact::BoxState boardToBoxCheck(U S, const Board& s) {
  exact::BoxState B; B.n = 0;
  for (int j = 0; j < N; j++) if (S >> j & 1) {
    const Sq& o = s[j];
    int q = B.n++;
    exact::Iv xi = {exact::dn(o.lx / ONE), exact::up(o.hx / ONE)};
    exact::Iv yi = {exact::dn(o.ly / ONE), exact::up(o.hy / ONE)};
    exact::Iv ai = sqAngleIvCheck(o);
    B.c[q][0] = 0.5 * (xi.l + xi.h); B.h[q][0] = exact::up(max(xi.h - B.c[q][0], B.c[q][0] - xi.l));
    B.c[q][1] = 0.5 * (yi.l + yi.h); B.h[q][1] = exact::up(max(yi.h - B.c[q][1], B.c[q][1] - yi.l));
    B.c[q][2] = 0.5 * (ai.l + ai.h); B.h[q][2] = exact::up(max(ai.h - B.c[q][2], B.c[q][2] - ai.l));
  }
  return B;
}

static bool verifyHardTree(Board& s, U S, const HardCaseData& hd, D lbox,
                           size_t& p, long& nCl, long& nFk) {
  if (!prop(S, s, ROUNDS)) { nCl++; p = skipHS(hd.steps, p); return true; }
  if (p >= hd.steps.size()) return false;
  const HStep& st = hd.steps[p++];
  if (st.i == -1) return false;
  if (st.i == -2) {
    auto it = hd.fcerts.find(st.box_id);
    if (it == hd.fcerts.end()) return false;
    exact::BoxState B = boardToBoxCheck(S, s);
    if (exact::verifyFarkasBox(B, lbox, it->second)) { nFk++; return true; }
    return false;
  }
  if (st.i<0 || st.i>=N || st.ax < 0 || st.ax > 4 || !(S >> st.i & 1)) return false;
  Split sp{st.i, st.ax, st.t};
  for (int e = 0; e < 2; e++) {
    Board u = s;
    if (!part(sp, e, u)) { nCl++; p = skipHS(hd.steps, p); continue; }
    if (!verifyHardTree(u, S, hd, lbox, p, nCl, nFk)) return false;
  }
  return true;
}

int main(int argc, char** argv) {
  setvbuf(stdout, 0, _IONBF, 0);
  if (argc < 2) {
    printf("Usage: %s <data.txt>\n", argv[0]);
    return 2;
  }

  ifstream in(argv[1]);
  if (!in) { printf("ERROR: cannot open %s\n", argv[1]); return 1; }
  string tok;
  if (!(in >> tok) || tok != "PROOF41_V1") { puts("ERROR: bad header (expected PROOF41_V1)"); return 1; }
  D side = 0, rad = 0; int nSq = 0;
  string k1, k2, k3;
  if (!(in >> k1 >> side >> k2 >> rad >> k3 >> nSq) || k1 != "SIDE" || k2 != "RADIUS" || k3 != "SQUARES" || nSq != 41) {
    puts("ERROR: bad SIDE/RADIUS/SQUARES header"); return 1;
  }

  int nMarks = 0;
  if (!(in >> tok >> nMarks) || tok != "MARKS" || nMarks <= 41 || nMarks > 64) { puts("ERROR: bad MARKS section"); return 1; }
  vector<array<D, 2>> marks(nMarks);
  for (int i = 0; i < nMarks; i++) if (!(in >> marks[i][0] >> marks[i][1])) return 1;


  constexpr D target = 6.92669309446881;
  if (side != 6.9267 || rad != 0.4944 || nMarks != 45 || !setupFromMarks(marks, side, rad)) return 1;
  int q=N-nSq;
  const U ALL=(1ULL<<N)-1;
  long nHard = 0;
  if (!(in >> tok >> nHard) || tok != "HARD_CASES") { puts("ERROR: expected HARD_CASES"); return 1; }
  if(nHard!=7) return 1;
  vector<HardCaseData> hards(nHard);
  for (long hi = 0; hi < nHard; hi++) {
    string hx;
    if (!(in >> tok >> hx) || tok != "HARD") { puts("ERROR: expected HARD"); return 1; }
    hards[hi].R = stoull(hx, 0, 16);
    if (__builtin_popcountll(hards[hi].R) != q || (hards[hi].R & ~ALL)) { puts("ERROR: invalid HARD R"); return 1; }
    if (!(in >> tok >> hx) || tok != "TREE") { puts("ERROR: expected TREE"); return 1; }
    if (stoull(hx, 0, 16) != hards[hi].R) { puts("ERROR: TREE R mismatch"); return 1; }
    string w;
    while (in >> w && w != ";") {
      HStep st{};
      if (w == ".") st.i = -1;
      else if (w[0] == 'B') { st.i = -2; st.box_id = atol(w.c_str() + 1); }
      else {
        int i, a; long long tv; if (sscanf(w.c_str(), "%d:%d:%lld", &i, &a, &tv) != 3) return 1;
        st.i = i; st.ax = a; st.t = tv;
      }
      hards[hi].steps.push_back(st);
    }
    long nCerts = 0;
    if (!(in >> tok >> nCerts) || tok != "FARKAS") { puts("ERROR: expected FARKAS"); return 1; }
    for (long ci = 0; ci < nCerts; ci++) {
      long bid; int nr;
      if (!(in >> tok >> bid >> nr) || tok != "cert") { puts("ERROR: expected cert"); return 1; }
      vector<exact::FarkasRow> rows(nr);
      for (int r = 0; r < nr; r++)
        if (!(in >> rows[r].type >> rows[r].a >> rows[r].b >> rows[r].k >> rows[r].sg >> rows[r].px >> rows[r].py >> rows[r].lam)) return 1;
      hards[hi].fcerts[bid] = move(rows);
    }
    if (!(in >> tok) || tok != "END_HARD") { puts("ERROR: expected END_HARD"); return 1; }
  }
  if (!(in >> tok) || tok != "END_HARD_CASES") { puts("ERROR: expected END_HARD_CASES"); return 1; }
  if (!(in >> tok) || tok != "END_PROOF41") { puts("ERROR: expected END_PROOF41"); return 1; }


  if (in >> tok) return 1;
  set<U> expected = {0x1002080200ULL,0x110021000ULL,0x4025000ULL,0x4040104000ULL,
                     0x44044000ULL,0xa0104000ULL,0xc021000ULL};
  for (const auto& hd:hards) {
    if (!expected.erase(hd.R)) return 1;
    // A valid preorder ensures all skipped subtrees stay in bounds.
    int need=1;
    for (const auto& st:hd.steps) {
      if (!need || st.i < -2 || st.i>=N) return 1;
      need += (st.i<0)?-1:1;
    }
    if (need) return 1;
  }
  if (!expected.empty()) return 1;
  sort(hards.begin(),hards.end(),[](auto& a,auto& b){return a.steps.size()<b.steps.size();});
  long nc=0,nf=0;
  bool all=true;
  for (const auto& hd:hards) {
    U S=ALL & ~hd.R;
    Board s; size_t p=0; long cl=0,fk=0;
    bool ok=start(S,s) && verifyHardTree(s,S,hd,target,p,cl,fk) && p==hd.steps.size();
    printf("%s group=%llx replay=%.17g steps=%zu/%zu closed=%ld farkas=%ld pack=0\n",
           ok?"PASS":"FAIL",hd.R,target,p,hd.steps.size(),cl,fk);
    nc+=cl; nf+=fk; all &= ok;
  }
  printf("%s seven groups closed=%ld farkas=%ld pack=0\n",all?"PASS":"FAIL",nc,nf);
  return all?0:1;
}
