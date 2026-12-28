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
#ifndef GRID
#define GRID "grid_192_48.h"
#endif
#include GRID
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
struct alignas(32) Zone{float x[VM],y[VM];D ar;int n,bin;unsigned live;int fresh;const Rules*b;};
// the list of areas is shared between copies of a square until one of them changes
struct ZV{shared_ptr<vector<Zone>> p;size_t size()const{return p?p->size():0;}bool empty()const{return !size();}const Zone*begin()const{return p?p->data():nullptr;}const Zone*end()const{return begin()+size();}const Zone&operator[](size_t i)const{return (*p)[i];}vector<Zone>&mut(){if(!p)p=make_shared<vector<Zone>>();else if(p.use_count()>1)p=make_shared<vector<Zone>>(*p);return *p;}void set(const vector<Zone>&v){p=make_shared<vector<Zone>>(v);}};
struct Sq{ZV z;D lx,ly,hx,hy,news=0;D g[J];short hint[K];}; typedef vector<Sq> Board;
D ACC=1e-3,TOL=3e-3,MINNEWS=2e-2;int ROUNDS=330;
static void rot4(int k,D x,D y,D&u,D&v){if(k==0){u=x;v=y;}else if(k==1){u=-y;v=x;}else if(k==2){u=-x;v=-y;}else{u=y;v=-x;}}
bool setup(D side,D own){istringstream f(R"MARKS(-2.4707 -2.5584
-1.4826 -2.5582
-0.4943 -2.5587
0.4943 -2.5587
1.4826 -2.5582
2.4707 -2.5584
-2.8143 -1.7348
-1.9733 -1.7052
-0.9866 -1.7052
0.0000 -1.7050
0.9866 -1.7052
1.9733 -1.7052
2.8143 -1.7348
-2.4709 -0.8525
-1.4826 -0.8530
-0.4942 -0.8529
0.4942 -0.8529
1.4826 -0.8530
2.4709 -0.8525
-2.8927 0.0000
-1.9737 0.0000
-0.9864 0.0000
0.0000 0.0000
0.9864 0.0000
1.9737 0.0000
2.8927 0.0000
-2.4709 0.8525
-1.4826 0.8530
-0.4942 0.8529
0.4942 0.8529
1.4826 0.8530
2.4709 0.8525
-2.8143 1.7348
-1.9733 1.7052
-0.9866 1.7052
0.0000 1.7050
0.9866 1.7052
1.9733 1.7052
2.8143 1.7348
-2.4707 2.5584
-1.4826 2.5582
-0.4943 2.5587
0.4943 2.5587
1.4826 2.5582
2.4707 2.5584)MARKS");D x,y;N=0;while(f>>x>>y){MX[N]=(D)llround(x*4e6);MY[N++]=(D)llround(y*4e6);}WALL=llround(side*2e6);OWN=llround(own*4e6);INIT=ceil(OWN*1.41422);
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
  if(n<3)return false;D A=area(s.x,s.y,s.n),B=area(sx,sy,n);if(!(B<A*(1-acc)))return false;if(n>VM){D lx=INF,ly=INF,hx=-INF,hy=-INF;for(int i=0;i<n;i++){lx=min(lx,sx[i]);ly=min(ly,sy[i]);hx=max(hx,sx[i]);hy=max(hy,sy[i]);}if((hx-lx)*(hy-ly)*2>=A)return false;sx[0]=lx;sy[0]=ly;sx[1]=hx;sy[1]=ly;sx[2]=hx;sy[2]=hy;sx[3]=lx;sy[3]=hy;n=4;}for(int i=0;i<n;i++){if(abs(sx[i])>=14000000||abs(sy[i])>=14000000)abort();s.x[i]=sx[i];s.y[i]=sy[i];}s.n=n;s.ar=n==4?area(sx,sy,n):B;return true;}
// cut by one rule (the centre lies in at least one of up to 8 half planes): 0 same, 1 smaller, 2 empty
static int cut8(Zone&s,const Rule&r,D acc,bool&done){V X=ld(r.dx),Y=ld(r.dy),T=ld(r.t),z0=s1(0);D g[VM][8];unsigned all=255;bool h[VM];int nh=0;for(int i=0;i<s.n;i++){V v=fma_(X,s1(s.x[i]),Y*s1(s.y[i]))-T;sto(g[i],v);unsigned k=ge(v,z0);all&=k;h[i]=k;nh+=h[i];}if(all){done=true;return 0;}if(nh==s.n)return 0;if(!nh)return 2;D cx[160],cy[160];int m=0;Quick Z;for(int i=0;i<s.n;i++){int k=i+1==s.n?0:i+1;if(h[i]){Z.add(s.x[i],s.y[i]);cx[m]=s.x[i];cy[m++]=s.y[i];}if(h[i]!=h[k]){int a=h[i]?k:i,b=h[i]?i:k;D f=1;for(int q=0;q<8;q++)if(g[b][q]>=0)f=min(f,-g[a][q]/(g[b][q]-g[a][q]));cross(Z,cx,cy,m,s.x[a],s.y[a],s.x[b],s.y[b],f);}}return Z.area()<s.ar*(1-acc)&&rebuild(s,cx,cy,m,acc);}
static bool stat(Zone&s,int n){while(n--){bool ch=false;for(unsigned l=s.live;l;l&=l-1){int k=__builtin_ctz(l);bool done=false;int c=cut8(s,s.b->r[k],1e-3,done);if(done)s.live&=~(1u<<k);if(c==2)return false;ch|=c==1;}if(!ch)break;}return true;}
static void box(Sq&o){o.lx=o.ly=INF;o.hx=o.hy=-INF;for(auto&z:o.z)for(int i=0;i<z.n;i++){{D X=z.x[i],Y=z.y[i];o.lx=min(o.lx,X);o.hx=max(o.hx,X);o.ly=min(o.ly,Y);o.hy=max(o.hy,Y);}}}

static thread_local long ncap=0,nsend=0,nreal=0; static thread_local long USE[64];
struct Cap{D F[JF+PAD],O[JF+2*PAD];D T[J+PAD];}; // F: reach in every fine direction; T: reach over the own sides, in coarse directions
// The corners are stored counter-clockwise and strictly convex, so while the direction turns, the corner of smallest reach only moves forward.
static void cap(Sq&s,Cap&C){alignas(64) D FR[J+PAD],Fl[J+PAD],h[J],o[JF+PAD];for(int l=0;l<J;l++)FR[l]=Fl[l]=s.g[l]=INF;for(int j=0;j<JF+PAD;j++){C.F[j]=INF;o[j]=INF;}const V inf=s1(INF);
  for(auto&z:s.z){const int a=z.bin;const D*w=WC[a];const int n=z.n;int c=0;for(int i=1;i<n;i++){D u=RX[0]*z.x[i]+RY[0]*z.y[i],v=RX[0]*z.x[c]+RY[0]*z.y[c];if(u<v)c=i;}{int p=c?c-1:n-1;if(RX[0]*z.x[p]+RY[0]*z.y[p]==RX[0]*z.x[c]+RY[0]*z.y[c])c=p;}
    int cs[4];for(int l=0;l<J;l+=8){V X=ld(RX+l),Y=ld(RY+l),m=fma_(X,s1(z.x[c]),Y*s1(z.y[c]));D lx=RX[l+7],ly=RY[l+7],cur=lx*z.x[c]+ly*z.y[c];for(int k=0;k<n;k++){int q=c+1==n?0:c+1;D nx=lx*z.x[q]+ly*z.y[q];if(nx>cur)break;c=q;cur=nx;m=vmin(m,fma_(X,s1(z.x[c]),Y*s1(z.y[c])));}V ww=ld(w+l);sto(s.g+l,vmin(m-ww,ld(s.g+l)));m=m+ww;sto(FR+l,vmin(ld(FR+l),sel(MR[a][l/8],inf,m)));sto(Fl+l,vmin(ld(Fl+l),sel(ML[a][l/8],inf,m)));}(void)cs;(void)h;
    // the gaps that contain the sides of this range: exact values at the fine directions
    for(int k=0;k<4;k++){V X=ld(SX[a][k]),Y=ld(SY[a][k]),m=fma_(X,s1(z.x[0]),Y*s1(z.y[0]));for(int i=1;i<n;i++)m=vmin(m,fma_(X,s1(z.x[i]),Y*s1(z.y[i])));D t[8];sto(t,m+ld(SW[a][k]));int j0=(a/M+k*KC)*M;for(int e=0;e<=M;e++){int j=(j0+e)%JF;C.F[j]=min(C.F[j],t[e]);}int fb=a%M;for(int e=fb;e<=fb+1;e++){int j=(j0+e)%JF;o[j]=min(o[j],t[e]);}}}
  Fl[J]=Fl[0];
  // reach in the fine directions from the two coarse neighbours (rounded down), together with the exact values
  for(int l=0;l<J;l++){int q=l%KC;D a=FR[l],b=Fl[l+1];if(a<1e299&&b<1e299)for(int s=0;s<=M;s++){int j=(l*M+s)%JF;C.F[j]=min(C.F[j],floor(GA[q][s]*a+GB[q][s]*b)-8);}}
  // own sides: a straight lower bound over each coarse gap
  for(int l=0;l<J+PAD;l++)C.T[l]=INF;
  for(int l=0;l<J;l++){int q=l%KC,s0=-1,s1_=-1;for(int s=0;s<=M;s++)if(o[(l*M+s)%JF]<1e299){if(s0<0)s0=s;s1_=s;}if(s0<0||s0==s1_)continue; // a gap holds a side only if two neighbouring fine directions have a value
    bool pair=false;for(int s=s0;s<s1_;s++)pair|=o[(l*M+s)%JF]<1e299&&o[(l*M+s+1)%JF]<1e299;if(!pair)continue;D g0,g1;{D a=GA[q][s0],b=GB[q][s0],c=GA[q][s1_],d=GB[q][s1_],u=o[(l*M+s0)%JF],v=o[(l*M+s1_)%JF],de=a*d-b*c;g0=(u*d-v*b)/de;g1=(a*v-c*u)/de;}
    D d=0;for(int s=s0;s<=s1_;s++){D v=o[(l*M+s)%JF];if(v<1e299)d=min(d,v-GA[q][s]*g0-GB[q][s]*g1);}g0=floor(g0+d*GK[q])-64;g1=floor(g1+d*GK[q])-64;C.T[l]=min(C.T[l],g0);int r=(l+1)%J;C.T[r]=min(C.T[r],g1);}
  // fine own-side values are needed too, near the sides of the other square
  for(int j=0;j<PAD;j++)C.F[JF+j]=C.F[j];for(int l=0;l<PAD;l++)C.T[J+l]=C.T[l];memcpy(C.O,o,JF*sizeof(D));for(int j=0;j<2*PAD;j++)C.O[JF+j]=C.O[j];}
// square t must keep clear of the square with cap C; true if t became smaller
static bool send(const Cap&C,Sq&t){D am=INF;for(auto&z:t.z)am=min(am,z.ar);V tl=s1(TOL*sqrt(am)*0.7);for(int l=0;l<J;l+=8)if(ge(ld(t.g+l)+tl*ld(LEN+l),ld(C.T+l)))return false;
 nreal++;D ex[4]={t.lx,t.hx,t.hx,t.lx},ey[4]={t.ly,t.ly,t.hy,t.hy};int ub[B],nb=0;D best=-INF;int bb=0;for(int b=0;b<B;b++){int l=8*b;V X=ld(RX+l),Y=ld(RY+l),m=X*s1(ex[0])+Y*s1(ey[0]);for(int e=1;e<4;e++)m=vmax(m,X*s1(ex[e])+Y*s1(ey[e]));V df=m-ld(C.T+l)-ld(WMIN+l);if(ge(df,s1(0))){D v=-rmin(s1(0)-df);if(v>best){best=v;bb=nb;}ub[nb++]=b;}}
  bool ch=false;size_t k=0;D QT[J+8],AX_[8],AY_[8],AT[8],AL_[8];
  // coarse directions rule out most of the fine ones: if a corner fails at both ends of a gap it fails at every fine direction in it
  static thread_local vector<Zone> buf;const size_t nz=t.z.size();const Zone*zs=t.z.begin();
  for(size_t i=0;i<nz;i++){const Zone&z=zs[i];const int a=z.bin;const D*w=WC[a],*wf=WF[a];
    for(int e=0;e<8;e++){AX_[e]=OX[a][e];AY_[e]=OY[a][e];AL_[e]=OL[a][e];}for(int k2=0;k2<4;k2++)for(int e=0;e<2;e++)AT[2*k2+e]=C.F[a+e+k2*K]+SW[a][k2][a%M+e];
    for(int b=0;b<nb;b++)sto(QT+8*b,ld(C.T+8*ub[b])+ld(w+8*ub[b]));
    int sp[4],ns=0;for(int k2=0;k2<4;k2++){int j0=(a/M+k2*KC)*M;bool any=false;for(int e=0;e<=M;e++)any|=C.O[j0+e]<1e299;if(any)sp[ns++]=j0;}
    auto fine=[&](int j,V px,V py,V tol){return ge(fma_(ld(FX+j),px,ld(FY+j)*py)+tol*ld(FL+j),ld(C.O+j)+ld(wf+j))!=0;};
    int hj=t.hint[a]; // fine direction that worked last time
    auto hits=[&](int v,V tol){V px=s1(z.x[v]),py=s1(z.y[v]);if(hj>=0&&fine(hj,px,py,tol))return true;if(ge(fma_(ld(AX_),px,ld(AY_)*py)+tol*ld(AL_),ld(AT)))return true;
      for(int e=0,lo=bb,hi=bb+1;e<nb;e++){int b=(e&1)?(hi<nb?hi++:lo--):(lo>=0?lo--:hi++),l0=8*ub[b];V m=fma_(ld(RX+l0),px,ld(RY+l0)*py)+tol*ld(LEN+l0)-ld(QT+8*b);unsigned q=ge(m,s1(0));if(!q)continue;D mm[8];sto(mm,m);while(q){int c=__builtin_ctz(q);for(unsigned u=q;u;u&=u-1){int d=__builtin_ctz(u);if(mm[d]>mm[c])c=d;}q&=~(1u<<c);int j=((l0+c)*M-M+1+JF)%JF;if(fine(j,px,py,tol)){hj=j;return true;}}}
      for(int e=0;e<ns;e++)if(fine(sp[e],px,py,tol)){hj=sp[e];return true;}return false;};
    bool keep=true;unsigned miss=0;V tol=s1(TOL*sqrt(z.ar)*0.7);bool out=false;for(int v=0;v<z.n&&!out;v++)out=!hits(v,tol);
    if(out)for(int v=0;v<z.n;v++)if(!hits(v,s1(0)))miss|=1u<<v;t.hint[a]=hj;bool same=true;Zone nw;
    if(miss){if(miss==(1u<<z.n)-1){keep=false;same=false;}else{D cx[160],cy[160];int m=0;Quick Z;for(int a0=0;a0<z.n;a0++){int b0=a0+1==z.n?0:a0+1;bool h0=!(miss>>a0&1),h1=!(miss>>b0&1);if(h0){Z.add(z.x[a0],z.y[a0]);cx[m]=z.x[a0];cy[m++]=z.y[a0];}if(h0!=h1){int p=h0?b0:a0,b=h0?a0:b0;V px=s1(z.x[p]),py=s1(z.y[p]),bx=s1(z.x[b]),by=s1(z.y[b]);D best=1;
        auto cut=[&](V x,V y,V t0){V gb=fma_(x,bx,y*by)-t0;unsigned q=ge(gb,s1(0));if(!q)return;V ga=fma_(x,px,y*py)-t0;best=min(best,rmin(sel(q,ga/(ga-gb),s1(1))));};
        cut(ld(AX_),ld(AY_),ld(AT));for(int e=0;e<ns;e++)cut(ld(FX+sp[e]),ld(FY+sp[e]),ld(C.O+sp[e])+ld(wf+sp[e]));if(hj>=0)cut(ld(FX+hj),ld(FY+hj),ld(C.O+hj)+ld(wf+hj));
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
        cross(Z,cx,cy,m,z.x[p],z.y[p],z.x[b],z.y[b],best);}}if(Z.area()<z.ar*(1-ACC)){nw=z;if(rebuild(nw,cx,cy,m,ACC)){same=false;nw.fresh=1;}}}}
    if(!same&&!ch){ch=true;buf.assign(zs,zs+i);}if(ch&&keep)buf.push_back(same?z:nw);}(void)k;if(ch)t.z.set(buf);return ch;}
static bool apart(const Sq&u,const Sq&v){return v.hx+1.5*ONE<u.lx||u.hx+1.5*ONE<v.lx||v.hy+1.5*ONE<u.ly||u.hy+1.5*ONE<v.ly;}
// false: some square has no place left. The square with the most news (share of its area lost since it last told its neighbours) goes first.
static D total(const Sq&o){D t=0;for(auto&z:o.z)t+=z.ar;return t;}
static bool prop(U S,Board&s,int left){static thread_local Cap C;while(left-->0){int j=-1;D m=MINNEWS;for(U u=S;u;u&=u-1){int i=__builtin_ctzll(u);if(s[i].news>m){m=s[i].news;j=i;}}if(j<0)break;ncap++;{Sq&q=s[j];size_t k=0;bool ch=false,fr=false;for(auto&z:q.z)fr|=z.fresh;if(fr){auto&Q_=q.z.mut();for(size_t i=0;i<Q_.size();i++){Zone&z=Q_[i];bool keep=true;if(z.fresh){D a=z.ar;keep=stat(z,1);z.fresh=0;ch|=!keep||z.ar<a;}if(keep){if(k!=i)Q_[k]=z;k++;}}Q_.resize(k);if(!k)return false;if(ch)box(q);}}cap(s[j],C);s[j].news=0;for(int i:NEAR[j])if(S>>i&1){if(apart(s[i],s[j]))continue;nsend++;D a=total(s[i]);if(send(C,s[i])){USE[j]++;if(s[i].z.empty())return false;box(s[i]);s[i].news+=(a-total(s[i]))/a;}}}return true;}
static bool start(U S,Board&s){s.assign(N,Sq());for(auto&o:s){for(int j=0;j<J;j++)o.g[j]=-INF;for(int a=0;a<K;a++)o.hint[a]=-1;}for(U u=S;u;u&=u-1){int i=__builtin_ctzll(u);for(int a=0;a<K;a++){const Rules&B=RU[i][a];if(B.lx>B.hx||B.ly>B.hy)continue;Zone z;z.bin=a;z.b=&B;z.live=0;z.fresh=0;for(size_t k=0;k<B.r.size();k++)if(B.peer[k]<0||(bool)(S>>B.peer[k]&1)==(bool)B.ban[k])z.live|=1u<<k;z.n=4;z.x[0]=z.x[3]=B.lx;z.x[1]=z.x[2]=B.hx;z.y[0]=z.y[1]=B.ly;z.y[2]=z.y[3]=B.hy;z.ar=(B.hx-B.lx)*(B.hy-B.ly)*2;if(stat(z,3))s[i].z.mut().push_back(z);}if(s[i].z.empty())return false;box(s[i]);s[i].news=1;}return true;}
// split: axis 0..3 = x, y, x+y, x-y at t (side 0: >= t, side 1: <= t); axis 4 = angle ranges t/1000 .. t%1000 (side 0 inside, side 1 outside)
struct Split{int i,ax;I t;}; static const D AX[4]={1,0,1,1},AY[4]={0,1,1,-1};
static bool part(const Split&p,int side,Board&s){Sq&o=s[p.i];auto&O=o.z.mut();size_t k=0;if(p.ax==4){int a=p.t/1000,b=p.t%1000;for(size_t i=0;i<O.size();i++)if((O[i].bin>=a&&O[i].bin<b)==(side==0)){if(k!=i)O[k]=O[i];k++;}}
  else{Rule r;for(int q=0;q<8;q++){r.dx[q]=r.dy[q]=0;r.t[q]=INF;}D g=side?-1:1;r.dx[0]=g*AX[p.ax];r.dy[0]=g*AY[p.ax];r.t[0]=g*(D)p.t;for(size_t i=0;i<O.size();i++){bool dn=false;int c=cut8(O[i],r,1e-3,dn);bool keep=c!=2;if(c==1)keep=stat(O[i],2);if(keep){if(k!=i)O[k]=O[i];k++;}}}O.resize(k);if(o.z.empty())return false;box(o);o.news=1;return true;}
