// Search for the weights and the shifts (not needed for the check).
//
//   g++ -O3 -march=native -ffast-math -std=c++17 find_weights.cpp -o find_weights -lpthread
//   ./find_weights k grid seconds full|zero out.txt [start files]
//
//   grid  H<heights>_X<ends of pieces>, both as offsets modulo 1 (u20: every 1/20).
//         58 squares: k = 8,  H0,.05,.15,.3,.5,.7,.85,.95_X0,.05,.15,.3,.5,.7,.85,.95
//         93 squares: k = 10, Hu20_X0,.05,.15,.3,.5,.7,.85,.95
//   full  alternates between (1) the linear program for the weights, (2) a search for positions that claim too little,
//         which become new constraints, and (3) a search for shifts that would lower the total weight, which become new columns.
//   zero  keeps the shifts of the start files and only adds positions.
//   fix   raises weights at the places in the file BAD until they claim TARGET + MARGIN. A repaired place stays repaired.
//
// Settings by environment variables: TH threads, TOL accuracy of the linear program, CUT and NEW largest number of new
// constraints and columns per round, MAXC, AGE, WW, WR, NOBASE, DROPB, JIT, NTT, DENS, EXTRA (file with further positions).
// The linear program is solved by an interior-point method with dense normal equations. Everything here is floating point.
// Weights on "directional selectors": rows at height i/r, X uniform on a segment [j/r,(j+1)/r], and a shift F per ray (NR rays in each of the two quadrants).
// A tile claims (X,h,f) if in every direction v the number X v1 + h v2 + f(v) lies in the projection of the tile. Disjoint tiles never claim the same selector.
#include <cmath>
#include <immintrin.h>
#include <sys/mman.h>
#include <vector>
#include <algorithm>
#include <random>
#include <cstring>
#include <array>
#include <set>
#include <thread>
#include <atomic>
#include <functional>
static int NT=2;static double YMIN=getenv("YMIN")?atof(getenv("YMIN")):3e-5;
#include <mutex>
#include <condition_variable>
struct Pool{std::mutex m;std::condition_variable cv,cd;std::function<void()> f;long gen=0;int busy=0,n=0;void start(int k){while(n<k){n++;std::thread([this]{long my=0;{std::unique_lock<std::mutex> l(m);my=gen;busy--;cd.notify_all();}for(;;){std::function<void()> h;{std::unique_lock<std::mutex> l(m);cv.wait(l,[&]{return gen!=my;});my=gen;h=f;}h();{std::unique_lock<std::mutex> l(m);if(--busy==0)cd.notify_all();}}}).detach();std::unique_lock<std::mutex> l(m);busy++;cd.wait(l,[&]{return busy==0;});}}
 void run(std::function<void()> h){{std::unique_lock<std::mutex> l(m);f=h;busy=n;gen++;}cv.notify_all();h();std::unique_lock<std::mutex> l(m);cd.wait(l,[&]{return busy==0;});}};
static Pool*pool=0;
template<class G> static void par(int a,int b,G g){std::atomic<int> nx(a);auto w=[&]{for(;;){int i=nx++;if(i>=b)break;g(i);}};if(NT<2||b-a<2){w();return;}if(!pool)pool=new Pool;pool->start(NT-1);pool->run(w);}
#ifdef _WIN32
#define EX __declspec(dllexport)
#else
#define EX
#endif
using namespace std; typedef double D;
static const int NR=7; static const D RA[NR][2]={{8,1},{4,1},{2,1},{1,1},{1,2},{1,4},{1,8}}; // rays, from flat to steep, f given at these vectors
static const int NF=2*NR;
struct Tile{D x,y,C,S;}; // C=cos, S=sin of the angle in (0,90)
struct Pre{D x,y,R; D H[NF]; D nv[2][2]; int nc[2]; D na[2],nb[2];}; // support at the rays, edge normals in the cones
static inline void cone(D a,D b,int&c,D&al,D&be){ // direction (a,b), a,b>=0, between ray c-1 and c (c=0: axis (1,0) and ray 0; c=NR: ray NR-1 and axis (0,1))
  c=0; while(c<NR&&b*RA[c][0]>a*RA[c][1])c++; D p0=c?RA[c-1][0]:1,p1=c?RA[c-1][1]:0,q0=c<NR?RA[c][0]:0,q1=c<NR?RA[c][1]:1,det=p0*q1-p1*q0; al=(a*q1-b*q0)/det; be=(p0*b-p1*a)/det; }
static void prep(const Tile&T,Pre&P){P.x=T.x;P.y=T.y;P.R=(T.C+T.S)/2;for(int i=0;i<NR;i++){D a=RA[i][0],b=RA[i][1];P.H[i]=(fabs(a*T.C+b*T.S)+fabs(-a*T.S+b*T.C))/2;P.H[NR+i]=(fabs(-a*T.C+b*T.S)+fabs(a*T.S+b*T.C))/2;}
  P.nv[0][0]=T.C;P.nv[0][1]=T.S;cone(T.C,T.S,P.nc[0],P.na[0],P.nb[0]);P.nv[1][0]=T.S;P.nv[1][1]=T.C;cone(T.S,T.C,P.nc[1],P.na[1],P.nb[1]);}
static inline D fat(const float*F,int c,D al,D be){return (c?al*F[c-1]:0)+(c<NR?be*F[c]:0);}
// interval of X (relative to the centre) that the tile claims on the row at relative height dh with shift F
static inline void claim(const Pre&P,D dh,const float*F,D&lo,D&hi){lo=-P.R;hi=P.R;
  for(int i=0;i<NR;i++){D a=RA[i][0],b=RA[i][1],c=dh*b+F[i],H=P.H[i];lo=max(lo,(-H-c)/a);hi=min(hi,(H-c)/a);c=dh*b+F[NR+i];H=P.H[NR+i];lo=max(lo,(c-H)/a);hi=min(hi,(c+H)/a);}
  D c=dh*P.nv[0][1]+fat(F,P.nc[0],P.na[0],P.nb[0]);lo=max(lo,(-.5-c)/P.nv[0][0]);hi=min(hi,(.5-c)/P.nv[0][0]);c=dh*P.nv[1][1]+fat(F+NR,P.nc[1],P.na[1],P.nb[1]);lo=max(lo,(c-.5)/P.nv[1][0]);hi=min(hi,(c+.5)/P.nv[1][0]);}
static inline void claim0(const Pre&P,D dh,D&lo,D&hi){D c=dh*P.nv[0][1];lo=max(-P.R,(-.5-c)/P.nv[0][0]);hi=min(P.R,(.5-c)/P.nv[0][0]);c=dh*P.nv[1][1];lo=max(lo,(c-.5)/P.nv[1][0]);hi=min(hi,(c+.5)/P.nv[1][0]);}
static D K;static int NS,NH; static D HT[512],XB[513]; static D Rr=8; // board, segments [XB[j],XB[j+1]] inside [0,k/2], heights HT[1..NH] in (0,k/2]; Rr: scale for the scan
static inline int hlo(D v){return lower_bound(HT+1,HT+NH+1,v-1e-11)-HT;} static inline int hhi(D v){return upper_bound(HT+1,HT+NH+1,v+1e-11)-HT-1;} static inline int seg(D x){int j=upper_bound(XB,XB+NS+1,x)-XB-1;return j<0?0:j>=NS?NS-1:j;}
struct Col{int h,j;bool z;float F[NF];};
static vector<Col> cols; static vector<vector<int>> at; static vector<D> W; // at[h*NS+j]: columns there
static int copies(D x,D y,D t,Tile*o){D s=1/sqrt(1+t*t),c=s,sn=t*s;int n=0;D hk=K/2.;for(int g=0;g<8;g++){D X=x,Y=y,C=c,S=sn;if(g&4){swap(X,Y);swap(C,S);}if(g&1){X=K-X;swap(C,S);}if(g&2){Y=K-Y;swap(C,S);}D R=(c+sn)/2;if(X-R>hk||Y-R>hk)continue;o[n++]={X,Y,C,S};}return n;}
extern "C" {
EX void init(D k,int nh,const D*ht,int ns,const D*xb,D sc){K=k;NH=nh;NS=ns;Rr=sc;for(int i=0;i<nh;i++)HT[i+1]=ht[i];for(int i=0;i<=ns;i++)XB[i]=xb[i];cols.clear();at.assign((NH+1)*NS,{});W.clear();}
EX int addcols(int n,const int*hj,const float*F){for(int i=0;i<n;i++){Col c;c.h=hj[2*i];c.j=hj[2*i+1];memcpy(c.F,F+i*NF,sizeof c.F);c.z=true;for(int q=0;q<NF;q++)if(c.F[q]!=0)c.z=false;at[c.h*NS+c.j].push_back(cols.size());cols.push_back(c);}W.resize(cols.size(),0);return cols.size();}
EX void keep(int n,const int*idx){vector<Col> o;for(int i=0;i<n;i++)o.push_back(cols[idx[i]]);cols=o;at.assign((NH+1)*NS,{});for(size_t i=0;i<cols.size();i++)at[cols[i].h*NS+cols[i].j].push_back(i);W.assign(cols.size(),0);}
EX void setw(const D*w){for(size_t i=0;i<cols.size();i++)W[i]=max(0.,w[i]);}
EX int ncols(){return cols.size();}
EX void getcols(int*hj,float*F){for(size_t i=0;i<cols.size();i++){hj[2*i]=cols[i].h;hj[2*i+1]=cols[i].j;memcpy(F+i*NF,cols[i].F,sizeof cols[i].F);}}
}
// coefficients; cb(col,len)
template<class CB> static inline void walk(D x,D y,D t,bool pos,CB cb){Tile o[8];int n=copies(x,y,t,o);for(int q=0;q<n;q++){Pre P;prep(o[q],P);int i0=hlo(P.y-P.R),i1=hhi(P.y+P.R);int j0=seg(P.x-P.R),j1=seg(P.x+P.R);for(int i=i0;i<=i1;i++){D dh=HT[i]-P.y;D l0,h0;claim0(P,dh,l0,h0);l0+=P.x;h0+=P.x;const float*last=0;D L=0,Hh=0;for(int j=j0;j<=j1;j++)for(int c:at[i*NS+j]){if(pos&&W[c]<=0)continue;D lo,hi;if(cols[c].z){lo=l0;hi=h0;}else{if(last&&!memcmp(last,cols[c].F,sizeof(float)*NF)){lo=L;hi=Hh;}else{claim(P,dh,cols[c].F,lo,hi);lo+=P.x;hi+=P.x;last=cols[c].F;L=lo;Hh=hi;}}D a=max(lo,XB[j]),b=min(hi,XB[j+1]);if(b>a)cb(c,b-a);}}}}
static D charge(D x,D y,D t){D s=0;walk(x,y,t,true,[&](int c,D l){s+=W[c]*l;});return s;}
extern "C" {
EX D chargex(D x,D y,D t){return charge(x,y,t);}
// sparse row; returns number of nonzeros
EX int row(D x,D y,D t,int cap,int*id,D*v){vector<pair<int,D>> r;walk(x,y,t,false,[&](int c,D l){r.push_back({c,l});});sort(r.begin(),r.end());int n=0;for(auto&p:r){if(n&&id[n-1]==p.first)v[n-1]+=p.second;else{if(n>=cap)return -1;id[n]=p.first;v[n++]=p.second;}}return n;}
EX int rows(int m,const D*P,int cap,int*ip,int*id,D*v){vector<vector<pair<int,D>>> R(m);par(0,(m+31)/32,[&](int b){for(int i=b*32;i<min(m,b*32+32);i++){auto&r=R[i];walk(P[3*i],P[3*i+1],P[3*i+2],false,[&](int c,D l){r.push_back({c,l});});sort(r.begin(),r.end());size_t n=0;for(size_t q=0;q<r.size();q++){if(n&&r[n-1].first==r[q].first)r[n-1].second+=r[q].second;else r[n++]=r[q];}r.resize(n);}});long n=0;ip[0]=0;for(int i=0;i<m;i++){if(n+(long)R[i].size()>cap)return -1;for(auto&p:R[i]){id[n]=p.first;v[n++]=p.second;}ip[i+1]=n;}return n;}
static int TGN=0;static const D*TGP=0; // tiles next to which the scan looks as well
typedef __m512 F16;
struct CG{float a,b,w,g[NF];bool z;}; // a column with shift divided by the slope of its ray
static vector<vector<CG>> CL;static vector<vector<float>> CB;
static void prep16(){CL.assign(NH+1,{});CB.assign(NH+1,{});for(int i=1;i<=NH;i++)for(int j=0;j<NS;j++)for(int c:at[i*NS+j])if(W[c]>0){CG g;g.a=XB[j];g.b=XB[j+1];g.w=W[c];g.z=cols[c].z;for(int q=0;q<NF;q++)g.g[q]=cols[c].F[q]/RA[q%NR][0];CL[i].push_back(g);}
 for(int i=1;i<=NH;i++)for(auto&g:CL[i])CB[i].push_back(g.b);}
static inline float hmin(F16 a){return _mm512_reduce_min_ps(a);}static inline float hmax(F16 a){return _mm512_reduce_max_ps(a);}
static void charge16f(const float*px,const float*py,const float*pt,float*out){F16 x0=_mm512_loadu_ps(px),y0=_mm512_loadu_ps(py),t=_mm512_loadu_ps(pt),one=_mm512_set1_ps(1.f),half=_mm512_set1_ps(.5f),zero=_mm512_setzero_ps(),kk=_mm512_set1_ps((float)K);
 F16 c=_mm512_div_ps(one,_mm512_sqrt_ps(_mm512_fmadd_ps(t,t,one))),sn=_mm512_mul_ps(c,t),Rv=_mm512_mul_ps(half,_mm512_add_ps(c,sn)),acc=zero;const float hk=K/2.f;auto ab=[&](F16 v){return _mm512_abs_ps(v);};
 // half shadows at the rays, divided by a, for the two orientations; normals (c,sn) flat and (sn,c) steep
 F16 HA[NR],HB[NR];for(int q=0;q<NR;q++){F16 a=_mm512_set1_ps(RA[q][0]),b=_mm512_set1_ps(RA[q][1]),f=_mm512_set1_ps(.5f/RA[q][0]);F16 u=_mm512_add_ps(ab(_mm512_fmadd_ps(a,c,_mm512_mul_ps(b,sn))),ab(_mm512_fmsub_ps(b,c,_mm512_mul_ps(a,sn)))),v=_mm512_add_ps(ab(_mm512_fmsub_ps(b,sn,_mm512_mul_ps(a,c))),ab(_mm512_fmadd_ps(a,sn,_mm512_mul_ps(b,c))));HA[q]=_mm512_mul_ps(u,f);HB[q]=_mm512_mul_ps(v,f);}
 // coefficients of the shift at the normals: flat (c,sn), steep (sn,c)
 struct Cf{int n;int q[NR];F16 v[NR];};Cf fl,st;{alignas(64) float fv[NR][16]={},sv[NR][16]={};alignas(64) float cc[16],ss[16];_mm512_store_ps(cc,c);_mm512_store_ps(ss,sn);for(int l=0;l<16;l++){int k;D al,be;cone(cc[l],ss[l],k,al,be);if(k)fv[k-1][l]+=al*RA[k-1][0];if(k<NR)fv[k][l]+=be*RA[k][0];cone(ss[l],cc[l],k,al,be);if(k)sv[k-1][l]+=al*RA[k-1][0];if(k<NR)sv[k][l]+=be*RA[k][0];}fl.n=st.n=0;for(int q=0;q<NR;q++){bool a=false,b=false;for(int l=0;l<16;l++){a|=fv[q][l]!=0;b|=sv[q][l]!=0;}if(a){fl.q[fl.n]=q;fl.v[fl.n++]=_mm512_load_ps(fv[q]);}if(b){st.q[st.n]=q;st.v[st.n++]=_mm512_load_ps(sv[q]);}}}
 F16 ic=_mm512_div_ps(one,c),is=_mm512_div_ps(one,sn),hc=_mm512_mul_ps(half,ic),hs=_mm512_mul_ps(half,is);
 for(int g=0;g<8;g++){F16 X=x0,Y=y0;bool odd=false;if(g&4){swap(X,Y);odd=!odd;}if(g&1){X=_mm512_sub_ps(kk,X);odd=!odd;}if(g&2){Y=_mm512_sub_ps(kk,Y);odd=!odd;}
  F16 xl=_mm512_sub_ps(X,Rv),xh=_mm512_add_ps(X,Rv),yl=_mm512_sub_ps(Y,Rv),yh=_mm512_add_ps(Y,Rv);float x1=hmin(xl),x2=hmax(xh),y1=hmin(yl),y2=hmax(yh);if(x1>hk||y1>hk)continue;
  const F16*H1=odd?HB:HA,*H2=odd?HA:HB; // quadrant 1 and 2
  const Cf&n1=odd?st:fl,&n2=odd?fl:st; // in quadrant 1 lies the normal (C,S), in quadrant 2 the normal (-S,C)
  F16 i1=odd?is:ic,i2=odd?ic:is,h1=odd?hs:hc,h2=odd?hc:hs,b1=odd?c:sn,b2=odd?sn:c; // 1/a, half width, second coordinate
  int i0=hlo(y1),ie=hhi(y2);
  for(int i=i0;i<=ie;i++){auto&C=CL[i];if(C.empty())continue;auto&E=CB[i];size_t e=upper_bound(E.begin(),E.end(),x1)-E.begin();if(e==C.size()||C[e].a>=x2)continue;F16 dh=_mm512_sub_ps(_mm512_set1_ps((float)HT[i]),Y);__mmask16 mk=_mm512_cmp_ps_mask(ab(dh),Rv,_CMP_LE_OQ);if(!mk)continue;
   F16 l1[NR],u1[NR],l2[NR],u2[NR];for(int q=0;q<NR;q++){F16 m=_mm512_mul_ps(dh,_mm512_set1_ps((float)(RA[q][1]/RA[q][0])));l1[q]=_mm512_sub_ps(_mm512_sub_ps(X,m),H1[q]);u1[q]=_mm512_add_ps(_mm512_sub_ps(X,m),H1[q]);l2[q]=_mm512_sub_ps(_mm512_add_ps(X,m),H2[q]);u2[q]=_mm512_add_ps(_mm512_add_ps(X,m),H2[q]);}
   F16 e1=_mm512_fnmadd_ps(_mm512_mul_ps(dh,b1),i1,X),e2=_mm512_fmadd_ps(_mm512_mul_ps(dh,b2),i2,X);F16 sm=zero;
   F16 zl=_mm512_max_ps(xl,_mm512_max_ps(_mm512_sub_ps(e1,h1),_mm512_sub_ps(e2,h2))),zh=_mm512_min_ps(xh,_mm512_min_ps(_mm512_add_ps(e1,h1),_mm512_add_ps(e2,h2)));
   for(;e<C.size()&&C[e].a<x2;e++){const CG&G=C[e];F16 lo,hi;if(G.z){lo=zl;hi=zh;}else{lo=xl;hi=xh;for(int q=0;q<NR;q++){F16 f=_mm512_set1_ps(G.g[q]),k=_mm512_set1_ps(G.g[NR+q]);lo=_mm512_max_ps(lo,_mm512_max_ps(_mm512_sub_ps(l1[q],f),_mm512_add_ps(l2[q],k)));hi=_mm512_min_ps(hi,_mm512_min_ps(_mm512_sub_ps(u1[q],f),_mm512_add_ps(u2[q],k)));}
     F16 f1=zero,f2=zero;for(int z=0;z<n1.n;z++)f1=_mm512_fmadd_ps(n1.v[z],_mm512_set1_ps(G.g[n1.q[z]]),f1);for(int z=0;z<n2.n;z++)f2=_mm512_fmadd_ps(n2.v[z],_mm512_set1_ps(G.g[NR+n2.q[z]]),f2);
     F16 m1=_mm512_fnmadd_ps(f1,i1,e1),m2=_mm512_fmadd_ps(f2,i2,e2);lo=_mm512_max_ps(lo,_mm512_max_ps(_mm512_sub_ps(m1,h1),_mm512_sub_ps(m2,h2)));hi=_mm512_min_ps(hi,_mm512_min_ps(_mm512_add_ps(m1,h1),_mm512_add_ps(m2,h2)));}
    F16 len=_mm512_sub_ps(_mm512_min_ps(hi,_mm512_set1_ps(G.b)),_mm512_max_ps(lo,_mm512_set1_ps(G.a)));sm=_mm512_fmadd_ps(_mm512_set1_ps(G.w),_mm512_max_ps(len,zero),sm);}
   acc=_mm512_mask_add_ps(acc,mk,acc,sm);}}
 _mm512_storeu_ps(out,acc);}
static inline double hmind(__m512d a){return _mm512_reduce_min_pd(a);}static inline double hmaxd(__m512d a){return _mm512_reduce_max_pd(a);}
static void charge8d(const double*px,const double*py,const double*pt,double*out){__m512d x0=_mm512_loadu_pd(px),y0=_mm512_loadu_pd(py),t=_mm512_loadu_pd(pt),one=_mm512_set1_pd(1.),half=_mm512_set1_pd(.5),zero=_mm512_setzero_pd(),kk=_mm512_set1_pd((double)K);
 __m512d c=_mm512_div_pd(one,_mm512_sqrt_pd(_mm512_fmadd_pd(t,t,one))),sn=_mm512_mul_pd(c,t),Rv=_mm512_mul_pd(half,_mm512_add_pd(c,sn)),acc=zero;const double hk=K/2.;auto ab=[&](__m512d v){return _mm512_abs_pd(v);};
 // half shadows at the rays, divided by a, for the two orientations; normals (c,sn) flat and (sn,c) steep
 __m512d HA[NR],HB[NR];for(int q=0;q<NR;q++){__m512d a=_mm512_set1_pd(RA[q][0]),b=_mm512_set1_pd(RA[q][1]),f=_mm512_set1_pd(.5/RA[q][0]);__m512d u=_mm512_add_pd(ab(_mm512_fmadd_pd(a,c,_mm512_mul_pd(b,sn))),ab(_mm512_fmsub_pd(b,c,_mm512_mul_pd(a,sn)))),v=_mm512_add_pd(ab(_mm512_fmsub_pd(b,sn,_mm512_mul_pd(a,c))),ab(_mm512_fmadd_pd(a,sn,_mm512_mul_pd(b,c))));HA[q]=_mm512_mul_pd(u,f);HB[q]=_mm512_mul_pd(v,f);}
 // coefficients of the shift at the normals: flat (c,sn), steep (sn,c)
 struct Cf{int n;int q[NR];__m512d v[NR];};Cf fl,st;{alignas(64) double fv[NR][8]={},sv[NR][8]={};alignas(64) double cc[8],ss[8];_mm512_store_pd(cc,c);_mm512_store_pd(ss,sn);for(int l=0;l<8;l++){int k;D al,be;cone(cc[l],ss[l],k,al,be);if(k)fv[k-1][l]+=al*RA[k-1][0];if(k<NR)fv[k][l]+=be*RA[k][0];cone(ss[l],cc[l],k,al,be);if(k)sv[k-1][l]+=al*RA[k-1][0];if(k<NR)sv[k][l]+=be*RA[k][0];}fl.n=st.n=0;for(int q=0;q<NR;q++){bool a=false,b=false;for(int l=0;l<8;l++){a|=fv[q][l]!=0;b|=sv[q][l]!=0;}if(a){fl.q[fl.n]=q;fl.v[fl.n++]=_mm512_load_pd(fv[q]);}if(b){st.q[st.n]=q;st.v[st.n++]=_mm512_load_pd(sv[q]);}}}
 __m512d ic=_mm512_div_pd(one,c),is=_mm512_div_pd(one,sn),hc=_mm512_mul_pd(half,ic),hs=_mm512_mul_pd(half,is);
 for(int g=0;g<8;g++){__m512d X=x0,Y=y0;bool odd=false;if(g&4){swap(X,Y);odd=!odd;}if(g&1){X=_mm512_sub_pd(kk,X);odd=!odd;}if(g&2){Y=_mm512_sub_pd(kk,Y);odd=!odd;}
  __m512d xl=_mm512_sub_pd(X,Rv),xh=_mm512_add_pd(X,Rv),yl=_mm512_sub_pd(Y,Rv),yh=_mm512_add_pd(Y,Rv);double x1=hmind(xl),x2=hmaxd(xh),y1=hmind(yl),y2=hmaxd(yh);if(x1>hk||y1>hk)continue;
  const __m512d*H1=odd?HB:HA,*H2=odd?HA:HB; // quadrant 1 and 2
  const Cf&n1=odd?st:fl,&n2=odd?fl:st; // in quadrant 1 lies the normal (C,S), in quadrant 2 the normal (-S,C)
  __m512d i1=odd?is:ic,i2=odd?ic:is,h1=odd?hs:hc,h2=odd?hc:hs,b1=odd?c:sn,b2=odd?sn:c; // 1/a, half width, second coordinate
  int i0=hlo(y1),ie=hhi(y2);
  for(int i=i0;i<=ie;i++){auto&C=CL[i];if(C.empty())continue;auto&E=CB[i];size_t e=upper_bound(E.begin(),E.end(),x1)-E.begin();if(e==C.size()||C[e].a>=x2)continue;__m512d dh=_mm512_sub_pd(_mm512_set1_pd((double)HT[i]),Y);__mmask8 mk=_mm512_cmp_pd_mask(ab(dh),Rv,_CMP_LE_OQ);if(!mk)continue;
   __m512d l1[NR],u1[NR],l2[NR],u2[NR];for(int q=0;q<NR;q++){__m512d m=_mm512_mul_pd(dh,_mm512_set1_pd((double)(RA[q][1]/RA[q][0])));l1[q]=_mm512_sub_pd(_mm512_sub_pd(X,m),H1[q]);u1[q]=_mm512_add_pd(_mm512_sub_pd(X,m),H1[q]);l2[q]=_mm512_sub_pd(_mm512_add_pd(X,m),H2[q]);u2[q]=_mm512_add_pd(_mm512_add_pd(X,m),H2[q]);}
   __m512d e1=_mm512_fnmadd_pd(_mm512_mul_pd(dh,b1),i1,X),e2=_mm512_fmadd_pd(_mm512_mul_pd(dh,b2),i2,X);__m512d sm=zero;
   __m512d zl=_mm512_max_pd(xl,_mm512_max_pd(_mm512_sub_pd(e1,h1),_mm512_sub_pd(e2,h2))),zh=_mm512_min_pd(xh,_mm512_min_pd(_mm512_add_pd(e1,h1),_mm512_add_pd(e2,h2)));
   for(;e<C.size()&&C[e].a<x2;e++){const CG&G=C[e];__m512d lo,hi;if(G.z){lo=zl;hi=zh;}else{lo=xl;hi=xh;for(int q=0;q<NR;q++){__m512d f=_mm512_set1_pd(G.g[q]),k=_mm512_set1_pd(G.g[NR+q]);lo=_mm512_max_pd(lo,_mm512_max_pd(_mm512_sub_pd(l1[q],f),_mm512_add_pd(l2[q],k)));hi=_mm512_min_pd(hi,_mm512_min_pd(_mm512_sub_pd(u1[q],f),_mm512_add_pd(u2[q],k)));}
     __m512d f1=zero,f2=zero;for(int z=0;z<n1.n;z++)f1=_mm512_fmadd_pd(n1.v[z],_mm512_set1_pd(G.g[n1.q[z]]),f1);for(int z=0;z<n2.n;z++)f2=_mm512_fmadd_pd(n2.v[z],_mm512_set1_pd(G.g[NR+n2.q[z]]),f2);
     __m512d m1=_mm512_fnmadd_pd(f1,i1,e1),m2=_mm512_fmadd_pd(f2,i2,e2);lo=_mm512_max_pd(lo,_mm512_max_pd(_mm512_sub_pd(m1,h1),_mm512_sub_pd(m2,h2)));hi=_mm512_min_pd(hi,_mm512_min_pd(_mm512_add_pd(m1,h1),_mm512_add_pd(m2,h2)));}
    __m512d len=_mm512_sub_pd(_mm512_min_pd(hi,_mm512_set1_pd(G.b)),_mm512_max_pd(lo,_mm512_set1_pd(G.a)));sm=_mm512_fmadd_pd(_mm512_set1_pd(G.w),_mm512_max_pd(len,zero),sm);}
   acc=_mm512_mask_add_pd(acc,mk,acc,sm);}}
 _mm512_storeu_pd(out,acc);}

// small slopes are divided by, so they need double precision
static void charge16(const double*px,const double*py,const double*pt,double*out){double m=1;for(int l=0;l<16;l++)m=min(m,pt[l]);if(m<.02){charge8d(px,py,pt,out);charge8d(px+8,py+8,pt+8,out+8);return;}float x[16],y[16],t[16],o[16];for(int l=0;l<16;l++){x[l]=px[l];y[l]=py[l];t[l]=pt[l];}charge16f(x,y,t,o);for(int l=0;l<16;l++)out[l]=o[l];}
struct Rng{unsigned long long g;double operator()(){g^=g<<13;g^=g>>7;g^=g<<17;return (g>>11)*0x1p-53;}};
static inline double wallR(double t){return (1+t)/(2*sqrt(1+t*t));}
// 16 positions around the best one, with steps of very different sizes
static void settle(Rng&U,double&x,double&y,double&t,double&v,int gen){double px[16],py[16],pt[16],o[16];double s0=.05;for(int z=0;z<gen;z++){bool ok=false;for(int l=0;l<16;l++){double q=pow(2.,-(l%8)*1.2),st=min(.06,.5*t)*q*s0*20,sx=min(.06,4*t+1e-6)*q*s0*20;double t1=min(1.,max(1e-7,t+st*(2*(double)U()-1))),r=wallR(t1);px[l]=min((double)(K/2),max(r,x+sx*(2*(double)U()-1)));py[l]=min((double)(K/2),max(r,y+sx*(2*(double)U()-1)));pt[l]=t1;}
  charge16(px,py,pt,o);int b=-1;for(int l=0;l<16;l++)if(o[l]<v-1e-7){v=o[l];b=l;}if(b>=0){x=px[b];y=py[b];t=pt[b];ok=true;}if(!ok)s0*=.55;}}
EX int scan(int nt,const D*T,int cap,D thr,D*out,unsigned seed,int dens){prep16();const D k=K,r=Rr;struct Jb{int q;};vector<vector<array<double,4>>> RR(nt+1);
 par(0,nt,[&](int q){Rng U{seed*1000003ull+q*7919ull+88172645463325252ull};for(int i=0;i<5;i++)U();double t=T[q],rr=wallR(t);vector<double> X;if(t<.2/r){for(int w=0;w<2;w++)for(int i=1;i<=NH;i++)for(int e=-2;e<=2;e++){D x=HT[i]+(w?.5:-.5)+e*t*.45*(1+.1*(U()-.5));if(x>=rr&&x<=k/2.+1e-9)X.push_back(min(x,k/2));}X.push_back(rr);X.push_back(k/2.);sort(X.begin(),X.end());X.erase(unique(X.begin(),X.end(),[&](double a,double b){return b-a<.1*t;}),X.end());}else{int m=(int)ceil((k/2.-rr)*r*dens);for(int i=0;i<=m;i++)X.push_back(min(k/2.,rr+(k/2.-rr)*(i?min(1.,(i+.8*(U()-.5))/m):0)));}
  int n=X.size(),n4=(n+3)/4*4;while((int)X.size()<n4)X.push_back(X.back());vector<double> V((size_t)n4*n4);double pt[16];for(double&v:pt)v=t;for(int i=0;i<n4;i+=4)for(int j=0;j<n4;j+=4){double px[16],py[16],o[16];for(int l=0;l<16;l++){px[l]=X[i+l/4];py[l]=X[j+l%4];}charge16(px,py,pt,o);for(int l=0;l<16;l++)V[(size_t)(i+l/4)*n4+j+l%4]=o[l];}
  auto&R=RR[q];const double TH2=1.03;for(int i=0;i<n;i++)for(int j=0;j<n;j++){double v=V[(size_t)i*n4+j];if(v>TH2)continue;if((i&&V[(size_t)(i-1)*n4+j]<v)||(j&&V[(size_t)i*n4+j-1]<v)||(i+1<n&&V[(size_t)(i+1)*n4+j]<v)||(j+1<n&&V[(size_t)i*n4+j+1]<v))continue;R.push_back({v,X[i],X[j],t});}
  sort(R.begin(),R.end());size_t lim=max(40,6*cap/nt+1);if(R.size()>lim)R.resize(lim);for(auto&p:R)settle(U,p[1],p[2],p[3],p[0],10);});
 vector<array<double,4>> G2(TGN);par(0,(TGN+15)/16,[&](int b){Rng U{seed*77003ull+b*104729ull+1234567891011ull};for(int i=0;i<5;i++)U();for(int i=16*b;i<min(TGN,16*b+16);i++){double x=TGP[3*i],y=TGP[3*i+1],t=TGP[3*i+2],v=9;settle(U,x,y,t,v,12);G2[i]={v,x,y,t};}});
 vector<array<D,4>> R;auto add=[&](const array<double,4>&q){if(q[0]>thr)return;R.push_back({q[0],q[1],q[2],q[3]});};for(auto&v:RR)for(auto&q:v)add(q);for(auto&q:G2)add(q);
 par(0,(int)R.size(),[&](int i){auto&q=R[i];D w=(1+q[3])/2/sqrt(1+q[3]*q[3]);q[1]=min(k/2,max(w,q[1]));q[2]=min(k/2,max(w,q[2]));q[0]=charge(q[1],q[2],q[3]);});
 sort(R.begin(),R.end());int c=0;set<array<int,3>> u;for(auto&q:R){if(q[0]>thr)break;D ce=q[3]<.02?40:r*2;if(!u.insert({(int)floor(q[1]*ce+.5),(int)floor(q[2]*ce+.5),(int)floor((q[3]<.02?3:20)*log(q[3]))}).second)continue;out[4*c]=q[1];out[4*c+1]=q[2];out[4*c+2]=q[3];out[4*c+3]=q[0];if(++c>=cap)break;}return c;}
// pricing: tiles with dual values y; for every (h,j) improve the shift; returns the columns with value above thr (value = mean claimed weight on the segment, 1 = break even)
struct Cell{int n,m;vector<float> mem;float*slo,*shi,*y,*L[NF],*H[NF],*n0,*n1,*e0,*e1,*a0,*b0,*a1,*b1,*pl,*ph,*sl,*sh;vector<int> idx;int*i0,*i1;
 void size(int k){n=k;m=(k+15)&~15;size_t need=(size_t)m*(3+2*NF+8+2+2*(NF+1))+16;if(mem.size()<need)mem.resize(need*5/4);float*p=(float*)(((size_t)mem.data()+63)&~(size_t)63);auto tk=[&](int c){float*r=p;p+=(size_t)m*c;return r;};slo=tk(1);shi=tk(1);y=tk(1);for(int q=0;q<NF;q++){L[q]=tk(1);H[q]=tk(1);}n0=tk(1);n1=tk(1);e0=tk(1);e1=tk(1);a0=tk(1);b0=tk(1);a1=tk(1);b1=tk(1);pl=tk(1);ph=tk(1);sl=tk(NF+1);sh=tk(NF+1);if(idx.size()<(size_t)2*m+16)idx.resize(2*m+16);i0=idx.data();i1=i0+m;
  for(int i=k;i<m;i++){slo[i]=1e9f;shi[i]=-1e9f;y[i]=0;for(int q=0;q<NF;q++){L[q][i]=0;H[q][i]=0;}n0[i]=n1[i]=e0[i]=e1[i]=a0[i]=b0[i]=a1[i]=b1[i]=0;i0[i]=i1[i]=0;}}};
// value of the shift F when the limits without one ray are already known (l,h), ray q<0: all rays are in l,h
static inline float edgeval(const Cell&C,const float*F,const float*lA,const float*hA,const float*lB,const float*hB,int q,float fq){alignas(64) float T0[16]={0},T1[16]={0};for(int r=0;r<NR;r++){T0[r+1]=F[r];T1[r+1]=F[NR+r];}if(q>=0)(q<NR?T0[q+1]:T1[q-NR+1])=fq*(float)RA[q%NR][0];
 __m512 t0=_mm512_load_ps(T0),t1=_mm512_load_ps(T1),s=_mm512_setzero_ps(),half=_mm512_set1_ps(.5f),z=s;const __m512i one=_mm512_set1_epi32(1);__m512 d=_mm512_set1_ps(q<0?0:q<NR?-fq:fq);
 for(int i=0;i<C.m;i+=16){__m512 l=_mm512_max_ps(_mm512_load_ps(lA+i),_mm512_load_ps(lB+i)),h=_mm512_min_ps(_mm512_load_ps(hA+i),_mm512_load_ps(hB+i));if(q>=0){l=_mm512_max_ps(l,_mm512_add_ps(_mm512_load_ps(C.L[q]+i),d));h=_mm512_min_ps(h,_mm512_add_ps(_mm512_load_ps(C.H[q]+i),d));}
  __m512i k0=_mm512_loadu_si512(C.i0+i),k1=_mm512_loadu_si512(C.i1+i);__m512 f0=_mm512_fmadd_ps(_mm512_load_ps(C.a0+i),_mm512_permutexvar_ps(k0,t0),_mm512_mul_ps(_mm512_load_ps(C.b0+i),_mm512_permutexvar_ps(_mm512_add_epi32(k0,one),t0)));__m512 f1=_mm512_fmadd_ps(_mm512_load_ps(C.a1+i),_mm512_permutexvar_ps(k1,t1),_mm512_mul_ps(_mm512_load_ps(C.b1+i),_mm512_permutexvar_ps(_mm512_add_epi32(k1,one),t1)));
  __m512 w0=_mm512_load_ps(C.n0+i),w1=_mm512_load_ps(C.n1+i),c=_mm512_fnmadd_ps(f0,w0,_mm512_load_ps(C.e0+i)),e=_mm512_fmadd_ps(f1,w1,_mm512_load_ps(C.e1+i));w0=_mm512_mul_ps(w0,half);w1=_mm512_mul_ps(w1,half);
  l=_mm512_max_ps(l,_mm512_max_ps(_mm512_sub_ps(c,w0),_mm512_sub_ps(e,w1)));h=_mm512_min_ps(h,_mm512_min_ps(_mm512_add_ps(c,w0),_mm512_add_ps(e,w1)));s=_mm512_fmadd_ps(_mm512_load_ps(C.y+i),_mm512_max_ps(z,_mm512_sub_ps(h,l)),s);}return _mm512_reduce_add_ps(s);}
static inline void addray(const Cell&C,int q,float f,const float*l0,const float*h0,float*l,float*h){__m512 d=_mm512_set1_ps(q<NR?-f:f);for(int i=0;i<C.m;i+=16){_mm512_store_ps(l+i,_mm512_max_ps(_mm512_load_ps(l0+i),_mm512_add_ps(_mm512_load_ps(C.L[q]+i),d)));_mm512_store_ps(h+i,_mm512_min_ps(_mm512_load_ps(h0+i),_mm512_add_ps(_mm512_load_ps(C.H[q]+i),d)));}}
static float fullval(const Cell&C,const float*F){memcpy(C.pl,C.slo,4*C.m);memcpy(C.ph,C.shi,4*C.m);for(int q=0;q<NF;q++)addray(C,q,F[q]/(float)RA[q%NR][0],C.pl,C.ph,C.pl,C.ph);return edgeval(C,F,C.pl,C.ph,C.pl,C.ph,-1,0);}
static vector<float> lastbv;
EX int price(int nt,const D*T,const D*y,D thr,int cap,int*hj,float*Fo,D*val,unsigned seed,int starts,D gridF,const char*mask){struct It{Pre P;D y;};vector<vector<It>> B(NH+1);for(int i=0;i<nt;i++)if(y[i]>YMIN){Tile o[8];int n=copies(T[3*i],T[3*i+1],T[3*i+2],o);for(int q=0;q<n;q++){Pre P;prep(o[q],P);int i0=hlo(P.y-P.R),i1=hhi(P.y+P.R);for(int h=i0;h<=i1;h++)B[h].push_back({P,y[i]});}}
 vector<array<float,NF>> best((NH+1)*NS);vector<D> bv((NH+1)*NS,0);if(lastbv.size()!=bv.size())lastbv.assign(bv.size(),99.f);static const float SKIP=atof(getenv("SKIP")?getenv("SKIP"):"0.93");static int calls=0;calls++;atomic<int> done(0);
 par(1,NH+1,[&](int hh){mt19937_64 g(seed*7919u+hh);auto U=[&]{return (g()>>11)*0x1p-53;};array<float,NF> prev{};static thread_local Cell C;vector<const It*> Lx;for(int j=0;j<NS;j++){int id=hh*NS+j;if(lastbv[id]<SKIP*8&&(id+calls)%6){bv[id]=0;continue;}done++;D a=XB[j],b=XB[j+1],H=HT[hh];Lx.clear();for(auto&i:B[hh])if(i.P.x+i.P.R>a&&i.P.x-i.P.R<b)Lx.push_back(&i);C.size(Lx.size());
   for(int i=0;i<C.n;i++){auto&I=*Lx[i];D dh=H-I.P.y;C.y[i]=I.y/(b-a);C.slo[i]=max(a-I.P.x,-I.P.R);C.shi[i]=min(b-I.P.x,I.P.R);for(int q=0;q<NR;q++){D ra=RA[q][0],m=dh*RA[q][1]/ra,h1=I.P.H[q]/ra,h2=I.P.H[NR+q]/ra;C.L[q][i]=-m-h1;C.H[q][i]=-m+h1;C.L[NR+q][i]=m-h2;C.H[NR+q][i]=m+h2;}C.n0[i]=1/I.P.nv[0][0];C.e0[i]=-dh*I.P.nv[0][1]/I.P.nv[0][0];C.n1[i]=1/I.P.nv[1][0];C.e1[i]=dh*I.P.nv[1][1]/I.P.nv[1][0];C.i0[i]=I.P.nc[0];C.i1[i]=I.P.nc[1];C.a0[i]=I.P.na[0];C.b0[i]=I.P.nb[0];C.a1[i]=I.P.na[1];C.b1[i]=I.P.nb[1];}
   auto&bf=best[id];D&bb=bv[id];vector<array<float,NF>> S;bool has=false;for(int c:at[id])if(!cols[c].z&&W[c]>2e-3)has=true;if(!has||(id+calls)%4==0)S.push_back({});if(!has||(id+calls)%4==2)S.push_back(prev);size_t n0=S.size();for(int c:at[id])if(!cols[c].z&&W[c]>0){array<float,NF> f;memcpy(f.data(),cols[c].F,sizeof f);S.push_back(f);}size_t n1=S.size();if(hh>1&&(!has||(id+calls)%4==1))for(int c:at[(hh-1)*NS+j])if(!cols[c].z&&W[c]>0){array<float,NF> f;memcpy(f.data(),cols[c].F,sizeof f);S.push_back(f);break;}size_t want=max(S.size()+1,(size_t)(has?0:starts+2));while(S.size()<want){array<float,NF> f=S[g()%S.size()];D am=.3*U();D dx=am*(2*U()-1),dy=am*(2*U()-1);for(int q=0;q<NR;q++){D m=min(RA[q][0],RA[q][1]);f[q]+=round((dx+dy)*m/gridF)*gridF;f[NR+q]+=round((dy-dx)*m/gridF)*gridF;}S.push_back(f);}
   const int m=C.m;for(size_t zs=0;zs<S.size();zs++){auto&f0=S[zs];array<float,NF> f=f0;float v=fullval(C,f.data());for(D st=zs>=n0&&zs<n1?.03125:.125;st>=gridF*.99;st/=2){bool imp=true;int ps=0;while(imp&&ps++<6){imp=false;
        // limits by the rays after q, then one ray after the other
        memcpy(C.sl+(size_t)NF*m,C.slo,4*m);memcpy(C.sh+(size_t)NF*m,C.shi,4*m);for(int q=NF-1;q>0;q--)addray(C,q,f[q]/(float)RA[q%NR][0],C.sl+(size_t)(q+1)*m,C.sh+(size_t)(q+1)*m,C.sl+(size_t)q*m,C.sh+(size_t)q*m);
        memcpy(C.pl,C.slo,4*m);memcpy(C.ph,C.shi,4*m);for(int q=0;q<NF;q++){const float ra=RA[q%NR][0];if(mask[q])for(int s=-1;s<=1;s+=2){float fq=f[q]+s*(float)st;float v1=edgeval(C,f.data(),C.pl,C.ph,C.sl+(size_t)(q+1)*m,C.sh+(size_t)(q+1)*m,q,fq/ra);if(v1>v*(1+1e-6f)+1e-7f){v=v1;f[q]=fq;imp=true;}}addray(C,q,f[q]/ra,C.pl,C.ph,C.pl,C.ph);}
        for(int d=0;d<4;d++){array<float,NF> f1=f;D dx=(d==0?st:d==1?-st:0),dy=(d==2?st:d==3?-st:0);for(int q=0;q<NR;q++){f1[q]+=(dx+dy);f1[NR+q]+=(dy-dx);}for(int q=0;q<NF;q++)if(!mask[q])f1[q]=f[q];float v1=fullval(C,f1.data());if(v1>v*(1+1e-6f)+1e-7f){v=v1;f=f1;imp=true;}}}}if(v>bb){bb=v;bf=f;}}prev=bf;lastbv[id]=bb;}});
 vector<pair<D,int>> o;for(int i=0;i<(NH+1)*NS;i++)if(bv[i]>thr)o.push_back({-bv[i],i});sort(o.begin(),o.end());int n=min(cap,(int)o.size());for(int i=0;i<n;i++){int q=o[i].second;hj[2*i]=q/NS;hj[2*i+1]=q%NS;memcpy(Fo+i*NF,best[q].data(),sizeof(float)*NF);val[i]=-o[i].first;}if(getenv("V"))fprintf(stderr,"  %d cells searched\n",(int)done);return n;}
EX void threads(int n){NT=n;}
}
#include <cstdio>
#include <chrono>
static double T1=0,T2=0,T3=0,TT[3];static double clk(){return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();}
// min c w, A w >= 1, w >= 0. Mehrotra steps on dense normal equations (A D A' + S/Y), warm start possible.
struct Huge{double*p=0;size_t n=0;void size(size_t k){if(k<=n)return;if(p)munmap(p,n*8);n=(k*8*9/8+(4<<20))/(2<<20)*(2<<20)/8;p=(double*)mmap(0,n*8,PROT_READ|PROT_WRITE,MAP_PRIVATE|MAP_ANONYMOUS,-1,0);madvise(p,n*8,MADV_HUGEPAGE);}};
struct Mat{Huge v;int m=0,ld=0;void size(int k){m=k;ld=(k+7)/8*8+8;v.size((size_t)ld*k+(1<<18));}double*r(int i){return (double*)(((size_t)v.p+(1<<21)-1)&~(size_t)((1<<21)-1))+(size_t)i*ld;}};
static Mat MM;static bool SPA=false;
static inline void dot4(const double*a,const double*b0,const double*b1,const double*b2,const double*b3,int n,double*o){double s0=0,s1=0,s2=0,s3=0;for(int i=0;i<n;i++){s0+=a[i]*b0[i];s1+=a[i]*b1[i];s2+=a[i]*b2[i];s3+=a[i]*b3[i];}o[0]=s0;o[1]=s1;o[2]=s2;o[3]=s3;}
static inline double dot1(const double*a,const double*b,int n){double s=0;for(int i=0;i<n;i++)s+=a[i]*b[i];return s;}
typedef double v4d __attribute__((vector_size(32),aligned(8)));
static inline double h4(v4d a){return a[0]+a[1]+a[2]+a[3];}
static void k43(const double*a0,const double*a1,const double*a2,const double*a3,const double*b0,const double*b1,const double*b2,int n,double*o){v4d s0={0,0,0,0},s1=s0,s2=s0,s3=s0,s4=s0,s5=s0,s6=s0,s7=s0,s8=s0,s9=s0,sa=s0,sb=s0;int i=0;for(;i+3<n;i+=4){v4d x=*(const v4d*)(b0+i),y=*(const v4d*)(b1+i),z=*(const v4d*)(b2+i),q=*(const v4d*)(a0+i);s0+=q*x;s1+=q*y;s2+=q*z;q=*(const v4d*)(a1+i);s3+=q*x;s4+=q*y;s5+=q*z;q=*(const v4d*)(a2+i);s6+=q*x;s7+=q*y;s8+=q*z;q=*(const v4d*)(a3+i);s9+=q*x;sa+=q*y;sb+=q*z;}
 double r[12]={h4(s0),h4(s1),h4(s2),h4(s3),h4(s4),h4(s5),h4(s6),h4(s7),h4(s8),h4(s9),h4(sa),h4(sb)};for(;i<n;i++){const double*A[4]={a0,a1,a2,a3},*B[3]={b0,b1,b2};for(int p=0;p<4;p++)for(int q=0;q<3;q++)r[3*p+q]+=A[p][i]*B[q][i];}for(int p=0;p<12;p++)o[p]=r[p];}
static inline void k68(const double*const*A,const double*B,int n,double*const*C){__m512d c0=_mm512_loadu_pd(C[0]),c1=_mm512_loadu_pd(C[1]),c2=_mm512_loadu_pd(C[2]),c3=_mm512_loadu_pd(C[3]),c4=_mm512_loadu_pd(C[4]),c5=_mm512_loadu_pd(C[5]);const double*a0=A[0],*a1=A[1],*a2=A[2],*a3=A[3],*a4=A[4],*a5=A[5];for(int z=0;z<6;z++){_mm_prefetch((const char*)(C[z]+8),_MM_HINT_T0);_mm_prefetch((const char*)(C[z]+16),_MM_HINT_T1);}
 for(int p=0;p<n;p++,B+=8){__m512d x=_mm512_loadu_pd(B);c0=_mm512_fnmadd_pd(_mm512_set1_pd(a0[p]),x,c0);c1=_mm512_fnmadd_pd(_mm512_set1_pd(a1[p]),x,c1);c2=_mm512_fnmadd_pd(_mm512_set1_pd(a2[p]),x,c2);c3=_mm512_fnmadd_pd(_mm512_set1_pd(a3[p]),x,c3);c4=_mm512_fnmadd_pd(_mm512_set1_pd(a4[p]),x,c4);c5=_mm512_fnmadd_pd(_mm512_set1_pd(a5[p]),x,c5);}
 _mm512_storeu_pd(C[0],c0);_mm512_storeu_pd(C[1],c1);_mm512_storeu_pd(C[2],c2);_mm512_storeu_pd(C[3],c3);_mm512_storeu_pd(C[4],c4);_mm512_storeu_pd(C[5],c5);}
static bool chol(Mat&M){int m=M.m;const int nb=192;static vector<double> PK;for(int k=0;k<m;k+=nb){int e=min(m,k+nb),w=e-k;for(int i=k;i<e;i++){double*ri=M.r(i);for(int j=k;j<i;j++)ri[j]=(ri[j]-dot1(ri+k,M.r(j)+k,j-k))/M.r(j)[j];double d=ri[i]-dot1(ri+k,ri+k,i-k);if(!(d>1e-300))d=1e-300;ri[i]=sqrt(d);}
  if(e==m)break;par(0,(m-e+23)/24,[&](int b){for(int i=e+b*24;i<min(m,e+b*24+24);i++){double*ri=M.r(i);for(int j=k;j<e;j++)ri[j]=(ri[j]-dot1(ri+k,M.r(j)+k,j-k))/M.r(j)[j];}});
  int nj=(m-e)/8,je=e+8*nj;if(PK.size()<(size_t)nj*8*w)PK.resize((size_t)nj*8*w);par(0,(nj+7)/8,[&](int b){for(int q=8*b;q<min(nj,8*b+8);q++){double*o=&PK[(size_t)q*8*w];for(int z=0;z<8;z++){const double*r=M.r(e+8*q+z)+k;for(int p=0;p<w;p++)o[8*p+z]=r[p];}}});
  const int B=24;int nbk=(m-e+B-1)/B;par(0,nbk,[&](int q0){int q=nbk-1-q0,i0=e+q*B,i1=min(m,i0+B),jl=min(nj,(i1-e+7)/8);for(int j=0;j<jl;j++){const double*pb=&PK[(size_t)j*8*w];int i=i0;for(;i+5<i1;i+=6){if(i+5<e+8*j)continue;const double*A[6];double*C[6];for(int z=0;z<6;z++){A[z]=M.r(i+z)+k;C[z]=M.r(i+z)+e+8*j;}k68(A,pb,w,C);}for(;i<i1;i++){double*c=M.r(i)+e+8*j;const double*a=M.r(i)+k;v4d x=*(v4d*)c,y=*(v4d*)(c+4);const double*b=pb;for(int p=0;p<w;p++,b+=8){v4d z=v4d{}+a[p];x-=z*(*(const v4d*)b);y-=z*(*(const v4d*)(b+4));}*(v4d*)c=x;*(v4d*)(c+4)=y;}}
   for(int i=max(i0,je);i<i1;i++){double*ri=M.r(i);for(int j=je;j<=i;j++)ri[j]-=dot1(ri+k,M.r(j)+k,w);}});}
 return true;}
static void solveL(Mat&M,vector<double>&b){int m=M.m;for(int i=0;i<m;i++)b[i]=(b[i]-dot1(M.r(i),b.data(),i))/M.r(i)[i];for(int i=m-1;i>=0;i--){double x=b[i]/=M.r(i)[i];double*ri=M.r(i);for(int j=0;j<i;j++)b[j]-=x*ri[j];}}
// neighbouring tiles claim nearly the same columns: 48 of them make one dense block, and the normal equations are sums of block products
struct Bat{vector<int> U,row;vector<double> B,S;};static const int BR=48;static vector<Bat> BT;
static void order(const vector<array<double,3>>&P,vector<int>&id,int a,int b,vector<pair<int,int>>&leaf){if(b-a<=BR){leaf.push_back({a,b});return;}double lo[3]={1e9,1e9,1e9},hi[3]={-1e9,-1e9,-1e9};for(int i=a;i<b;i++)for(int d=0;d<3;d++){double v=P[id[i]][d]*(d==2?.5:1);lo[d]=min(lo[d],v);hi[d]=max(hi[d],v);}int d=0;for(int e=1;e<3;e++)if(hi[e]-lo[e]>hi[d]-lo[d])d=e;int m=a+((b-a)/2+BR-1)/BR*BR;if(m>=b)m=a+(b-a)/2;nth_element(id.begin()+a,id.begin()+m,id.begin()+b,[&](int x,int y){return P[x][d]<P[y][d];});order(P,id,a,m,leaf);order(P,id,m,b,leaf);}
static vector<array<double,3>> rowpos;
static void makebat(int m,int n,const int*ip,const int*ix,const double*av){vector<int> id(m);for(int i=0;i<m;i++)id[i]=i;vector<pair<int,int>> leaf;order(rowpos,id,0,m,leaf);BT.assign(leaf.size(),Bat());par(0,leaf.size(),[&](int q){Bat&T=BT[q];T.row.assign(id.begin()+leaf[q].first,id.begin()+leaf[q].second);for(int i:T.row)T.U.insert(T.U.end(),ix+ip[i],ix+ip[i+1]);sort(T.U.begin(),T.U.end());T.U.erase(unique(T.U.begin(),T.U.end()),T.U.end());T.B.assign(T.U.size()*BR,0.);for(size_t r=0;r<T.row.size();r++){int i=T.row[r];size_t p=0;for(int e=ip[i];e<ip[i+1];e++){while(T.U[p]!=ix[e])p++;T.B[p*BR+r]=av[e];}}});}
static void formbat(int n,const vector<double>&d1){int nb=BT.size();par(0,nb,[&](int q){Bat&T=BT[q];int u=T.U.size();if(T.S.size()!=T.B.size())T.S.resize(T.B.size());double sc[BR]={0};for(size_t r=0;r<T.row.size();r++)sc[r]=sqrt(1/d1[T.row[r]]);double*s=T.S.data();const double*b=T.B.data();for(int a=0;a<u;a++,s+=BR,b+=BR)for(int r=0;r<BR;r++)s[r]=b[r]*sc[r];});
 // every block of rows of the matrix belongs to one thread
 const int RB=max(64,min(192,n/24));int nk=(n+RB-1)/RB;par(0,nk,[&](int q0){int q=nk-1-q0,i0=q*RB,i1=min(n,i0+RB);if(!SPA)for(int i=i0;i<i1;i++)memset(MM.r(i),0,8*(i+1));
  for(int z=0;z<nb;z++){const Bat&T=BT[z];const int*U=T.U.data();int u=T.U.size();int a=lower_bound(U,U+u,i0)-U,a1=lower_bound(U+a,U+u,i1)-U;const double*S=T.S.data();
   for(;a+3<a1;a+=4){double*r0=MM.r(U[a]),*r1=MM.r(U[a+1]),*r2=MM.r(U[a+2]),*r3=MM.r(U[a+3]);const double*s0=S+(size_t)a*BR,*s1=s0+BR,*s2=s1+BR,*s3=s2+BR;int b=0;double o[12];const double*sb=S;for(;b+2<a;b+=3,sb+=3*BR){k43(s0,s1,s2,s3,sb,sb+BR,sb+2*BR,BR,o);int x=U[b],y=U[b+1],w=U[b+2];r0[x]+=o[0];r0[y]+=o[1];r0[w]+=o[2];r1[x]+=o[3];r1[y]+=o[4];r1[w]+=o[5];r2[x]+=o[6];r2[y]+=o[7];r2[w]+=o[8];r3[x]+=o[9];r3[y]+=o[10];r3[w]+=o[11];}
    for(int c=0;c<4;c++){double*rr=c==0?r0:c==1?r1:c==2?r2:r3;for(int e=b;e<=a+c;e++)rr[U[e]]+=dot1(s0+c*BR,S+(size_t)e*BR,BR);}}
   for(;a<a1;a++){double*rr=MM.r(U[a]);for(int e=0;e<=a;e++)rr[U[e]]+=dot1(S+(size_t)a*BR,S+(size_t)e*BR,BR);}}});}

static vector<int> Perm,BB;static vector<vector<char>> NZ;static vector<vector<int>> BI; // new -> old column, block bounds, block pattern, rows per block column
static void nd(vector<int>&id,const vector<array<double,2>>&q,vector<int>&out,vector<int>&cuts){const double w=atof(getenv("SEP")?getenv("SEP"):"1.3");const int mb=160;auto emit=[&](vector<int>&v){size_t n=v.size();if(!n)return;int k=(n+mb-1)/mb;for(int b=0;b<k;b++){for(size_t i=n*b/k;i<n*(b+1)/k;i++)out.push_back(v[i]);cuts.push_back(out.size());}};
 double lo[2]={1e9,1e9},hi[2]={-1e9,-1e9};for(int i:id)for(int d=0;d<2;d++){lo[d]=min(lo[d],q[i][d]);hi[d]=max(hi[d],q[i][d]);}int d=hi[1]-lo[1]>hi[0]-lo[0];
 if(hi[d]-lo[d]<2.2*w||(int)id.size()<2*mb){sort(id.begin(),id.end(),[&](int a,int b){return q[a][d]<q[b][d];});emit(id);return;}
 vector<double> c;for(int i:id)c.push_back(q[i][d]);nth_element(c.begin(),c.begin()+c.size()/2,c.end());double m=c[c.size()/2];m=min(max(m,lo[d]+.6*w),hi[d]-.6*w);vector<int> L,Rr2,S;for(int i:id){double v=q[i][d];(v<m-w/2?L:v>m+w/2?Rr2:S).push_back(i);}nd(L,q,out,cuts);nd(Rr2,q,out,cuts);int e=1-d;sort(S.begin(),S.end(),[&](int a,int b){return q[a][e]<q[b][e];});emit(S);}
static void plan(int n){vector<array<double,2>> q(n);for(int i=0;i<n;i++){double a=HT[cols[i].h],b=(XB[cols[i].j]+XB[cols[i].j+1])/2;q[i]={min(a,b),max(a,b)};}vector<int> id(n);for(int i=0;i<n;i++)id[i]=i;Perm.clear();BB.assign(1,0);nd(id,q,Perm,BB);}
static void pattern(){int B=BB.size()-1;NZ.assign(B,vector<char>(B,0));vector<int> bo(BB.back());for(int b=0;b<B;b++)for(int i=BB[b];i<BB[b+1];i++)bo[i]=b;for(auto&T:BT){vector<int> u;for(int i:T.U)if(u.empty()||u.back()!=bo[i])u.push_back(bo[i]);for(size_t a=0;a<u.size();a++)for(size_t b=0;b<=a;b++)NZ[u[a]][u[b]]=1;}for(int b=0;b<B;b++)NZ[b][b]=1;
 BI.assign(B,{});double fl=0;for(int j=0;j<B;j++){for(int i=j+1;i<B;i++)if(NZ[i][j])BI[j].push_back(i);double h=0;for(int i:BI[j])h+=BB[i+1]-BB[i];double w=BB[j+1]-BB[j];fl+=w*w*w/3+h*w*w+h*h*w;for(size_t a=0;a<BI[j].size();a++)for(size_t b=0;b<=a;b++)NZ[BI[j][a]][BI[j][b]]=1;}if(getenv("V"))fprintf(stderr,"  %d blocks, %.1f Gflop per factor (dense %.1f)\n",B,fl*1e-9,pow((double)BB.back(),3)/3e9);}
static void zeroM(){int B=BB.size()-1;par(0,B,[&](int q){int i=B-1-q;for(int r=BB[i];r<BB[i+1];r++)for(int j=0;j<=i;j++)if(NZ[i][j])memset(MM.r(r)+BB[j],0,8*(BB[j+1]-BB[j]));});}
static void potS(double*d,int w,int ld){for(int i=0;i<w;i++){double*ri=d+(size_t)i*ld;for(int j=0;j<i;j++){double*rj=d+(size_t)j*ld;ri[j]=(ri[j]-dot1(ri,rj,j))/rj[j];}double q=ri[i]-dot1(ri,ri,i);if(!(q>1e-300))q=1e-300;ri[i]=sqrt(q);}}
static void trsS(const double*d,int w,double*a,int r,int ld){for(int i=0;i<r;i++){double*ri=a+(size_t)i*ld;for(int j=0;j<w;j++){const double*rj=d+(size_t)j*ld;ri[j]=(ri[j]-dot1(ri,rj,j))/rj[j];}}}
static inline void k68p(const double*A,const double*B,int n,double*const*C){for(int z=0;z<6;z++)_mm_prefetch((const char*)(C[z]+8),_MM_HINT_T0);__m512d c0=_mm512_loadu_pd(C[0]),c1=_mm512_loadu_pd(C[1]),c2=_mm512_loadu_pd(C[2]),c3=_mm512_loadu_pd(C[3]),c4=_mm512_loadu_pd(C[4]),c5=_mm512_loadu_pd(C[5]);
 for(int p=0;p<n;p++,B+=8,A+=6){__m512d x=_mm512_loadu_pd(B);c0=_mm512_fnmadd_pd(_mm512_set1_pd(A[0]),x,c0);c1=_mm512_fnmadd_pd(_mm512_set1_pd(A[1]),x,c1);c2=_mm512_fnmadd_pd(_mm512_set1_pd(A[2]),x,c2);c3=_mm512_fnmadd_pd(_mm512_set1_pd(A[3]),x,c3);c4=_mm512_fnmadd_pd(_mm512_set1_pd(A[4]),x,c4);c5=_mm512_fnmadd_pd(_mm512_set1_pd(A[5]),x,c5);}
 _mm512_storeu_pd(C[0],c0);_mm512_storeu_pd(C[1],c1);_mm512_storeu_pd(C[2],c2);_mm512_storeu_pd(C[3],c3);_mm512_storeu_pd(C[4],c4);_mm512_storeu_pd(C[5],c5);}
// C -= A B' with B packed in panels of 8 rows
static void gemS(const double*A,int na,const double*PB,int nb,int w,double*C,int ld){double T[6][8];static thread_local vector<double> Q;Q.resize((size_t)(na+5)/6*6*w+8);double*q0=(double*)(((size_t)Q.data()+63)&~(size_t)63);for(int i=0;i<na;i+=6){double*o=q0+(size_t)i*w;for(int z=0;z<6;z++){const double*a=A+(size_t)min(i+z,na-1)*ld;for(int p=0;p<w;p++)o[6*p+z]=a[p];}}
 for(int j=0;j<nb;j+=8){const double*pb=PB+(size_t)j*w;int c=min(8,nb-j);for(int i=0;i<na;i+=6){int r=min(6,na-i);double*o[6];for(int z=0;z<6;z++)o[z]=C+(size_t)(i+min(z,r-1))*ld+j;const double*a=q0+(size_t)i*w;if(r==6&&c==8){k68p(a,pb,w,o);continue;}memset(T,0,sizeof T);double*t[6];for(int z=0;z<6;z++)t[z]=T[z];k68p(a,pb,w,t);for(int z=0;z<r;z++)for(int q=0;q<c;q++)o[z][q]+=T[z][q];}}}
// the factor is stored block by block, and every block is finished in one go
static Huge ARN;static vector<vector<double*>> LB,LA,LP; // block, packed by 6 rows, packed by 8 rows
static void gemP(const double*QA,int na,const double*PB,int nb,int w,double*C,int ld){double T[6][8];const double*pb0=PB;for(int j=0;j<nb;j+=8){const double*pb=pb0+(size_t)j*w;int c=min(8,nb-j);for(int i=0;i<na;i+=6){int r=min(6,na-i);double*o[6];const double*a=QA+(size_t)i*w;if(r==6&&c==8){for(int z=0;z<6;z++)o[z]=C+(size_t)(i+z)*ld+j;k68p(a,pb,w,o);continue;}memset(T,0,sizeof T);for(int z=0;z<6;z++)o[z]=T[z];k68p(a,pb,w,o);for(int z=0;z<r;z++)for(int q=0;q<c;q++)C[(size_t)(i+z)*ld+j+q]+=T[z][q];}}}
static void layout(){int B=BB.size()-1;LB.assign(B,vector<double*>(B,nullptr));LA=LP=LB;size_t n=0;auto sz=[&](size_t k){size_t a=n;n+=(k+7)/8*8+8;return a;};vector<array<size_t,5>> L;for(int i=0;i<B;i++)for(int j=0;j<=i;j++)if(NZ[i][j]){size_t h=BB[i+1]-BB[i],w=BB[j+1]-BB[j];size_t a=sz(h*w),b=i>j?sz((h+5)/6*6*w):0,c=i>j?sz((h+7)/8*8*w):0;L.push_back({(size_t)i,(size_t)j,a,b,c});}ARN.size(n+8);for(auto&q:L){LB[q[0]][q[1]]=ARN.p+q[2];if(q[0]>q[1]){LA[q[0]][q[1]]=ARN.p+q[3];LP[q[0]][q[1]]=ARN.p+q[4];}}}
static bool cholS(Mat&M){int B=BB.size()-1;if(!B)return true;for(int j=0;j<B;j++){int w=BB[j+1]-BB[j];auto&I=BI[j];int k=I.size();
  par(0,k+1,[&](int a){int b=a?I[a-1]:j,n=BB[b+1]-BB[b];double*C=LB[b][j];for(int r=0;r<n;r++)memcpy(C+(size_t)r*w,M.r(BB[b]+r)+BB[j],8*w);for(int z=0;z<j;z++)if(NZ[b][z]&&NZ[j][z])gemP(LA[b][z],n,LP[j][z],w,BB[z+1]-BB[z],C,w);});
  double*d=LB[j][j];potS(d,w,w);
  par(0,k,[&](int a){int b=I[a],n=BB[b+1]-BB[b];double*x=LB[b][j];trsS(d,w,x,n,w);double*P=LP[b][j],*Q=LA[b][j];for(int q=0;q<n;q+=8)for(int z=0;z<8;z++){double*o=P+(size_t)q*w+z;if(q+z<n){const double*r=x+(size_t)(q+z)*w;for(int p=0;p<w;p++)o[8*p]=r[p];}else for(int p=0;p<w;p++)o[8*p]=0;}for(int i=0;i<n;i+=6)for(int z=0;z<6;z++){double*o=Q+(size_t)i*w+z;if(i+z<n){const double*r=x+(size_t)(i+z)*w;for(int p=0;p<w;p++)o[6*p]=r[p];}else for(int p=0;p<w;p++)o[6*p]=0;}});}
 return true;}
static void solveS(Mat&M,vector<double>&b){int B=BB.size()-1;for(int j=0;j<B;j++){int a=BB[j],e=BB[j+1],w=e-a;const double*d=LB[j][j];for(int i=0;i<w;i++)b[a+i]=(b[a+i]-dot1(d+(size_t)i*w,&b[a],i))/d[(size_t)i*w+i];for(int I:BI[j]){const double*x=LB[I][j];for(int i=BB[I];i<BB[I+1];i++,x+=w)b[i]-=dot1(x,&b[a],w);}}
 for(int j=B-1;j>=0;j--){int a=BB[j],e=BB[j+1],w=e-a;for(int I:BI[j]){const double*r=LB[I][j];for(int i=BB[I];i<BB[I+1];i++,r+=w){double x=b[i];for(int p=0;p<w;p++)b[a+p]-=x*r[p];}}const double*d=LB[j][j];for(int i=w-1;i>=0;i--){double x=b[a+i]/=d[(size_t)i*w+i];const double*r=d+(size_t)i*w;for(int p=0;p<i;p++)b[a+p]-=x*r[p];}}}

static int ipm0(int m,int n,const int*ip,const int*ix,const double*av,const double*c,double*w,double*y,double tol,int maxit,int warm,double mu0,double*info){
 vector<int> cp(n+1,0),ci(ip[m]);vector<double> cv(ip[m]);for(int e=0;e<ip[m];e++)cp[ix[e]+1]++;for(int j=0;j<n;j++)cp[j+1]+=cp[j];{vector<int> q(cp.begin(),cp.end()-1);for(int i=0;i<m;i++)for(int e=ip[i];e<ip[i+1];e++){int p=q[ix[e]]++;ci[p]=i;cv[p]=av[e];}}
 auto Ax=[&](const double*x,vector<double>&o){par(0,(m+255)/256,[&](int b){for(int i=b*256;i<min(m,b*256+256);i++){double s=0;for(int e=ip[i];e<ip[i+1];e++)s+=av[e]*x[ix[e]];o[i]=s;}});};
 auto Aty=[&](const double*x,vector<double>&o){par(0,(n+255)/256,[&](int b){for(int j=b*256;j<min(n,b*256+256);j++){double s=0;for(int e=cp[j];e<cp[j+1];e++)s+=cv[e]*x[ci[e]];o[j]=s;}});};
 vector<double> s(m),z(n),t1(m),t2(n),rp(m),rd(n),rhs(m),dw(n),dy(m),ds(m),dz(n),dw2(n),ds2(m),dz2(n),D0(n),d1(m);
 if(!warm){for(int j=0;j<n;j++)w[j]=1./n;Ax(w,t1);double mn=1e9;for(int i=0;i<m;i++)mn=min(mn,t1[i]);for(int j=0;j<n;j++)w[j]*=1.5/max(mn,1e-6);for(int i=0;i<m;i++)y[i]=1./m;Aty(y,t2);double mx=0;for(int j=0;j<n;j++)mx=max(mx,t2[j]/c[j]);for(int i=0;i<m;i++)y[i]*=.5/mx;mu0=0;}
 Ax(w,t1);Aty(y,t2);for(int i=0;i<m;i++)s[i]=t1[i]-1;for(int j=0;j<n;j++)z[j]=c[j]-t2[j];
 if(warm){double m0=mu0;for(int j=0;j<n;j++){double q=max(z[j],0.);z[j]=max(q,1e-3*c[j]);if(w[j]*z[j]<m0)w[j]=m0/z[j];}for(int i=0;i<m;i++){s[i]=max(s[i],1e-3);if(y[i]*s[i]<m0)y[i]=m0/s[i];}}
 else{for(int i=0;i<m;i++)s[i]=max(s[i],1e-3);for(int j=0;j<n;j++)z[j]=max(z[j],1e-3);}
 bool ns=SPA||n<m;int dm0=ns?n:m;MM.size(dm0);if(ns&&(int)rowpos.size()==m){makebat(m,n,ip,ix,av);if(SPA){pattern();layout();}}int it=0;double pobj=0,dobj=0,pinf=0,dinf=0;
 for(;it<maxit;it++){Ax(w,t1);Aty(y,t2);pinf=dinf=0;double mu=0;pobj=dobj=0;for(int i=0;i<m;i++){rp[i]=1-t1[i]+s[i];pinf=max(pinf,fabs(rp[i]));mu+=s[i]*y[i];dobj+=y[i];}for(int j=0;j<n;j++){rd[j]=c[j]-t2[j]-z[j];dinf=max(dinf,fabs(rd[j])/c[j]);mu+=w[j]*z[j];pobj+=c[j]*w[j];}mu/=m+n;static const double GAP=atof(getenv("GAP")?getenv("GAP"):"0");if(pinf<tol*3&&dinf<tol*3&&mu*(m+n)<max(tol,GAP)*pobj)break;
  for(int j=0;j<n;j++)D0[j]=w[j]/z[j];for(int i=0;i<m;i++)d1[i]=s[i]/y[i];double dm=0;for(int j=0;j<n;j++)dm=max(dm,D0[j]);
  double tq=clk();
  if(!ns){par(0,m,[&](int q){int i=m-1-q;double*r=MM.r(i);memset(r,0,8*(i+1));for(int e=ip[i];e<ip[i+1];e++){int j=ix[e];double f=av[e]*D0[j];if(D0[j]<1e-13*dm)continue;const int*a=&ci[cp[j]];const double*b=&cv[cp[j]];int L=cp[j+1]-cp[j];for(int p=0;p<L&&a[p]<=i;p++)r[a[p]]+=f*b[p];}r[i]+=d1[i]+1e-12;});}
  else if((int)rowpos.size()==m){if(SPA)zeroM();formbat(n,d1);for(int i=0;i<n;i++)MM.r(i)[i]+=1/D0[i];}
  else par(0,n,[&](int q){int i=n-1-q;double*r=MM.r(i);memset(r,0,8*(i+1));for(int e=cp[i];e<cp[i+1];e++){int j=ci[e];double f=cv[e]/d1[j];const int*a=ix+ip[j];const double*b=av+ip[j];int L=ip[j+1]-ip[j];for(int p=0;p<L&&a[p]<=i;p++)r[a[p]]+=f*b[p];}r[i]+=1/D0[i];});
  T1+=clk()-tq;tq=clk();if(SPA){if(!cholS(MM)){fprintf(stderr,"factor failed\n");break;}}else chol(MM);T2+=clk()-tq;tq=clk();
  auto step=[&](const vector<double>&r1,const vector<double>&r2,vector<double>&Dw,vector<double>&Dy,vector<double>&Ds,vector<double>&Dz){ // r1: target of y ds + s dy, r2: target of z dw + w dz
    if(ns){for(int i=0;i<m;i++)t1[i]=(r1[i]+y[i]*rp[i])/s[i];vector<double> g(n);Aty(t1.data(),g);vector<double> b(n);for(int j=0;j<n;j++)b[j]=r2[j]/w[j]-rd[j]+g[j];(SPA?solveS(MM,b):solveL(MM,b));for(int j=0;j<n;j++){Dw[j]=b[j];Dz[j]=(r2[j]-z[j]*Dw[j])/w[j];}Ax(Dw.data(),t1);for(int i=0;i<m;i++){Ds[i]=t1[i]-rp[i];Dy[i]=(r1[i]-y[i]*Ds[i])/s[i];}return;}
    for(int j=0;j<n;j++)t2[j]=(r2[j]-w[j]*rd[j])/z[j];Ax(t2.data(),t1);for(int i=0;i<m;i++)Dy[i]=rp[i]+r1[i]/y[i]-t1[i];solveL(MM,Dy);vector<double> g(n);Aty(Dy.data(),g);for(int j=0;j<n;j++){Dz[j]=rd[j]-g[j];Dw[j]=(r2[j]-w[j]*Dz[j])/z[j];}for(int i=0;i<m;i++)Ds[i]=(r1[i]-s[i]*Dy[i])/y[i];};
  vector<double> r1(m),r2(n);for(int i=0;i<m;i++)r1[i]=-s[i]*y[i];for(int j=0;j<n;j++)r2[j]=-w[j]*z[j];step(r1,r2,dw,dy,ds,dz);
  auto len=[&](const vector<double>&Dw,const vector<double>&Dy,const vector<double>&Ds,const vector<double>&Dz,double&ap,double&ad){ap=ad=1e30;for(int j=0;j<n;j++){if(Dw[j]<0)ap=min(ap,-w[j]/Dw[j]);if(Dz[j]<0)ad=min(ad,-z[j]/Dz[j]);}for(int i=0;i<m;i++){if(Ds[i]<0)ap=min(ap,-s[i]/Ds[i]);if(Dy[i]<0)ad=min(ad,-y[i]/Dy[i]);}};
  double ap,ad;len(dw,dy,ds,dz,ap,ad);ap=min(1.,ap);ad=min(1.,ad);double ma=0;for(int j=0;j<n;j++)ma+=(w[j]+ap*dw[j])*(z[j]+ad*dz[j]);for(int i=0;i<m;i++)ma+=(s[i]+ap*ds[i])*(y[i]+ad*dy[i]);ma/=m+n;double sg=pow(ma/mu,3);sg=max(sg,1e-4);if(GAP>0){double mT=.7*GAP*fabs(pobj)/(m+n);sg=max(sg,min(1.,mT/mu));}
  for(int i=0;i<m;i++)r1[i]=sg*mu-s[i]*y[i]-ds[i]*dy[i];for(int j=0;j<n;j++)r2[j]=sg*mu-w[j]*z[j]-dw[j]*dz[j];vector<double> dy2(m);step(r1,r2,dw2,dy2,ds2,dz2);len(dw2,dy2,ds2,dz2,ap,ad);
  if(min(ap,ad)<.1){double a0,b0;for(int i=0;i<m;i++)r1[i]=.3*mu-s[i]*y[i];for(int j=0;j<n;j++)r2[j]=.3*mu-w[j]*z[j];step(r1,r2,dw,dy,ds,dz);len(dw,dy,ds,dz,a0,b0);if(min(a0,b0)>min(ap,ad)){ap=a0;ad=b0;dw2=dw;dy2=dy;ds2=ds;dz2=dz;}}
  ap=min(1.,.98*ap);ad=min(1.,.98*ad);for(int j=0;j<n;j++){w[j]+=ap*dw2[j];z[j]+=ad*dz2[j];}for(int i=0;i<m;i++){s[i]+=ap*ds2[i];y[i]+=ad*dy2[i];}
  T3+=clk()-tq;
  if(info[7]>0)fprintf(stderr,"  %2d p %.6f d %.6f pinf %.1e dinf %.1e mu %.2e step %.3f %.3f\n",it,pobj,dobj,pinf,dinf,mu,ap,ad);}
 TT[0]=T1;TT[1]=T2;TT[2]=T3;T1=T2=T3=0;
 info[0]=pobj;info[1]=dobj;info[2]=pinf;info[3]=dinf;return it;}



extern "C" EX int ipm(int m,int n,const int*ip,const int*ix,const double*av,const double*c,double*w,double*y,double tol,int maxit,int warm,double mu0,double*info){
 SPA=getenv("SPARSE")&&(int)rowpos.size()==m&&n==(int)cols.size();if(!SPA)return ipm0(m,n,ip,ix,av,c,w,y,tol,maxit,warm,mu0,info);
 plan(n);vector<int> inv(n);for(int i=0;i<n;i++)inv[Perm[i]]=i;vector<int> jx(ip[m]);vector<double> a2(ip[m]);par(0,(m+63)/64,[&](int b){vector<pair<int,double>> r;for(int i=64*b;i<min(m,64*b+64);i++){r.clear();for(int e=ip[i];e<ip[i+1];e++)r.push_back({inv[ix[e]],av[e]});sort(r.begin(),r.end());int e=ip[i];for(auto&p:r){jx[e]=p.first;a2[e++]=p.second;}}});
 vector<double> c2(n),w2(n);for(int i=0;i<n;i++){c2[i]=c[Perm[i]];w2[i]=w[Perm[i]];}int it=ipm0(m,n,ip,jx.data(),a2.data(),c2.data(),w2.data(),y,tol,maxit,warm,mu0,info);for(int i=0;i<n;i++)w[Perm[i]]=w2[i];return it;}
#include <cstdlib>
#include <string>
#include <chrono>
#include <sstream>
#include <map>
#include <mutex>
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#undef small
#undef near
#undef far
#endif
static double now(){return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count();}
static const char*env(const char*n,const char*d){const char*v=getenv(n);return v?v:d;}
// the boxes of the check reach a little beyond the board (their wall is a chord under the curve R): OUT is how far places may lie outside
static D OUTW=atof(getenv("OUT")?getenv("OUT"):"0");
// the wall of a range of slopes is a chord under R, so the gap grows with t^2
static D ow(D t){return OUTW*(t>.0079?2.1*t*t:7*t*t);}
// positions in [0,k/2]: "list" or "r" (r per unit) or pieces "list@4|u12@7|u1": every part up to the given position; a list holds offsets modulo 1, u12 is an even spacing
static vector<D> pts(const string&s,D k){vector<D> o;D q=k/2.;stringstream sp(s);string part;D from=0;while(getline(sp,part,'|')){D to=q;size_t at=part.find('@');if(at!=string::npos){to=min(q,atof(part.substr(at+1).c_str()));part=part.substr(0,at);}vector<D> f;if(part[0]=='u'){D r=atof(part.substr(1).c_str());for(int i=0;i<=(int)ceil(q*r)+1;i++)f.push_back(i/r);}else if(part.find(',')==string::npos&&part.find('.')==string::npos){int r=atoi(part.c_str());for(int i=0;i<=(int)floor(q*r+1e-9);i++)f.push_back((D)i/r);}else{vector<D> g;stringstream ss(part);string a;while(getline(ss,a,','))g.push_back(atof(a.c_str()));for(int i=-1;i<=q+1;i++)for(D v:g)f.push_back(i+v);}for(D v:f)if(v>=from-1e-9&&v<=to+1e-9)o.push_back(v);o.push_back(from);from=to;}o.push_back(0);o.push_back(q);sort(o.begin(),o.end());vector<D> r;for(D v:o)if(v>=-1e-12&&v<=q+1e-12&&(r.empty()||v-r.back()>1e-9))r.push_back(fabs(v)<1e-12?0:v);return r;}
struct Row{D x,y,t,dual;int age;};
static vector<pair<int,D>> onerow(D x,D y,D t){D hk=K/2.,rr=(1+t)/(2*sqrt(1+t*t));vector<pair<int,D>> r;walk(min(hk,max(rr-ow(t),x)),min(hk,max(rr-ow(t),y)),min(1.,t),false,[&](int c,D l){r.push_back({c,l});});sort(r.begin(),r.end());size_t q0=0;for(size_t q=0;q<r.size();q++){if(q0&&r[q0-1].first==r[q].first)r[q0-1].second+=r[q].second;else r[q0++]=r[q];}r.resize(q0);return r;}
// least claimed lengths over nearby tiles: a line that the tile only just touches does not count
static vector<pair<int,D>> infrow(D x,D y,D t){D et=min(1e-7,t/4),ex=1e-7;auto r=onerow(x,y,t);for(int c=0;c<8;c++){auto s=onerow(x+(c&1?ex:-ex),y+(c&2?ex:-ex),t+(c&4?et:-et));vector<pair<int,D>> z;size_t p=0;for(auto&q:r){while(p<s.size()&&s[p].first<q.first)p++;if(p<s.size()&&s[p].first==q.first)z.push_back({q.first,min(q.second,s[p].second)});}r.swap(z);}return r;}
static void save(const char*fn,const vector<D>&w,const vector<Row>&P,D val,D mn){string tmp=string(fn)+".tmp";FILE*h=fopen(tmp.c_str(),"w");fprintf(h,"%.17g %d %d %.12f %.12f\n",K,NH,NS,val,mn);for(int i=1;i<=NH;i++)fprintf(h,"%.17g ",HT[i]);fprintf(h,"\n");for(int i=0;i<=NS;i++)fprintf(h,"%.17g ",XB[i]);fprintf(h,"\n%d\n",(int)cols.size());for(size_t i=0;i<cols.size();i++){fprintf(h,"%d %d %.12g",cols[i].h,cols[i].j,w[i]);for(int q=0;q<NF;q++)fprintf(h," %g",cols[i].F[q]*128.);fprintf(h,"\n");}fprintf(h,"%d\n",(int)P.size());for(auto&p:P)fprintf(h,"%.17g %.17g %.17g %.9g\n",p.x,p.y,p.t,p.dual);fclose(h);remove(fn);rename(tmp.c_str(),fn);}
int main(int c,char**a){
#ifdef _WIN32
 SetThreadExecutionState(ES_CONTINUOUS|ES_SYSTEM_REQUIRED|0x40);{REASON_CONTEXT rc;memset(&rc,0,sizeof rc);rc.Version=POWER_REQUEST_CONTEXT_VERSION;rc.Flags=POWER_REQUEST_CONTEXT_SIMPLE_STRING;rc.Reason.SimpleReasonString=(LPWSTR)L"square packing proof";HANDLE h=PowerCreateRequest(&rc);PowerSetRequest(h,PowerRequestSystemRequired);PowerSetRequest(h,PowerRequestExecutionRequired);PROCESS_POWER_THROTTLING_STATE s;memset(&s,0,sizeof s);s.Version=PROCESS_POWER_THROTTLING_CURRENT_VERSION;s.ControlMask=PROCESS_POWER_THROTTLING_EXECUTION_SPEED;s.StateMask=0;SetProcessInformation(GetCurrentProcess(),ProcessPowerThrottling,&s,sizeof s);}
#endif
 D k=atof(a[1]);string gs=a[2];D TL=atof(a[3]);string mode=a[4];const char*fn=a[5];NT=atoi(env("TH","2"));size_t us=gs.find('_');vector<D> hh=pts(gs.substr(1,us-1),k),xx=pts(gs.substr(us+2),k);if(hh[0]<=1e-12)hh.erase(hh.begin());D sc=atof(env("SC","8"));init(k,hh.size(),hh.data(),xx.size()-1,xx.data(),sc);
 char mask[NF];for(int q=0;q<NF;q++)mask[q]=mode=="full"?1:mode=="one"?q%7==3:mode=="r5"?(q%7>0&&q%7<6):mode=="r3"?(q%7>1&&q%7<5):0;bool pr=mode!="zero";
 bool nob=getenv("NOBASE")!=0;if(!nob){vector<int> hj;for(int h=1;h<=NH;h++)for(int j=0;j<NS;j++){hj.push_back(h);hj.push_back(j);}vector<float> F(NH*NS*NF,0.f);addcols(NH*NS,hj.data(),F.data());}int nb=nob?0:NH*NS;
 vector<D> T={1e-6,1e-5,1e-4};for(int i=0;i<4;i++)T.push_back(1e-3*pow(.2/sc/1e-3,i/3.));for(int i=0;i<28;i++)T.push_back(.25/sc+(1-.25/sc)*i/27);
 vector<D> W0;vector<Row> P;if(!getenv("NOINIT"))for(D t:{1e-3,.01,.05,.1,.2,.3,.4,.5,.6,.7,.8,.9,1.}){D R=(1+t)/2/sqrt(1+t*t);for(int i=0;i<=k;i++)for(int j=0;j<=k;j++)P.push_back({R+(k/2.-R)*i/k,R+(k/2.-R)*j/k,t,0,0});}
 for(int f=6;f<c;f++){FILE*h=fopen(a[f],"r");if(!h)continue;D k1;int h1,s1,n;D v1,m1;if(fscanf(h,"%lf %d %d %lf %lf",&k1,&h1,&s1,&v1,&m1)!=5)continue;vector<D> H1(h1+1),X1(s1+1);for(int i=1;i<=h1;i++)if(fscanf(h,"%lf",&H1[i])!=1)return 1;for(int i=0;i<=s1;i++)if(fscanf(h,"%lf",&X1[i])!=1)return 1;if(fscanf(h,"%d",&n)!=1)return 1;vector<int> hj;vector<float> FF;vector<D> ww;for(int i=0;i<n;i++){int q,j;D w,F[NF];if(fscanf(h,"%d %d %lf",&q,&j,&w)!=3)return 1;bool nz=false;for(int e=0;e<NF;e++){if(fscanf(h,"%lf",&F[e])!=1)return 1;if(F[e]!=0)nz=true;}if((!nz&&!nob)||w<atof(env("WW","1e-6")))continue;int b=0;for(int e=1;e<=NH;e++)if(fabs(HT[e]-H1[q])<1e-9)b=e;if(!b)continue;for(int e=0;e<NS;e++)if(XB[e]<X1[j+1]-1e-9&&XB[e+1]>X1[j]+1e-9){hj.push_back(b);hj.push_back(e);ww.push_back(w);for(int g=0;g<NF;g++)FF.push_back(F[g]/128.);}}addcols(hj.size()/2,hj.data(),FF.data());W0.insert(W0.end(),ww.begin(),ww.end());if(fscanf(h,"%d",&n)!=1)return 1;for(int i=0;i<n;i++){Row r;r.age=0;if(fscanf(h,"%lf %lf %lf %lf",&r.x,&r.y,&r.t,&r.dual)!=4)return 1;if(r.dual>atof(env("WR","1e-6")))P.push_back(r);}fclose(h);printf("start from %s: %zu shifted columns, %zu tiles\n",a[f],cols.size()-nb,P.size());}
 if(getenv("EXTRA")){FILE*h=fopen(getenv("EXTRA"),"r");Row r;r.age=0;r.dual=0;D v;while(h&&fscanf(h,"%lf %lf %lf %lf",&r.x,&r.y,&r.t,&v)==4)P.push_back(r);if(h)fclose(h);}
 if(mode=="fix"){ // only raise weights: what is claimed never becomes less, so every repaired place stays repaired
  D TG=atof(env("TARGET","0.9995")),MG=atof(env("MARGIN","2e-6"));int n=cols.size(),J=atoi(env("JN","80"));vector<D> w(W0),cost(n);for(int j=0;j<n;j++)cost[j]=8*(XB[cols[j].j+1]-XB[cols[j].j]);setw(w.data());D v0=0;for(int j=0;j<n;j++)v0+=cost[j]*w[j];vector<array<D,3>> B;FILE*h=fopen(env("BAD","none"),"r");D x,y,t,v;while(h&&fscanf(h,"%lf %lf %lf %lf",&x,&y,&t,&v)==4)B.push_back({x,y,t});if(h)fclose(h);int nb0=B.size();vector<Row> Q;mutex mq;int R0=atoi(env("RND","3"));D t0=now();printf("fix: %d places, mass %.6f\n",nb0,v0);
  for(int rd=0;rd<R0;rd++){int ad=0;D lw=1e9;par(0,(int)B.size(),[&](int i){mt19937_64 g(rd*1000003u+i);auto U=[&]{return (g()>>11)*0x1p-53;};vector<Row> q;D cx=B[i][0],cy=B[i][1],ct=B[i][2],cv=charge(cx,cy,ct);Row self={cx,cy,ct,cv,0};if(cv<TG)q.push_back(self);D bx=cx,by=cy,bt=ct,bv=cv;for(int z=0;z<J;z++){D sc2=pow(10.,-3.*U()),r=min(.04,2*ct+1e-6)*sc2,rt=min(.04,.4*ct)*sc2;bool fromb=z%2;D X=(fromb?bx:cx)+r*(2*U()-1),Y=(fromb?by:cy)+r*(2*U()-1),T1=min(1.,max(1e-7,(fromb?bt:ct)+rt*(2*U()-1))),rr=(1+T1)/(2*sqrt(1+T1*T1));X=min(k/2.,max(rr-ow(T1),X));Y=min(k/2.,max(rr-ow(T1),Y));D c1=charge(X,Y,T1);if(c1<TG)q.push_back({X,Y,T1,c1,0});if(c1<bv){bv=c1;bx=X;by=Y;bt=T1;}}{Row lowr=self;for(D eta:{1e-8,1e-7,1e-6,1e-5,1e-4})for(int c=0;c<26;c++){int e=c<13?c:c+1;D ex=(e%3-1)*eta,ey=(e/3%3-1)*eta,et=(e/9-1)*min(eta,ct/4),T1=min(1.,ct+et),rr=(1+T1)/(2*sqrt(1+T1*T1)),X=min(k/2.,max(rr-ow(T1),cx+ex)),Y=min(k/2.,max(rr-ow(T1),cy+ey)),c1=charge(X,Y,T1);if(c1<TG)q.push_back({X,Y,T1,c1,0});}}sort(q.begin(),q.end(),[](const Row&a,const Row&b){return a.dual<b.dual;});{static const int KQ=atoi(env("KEEP","6"));vector<Row> z;for(auto&r:q){bool dup=false;for(auto&o:z)if(fabs(o.dual-r.dual)<1e-7)dup=true;if(!dup)z.push_back(r);if((int)z.size()>=KQ)break;}q=z;}lock_guard<mutex> l(mq);for(auto&r:q){Q.push_back(r);ad++;lw=min(lw,r.dual);}});
   int m=Q.size();if(!ad)break;if(getenv("ROWSONLY")){printf("  %d tiles below %.6f (lowest %.6f)\n",ad,TG,lw);break;}vector<vector<pair<int,D>>> R(m);
   par(0,m,[&](int i){R[i]=onerow(Q[i].x,Q[i].y,Q[i].t);});
   vector<int> ip(1,0),ix;vector<D> av;vector<int> kp;for(int i=0;i<m;i++){D s0=0;for(auto&p:R[i])s0+=p.second*W0[p.first];D df=TG+MG-s0;if(df<=0)continue;for(auto&p:R[i]){ix.push_back(p.first);av.push_back(p.second/df*1e-3);}ip.push_back(ix.size());kp.push_back(i);}int m2=kp.size();if(!m2)break;
   vector<D> dw(n),yy(m2);D info[8]={0};rowpos.clear();if(m2>n||getenv("SPARSE")){for(int i:kp)rowpos.push_back({Q[i].x,Q[i].y,Q[i].t});}int ni=ipm(m2,n,ip.data(),ix.data(),av.data(),cost.data(),dw.data(),yy.data(),1e-4,100,0,0,info);D ex=0;for(int j=0;j<n;j++){D d=max(0.,dw[j])*1e-3;w[j]=W0[j]+d;ex+=cost[j]*d;}
   D sc1=1;for(int i=0;i<m2;i++){D s0=0;for(int e=ip[i];e<ip[i+1];e++)s0+=av[e]*max(0.,dw[ix[e]]);if(s0>0)sc1=max(sc1,1/s0);}if(sc1>1){ex*=sc1;for(int j=0;j<n;j++)w[j]=W0[j]+(w[j]-W0[j])*sc1;}
   setw(w.data());printf("  round %d: %d tiles below %.6f (lowest %.6f), added mass %.6f -> %.6f, quotient %.6f  (lp %d it, %.1fs)\n",rd,m2,TG,lw,ex,v0+ex,(v0+ex)/TG,ni,now()-t0);fflush(stdout);}
  D val=0;for(int j=0;j<n;j++)val+=cost[j]*w[j];for(auto&r:Q)r.dual=9;vector<Row> PS=P;PS.insert(PS.end(),Q.begin(),Q.end());save(fn,w,PS,val,1.);printf("END fix mass %.6f target %.6f quotient %.6f\n",val,TG,val/TG);return 0;}
 int CUT=atoi(env("CUT","700")),NEWC=atoi(env("NEW","2000")),ST=atoi(env("ST","6")),MAXC=atoi(env("MAXC","6000")),AGE=atoi(env("AGE","4"));D tol=atof(env("TOL","1e-4")),PT=atof(env("PT","5e-4"));int PE=atoi(env("PE","1"));D THR=atof(env("THR","1e-5"));D KW=atof(env("KW","1e-6")),KR=atof(env("KR","1e-3")),RS=atof(env("RS","1e-3")),RY=atof(env("RY","1e-6"));D best=1e9;D t0=now();int AV=atoi(env("AVG","0"));vector<vector<D>> hist;vector<D> buf(4*20000);
 for(int it=1;now()-t0<TL;it++){int m=P.size(),n=cols.size();D ts=now();vector<vector<pair<int,D>>> R(m);par(0,(m+31)/32,[&](int b){for(int i=b*32;i<min(m,b*32+32);i++)R[i]=onerow(P[i].x,P[i].y,P[i].t);});
  vector<int> ip(m+1,0);for(int i=0;i<m;i++)ip[i+1]=ip[i]+R[i].size();vector<int> ix(ip[m]);vector<D> av(ip[m]);for(int i=0;i<m;i++){int e=ip[i];for(auto&p:R[i]){ix[e]=p.first;av[e++]=p.second;}}R.clear();
  vector<D> cost(n),w(n),y(m);for(int j=0;j<n;j++)cost[j]=8*(XB[cols[j].j+1]-XB[cols[j].j]);D info[8]={0};info[7]=atof(env("V","0"));rowpos.resize(m);for(int i=0;i<m;i++)rowpos[i]={P[i].x,P[i].y,P[i].t};static vector<D> wkeep;bool wm=atof(env("WARM","0"))>0&&it>1;if(wm){for(int j=0;j<n;j++)w[j]=j<(int)wkeep.size()?wkeep[j]:1e-5;for(int i=0;i<m;i++)y[i]=P[i].dual;}int ni=ipm(m,n,ip.data(),ix.data(),av.data(),cost.data(),w.data(),y.data(),tol,80,wm,atof(env("WARM","0")),info);wkeep=w;D tl=now()-ts;D val=0;for(int j=0;j<n;j++)val+=cost[j]*w[j];for(int i=0;i<m;i++)P[i].dual=y[i];
  D valw=val;if(AV&&!pr){if(!hist.empty()&&hist[0].size()!=w.size())hist.clear();hist.push_back(w);if((int)hist.size()>AV)hist.erase(hist.begin());}
  setw(w.data());{int N=atoi(env("NTT","28"));if(getenv("JIT")){static mt19937_64 gj(12345);auto U=[&]{return (gj()>>11)*0x1p-53;};T={1e-6,1e-5,1e-4};int S=max(8,N/4);for(int i=0;i<S;i++)T.push_back(1e-6*pow(.25/sc/1e-6,(i+U())/S));for(int i=0;i<N;i++)T.push_back(.25/sc+(1-.25/sc)*(i+U())/N);sort(T.begin(),T.end());}}
  ts=now();vector<D> tgp;{D ymx=atof(env("NEAR","1e-3"));for(int i=0;i<m;i++)if(y[i]>ymx){tgp.push_back(P[i].x);tgp.push_back(P[i].y);tgp.push_back(P[i].t);}}TGN=tgp.size()/3;TGP=tgp.data();int nn=scan(T.size(),T.data(),CUT,1-THR,buf.data(),it*7+1,atoi(env("DENS","3")));D mn=nn?buf[3]:1;if(AV&&!pr){vector<D> keepb(buf.begin(),buf.begin()+4*nn);vector<D> wa(n,0.);for(auto&q:hist)for(int j=0;j<n;j++)wa[j]+=q[j]/hist.size();val=0;for(int j=0;j<n;j++)val+=cost[j]*wa[j];setw(wa.data());int n2=scan(T.size(),T.data(),CUT,1-THR,buf.data(),it*7+3,atoi(env("DENS","3")));D m2=n2?buf[3]:1;printf("  this LP: %.4f lowest %.5f (%d); mean of %d: %.4f lowest %.5f (%d) -> %.4f\n",valw,mn,nn,(int)hist.size(),val,m2,n2,val/m2);mn=m2;w=wa;if((nn+n2)*4>(int)buf.size())buf.resize(4*(nn+n2+100));for(int i=0;i<4*nn;i++)buf[4*n2+i]=keepb[i];nn+=n2;}D tsn=now()-ts;ts=now();int nc=0;vector<int> hj(2*NH*NS+2);vector<float> Fo((size_t)NF*(NH*NS+1));vector<D> vo(NH*NS+1);if(pr&&it%PE==0){vector<D> PP(3*m);for(int i=0;i<m;i++){PP[3*i]=P[i].x;PP[3*i+1]=P[i].y;PP[3*i+2]=P[i].t;}vector<D> y2(y);{static const D YC=atof(env("YCUT","0"));if(YC>0){vector<D> q(y);sort(q.begin(),q.end());D tot=0,c0=0;for(D v:q)tot+=v;for(D v:q){c0+=v;if(c0>YC*tot)break;YMIN=v;}D us=0;for(D v:y)if(v>YMIN)us+=v;for(D&v:y2)v*=tot/us;YMIN*=tot/us;}}nc=price(m,PP.data(),y2.data(),8*(1+PT),NEWC,hj.data(),Fo.data(),vo.data(),it*3+1,ST,1./128,mask);}D tp=now()-ts;
  {vector<Row> PS=P;for(int i=0;i<nn;i++)PS.push_back({buf[4*i],buf[4*i+1],buf[4*i+2],9,0});save(fn,w,PS,val,mn);if(val/mn<best){best=val/mn;save((string(fn)+".best").c_str(),w,PS,val,mn);}}
  int us=0;for(int j=nb;j<n;j++)us+=w[j]>1e-5;printf("it %d rows %d cols %d (used shifts %d) LP %.4f..%.4f D %.4f | lowest %.4f -> D %.4f best %.4f | new rows %d cols %d top %.3f | lp %d it %.1fs (%.0f+%.0f+%.0f) scan %.1fs price %.1fs  %.0fs\n",it,m,n,us,info[1],val,k*k-val,mn,k*k-val/mn,k*k-best,nn,nc,nc?vo[0]/8:0.,ni,tl,TT[0],TT[1],TT[2],tsn,tp,now()-t0);fflush(stdout);
  if(!nn&&!nc&&(!pr||it%PE==0))break;
  vector<D> act(m,0);for(int i=0;i<m;i++)for(int e=ip[i];e<ip[i+1];e++)act[i]+=av[e]*w[ix[e]];
  if((int)cols.size()-nb>MAXC){vector<D> rc(cost);for(int i=0;i<m;i++)for(int e=ip[i];e<ip[i+1];e++)rc[ix[e]]-=av[e]*y[i];vector<int> kp;for(int j=0;j<n;j++)if((j<nb&&!getenv("DROPB"))||w[j]>KW||rc[j]<KR*cost[j])kp.push_back(j);if((int)kp.size()<n){keep(kp.size(),kp.data());vector<D> w2;for(int j:kp)w2.push_back(w[j]);w.swap(w2);wkeep=w;}}
  vector<Row> Q;for(int i=0;i<m;i++){if(act[i]-1>RS&&y[i]<RY)P[i].age++;else P[i].age=0;if(P[i].age<AGE)Q.push_back(P[i]);}P=Q;for(int i=0;i<nn;i++)P.push_back({buf[4*i],buf[4*i+1],buf[4*i+2],0,0});if(nc)addcols(nc,hj.data(),Fo.data());if(getenv("NEXT")){w.resize(cols.size(),2e-3);vector<Row> PS=P;for(int i=(int)PS.size()-nn;i<(int)PS.size();i++)if(i>=0)PS[i].dual=9;save((string(fn)+".next").c_str(),w,PS,val,1.);}}
 printf("END best D %.5f\n",k*k-best);}
