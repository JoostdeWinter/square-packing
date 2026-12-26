// Step 1. Search for layouts with two mirrored bands of tilted squares.
// Each band is a stack of rows that may slide. Dynamic programming chooses the row lengths together with the
// straight squares on both sides, a local search fills the rest with straight squares, and the overlaps are then reduced.
// Build: g++ -O3 -march=native -ffast-math -std=c++17 -o layouts layouts.cpp
// Run:   EPS=.02 SOFT=4 ./layouts SIDE COUNT SECONDS SEED ANGLE_MIN ANGLE_MAX OUTPUT_PREFIX 2
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <deque>
#include <string>
#include <random>
#include <chrono>
#include <algorithm>
#include <numeric>
#include <map>
#include <set>
#include <array>
using namespace std;typedef double D;const D q=sqrt(.5);mt19937_64 g;static inline D U(){return (g()>>11)*0x1p-53;}static D Nn(){return sqrt(-2*log(U()+1e-300))*cos(2*M_PI*U());}
D L;int b,r;struct S0{D x,y;};vector<S0> S;vector<vector<int>> A;struct Sg{D v,s;int m;};D TH,CT,SN,HH,EPS=.03;void setT(D t){TH=t;CT=cos(t);SN=sin(t);HH=(CT+SN)/2;}typedef vector<Sg> St;
namespace sf{D L;int n;typedef mt19937_64 R;
struct EG{vector<pair<int,int>> pr;void nb(const vector<D>&x,const vector<char>&m,D cut=1.75){pr.clear();static vector<vector<int>> g;int G=(int)(L/1.8)+3;g.assign(G*G,{});auto ci=[&](D v){int c=(int)((v+1)/1.8);return max(0,min(G-1,c));};for(int i=0;i<n;i++)g[ci(x[3*i])*G+ci(x[3*i+1])].push_back(i);for(int i=0;i<n;i++){int a=ci(x[3*i]),b=ci(x[3*i+1]);for(int p=max(0,a-1);p<=min(G-1,a+1);p++)for(int q=max(0,b-1);q<=min(G-1,b+1);q++)for(int j:g[p*G+q])if(j>i&&(m[i]||m[j])){D dx=x[3*i]-x[3*j],dy=x[3*i+1]-x[3*j+1];if(dx*dx+dy*dy<cut*cut)pr.push_back({i,j});}}}
 D f(const vector<D>&x,const vector<char>&m,vector<D>&g,D*mx=0,vector<D>*per=0){fill(g.begin(),g.end(),0);if(per)per->assign(n,0);static vector<D> C,S;C.resize(n);S.resize(n);for(int i=0;i<n;i++){C[i]=cos(x[3*i+2]);S[i]=sin(x[3*i+2]);}D E=0,M=0;
  for(auto&q:pr){int i=q.first,j=q.second;D dx=x[3*j]-x[3*i],dy=x[3*j+1]-x[3*i+1];if(dx*dx+dy*dy>=2)continue;D cd=C[i]*C[j]+S[i]*S[j],sd=S[j]*C[i]-C[j]*S[i];D r=.5+(fabs(cd)+fabs(sd))/2;D dr=((cd>0?-1:1)*sd+(sd>0?1:-1)*cd)/2;
   D b=1e9;int bk=0;D v[4]={dx*C[i]+dy*S[i],-dx*S[i]+dy*C[i],dx*C[j]+dy*S[j],-dx*S[j]+dy*C[j]};for(int k=0;k<4;k++){D p=r-fabs(v[k]);if(p<b){b=p;bk=k;if(b<=0)break;}}if(b<=0)continue;E+=b*b;if(b>M)M=b;if(per){(*per)[i]+=b*b;(*per)[j]+=b*b;}
   int o=bk<2?i:j;D ax=bk%2?-S[o]:C[o],ay=bk%2?C[o]:S[o],sg=v[bk]>0?1:-1,h=2*b;g[3*j]-=h*sg*ax;g[3*j+1]-=h*sg*ay;g[3*i]+=h*sg*ax;g[3*i+1]+=h*sg*ay;D dv=bk%2?-v[bk-1]:v[bk+1];g[3*o+2]-=h*sg*dv;g[3*j+2]+=h*dr;g[3*i+2]-=h*dr;}
  for(int i=0;i<n;i++)if(m[i]){D h=(fabs(C[i])+fabs(S[i]))/2,dh=((C[i]>0?-1:1)*S[i]+(S[i]>0?1:-1)*C[i])/2;for(int k=0;k<2;k++){D p=h-x[3*i+k];if(p>0){E+=p*p;M=max(M,p);g[3*i+k]-=2*p;g[3*i+2]+=2*p*dh;if(per)(*per)[i]+=p*p;}p=x[3*i+k]+h-L;if(p>0){E+=p*p;M=max(M,p);g[3*i+k]+=2*p;g[3*i+2]+=2*p*dh;if(per)(*per)[i]+=p*p;}}}
  for(int i=0;i<n;i++)if(!m[i])g[3*i]=g[3*i+1]=g[3*i+2]=0;if(mx)*mx=M;return E;}};
D dot(const vector<D>&a,const vector<D>&b){D s=0;for(size_t i=0;i<a.size();i++)s+=a[i]*b[i];return s;}
D mini(vector<D>&x,const vector<char>&m,int its,D stop=1e-22){EG e;e.nb(x,m);int N=x.size();vector<D> g(N),gn(N),d(N),xn(N);D E=e.f(x,m,g);std::deque<vector<D>> s,y;std::deque<D> rho;D E0=E;for(int it=0;it<its;it++){if(E<stop)break;if(it%15==14){e.nb(x,m);}d=g;vector<D> al(s.size());for(int k=s.size()-1;k>=0;k--){al[k]=rho[k]*dot(s[k],d);for(int i=0;i<N;i++)d[i]-=al[k]*y[k][i];}D ga=s.empty()?.3:dot(s.back(),y.back())/dot(y.back(),y.back());for(auto&v:d)v*=ga;for(size_t k=0;k<s.size();k++){D b=rho[k]*dot(y[k],d);for(int i=0;i<N;i++)d[i]+=(al[k]-b)*s[k][i];}
   D gd=dot(g,d);if(gd<=0){d=g;for(auto&v:d)v*=.3;gd=dot(g,d);s.clear();y.clear();rho.clear();}D mxs=0;for(D v:d)mxs=max(mxs,fabs(v));D t=mxs>.15?.15/mxs:1;bool ok=false;D En;for(int l=0;l<12;l++){for(int i=0;i<N;i++)xn[i]=x[i]-t*d[i];En=e.f(xn,m,gn);if(En<=E-1e-4*t*gd){ok=true;break;}t*=.4;}
   if(!ok){if(s.empty())break;s.clear();y.clear();rho.clear();continue;}vector<D> a(N),b(N);for(int i=0;i<N;i++){a[i]=xn[i]-x[i];b[i]=gn[i]-g[i];}D ab=dot(a,b);if(ab>1e-18){s.push_back(a);y.push_back(b);rho.push_back(1/ab);if(s.size()>9){s.pop_front();y.pop_front();rho.pop_front();}}x=xn;g=gn;E=En;if(it%60==59){if(E>E0*.97)break;E0=E;}}
 EG z;z.nb(x,m);return z.f(x,m,g);}
static void place(vector<D>&x,int i,int tries,D cx,D cy,D rr){D be=1e9,bx=0,by=0,bt=0;for(int z=0;z<tries;z++){D a,b;int k=0;do{a=.5+U()*(L-1);b=.5+U()*(L-1);}while(hypot(a-cx,b-cy)>rr&&++k<400);D t=U()<.4?0:U()<.5?M_PI/4:U()*M_PI/2,e=0,h=(fabs(cos(t))+fabs(sin(t)))/2;for(D p:{h-a,h-b,a+h-L,b+h-L})if(p>0)e+=p*p;for(int j=0;j<(int)x.size()/3&&e<be;j++)if(j!=i){D dx=x[3*j]-a,dy=x[3*j+1]-b;if(dx*dx+dy*dy>=2)continue;D u=x[3*j+2],r=.5+(fabs(cos(u-t))+fabs(sin(u-t)))/2,p=min(min(r-fabs(dx*cos(t)+dy*sin(t)),r-fabs(-dx*sin(t)+dy*cos(t))),min(r-fabs(dx*cos(u)+dy*sin(u)),r-fabs(-dx*sin(u)+dy*cos(u))));if(p>0)e+=p*p;}if(e<be){be=e;bx=a;by=b;bt=t;}}x[3*i]=bx;x[3*i+1]=by;x[3*i+2]=bt;}
}
template<class F> D soft(vector<D>&X,int target,D LL,D secs,F el,D T){using namespace sf;sf::L=LL;D sc=LL/::L;for(size_t i=0;i<X.size();i+=3){X[i]*=sc;X[i+1]*=sc;}while((int)X.size()/3<target){X.resize(X.size()+3,-99);place(X,(int)X.size()/3-1,4000,LL/2,LL/2,99);}sf::n=target;int n=target;vector<char> mob(n,1);D t1=el();vector<D> cur=X,best;D Ec=mini(cur,mob,500),Eb=Ec;best=cur;vector<D> g0(3*n),per;EG e;long ct=0;D lim=secs;
 while(el()-t1<lim&&el()<T&&Eb>1e-20){vector<D> x=cur;vector<char> m(n,0);D cx=0,cy=0;int mv=g()%10;bool row=false;e.nb(x,mob);e.f(x,mob,g0,0,&per);D sm=0;for(D v:per)sm+=v;auto pick=[&]{if(g()%4==0)return (int)(g()%n);D u=U()*sm;for(int i=0;i<n;i++){u-=per[i];if(u<=0)return i;}return n-1;};int b=pick();
  if(mv<4){row=true;D t=x[3*b+2]+(g()&1?M_PI/2:0),c=cos(t),sn=sin(t),lo=-U()*18,hi=U()*18;if(g()%3==0)lo=-99;if(g()%3==0)hi=99;D de=(U()*2-1)*(g()&1?.75:.3);int w=g()%4==0?1+g()%3:0;for(int i=0;i<n;i++){D dx=x[3*i]-x[3*b],dy=x[3*i+1]-x[3*b+1],a=dx*c+dy*sn,p=-dx*sn+dy*c;if(fabs(sin(2*(x[3*i+2]-x[3*b+2])))<.12&&p>-.5&&p<.5+w&&a>=lo&&a<=hi){x[3*i]+=de*c;x[3*i+1]+=de*sn;}}if(g()%3==0){int z=0;for(int i=0;i<n;i++)if(per[i]>per[z])z=i;place(x,z,1200,LL/2,LL/2,99);}}
  else if(mv<7){D ox=x[3*b],oy=x[3*b+1];place(x,b,80+g()%800,LL/2,LL/2,99);for(int i=0;i<n;i++)if(hypot(x[3*i]-ox,x[3*i+1]-oy)<2.6)m[i]=1;cx=x[3*b];cy=x[3*b+1];}
  else{cx=x[3*b];cy=x[3*b+1];D r=.8+U()*1.7;if(g()&1){vector<int> id;for(int i=0;i<n;i++)if(hypot(x[3*i]-cx,x[3*i+1]-cy)<r)id.push_back(i);for(int i:id)x[3*i]=x[3*i+1]=-60;shuffle(id.begin(),id.end(),g);for(int i:id)place(x,i,70,cx,cy,r+.4);}else{D sg=.05+U()*.4;bool an=g()&1;for(int i=0;i<n;i++)if(hypot(x[3*i]-cx,x[3*i+1]-cy)<r){x[3*i]+=sg*Nn();x[3*i+1]+=sg*Nn();x[3*i+2]=an?U()*M_PI/2:x[3*i+2]+sg*Nn();}}}
  D E1;if(!row){for(int i=0;i<n;i++)if(hypot(x[3*i]-cx,x[3*i+1]-cy)<4.2)m[i]=1;E1=mini(x,m,120);if(E1<Ec*2.5+2e-3)E1=mini(x,mob,350);}else E1=mini(x,mob,350);ct++;if(E1<Ec*1.0001||U()<exp(-(E1-Ec)/(.12*Ec+1e-9))){cur=x;Ec=E1;}if(E1<Eb-1e-15){if(E1<Eb*.7&&Eb<3e-3)lim+=secs*.5;Eb=E1;best=x;}if(ct%60==0&&Ec>Eb*3){cur=best;Ec=Eb;}}
 if(Eb<1e-4)for(int k=0;k<4;k++)Eb=min(Eb,mini(best,mob,3000));X=best;return Eb;}

struct Ext{int j;D u;};struct Sq{D x,y;vector<Ext> e;};
int R;D V0;vector<D> vA,vB;
// extents of a unit straight square in each row strip; right=true: max u, else min u
static void ext(Sq&q,bool right,D e,D cc=1,D ss=0){q.e.clear();D cu[4],cv[4];const D X[4]={-.5,.5,.5,-.5},Y[4]={-.5,-.5,.5,.5};D lo=1e9,hi=-1e9;for(int k=0;k<4;k++){D x=q.x+X[k]*cc-Y[k]*ss,y=q.y+X[k]*ss+Y[k]*cc;cu[k]=x*CT+y*SN;cv[k]=y*CT-x*SN;lo=min(lo,cv[k]);hi=max(hi,cv[k]);}
 int j0=max(0,(int)floor(lo-V0)),j1=min(R-1,(int)floor(hi-V0));for(int j=j0;j<=j1;j++){D a=V0+j+e,b=V0+j+1-e;if(hi<=a||lo>=b)continue;D m=right?-1e9:1e9;auto up=[&](D u){m=right?max(m,u):min(m,u);};for(int k=0;k<4;k++){if(cv[k]>=a&&cv[k]<=b)up(cu[k]);int l=(k+1)&3;for(D z:{a,b})if((cv[k]-z)*(cv[l]-z)<0)up(cu[k]+(cu[l]-cu[k])*(z-cv[k])/(cv[l]-cv[k]));}q.e.push_back({j,m});}}
int MM=14;
// one half step. side: +1 optimise left squares with right ends b fixed; -1 the mirror. fixedEnd[j]; returns best value (rows+squares of this side)
static double half(const vector<Sq>&Q,const vector<char>&dis,const vector<D>&fe,int side,vector<int>&m,vector<char>&keep,D noise){int M=MM+1;static vector<float> cnt,dp,nz;static vector<signed char> bt;cnt.assign((size_t)(R+2)*M*M*M,0);int n=Q.size();
 auto lim=[&](int j){D wl=side>0?vA[j]:vB[j];D len=side>0?fe[j]-wl:wl-fe[j];return max(0,min(MM,(int)floor(len+EPS)));};
 static vector<array<int,4>> th;th.assign(n,{0,0,0,0});for(int c=0;c<n;c++){if(dis[c])continue;const Sq&q=Q[c];if(q.e.empty())continue;int j0=q.e[0].j;int t[3]={MM,MM,MM};bool ok=true;for(auto&e:q.e){D len=side>0?fe[e.j]-e.u:e.u-fe[e.j];int v=(int)floor(len+EPS);v=max(0,min(MM,v));if(e.j-j0>2){ok=false;break;}t[e.j-j0]=v;}if(!ok)continue;th[c]={j0+1,t[0],t[1],t[2]};cnt[(((size_t)j0*M+t[0])*M+t[1])*M+t[2]]+=1;}
 // suffix sums: value(m0,m1,m2)=# with t0>=m0,t1>=m1,t2>=m2
 for(int j=0;j<R;j++){float*C=&cnt[(size_t)j*M*M*M];for(int a=0;a<M;a++)for(int b=0;b<M;b++)for(int c=M-2;c>=0;c--)C[(a*M+b)*M+c]+=C[(a*M+b)*M+c+1];for(int a=0;a<M;a++)for(int b=M-2;b>=0;b--)for(int c=0;c<M;c++)C[(a*M+b)*M+c]+=C[(a*M+b+1)*M+c];for(int a=M-2;a>=0;a--)for(int b=0;b<M;b++)for(int c=0;c<M;c++)C[(a*M+b)*M+c]+=C[((a+1)*M+b)*M+c];}
 vector<int> lm(R+2,0);for(int j=0;j<R;j++)lm[j]=lim(j);nz.assign((R+2)*M,0);for(int j=0;j<R;j++)for(int k=0;k<M;k++)nz[j*M+k]=k+noise*U();
 dp.assign((size_t)(R+1)*M*M,-1e9);bt.assign((size_t)(R+1)*M*M,0);// dp[j][m_j][m_{j+1}]
 for(int a=0;a<=lm[0];a++)for(int b=0;b<=lm[1];b++)dp[a*M+b]=nz[a]+nz[M+b];
 for(int j=0;j<R;j++){const float*C=&cnt[(size_t)j*M*M*M];float*P=&dp[(size_t)j*M*M],*N=&dp[(size_t)(j+1)*M*M];signed char*Z=&bt[(size_t)(j+1)*M*M];int l2=j+2<R?lm[j+2]:0;for(int a=0;a<=lm[j];a++)for(int b=0;b<=(j+1<R?lm[j+1]:0);b++){float p=P[a*M+b];if(p<-1e8)continue;for(int c=0;c<=l2;c++){float v=p+C[(a*M+b)*M+c]+(j+2<R?nz[(j+2)*M+c]:0);if(v>N[b*M+c]){N[b*M+c]=v;Z[b*M+c]=a;}}}}
 float bv=dp[(size_t)R*M*M];m.assign(R+2,0);int b=0,c=0;for(int j=R;j>0;j--){int a=bt[(size_t)j*M*M+b*M+c];m[j-1]=a;c=b;b=a;}
 keep.assign(n,0);for(int q=0;q<n;q++)if(!dis[q]&&th[q][0]){int j=th[q][0]-1;if(m[j]<=th[q][1]&&m[j+1]<=th[q][2]&&m[j+2]<=th[q][3])keep[q]=1;}
 return bv;}

typedef array<D,3> T3;
static inline D dep(D x1,D y1,D t1,D x2,D y2,D t2){D dx=x2-x1,dy=y2-y1;D r=.5+(fabs(cos(t1-t2))+fabs(sin(t1-t2)))/2;D c1=cos(t1),s1=sin(t1),c2=cos(t2),s2=sin(t2);return min(min(r-fabs(dx*c1+dy*s1),r-fabs(-dx*s1+dy*c1)),min(r-fabs(dx*c2+dy*s2),r-fabs(-dx*s2+dy*c2)));}
int mis(const vector<T3>&t,vector<char>&in,int its){int n=S.size();int G=(int)L+3;static vector<vector<int>> gr;gr.assign(G*G,{});for(int i=0;i<(int)t.size();i++)gr[max(0,min(G-1,(int)t[i][0]))*G+max(0,min(G-1,(int)t[i][1]))].push_back(i);static vector<char> ok;ok.assign(n,1);for(int i=0;i<n;i++){int x=S[i].x,y=S[i].y;for(int p=max(0,x-2);p<=min(G-1,x+2)&&ok[i];p++)for(int q=max(0,y-2);q<=min(G-1,y+2)&&ok[i];q++)for(int k:gr[p*G+q]){D dx=S[i].x-t[k][0],dy=S[i].y-t[k][1];if(dx*dx+dy*dy<2&&dep(S[i].x,S[i].y,0,t[k][0],t[k][1],t[k][2])>EPS){ok[i]=0;break;}}}
 static vector<int> cf,bl,pos,tb;cf.assign(n,0);bl.assign(n,-1);pos.assign(n,0);tb.assign(n,0);vector<int> B[2];auto rem=[&](int v){int c=bl[v];if(c<0)return;int p=pos[v],w=B[c].back();B[c][p]=w;pos[w]=p;B[c].pop_back();bl[v]=-1;};auto put=[&](int v){rem(v);if(!ok[v]||in[v]||cf[v]>1)return;bl[v]=cf[v];pos[v]=B[cf[v]].size();B[cf[v]].push_back(v);};
 int sz=0;in.assign(n,0);for(int i=0;i<n;i++)put(i);int best=sz;static vector<char> bi;bi=in;bool dirty=false;
 for(int it=1;it<=its;it++){int v=-1;if(B[0].size())v=B[0][g()%B[0].size()];else if(B[1].size()){v=B[1][g()%B[1].size()];if(tb[v]>it)continue;}else break;for(int u:A[v])if(in[u]){in[u]=0;sz--;tb[u]=it+5+g()%8;for(int w:A[u]){cf[w]--;put(w);}put(u);}rem(v);in[v]=1;sz++;for(int w:A[v]){cf[w]++;put(w);}dirty=true;if(sz>=best){if(sz>best||it%64==0||it==its){best=sz;bi=in;dirty=false;}}}
 if(dirty)in=bi;return best;}
struct Par{D th=0,v0=0,ys0=0,ys1=0,ph=0,px=0,py=0,off=0;int dg=0,tr=0;};
int K;
static vector<T3> flip(const vector<T3>&a){vector<T3> b;for(auto&t:a)b.push_back({t[1],t[0],M_PI/2-t[2]});return b;}
// optimise one band given obstacles (in band frame, not transposed); returns rows+straight count
int opt(const Par&E,const vector<T3>&obs,vector<T3>&out,D cut){static vector<Sq> Q[2];static vector<char> kp[2],dis[2],hit[2];static vector<int> m[2];setT(E.th);D v00=E.v0-floor(E.v0);V0=-L*SN-1+v00;R=(int)ceil(L*(CT+SN)+2)+1;out.clear();
 D ph=E.ph,px=E.px,py=E.py,nx=sin(ph),ny=-cos(ph);D nu=nx*CT+ny*SN,nv=-nx*SN+ny*CT,p0=px*nx+py*ny;if(nu<.05)return 0;
 vA.assign(R,1e9);vB.assign(R,-1e9);vector<D> ce(R);for(int j=0;j<R;j++){D lo=-1e9,hi=1e9;for(D v:{V0+j+EPS,V0+j+1-EPS}){auto cl=[&](D c,D d){D a=(-EPS-d)/c,b=(L+EPS-d)/c;if(a>b)swap(a,b);lo=max(lo,a);hi=min(hi,b);};cl(CT,-v*SN);cl(SN,v*CT);}vA[j]=lo;vB[j]=hi;D v=V0+j+.5;ce[j]=(p0-v*nv)/nu;if(cut>0&&ce[j]*SN+v*CT<cut)vB[j]=lo;}
 for(auto&o:obs){Sq q{o[0],o[1],{}};D cc=cos(o[2]),ss=sin(o[2]);ext(q,true,EPS,cc,ss);auto hi=q.e;ext(q,false,EPS,cc,ss);for(size_t k=0;k<q.e.size();k++){int j=q.e[k].j;D a=q.e[k].u,b=hi[k].u;if((a+b)/2<ce[j])vA[j]=max(vA[j],b);else vB[j]=min(vB[j],a);}}
 for(int j=0;j<R;j++)if(vB[j]<vA[j])vB[j]=vA[j];
 int G=K+4;static vector<vector<int>> og;og.assign(G*G,{});for(int i=0;i<(int)obs.size();i++)og[max(0,min(G-1,(int)obs[i][0]))*G+max(0,min(G-1,(int)obs[i][1]))].push_back(i);
 D ys[2]={E.dg?-1:E.ys0,E.dg?L+1:E.ys1};for(int s=0;s<2;s++){Q[s].clear();for(int i=0;i<K;i++)for(int j=0;j<K;j++){D x=s?L-.5-i:.5+i;D yb=.5+j,yt=L-.5-j;if(yb+.5<=ys[s]+1e-9||ys[s]>L)Q[s].push_back({x,yb,{}});if(ys[s]<=L&&yt-.5>=ys[s]-1e-9)Q[s].push_back({x,yt,{}});}hit[s].assign(Q[s].size(),0);for(size_t k=0;k<Q[s].size();k++){Sq&q=Q[s][k];ext(q,s==0,EPS);if(obs.empty())continue;int x=q.x,y=q.y;for(int p=max(0,x-2);p<=min(G-1,x+2)&&!hit[s][k];p++)for(int r=max(0,y-2);r<=min(G-1,y+2)&&!hit[s][k];r++)for(int o:og[p*G+r]){D dx=q.x-obs[o][0],dy=q.y-obs[o][1];if(dx*dx+dy*dy<2&&dep(q.x,q.y,0,obs[o][0],obs[o][1],obs[o][2])>EPS){hit[s][k]=1;break;}}}}
 vector<D> fe(R);for(int j=0;j<R;j++)fe[j]=min(vB[j],max(vA[j],ce[j]+E.off/nu));
 kp[0].assign(Q[0].size(),0);kp[1].assign(Q[1].size(),0);for(size_t q=0;q<Q[1].size();q++){kp[1][q]=!hit[1][q];for(auto&e:Q[1][q].e)if(e.u<fe[e.j]-EPS)kp[1][q]=0;}
 int best=0,nof=0;vector<int> bm;vector<D> bs(R);
 for(int it=0;it<14&&nof<3;it++){int s=it&1,o=1-s;dis[s]=hit[s];{static vector<vector<int>> G2;G2.assign(G*G,{});for(size_t q=0;q<Q[o].size();q++)if(kp[o][q])G2[(int)(Q[o][q].x)*G+(int)(Q[o][q].y)].push_back(q);for(size_t q=0;q<Q[s].size();q++){int x=Q[s][q].x,y=Q[s][q].y;for(int p=max(0,x-1);p<=x+1&&!dis[s][q];p++)for(int r=max(0,y-1);r<=y+1&&!dis[s][q];r++)for(int w:G2[p*G+r])if(fabs(Q[o][w].x-Q[s][q].x)<.99&&fabs(Q[o][w].y-Q[s][q].y)<.99){dis[s][q]=1;break;}}}
  half(Q[s],dis[s],fe,s==0?1:-1,m[s],kp[s],.02);int tot=0;for(int j=0;j<R;j++)tot+=m[s][j];for(char k:kp[0])tot+=k;for(char k:kp[1])tot+=k;
  vector<D> ct(R);for(int j=0;j<R;j++)ct[j]=s==0?vA[j]:vB[j];for(size_t q=0;q<Q[s].size();q++)if(kp[s][q])for(auto&e:Q[s][q].e)if(m[s][e.j]>0)ct[e.j]=s==0?max(ct[e.j],e.u):min(ct[e.j],e.u);
  if(tot>best){best=tot;nof=0;bm=m[s];for(int j=0;j<R;j++)bs[j]=s==0?(ct[j]+fe[j]-bm[j])/2:(ct[j]-bm[j]+fe[j])/2;}else nof++;
  static vector<D> fl,fr;fl=vA;fr=vB;for(int w=0;w<2;w++)for(size_t q=0;q<Q[w].size();q++)if(kp[w][q])for(auto&e:Q[w][q].e){if(w==0)fl[e.j]=max(fl[e.j],e.u);else fr[e.j]=min(fr[e.j],e.u);}
  for(int j=0;j<R;j++)if(m[s][j]==0)ct[j]=min(vB[j],max(vA[j],s==0?min(fl[j],fr[j]):max(fl[j],fr[j])));
  fe=ct;}
 for(int j=0;j<R;j++)for(int i=0;i<bm[j];i++){D uu=bs[j]+i+.5,vv=V0+j+.5;out.push_back({uu*CT-vv*SN,uu*SN+vv*CT,TH});}
 return best;}
int main(int c,char**a){L=atof(a[1]);int target=atoi(a[2]);D T=atof(a[3]);long sd=atol(a[4]);g.seed(sd*104729+7);D A0=atof(a[5])*M_PI/180,A1=atof(a[6])*M_PI/180;string out=a[7];int NB=c>8?atoi(a[8]):2;auto ev=[](const char*k,D d){return getenv(k)?atof(getenv(k)):d;};D E0=ev("EPS",.02);D SOFT=ev("SOFT",3);int GAP=ev("GAP",0);MM=ev("MM",12);
 K=floor(L);set<pair<long long,long long>> z;for(int e=0;e<4;e++)for(int i=0;i<K;i++)for(int j=0;j<K;j++){D x=e&1?L-.5-i:.5+i,y=e&2?L-.5-j:.5+j;if(z.insert({llround(x*1e7),llround(y*1e7)}).second)S.push_back({x,y});}int n=S.size();A.resize(n);for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j&&fabs(S[i].x-S[j].x)<1-.01&&fabs(S[i].y-S[j].y)<1-.01)A[i].push_back(j);
 auto t0=chrono::steady_clock::now();auto el=[&]{return chrono::duration<D>(chrono::steady_clock::now()-t0).count();};map<int,int> H;int starts=0,GB=0,softn=0,mi=0;D Emin=1e9;
 auto wr=[&](string fn,vector<D>&X){FILE*h=fopen(fn.c_str(),"w");for(size_t i=0;i<X.size();i+=3)fprintf(h,"%.17g %.17g %.17g\n",X[i],X[i+1],X[i+2]);fclose(h);};
 struct El{Par p[2];vector<T3> s[2];D sc=0;int nb=1;};vector<array<D,4>> sd0;vector<El> pool;long rs=0,RS=ev("RS",30000);int PS=ev("PS",30);vector<D> EE;long ne=0;D softT=0;
 while(el()<T){starts++;El E;EPS=E0*(.5+U());int tot=0;int last=0;
  if(pool.size()>=8&&g()%5){int a=g()%pool.size(),b=g()%pool.size();E=pool[pool[a].sc>pool[b].sc?a:b];int k=g()%E.nb;Par&P=E.p[k];D sg=pow(10,-U()*2);P.th+=Nn()*.02*sg;P.v0+=Nn()*.3*sg;P.ph+=Nn()*.06*sg;P.px+=Nn()*sg;P.py+=Nn()*sg;P.off+=Nn()*.7*sg;if(!P.dg&&g()%4==0)(g()&1?P.ys0:P.ys1)+=Nn()*2;P.th=min(A1,max(A0,P.th));vector<T3> ob;if(E.nb>1)ob=P.tr!=0?flip(E.s[1-k]):E.s[1-k];vector<T3> o;tot=opt(P,ob,o,0);E.s[k]=P.tr?flip(o):o;tot+=ob.size();if(E.nb>1&&g()%3==0){int k2=1-k;Par&P2=E.p[k2];ob=P2.tr?flip(E.s[k]):E.s[k];tot=opt(P2,ob,o,0);E.s[k2]=P2.tr?flip(o):o;tot+=ob.size();}}
  else{E.nb=NB==3?1+(int)(g()%2):NB;auto rp=[&](Par&P){P.dg=E.nb==1?(int)(g()%2):0;P.th=A0+U()*(A1-A0);P.v0=U();P.ys0=g()%3==0?(g()&1?-1:L+1):U()*L;P.ys1=g()%3==0?(g()&1?-1:L+1):U()*L;P.ph=P.dg?M_PI/4+(U()-.5)*.7:M_PI/2+(U()-.5)*(E.nb==1?.9:.6);P.px=L*(E.nb==1?.2+.6*U():.08+.35*U());P.py=P.dg?P.px+(U()-.5)*.5*L:L/2;P.off=(1+U()*MM)/2;if(E.nb==2&&g()%3)P.ys1=-1;};rp(E.p[0]);vector<T3> o;D cut=E.nb==2?U()*.4*L:0;tot=opt(E.p[0],{},o,cut);E.s[0]=o;if(E.nb==2){if(g()&1)rp(E.p[1]);else E.p[1]=E.p[0];E.p[1].tr=1;tot=opt(E.p[1],flip(E.s[0]),o,0)+E.s[0].size();E.s[1]=flip(o);tot=opt(E.p[0],E.s[1],o,0)+E.s[1].size();E.s[0]=o;}}
  if(tot>L*L)continue;D thr=pool.size()<(size_t)PS?-1:pool.back().sc;if(tot+1-25*EPS<thr)continue;vector<T3> t=E.s[0];if(E.nb>1)t.insert(t.end(),E.s[1].begin(),E.s[1].end());if(t.empty())continue;vector<char> in;mi++;int nd=t.size(),v=nd+mis(t,in,30000);H[v]++;vector<D> X;auto conf=[&](vector<D>&X){X.clear();for(auto&w:t){X.push_back(w[0]);X.push_back(w[1]);X.push_back(w[2]);}for(int i=0;i<n;i++)if(in[i]){X.push_back(S[i].x);X.push_back(S[i].y);X.push_back(0);}};D E0q=1;if(v>=target){conf(X);while((int)X.size()/3>target){int k=nd+g()%(X.size()/3-nd);for(int w=0;w<3;w++)X[3*k+w]=X[X.size()-3+w];X.resize(X.size()-3);}sf::L=L;sf::n=target;vector<char> mb(target,1);E0q=sf::mini(X,mb,400);E.sc=target+2-10*sqrt(E0q);ne++;}else E.sc=v-25*EPS+.01*U();{bool dup=false;for(auto&p:pool)if(p.nb==E.nb&&fabs(p.p[0].th-E.p[0].th)<.004&&fabs(p.p[0].v0-E.p[0].v0)<.06&&fabs(p.p[0].px-E.p[0].px)<.5&&(E.nb==1||(fabs(p.p[1].th-E.p[1].th)<.004&&fabs(p.p[1].v0-E.p[1].v0)<.06&&fabs(p.p[1].px-E.p[1].px)<.5))){dup=true;if(E.sc>p.sc)p=E;break;}if(!dup)pool.push_back(E);sort(pool.begin(),pool.end(),[](const El&a,const El&b){return a.sc>b.sc;});if((int)pool.size()>PS)pool.resize(PS);if(starts-rs>RS){rs=starts;pool.clear();}}
  if(v>GB){GB=v;vector<D> X;conf(X);wr(out+"_"+to_string(sd)+"_best.txt",X);if(getenv("V")){printf("%s s%ld %.0fs count %d (dp %d, tilted %d nb %d at %.3f %.3f eps %.3f)\n",out.c_str(),sd,el(),v,tot,nd,E.nb,E.p[0].th*180/M_PI,E.p[1].th*180/M_PI,EPS);fflush(stdout);}}
  if(v>=target){EE.push_back(E0q);sort(EE.begin(),EE.end());if((int)EE.size()>40)EE.resize(40);int lim=min(3,(int)EE.size()/12);if(E0q>EE[lim]*1.0001&&E0q>Emin)continue;if(softT>.45*el())continue;softn++;D ts=el();D En=soft(X,target,L,SOFT,el,1e18);if(En<4e-5&&En>2e-17)En=soft(X,target,L,SOFT*4,el,1e18);softT+=el()-ts;E.sc=target+2-10*sqrt(En);if(pool.size())pool[0].sc=max(pool[0].sc,E.sc);if(En<Emin||En<1e-4){printf("%s s%ld %.0fs soft from %d (t%d nb%d) at %.3f %.3f eps %.3f: energy %.3e from %.3e\n",out.c_str(),sd,el(),v,nd,E.nb,E.p[0].th*180/M_PI,E.p[1].th*180/M_PI,EPS,En,E0q);fflush(stdout);}if(En<Emin){Emin=En;wr(out+"_"+to_string(sd)+"_soft.txt",X);if(En<2e-17){printf("FOUND %s\n",out.c_str());break;}}}}
 printf("%s s%ld END starts %d mis %d evals %ld soft %d Emin %.2e best %d |",out.c_str(),sd,starts,mi,ne,softn,Emin,GB);int k=0;for(auto p=H.rbegin();p!=H.rend()&&k<4;++p,++k)printf(" %d:%d",p->first,p->second);puts("");}
