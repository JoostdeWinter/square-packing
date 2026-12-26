// Step 2. Reduce the remaining overlaps in a box of fixed side by moving rows and single squares.
// Build: g++ -O3 -march=native -ffast-math -std=c++17 -o h reduce.cpp
// Run:   ./h SIDE INPUT SECONDS SEED OUTPUT [NEW_SIDE]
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

int main(int c,char**a){L=atof(a[1]);D T=atof(a[3]);g.seed(atol(a[4])*7+1);vector<D> X;FILE*h=fopen(a[2],"r");D x;while(fscanf(h,"%lf",&x)==1)X.push_back(x);fclose(h);int n=X.size()/3;D L1=c>6?atof(a[6]):L;auto t0=chrono::steady_clock::now();auto el=[&]{return chrono::duration<D>(chrono::steady_clock::now()-t0).count();};D E=soft(X,n,L1,T,el,T);h=fopen(a[5],"w");for(int i=0;i<n;i++)fprintf(h,"%.17g %.17g %.17g\n",X[3*i],X[3*i+1],X[3*i+2]);fclose(h);printf("%s n %d L %.8f E %.3e\n",a[5],n,L1,E);}