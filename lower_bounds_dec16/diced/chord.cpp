// Integer test for a projection with a piecewise linear charge on chord lengths.
// Geometry, normalization and arithmetic bounds in SLICES.md.
#ifdef NDEBUG
#error Enable assertions
#endif
#include <cassert>
#include <cstdint>
#include <algorithm>
#include <fstream>
#include <iostream>
#include <string>
#include <ctime>
#include <vector>
using namespace std;
using Z=int64_t;
using W=__int128_t;
constexpr Z V=100000000,S=1000000000000LL;
Z n,L,T,D,N,M,U,k,P;
vector<Z> z,w,f,g;
long long cells;
void load(const char* file){
 ifstream in(file);
 assert(in>>n>>L>>T>>D>>N);
 assert(1<=n&&n<=1000 && 3*S<=L&&L<=32*S && V/2<=T && T<=V);
 assert(1000<=D&&D<=1000000000000LL&&3<=N&&N<=10000);
 k=L/S;U=L-k*S;
 assert(0<U&&4*U<=S);
 z.resize(N+1);w.resize(N);f.resize(N);g.resize(N);
 for(Z& v:z)assert(in>>v && v>=0&&v<=L);
 for(Z& v:f)assert(in>>v && v>=0&&v<=25*V);
 for(Z& v:g)assert(in>>v && v>=0&&v<=25*V);
 string extra;assert(!(in>>extra));
 assert(z[0]==0&&z[N]==L);
 W mass=0,total=0;
 for(int i=0;i<N;i++){
  assert(z[i]<z[i+1] && z[i+1]-z[i]<=S);
  assert(z[i]+z[N-i]==L && f[i]==f[N-i-1] && g[i]==g[N-i-1]);
  mass+=W(z[i+1]-z[i])*f[i];
  total+=W(z[i+1]-z[i])*g[i];
  w[i]=f[i]+Z(W(g[i])*(S-U)/S);
 }
 assert(mass+total>0 && mass+total<64*W(V)*S);
 assert(mass*L+total*k*(S-U) < W(n)*T*S*S);
 M=*max_element(f.begin(),f.end());
 P=*max_element(g.begin(),g.end());
}
struct Term {Z u,c;int i;Z extra;};
W axial;
void axis(){
 W y=0;
 int i=0,j=0;
 for(;z[j+1]<=S;j++)y+=W(z[j+1]-z[j])*w[j];
 y+=W(S-z[j])*w[j];axial=y;
 for(Z X=0;X<L-S;){
  while(z[i+1]<=X)i++;
  while(z[j+1]<=X+S)j++;
  Z next=min(z[i+1],z[j+1]-S);
  assert(next>X&&next<=L-S);
  y+=W(w[j]-w[i])*(next-X);axial=min(y,axial);X=next;
 }
 assert(axial>=W(S)*T);
}
bool test(Z previous,Z current){
 // A,B are the two legs floored to the lattice. Upper bounds are one tick larger.
 W v=current,d=D,den=d*d+v*v;
 Z a=Z((d*d-v*v)*S/den),b=Z(2*d*v*S/den);
 assert(a>0&&a<=S&&b>0&&b<=S&&(L+1)/2+a+b<L);
 if(axial>=W(T)*S+W(S-a+b+1)*(M+P))return true;
 W h0=previous;
 Z last=Z((d*d-h0*h0)*S/(d*d+h0*h0))+1;
 bool top=W(max(last,b+1))*(S+U)<=W(S)*S;
 Z high=max(a,b),low=min(a,b);
 Term r[10]={{0,1,0,0},{high,-1,0,0},{low,-1,0,0},{high+low,1,0,0}};
 int count=4;
 auto add=[&](Z u,Z coeff){
  assert(0<u&&u<=S+U);
  Z x=coeff>0?Z((W(a+1)*(b+1)*u+W(S)*S-1)/(W(S)*S)):Z(W(a)*b*u/(W(S)*S));
  if(x>=low)return;
  r[count++]={x,0,0,coeff};
  r[count++]={high+low-x,0,0,coeff};
  r[1].extra-=coeff;r[2].extra-=coeff;
 };
 add(U,1);add(S,-1);if(top)add(S+U,1);
 // Upper bound on twice the interpolation penalty for the area test.
 W u=W(4)*(M+17*P+2*T)*S*S;
 W h=W(current-previous)*(current-previous),s=d*d;
 W penalty=(u/s)*h+((u%s)*h+s-1)/s;
 W need=W(2)*T*(a+1)*(b+1)+penalty;
 W y=-need,g=0;
 for(int l=1;l<count;l++){
  auto& t=r[l];
  for(;;){
   Z lo=z[t.i],hi=min(z[t.i+1],t.u);
   W piece=W(hi-lo)*(f[t.i]*t.c+::g[t.i]*t.extra);
   g+=piece;y+=piece*(2*t.u-lo-hi);
   if(hi==t.u)break;
   t.i++;
  }
 }
 Z X=0,end=(L+1)/2;
 while(X<end){
  if(y<0)return false;
  Z right=end,curvature=0;
  for(int l=0;l<count;l++){
   auto& t=r[l];
   while(z[t.i+1]<=X+t.u)t.i++;
   right=min(right,z[t.i+1]-t.u);
   curvature+=t.c*f[t.i]+t.extra*::g[t.i];
  }
  Z width=right-X;
  assert(width>0 && width<=S);
  cells++;
  W gg=g+W(curvature)*width;
  if(g<0 && gg>0){
   assert(curvature>0);
   W distance=(-g+curvature-1)/curvature;
   assert(distance<=width);
   if(y+g*distance<0)return false;
  }
  y+=(g+gg)*width;g=gg;X=right;
 }
 return y>=0;
}
int main(int argc,char** argv){
 assert(argc>=2);
 for(int i=1;i<argc;i++){
  clock_t start=clock();cells=0;
  load(argv[i]);axis();
  Z j=0,last=0;
  // Refine the single angle where the upper positive part first appears.
  Z lo=0,hi=D;
  while(lo+1<hi){
   Z t=(lo+hi)/2;
   if(W(t)*t*(2*S+U)<=W(D)*D*U)lo=t;else hi=t;
  }
  while(W(D+last)*(D+last)<W(2)*D*D){
   j++;
   Z end=j*j;
   for(Z current:{lo,hi+3,end}){
    if(current<=last||current>end)continue;
    if(!test(last,current)){
     cerr<<"UNDECIDED n "<<n<<" j "<<j<<" D "<<D<<" q "<<double(current)/D<<endl;
     return 1;
    }
    last=current;
   }
  }
  cout<<"PASS slices "<<n<<" side "<<L<<" threshold "<<T<<" intervals "<<j<<" pieces "<<cells<<" CPU "<<double(clock()-start)/CLOCKS_PER_SEC<<endl;
 }
}
