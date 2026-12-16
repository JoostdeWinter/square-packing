// Verify a density depending on x alone. See PROJECTION.md for the interpolation bound.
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
constexpr Z V=100000000;
Z S,rail;
Z n,L,T,D,N,M;
vector<Z> z,w;
long long cells=0;
void load(const char* file){
 ifstream in(file);
 assert(in>>n>>L>>T>>D>>N);
 S=10000000000000LL;rail=0;
 if(n<0){
  assert(n>=-1000);
  n=-n;assert(in>>S>>rail && S>=1000000000000LL && S<=10000000000000LL && rail>0);
 }
 assert(1<=n&&n<=1000 && 3*S<=L&&L<=32*S && V/2<=T && T<=2*V && D>100 && D<=2000000000 && 3<=N&&N<=10000);
 z.resize(N+1);w.resize(N);
 for(Z& v:z)assert(in>>v && v>=0&&v<=L);
 for(Z& v:w)assert(in>>v && v>=0&&v<=128*V);
 string extra;assert(!(in>>extra));
 assert(z[0]==0&&z[N]==L);
 W mass=0;
 for(int i=0;i<N;i++){
  assert(z[i]<z[i+1] && z[i+1]-z[i]<=S);
  assert(z[i]+z[N-i]==L && w[i]==w[N-i-1]);
  mass+=W(z[i+1]-z[i])*w[i];
 }
 assert(mass>0 && mass<64*W(V)*S);
 if(rail){assert(mass*L==W(n)*T*S*S);}
 else{assert(mass*L<W(n)*T*S*S);}
 M=*max_element(w.begin(),w.end());
}
struct Term {Z u;int i;};
// Exact minimum of all length-one interval charges (up to length*weight units).
W axial=0;
void axis(){
 W y=0;
 int i=0,k=0;
 for(;z[k+1]<=S;k++)y+=W(z[k+1]-z[k])*w[k];
 y+=W(S-z[k])*w[k];axial=y;
 for(Z X=0;X<L-S;){
  while(z[i+1]<=X)i++;
  while(z[k+1]<=X+S)k++;
  Z next=min(z[i+1],z[k+1]-S);
  assert(next>X&&next<=L-S);
  y+=W(w[k]-w[i])*(next-X);axial=min(y,axial);X=next;
 }
 assert(axial>=W(S)*T);
}
bool test(Z j){
 // q = tan(theta/2) = j^2/D. Downward rounding of a,b only discards nonnegative mass.
 W p=j*j,d=D,den=d*d+p*p;
 Z a=Z((d*d-p*p)*S/den),b=Z(2*d*p*S/den);
 assert(a>0 && a<=S && b>0 && b<=S && (L+1)/2+a+b<L);
 // At small tilt bound the cost of shortening the unit interval before averaging.
 if(axial-W(S-a)*M>=W(a+1)*T)return true;
 // Deviation of 2J below its chord bounded using one endpoint's margin.
 W u=W(4)*(M+2*T)*S*S;
 W h=W(2*j-1)*(2*j-1),v=d*d;
 W penalty=(u/v)*h+((u%v)*h+v-1)/v;
 W need=W(2)*T*(a+1)*(b+1)+penalty;
 // 2J at X=0 and half the first derivative. J is the unnormalized integral.
 Term r[4]={{0,0},{a,0},{b,0},{a+b,0}};
 W y=-need,g=0;
 for(int l=1;l<4;l++){
  auto& t=r[l];
  int sign=l==3?1:-1;
  for(;;){
   Z lo=z[t.i],hi=min(z[t.i+1],t.u);
   W piece=W(hi-lo)*w[t.i];
   g+=sign*piece;
   y+=sign*piece*(2*t.u-lo-hi);
   if(hi==t.u)break;
   t.i++;
  }
 }
 Z X=0,end=(L+1)/2;
 while(X<end){
  if(y<0)return false;
  Z right=end;
  for(auto& t:r){
   while(z[t.i+1]<=X+t.u)t.i++;
   right=min(right,z[t.i+1]-t.u);
  }
  Z width=right-X;
  assert(width>0 && width<=S);
  cells++;
  Z curvature=w[r[3].i]-w[r[1].i]-w[r[2].i]+w[r[0].i];
  W gg=g+W(curvature)*width;
  if(g<0 && gg>0){
   // Avoid squaring a large numerator. Round the minimizer to the right in this product.
   assert(curvature>0);
   W distance=(-g+curvature-1)/curvature;
   assert(distance<=width);
   if(y+g*distance<0)return false;
  }
  y+=(g+gg)*width;g=gg;X=right;
 }
 return y>=0;
}
// Extra estimates for certificates of exact total n. See PROJECTION.md.
Z limit_small(){
 assert(T==V&&N%8==1);
 Z k=N/8,m=n-k*k;
 assert(10<=k && k<=31 && 1<=m && L*k==n*S && S==k*200000000000LL);
 Z gap=L-k*S;
 assert(gap>S*3/100 && gap<S/3 && rail>=200 && rail<=10000);
 assert(M<=V*rail);
 for(int i=0;i<k;i++){
  Z j=i*8,t=i*S;
  assert(z[j]==t && z[j+1]==t+gap && w[j]==0);
  assert(z[j+2]==t+gap+S*3/100 && z[j+7]==t+S-S*3/100);
  if(i)for(int r=0;r<8;r++)assert(z[j+r]==z[r]+t);
  W val=0;
  for(int r=1;r<8;r++)val+=W(w[j+r])*(z[j+r+1]-z[j+r]);
  assert(val==W(V)*S);
 }
 assert(w[8*k]==0 && z[8*k]==k*S);
 for(int i=0;i<k-1;i++){
  int j=8*i;
  W diff=0;
  for(int r=1;r<=7;r++){
   diff+=W(w[j+r+8]-w[j+r])*(z[j+r+1]-z[j+r]);
   if(r<7)assert(diff*rail*rail>=W(4)*S*M);
  }
  assert(diff==0);
  // Slope just to the right of a gap. Reflection handles its other side.
  Z p=w[j+1],q=w[j+9],s=q-p;
  assert(s>0 && W(2)*s*(rail*V-q)>=W(q)*q);
 }
 Z j=0;
 while((j+1)*(j+1)*rail<=D)j++;
 assert(j>0);
 return j;
}

int main(int argc,char** argv){
 assert(argc>=2);
 for(int i=1;i<argc;i++){
  clock_t start=clock();cells=0;
  load(argv[i]);axis();
  Z j=rail?limit_small():0;
  do{
   j++;
   if(!test(j)){
    cerr<<"UNDECIDED n "<<n<<" j "<<j<<" D "<<D<<" q "<<double(j*j)/D<<endl;
    return 1;
   }
  }while(W(D+j*j)*(D+j*j)<W(2)*D*D);
  cout<<"PASS projection "<<n<<" side "<<L<<" threshold "<<T<<" intervals "<<j<<" pieces "<<cells<<" CPU "<<double(clock()-start)/CLOCKS_PER_SEC<<endl;
 }
}
