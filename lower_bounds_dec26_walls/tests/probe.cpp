// Test of the main program: the bound of a box is compared with the true weight of random squares in that box.
// The true weight comes from clipping the square to every cell, which shares no code with the program.
// Usage: probe witness.txt [test one box in this many] [largest step between starting regions]
#include <cstdint>
#include <random>
template<class B,class P,class V>void probe(const B&,const P&,V);
#define PROBE probe
#define NO_MAIN
#include "../src/check.cpp"
typedef long double R_;
static mt19937_64 rng(20261226);static I every=200,tests=0,seen=0;static double worst=1e9,small_=1e9;
static R_ clipArea(R_ x,R_ y,R_ t,R_ x1,R_ x2,R_ y1,R_ y2){ // square with centre (x,y), slope t, inside the rectangle
 R_ s=sqrtl(1+t*t),c=1/s,q=t/s;vector<pair<R_,R_>> P;for(auto z:{pair<R_,R_>{-.5L,-.5L},{.5L,-.5L},{.5L,.5L},{-.5L,.5L}})P.push_back({x+z.first*c-z.second*q,y+z.first*q+z.second*c});
 for(int e=0;e<4;e++){vector<pair<R_,R_>> O;auto d=[&](pair<R_,R_> p){return e==0?p.first-x1:e==1?x2-p.first:e==2?p.second-y1:y2-p.second;};
  for(size_t i=0;i<P.size();i++){auto a=P[i],b=P[(i+1)%P.size()];R_ u=d(a),v=d(b);if(u>=0)O.push_back(a);if((u>=0)!=(v>=0)){R_ w=u/(u-v);O.push_back({a.first+w*(b.first-a.first),a.second+w*(b.second-a.second)});}}P=O;if(P.empty())return 0;}
 R_ A=0;for(size_t i=0;i<P.size();i++){auto a=P[i],b=P[(i+1)%P.size()];A+=(a.first-P[0].first)*(b.second-P[0].second)-(b.first-P[0].first)*(a.second-P[0].second);}return A/2;}
static R_ weight(R_ x,R_ y,R_ t){ // in units of 1
 R_ sum=0;const R_ g=1e-9L;for(int i=0;i<nk;i++){if(K[i+1]*g<y-.7072L||K[i]*g>y+.7072L)continue;for(int j=0;j<nk;j++){if(K[j+1]*g<x-.7072L||K[j]*g>x+.7072L)continue;sum+=clipArea(x,y,t,K[j]*g,K[j+1]*g,K[i]*g,K[i+1]*g)*dens[size_t(i)*nk+j]/D;}}
 R_ s=sqrtl(1+t*t),c=1/s,q=t/s;
 for(int o=0;o<2;o++){R_ cx=o?y:x,cy=o?x:y,k=o?-q:q;for(int h=0;h<nh;h++){R_ d=Y[h]*g-cy;R_ lo=(-.5L-d*k)/c,hi=(.5L-d*k)/c;if(k==0){if(fabsl(d)>.5L)continue;}else{R_ p=(d*c-.5L)/k,e=(d*c+.5L)/k;lo=max(lo,min(p,e));hi=min(hi,max(p,e));}
   if(lo>=hi)continue;R_ a=max<R_>(0,cx+lo),b=min<R_>(N*g,cx+hi);for(int j=0;j<nk;j++){R_ l=max(a,K[j]*g),r=min(b,K[j+1]*g);if(l<r)sum+=(r-l)*rho[size_t(h)*nk+j]*g;}}}
 return sum;}
template<class B,class P,class V>void probe(const B&b,const P&p,V sum){
 if(seen++%every)return;uniform_real_distribution<double> un(0,1);
 for(int q=0;q<6;q++){R_ f[3];for(auto&z:f){double g=un(rng);z=q<2?(R_)g:g<.4?0:g<.8?1:un(rng);}
  if(f[0]==0&&!p.t[0])f[0]=1e-3L;R_ t=(p.t[0]+f[0]*(p.t[1]-p.t[0]))/(R_)D;auto at=[&](const Band&r,R_ g){R_ lo=(r.a.q+r.a.z*t)/FINE,hi=(r.b.q+r.b.z*t)/FINE;return (lo+g*(hi-lo))*1e-9L;};
  R_ x=at(b.x,f[1]),y=at(b.y,f[2]),half=(1+t)/sqrtl(1+t*t)/2;if(x<half||y<half)continue; // outside the board
  R_ bound=0;for(int k=0;k<8;k++)bound+=(k&4?f[0]:1-f[0])*(k&2?f[1]:1-f[1])*(k&1?f[2]:1-f[2])*(R_)sum[k];
  R_ w=weight(x,y,t);double gap=double(w-bound/1e18L);tests++;worst=min(worst,gap);small_=min(small_,double(w));
  if(gap<-1e-12){cout<<"WRONG BOUND gap "<<gap<<" weight "<<double(w)<<" depth "<<b.depth<<" slopes "<<p.t[0]<<" "<<p.t[1]<<" at "<<double(x)<<" "<<double(y)<<" "<<double(t)<<endl;exit(1);}}}
int main(int c,char**v){if(c<2)return 2;if(c>2)every=atoll(v[2]);int step=c>3?atoi(v[3]):5;W cost;if(!readWitness(v[1],cost))return 2;cover();Work*w=new Work;I n=0,bad=0;
 for(size_t j=0;j<regions.size();j+=1+rng()%step){I left=200000;bad+=!prove(*w,{regions[j].x,regions[j].y,0},slopes[regions[j].k],true,left);n++;}
 cout<<n<<" regions ("<<bad<<" undecided), "<<tests<<" random squares, smallest weight minus bound "<<worst<<", smallest weight "<<small_<<endl;}
