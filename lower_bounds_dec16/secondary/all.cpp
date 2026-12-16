// Second computation for the six-missing-squares family. Uses tangent
// minorants, eight product weights, and signed chord integration.
#include <cstdint>
#include <cstdlib>
#include <cmath>
#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <algorithm>
#include <array>
#include <cassert>
#include <ctime>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
using Z=int64_t;
using B=__int128_t;
constexpr Z U=1000000000, L=5800000000, T=10000000;
Z H;
constexpr Z half=U/2;
using Score=array<B,8>;
Z fd(B x,Z d){assert(d>0);B a=x/d; if(x<0&&a*d!=x)--a;assert(abs((long double)a)<8e18L);return Z(a);}
Z root(B x) {
 Z r=sqrt((long double)x);
 while(B(r)*r>x)--r;
 while(B(r+1)*(r+1)<=x)++r;
 return r;
}
struct End{
 Z q,s;
 Z eval(Z t)const {return q+fd(B(s)*t,T);}
 End operator-()const{return {-q,-s};}
};
struct Span{
 End u[2];
 Z minv(Z a,Z b) const {return min(u[0].eval(a),u[0].eval(b));}
 Z maxv(Z a,Z b) const {return 1+max(u[1].eval(a),u[1].eval(b));}
};
struct Tile{Span xy[2];Z a,b;};
struct Plane{
 Z t,hyp,ray,tanS,recip,w;
};
struct Interval{
 Z a,b;Plane d[2];Z lower;
 Interval(Z l,Z r):a(l),b(r){
  Z u=(a+b)/2;Z s=root(B(U)*U+B(U)*U*u*u/(T*T));
  for(int j:{0,1}){
   auto &p=d[j];p.t=j?b:a;Z t=p.t;
   p.hyp=root(B(U)*U+B(U)*U*t*t/(T*T));
   p.ray=1+Z(B(U)*U*(T+t)/(2*T*(p.hyp)));
   // At the interval midpoint use (1+t*t_mid)/sqrt(1+t_mid^2).
   p.tanS=Z(B(U)*U*(T*T+t*u)/(B(T)*T*(s+1)));
   Z m=a?u:b;assert(m>0);
   p.recip=fd(B(U)*T*(2*m-t),m*m);
   p.w=Z(B(U)*U*t/(2*T*(U+p.hyp+1)));
  }
  lower=Z(B(U)*U*(T+a)/(2*T*(d[0].hyp+1)));
 }
 Z bound(End y,Z h,int e)const{
  const auto &p=d[e];Z t=p.t;
  Z C=half+h-y.q;
  assert(C>=0||a>0);
  // Convex and concave quadratics have different minorants.
  Z mid=(a+b)/2;
  Z sq=y.s>0 ? mid*(2*t-mid) : t*t;
  Z line=p.tanS/2+fd(B(y.q-h)*t*T+B(y.s)*sq,T*T);
  Z inv=p.w-y.s+(C>=0?fd(B(C)*p.recip,U):fd(B(C)*T,t));
  return min(line,inv);
 }
};
struct Segment{Z h,p,q,rho;};
vector<Segment> segs[151];
struct Sum{
 Score acc={};
 vector<Score> edges;
 void add(const Score &s){
   auto [lo,hi]=minmax_element(s.begin(),s.end());
   if(*hi<=0)return;
   if(*lo>=0){for(int i=0;i<8;i++)acc[i]+=s[i];}
   else edges.push_back(s);
 }
 bool enough(B need){
   while(true){
    B low=*min_element(acc.begin(),acc.end());
    if(low>=need)return true;
    int which=-1;
    for(int k=0;k<int(edges.size());k++){
      B c=acc[0]+edges[k][0];
      for(int i=1;i<8 && c>low;i++)c=min(c,acc[i]+edges[k][i]);
      if(c>low)low=c,which=k;
    }
    if(which<0)return false;
    for(int i=0;i<8;i++)acc[i]+=edges[which][i];
    edges[which]=edges.back();edges.pop_back();
   }
 }
};
// Vertex numbers e*4 + j*2 + i refer to t[e], y[j], x[i].
struct Chords{
 Z left[8],right[8];
 bool form(const Tile& box,const Interval& ang, Z h,int axis){
  auto& along=box.xy[axis];auto& normal=box.xy[1-axis];
  if(box.a==0)for(auto p:normal.u)if(abs(h-p.q)>half)return false;
  for(int e=0;e<2;e++){
    Z t=ang.d[e].t;
    for(int z=0;z<2;z++){
     auto p=normal.u[z];
     Z low=ang.bound(-p,-h,e),high=ang.bound(p,h,e);
     if(axis)swap(low,high);
     for(int j=0;j<2;j++){
      int i=e*4+(axis?2*j+z:2*z+j);
      auto q=along.u[j];
      left[i]=-(-q).eval(t)-low;
      right[i]=q.eval(t)+high;
     }
    }
  }
  return true;
 }
 Score widths(Z l,Z r,Z rho)const{
  Score a;
  for(int i=0;i<8;i++)a[i]=B(rho)*(min(right[i],r)-max(left[i],l));
  return a;
 }
};
void lines(Sum &total,const Tile& box,const Interval& ang,int axis){
 auto span=box.xy[1-axis];Z R=ang.d[1].ray;
 int bot=max<Z>(0,(span.minv(box.a,box.b)-R+U/10-1)/(U/10));
 int top=min<Z>(150,(span.maxv(box.a,box.b)+R)/(U/10));
 for(int i=bot;i<=top;i++){
  if(segs[i].empty())continue;
  Chords c;if(!c.form(box,ang,i*(U/10),axis))continue;
  Z pl=*min_element(c.left,c.left+8),pr=*max_element(c.right,c.right+8);
  for(auto s:segs[i]){
   if(s.p>=pr)break;
   if(s.q>pl)total.add(c.widths(s.p,s.q,s.rho));
  }
 }
}
void add_band(Sum& total,Score a,Score b,Z h){
 Score score;
 for(int i=0;i<8;i++){
   B t=(a[i]+b[i])*h;
   score[i]=(t-(t<0))/2;
 }
 total.add(score);
}
void patch(Sum& total,const Tile& box,const Interval& ang){
 Z a=box.a,b=box.b,R=ang.d[1].ray;
 Z x0=box.xy[0].minv(a,b),x1=box.xy[0].maxv(a,b),y0=box.xy[1].minv(a,b),y1=box.xy[1].maxv(a,b);
 if(min(x1,y1)+R<=L)return;
 bool wallX=x0-R>=L&&x1+R<=H,wallY=y0-R>=L&&y1+R<=H;
 if((wallX||wallY)&&max(x1,y1)+R<=H){
  int axis=wallX?1:0; auto s=box.xy[axis];
  Z base[8],t[8];
  vector<Z> knots={-half,half,0};
  for(int i=0;i<8;i++){
   auto p=ang.d[i/4];auto c=s.u[(i>>axis)&1];t[i]=p.t;
   Z dist=c.eval(p.t)-L;
   Z curvature=max<Z>(0,s.maxv(a,b)-L)+2*abs(c.s);
   base[i]=half+fd(B(dist)*(p.hyp+(dist<0)),U)+fd(-B(curvature)*(b-a)*(b-a),8*T*T);
   if(p.t)for(Z v:{Z(0),U}){
    Z h=(v-base[i])*T/p.t;
    if(abs(h)<half)knots.push_back(h);
   }
  }
  auto width=[&](Z u){Score sc;for(int i=0;i<8;i++)sc[i]=min(U,base[i]+fd(B(u)*t[i],T));return sc;};
  sort(knots.begin(),knots.end());Score prev=width(knots[0]);
  for(size_t j=1;j<knots.size();j++)if(knots[j]>knots[j-1]){
    Score now=width(knots[j]);add_band(total,prev,now,knots[j]-knots[j-1]);prev=now;
  }
  return;
 }
 Z bot=max(L,y0-R),top=min(H,y1+R);
 if(a==0)for(auto p:box.xy[1].u)bot=max(bot,p.q-half),top=min(top,p.q+half);
 if(bot>=top)return;
 vector<Z> z={bot,top};
 auto add=[&](Z h){if(bot<h&&h<top)z.push_back(h);};
 for(auto p:ang.d){
  for(auto y:box.xy[1].u)for(Z sign:{-1,1}){
   Z v=y.eval(p.t);
   add(v+sign*p.ray);add(v+sign*(T-p.t)*(U*U/(2*p.hyp))/T);
   for(auto x:box.xy[0].u){
    Z u=x.eval(p.t);
    for(Z edge:{L,H}){add(v+sign*p.hyp/2+(edge-u)*p.t/T);
    if(p.t)add(v+((u-edge)+sign*p.hyp/2)*T/p.t);}
   }
  }
 }
 sort(z.begin(),z.end());Score prev={};Z last=bot-1;
 for(Z y:z)if(y>last){
  Chords c;bool ok=c.form(box,ang,y,0);assert(ok);
  auto now=c.widths(L,H,1);
  if(last>=bot)add_band(total,prev,now,y-last);
  prev=now;last=y;
 }
}
long long visits=0;
bool decide(Tile box, Z threshold,int depth){
 visits++;Interval ang(box.a,box.b);
 if(box.b<=T/20){
  // Use the decreasing slope (1-t/(1+s))/(2s) at b.
  Z sup=ang.d[1].hyp+1;
  Z slope=fd(B(U)*U*(U+sup-box.b*(U/T)),2*sup*(U+sup));
  for(auto& s:box.xy){
   if(s.u[0].q==half)s.u[0].s=max(s.u[0].s,slope);
   if(s.u[0].q==s.u[1].q&&s.u[0].s>s.u[1].s)return true;
  }
 }else{
  for(auto& s:box.xy){
   assert(!s.u[0].s&&!s.u[1].s);s.u[0].q=max(s.u[0].q,ang.lower);
   if(s.u[0].q>s.u[1].q)return true;
  }
 }
 bool interior=true;Z spans[3];
 for(int i=0;i<2;i++){
  auto s=box.xy[i];
  auto w=[&](Z t){return (s.u[1].q-s.u[0].q)*T+(s.u[1].s-s.u[0].s)*t;};
  assert(min(w(box.a),w(box.b))>=0);
  spans[i]=max(w(box.a),w(box.b))/T+abs(s.u[1].s-s.u[0].s)/12;
  if(s.minv(box.a,box.b)-ang.d[1].ray<L||s.maxv(box.a,box.b)+ang.d[1].ray>H)interior=false;
 }
 if(interior)return true;
 Sum total;
 lines(total,box,ang,0);lines(total,box,ang,1);if(H>L)patch(total,box,ang);
 if(total.enough(B(threshold)*U))return true;
 if(depth>=70||box.b-box.a<=1){
  cerr<<"unresolved "<<box.xy[0].u[0].q<<" "<<box.xy[1].u[0].q<<" "<<box.a<<" "<<box.b<<" "<<depth<<"\n";
  return false;
 }
 spans[2]=(box.b-box.a)*U/T;
 if(box.a>=T/20)spans[2]+=spans[2]*T/(3*box.a);
 int axis=max_element(spans,spans+3)-spans;
 Tile other=box;
 if(axis==2)other.a=box.b=(box.a+box.b)/2;
 else{
  End a=box.xy[axis].u[0],b=box.xy[axis].u[1];
  other.xy[axis].u[0]=box.xy[axis].u[1]={(a.q+b.q)/2,(a.s+b.s)/2};
 }
 return decide(box,threshold,depth+1)&&decide(other,threshold,depth+1);
}
vector<Span> bands(Z i,bool small){
 Z x=i*(U/10),y=x+U/10;
 End a{x,0},b{y,0},c{x,half},d{y,-half};
 if(!small)return {Span{{a,b}}};
 return {Span{{a,c}},Span{{c,d}},Span{{d,b}}};
}
void read(string name,int side){
 H=side*U-L;ifstream in(name);Z tot=0;
 for(auto& row:segs)row.clear();
 for(int i=0;i<=10*side;i++){
  vector<pair<Z,Z>> stack={{0,0}};
  Z expected[150]={},seen[150]={};
  for(int j=0;j<=10*side;j++){
   Z val=0;
   if(j<10*side){in>>val;assert(in&&val>=0&&val<=U);tot+=val;expected[j]=val;}
   Z x=j;
   while(stack.back().first>val){
    auto [level,start]=stack.back();stack.pop_back();
    Z step=level-max(val,stack.back().first);
    segs[i].push_back({i*U/10,start*U/10,j*U/10,10*step});
    for(int q=start;q<j;q++)seen[q]+=step;
    x=start;
   }
   if(stack.back().first<val)stack.push_back({val,x});
  }
  assert(stack.size()==1);
  for(int j=0;j<150;j++)assert(seen[j]==expected[j]);
  sort(segs[i].begin(),segs[i].end(),[](const Segment&a,const Segment&b){return a.p<b.p;});
 }
 assert(tot==(side==11?57499759884LL:side==15?103646837526LL:side==13?80446835198LL:68881656694LL));
}
int main(int argc,char**argv){
 assert(argc==5);
 Z bins[]={0,T/20,T/10,T/5,2*T/5,7*T/10,T};
 for(int side:{11,12,13,15}){
  read(argv[side==11?4:side==15?1:side==13?2:3],side);
  int roots=0;Z start=visits;
  for(int i=5;i<5*side;i++)for(int j=5;j<5*side;j++){
   if(side==13&&max(i,j)<62)continue;
   if(side==12&&max(i,j)<48)continue;
   Z goal=max(i,j)>=70?999970000:999475000;
   if((i==12&&j==25)||(i==15&&j==30))goal-=100000;
   if(side==12&&i==55&&j==5)goal-=340000;
   if(side==11)goal=U;
   for(int k=0;k<6;k++){
    for(auto X:bands(i,!k))for(auto Y:bands(j,!k)){
     bool ok=decide({{X,Y},bins[k],bins[k+1]},goal,0);
     if(!ok){cerr<<"root "<<i<<" "<<j<<" "<<k<<"\n";return 1;}
    }
    roots++;
   }
   if((j+1)==5*side)cerr<<side<<" "<<i<<" "<<visits<<" "<<double(clock())/CLOCKS_PER_SEC<<"\n";
  }
  cout<<"PASS board "<<side<<" roots "<<roots<<" nodes "<<visits-start<<" CPU cumulative "<<double(clock())/CLOCKS_PER_SEC<<endl;
 }
}
