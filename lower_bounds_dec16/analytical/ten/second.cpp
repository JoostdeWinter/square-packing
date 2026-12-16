// Additional check for 94 squares, using tangent minorants from secondary/all.cpp
// and a uniform piecewise linear lower envelope of the projected half-width.
// Prepared with OpenAI ChatGPT and Codex. See README.md for details.
#include <map>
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
constexpr Z U=1000000000, T=10000000;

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
// Two sectors in the order (1,z), (-z,1), now including both endpoints.
constexpr Z knot[]={-T,-35*T/100,-T/10,0,T/10,35*T/100,T};
struct Direction {
 Z w,x[7],y[7];
};
vector<Direction> directions;
Z readq(string file){
 ifstream in(file);
 int n;in>>n;assert(in&&n>=0&&n<=15000);
 Z cost=0;
 for(int i=0;i<n;i++){
  Z price;in>>price;assert(in&&price>=0&&price<=U);
  map<pair<Z,Z>,Z> table;
  for(int a:{0,1})for(int j=0;j<6;j++){
   Z x=a?-knot[j]:T,y=a?T:knot[j],v;
   in>>v;assert(in&&-22*U<=v&&v<=22*U);
   table[{x,y}]=v;
   table[{-x,-y}]=-v;
  }
  assert(table.size()==24);
  for(int sx:{-1,1})for(int sy:{-1,1})for(int turn:{0,1}){
   auto read=[&](Z x,Z y){
    Z shift=(10*U/T)*((sx<0?x:0)+(sy<0?y:0));
    x*=sx;y*=sy;
    if(turn)swap(x,y);
    Z result=table.at({x,y})+shift;
    assert(abs(result)<=22*U);
    return result;
   };
   Direction q;q.w=price;cost+=q.w;
   for(int j=0;j<7;j++){
    q.x[j]=read(T,knot[j]);
    q.y[j]=read(-knot[j],T);
   }
   directions.push_back(q);
  }
 }
 string extra;assert(!(in>>extra));return cost;
}
// An affine projected-width lower bound valid simultaneously on the whole tilt interval.
// In scaled units 2 rho = s(t)+(z-t)_+ (1+t)/s(t)+(t-z)_+ (1-t)/s(t).
struct Projection {
 struct Rule{
  int l,h;
  Z u,v,lx,hx,ly,hy;
  bool pass(const Direction&r)const{
   Z x=u*r.x[l]+v*r.x[h],y=u*r.y[l]+v*r.y[h];
   return x>=lx&&x<=hx&&y>=ly&&y<=hy;
  }
 };
 Rule rules[9];
 Z xlo,xhi,ylo,yhi;
 Projection(const Tile&box,const Interval&ang){
  Z a=box.a,b=box.b;
  Z xmin=box.xy[0].minv(a,b),xmax=box.xy[0].maxv(a,b);
  Z ymin=box.xy[1].minv(a,b),ymax=box.xy[1].maxv(a,b);
  Z upper=ang.d[1].ray;
  xlo=xmin-upper;xhi=xmax+upper;
  ylo=ymin-upper;yhi=ymax+upper;
  Z left=fd(B(U)*U*(T-b),2*T*(ang.d[1].hyp+1)),right=ang.lower;
  for(int j=0;j<9;j++){
   Rule&r=rules[j];Z z;
   if(j<7){
    z=knot[j];r.l=r.h=j;r.u=1;r.v=0;
   }else{
    z=j==7?a:b;
    r.h=int(lower_bound(knot,knot+7,z)-knot);
    assert(1<=r.h&&r.h<=6);
    r.l=r.h-1;
    r.u=knot[r.h]-z;
    r.v=z-knot[r.l];
    assert(r.u>=0&&r.v>=0);
   }
   Z rad=(ang.d[0].hyp/2)*T+left*max<Z>(0,a-z)+right*max<Z>(0,z-b);
   auto lower=[&](Z value){return -fd(-B(value-rad)*(r.u+r.v),T);};
   auto higher=[&](Z value){return fd(B(value+rad)*(r.u+r.v),T);};
   r.lx=lower(xmax*T+max(ymin*z,ymax*z));
   r.hx=higher(xmin*T+min(ymin*z,ymax*z));
   r.ly=lower(ymax*T-min(xmin*z,xmax*z));
   r.hy=higher(ymin*T-max(xmin*z,xmax*z));
  }
 }
 int operator()(const Direction&q)const{
  if(q.x[3]<xlo||q.x[3]>xhi||q.y[3]<ylo||q.y[3]>yhi)return -1;
  for(int j:{3,0,6,1,5,2,4,7,8})if(!rules[j].pass(q))return 0;
  return 1;
 }
};
Z supplement[50][50]={};
Z readpoints(string file,Z& threshold){
 ifstream in(file);
 int n;in>>n>>threshold;
 assert(in&&n>=0&&n<=10000&&9*U/10<=threshold&&threshold<=11*U/10);
 Z cost=0;
 for(int k=0;k<n;k++){
  Z x,y,w;
  in>>x>>y>>w;
  assert(in&&0<=x&&x<=y&&y<=100&&0<=w&&w<=U);
  for(int d:{0,1})for(Z h:{x,200-x})for(Z v:{y,200-y}){
   cost+=w;
   for(int i=5;i<50;i++)for(int j=5;j<50;j++){
    bool include=true;
    for(int a:{i,i+1})for(int b:{j,j+1}){
     Z dx=2*a-(d?v:h),dy=2*b-(d?h:v);
     if(dx*dx+dy*dy>100)include=false;
    }
    if(include)supplement[i][j]+=w;
   }
  }
 }
 string extra;assert(!(in>>extra));return cost;
}
long long visits=0;
bool decide(Tile box, Z threshold,int depth, const vector<int>& candidates){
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
 Z spans[3];
 for(int i=0;i<2;i++){
  auto s=box.xy[i];
  auto w=[&](Z t){return (s.u[1].q-s.u[0].q)*T+(s.u[1].s-s.u[0].s)*t;};
  assert(min(w(box.a),w(box.b))>=0);
  spans[i]=max(w(box.a),w(box.b))/T+abs(s.u[1].s-s.u[0].s)/12;

 }

 Sum total;
 lines(total,box,ang,0);lines(total,box,ang,1);
 if(total.enough(B(threshold)*U))return true;
 vector<int> pending;
 if(!candidates.empty()){
  Projection projection(box,ang);
  for(int index:candidates) {
   int v=projection(directions[index]);
   if(v==1)threshold-=directions[index].w;
   if(v==0)pending.push_back(index);
  }
  if(total.enough(B(threshold)*U))return true;
 }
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
 return decide(box,threshold,depth+1,pending)&&decide(other,threshold,depth+1,pending);
}
vector<Span> bands(Z i,bool small){
 Z x=i*(U/10),y=x+U/10;
 End a{x,0},b{y,0},c{x,half},d{y,-half};
 if(!small)return {Span{{a,b}}};
 return {Span{{a,c}},Span{{c,d}},Span{{d,b}}};
}
Z readline(string name){
 const int side=10;Z matrix[101][100];
 ifstream in(name);Z tot=0;
 for(auto& row:segs)row.clear();
 for(int i=0;i<=10*side;i++){
  vector<pair<Z,Z>> stack={{0,0}};
  Z expected[150]={},seen[150]={};
  for(int j=0;j<=10*side;j++){
   Z val=0;
   if(j<10*side){in>>val;assert(in&&val>=0&&val<=U);tot+=val;expected[j]=matrix[i][j]=val;}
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
 string tail;assert(!(in>>tail));
 for(int i=0;i<=100;i++)for(int j=0;j<100;j++){
  assert(matrix[i][j]==matrix[i][99-j]);
  assert(matrix[i][j]==matrix[100-i][j]);
 }
 return 2*tot;
}
int main(int argc,char**argv){
 assert(argc==4);
 Z bins[]={0,T/20,T/10,T/5,2*T/5,7*T/10,T};
 Z line=readline(argv[1]),q=readq(argv[2]),required,points=readpoints(argv[3],required);
 Z diff=94*required-line-q-points;
 cout<<"Line "<<line<<" selectors "<<q<<" points "<<points<<" margin "<<diff<<endl;
 assert(diff>0);
 int roots=0;
 for(int i=5;i<50;i++)for(int j=5;j<50;j++){
  vector<int> candidates;
  for(int k=0;k<int(directions.size());k++){
   auto&r=directions[k];
   if(abs(r.x[3]-i*(U/10))<=U&&abs(r.y[3]-j*(U/10))<=U)candidates.push_back(k);
  }
  for(int k=0;k<6;k++){
   for(auto X:bands(i,!k))for(auto Y:bands(j,!k)){
    bool ok=decide({{X,Y},bins[k],bins[k+1]},required-supplement[i][j],0,candidates);
    if(!ok){cerr<<"root "<<i<<" "<<j<<" "<<k<<"\n";return 1;}
   }
   roots++;
  }
  if(j==49)cerr<<"row "<<i<<" nodes "<<visits<<" CPU "<<double(clock())/CLOCKS_PER_SEC<<endl;
 }
 assert(roots==12150);
 cout<<"PASS board 10 n=94 roots "<<roots<<" nodes "<<visits<<" CPU "<<double(clock())/CLOCKS_PER_SEC<<endl;
}
