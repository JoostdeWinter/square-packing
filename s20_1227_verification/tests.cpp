#define main verify_program
#include "geometry.cpp"
#undef main
// Check a rational point (x/d,y/d) in any convex hull dimension.
bool inside(const Poly&p,W x,W y,W d){
 if(!p.size())return false;
 Z l=L,r=0,b=L,u=0;
 for(unsigned i=0;i<p.size();i++){
  V a=p[i],h=p[(i+1)%p.size()]-a;
  if(h.x*(y-d*a.y)-h.y*(x-d*a.x)<0)return false;
  l=min(l,a.x);r=max(r,a.x);b=min(b,a.y);u=max(u,a.y);
 }
 return d*l<=x&&x<=d*r&&d*b<=y&&y<=d*u;
}
bool actual_separation(Ray a,Ray b,V delta){
 // Compare full supports in the normal of a. Unscaled products are small
 // on these test grids, exact 128-bit comparisons.
 Z z=max(abs(a.v.dot(delta)),abs(a.v.cross(delta)));
 W h=W(H)*a.d*b.d+W(H)*(abs(a.v.dot(b.v))+abs(a.v.cross(b.v)));
 return W(z)*b.d>h;
}
int main(){
 mt19937 rng(308515);int crossings=0,separated=0;
 auto sample=[&](int n){return int(rng()%n);};
 Poly h{{0,0},{1,0},{1,1},{0,1}};
 for(auto c:vector<Cut>{{{3,0},1},{{-3,0},-2},{{0,3},1},{{0,-3},-2}})one(h,c.v,c.offset);
 for(int i:{1,2})for(int j:{1,2})assert(inside(h,i,j,3));
 for(int r=0;r<15000;r++){
  Poly p;int m=1+sample(12);while(m--)p.push_back({sample(100),sample(100)});
  p=hull(p);auto q=p;
  vector<Cut> cs;int n=1+sample(6);
  while(n--)cs.push_back({{sample(25)-12,sample(25)-12},sample(1801)-900});
  trim(q,cs);
  for(auto c:cs)for(int i=0;i<(int)p.size();i++){
   auto v=p[i],w=p[(i+1)%p.size()];Z l=c.f(v),u=c.f(w);
   if(l>=0)assert(inside(q,v.x,v.y,1));
   if(l*u<0){
    ++crossings;
    assert(inside(q,v.x*abs(u)+w.x*abs(l),v.y*abs(u)+w.y*abs(l),abs(u-l)));
   }
  }
 }
 for(int n:{32,40,64,120,128,240,256,480,512}){
  auto&g=grid(n);
  for(int i=0;i<n;i++){
   auto&b=g.bins[i];assert(b.l.v.cross(b.m.v)>0&&b.m.v.cross(b.r.v)>0);
   if(i)assert(g.bins[i-1].r.v==b.l.v);
   assert(b.l.v.dot(b.l.v)==b.l.d*b.l.d);
   for(auto [v,d]:{b.l,b.m,b.r}){
    assert(W(b.radius)*d*d<=W(H)*(v.x+v.y)*d-W(U)*v.x*v.y);
    Z dst=sample(7071069),len=b.chord(dst);
    if(len){
     assert(len*max(v.x,v.y)<=U*d);
     assert(W(len)*v.x*v.y<=W(H*(v.x+v.y)-dst*d)*d);
    }
    Z room=sample(14142137),rad=b.strip(room);
    if(rad>=0){
     assert(room*max(v.x,v.y)<=U*d);
     assert(W(room)*v.x*v.y<=W(H*(v.x+v.y)-rad*d)*d);
    }
   }
  }
  for(int r=0;r<700;r++){
   int i=sample(n),j=(r%3==0)?i:(r%3==1?(i+1)%n:sample(n));
   auto pick=[&](int k){auto&b=g.bins[k];return array<Ray,3>{b.l,b.m,b.r}[sample(3)];};
   auto a=pick(i),b=pick(j);
   V x{L/2,L/2},y{x.x+sample(3*U)-3*H,x.y+sample(3*U)-3*H};
   if(!actual_separation(a,b,x-y)&&!actual_separation(b,a,x-y))continue;
   ++separated;
   Tile A(n),B(n);A[i]={x};B[j]={y};
   Profile(g,B).apply(g,A);assert(live(A));
  }
 }
 cout<<crossings<<" crossings retained, "<<separated<<" strictly separated pairs retained.\n";
 auto rows=lines("spec/v3/assignments.txt"),proofs=lines("spec/v3/proofs.txt");
 for(int n:{1,5063}){
  auto p=proofs[n-1];
  for(auto bad:{p+" 1000",p.substr(0,p.size()/2)}){
   bool rejected=false;
   try{Reader r(-1,bad);r.solve(Input(rows[n-1]),true);}
   catch(const exception&){rejected=true;}
   assert(rejected);
  }
 }
 cout<<"Two truncated and two extended proofs rejected.\n";
}
