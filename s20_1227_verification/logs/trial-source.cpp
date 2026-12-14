// Alternate s(20) calculation. Read the certificates as hints. Verify every leaf.
// Build with g++ -std=c++20 -O3 -march=native -fopenmp geometry.cpp -o geometry
#include <bits/stdc++.h>
using namespace std;
using Z=long long;
using W=__int128;
constexpr Z U=10000000,H=U/2,L=5*U,inf=1LL<<60;
void require(bool b,string why="invalid record"){if(!b)throw runtime_error(why);}
struct V{
 Z x,y;
 Z get(int i)const{return i?y:x;}
 V turn()const{return {-y,x};}
 V operator-(V b)const{return {x-b.x,y-b.y};}
 Z dot(V b)const{return x*b.x+y*b.y;}
 Z cross(V b)const{return x*b.y-y*b.x;}
 auto operator<=>(const V&)const=default;
};
using Poly=vector<V>;
void append(Poly& a,const Poly& b){a.insert(a.end(),b.begin(),b.end());}
Poly hull(Poly a){
 sort(a.begin(),a.end()); a.erase(unique(a.begin(),a.end()),a.end());
 if(a.size()<3)return a;
 Poly h;h.reserve(a.size()*2);
 for(int pass=0;pass<2;pass++){
  auto start=h.size();
  for(auto p:a){
   while(h.size()>=start+2){
    V t=h.back(),s=h[h.size()-2];
    if((t-s).cross(p-t)>0)break;
    h.pop_back();
   }
   h.push_back(p);
  }
  h.pop_back();reverse(a.begin(),a.end());
 }
 return h;
}
struct Cut{V v; Z offset; Z f(V p)const{return v.dot(p)-offset;}};
// Outer hull of a disjunction, with exact comparisons on mixed edges.
bool trim(Poly& p,span<const Cut> cs){
 if(p.empty())return false;
 int n=p.size(),count=0;
 vector<char> ok(n);
 for(int i=0;i<n;++i)for(auto &h:cs)if(h.f(p[i])>=0){ok[i]=1;count++;break;}
 if(count==n)return false;
 if(!count){p.clear();return true;}
 Poly a;
 for(int i=0;i<n;++i){
  if(ok[i])a.push_back(p[i]);
  int j=(i+1)%n;
  if(ok[i]==ok[j])continue;
  V no=p[ok[i]?j:i],yes=p[ok[i]?i:j];
  Z top=0,bot=1;
  for(auto&h:cs){
   Z t=h.f(yes);if(t<=0)continue;
   Z b=-h.f(no);
   if(W(t)*bot>W(top)*b)top=t,bot=b;
  }
  if(!top)continue;
  Z d=top+bot;
  W x=W(no.x)*top+W(yes.x)*bot,y=W(no.y)*top+W(yes.y)*bot;
  Z i0=x/d,j0=y/d;
  for(Z r=i0;r<=i0+(x%d!=0);r++)for(Z s=j0;s<=j0+(y%d!=0);s++)a.push_back({r,s});
 }
 a=hull(move(a));if(p==a)return false;p=move(a);return true;
}
bool one(Poly&p,V v,Z offset){
 Cut c{v,offset};for(auto pt:p)if(c.f(pt)<0)return trim(p,{&c,1});
 return false;
}
V unit(int k){return k?V{0,1}:V{1,0};}
bool half(Poly& p,int k,int sign,Z coord){V n=unit(k);return one(p,sign>0?n:n.turn().turn(),sign*coord);}
struct Ray{V v;Z d;};
Ray angle(Z i,Z g,bool nonuniform){
 if(nonuniform){
  bool flip=2*i>g; i=min(i,g-i);
  assert(g%6==0);
  i+=max<Z>(0,i-g/6)+7*max<Z>(0,i-g/3);
  g*=4;if(flip)i=g-i;
 }
 return {{g*g-i*i,2*g*i},g*g+i*i};
}
Z support(Ray a,V n,bool up=false){return (W(H)*(abs(a.v.dot(n))+abs(a.v.cross(n)))+(up?a.d-1:0))/a.d;}
struct Bin{
 Ray l,m,r;
 Z board,wide,radius,plateau;
 array<Z,3> wh,prod;
 int angles;
 Bin(int i,int g,bool f):l(angle(i,g,f)),m(angle(2*i+1,2*g,f)),r(angle(i+1,g,f)){
  board=min(support(l,{1,0}),support(r,{1,0}));
  wide=max(support(l,m.v,true),support(r,m.v,true));
  plateau=2*U;radius=H;angles=0;
  for(auto [v,d]:{l,r}){
   plateau=min(plateau,U*d/max(v.x,v.y));
   wh[angles]=H*(v.x+v.y)/d;
   prod[angles]=(W(U)*v.x*v.y+W(d)*d-1)/(W(d)*d);
   radius=min<Z>(radius,(W(H)*(v.x+v.y)*d-W(U)*v.x*v.y)/(W(d)*d));angles++;
  }
  if(l.v.x>=l.v.y && r.v.x<=r.v.y)wh[2]=7071067,prod[2]=H,angles=3,radius=2071067;
 }
 Z chord(Z d)const{
  Z z=plateau;
  for(int j=0;j<angles;j++){
   if(d>=wh[j])return 0;
   if(prod[j])z=min(z,(wh[j]-d)*U/prod[j]);
  }return z;
 }
 Z strip(Z len)const{
  if(len>plateau)return -1;
  Z r=U;for(int j=0;j<angles;j++)r=min(r,wh[j]-(prod[j]*len+U-1)/U);return r;
 }
 void mark(Poly&p,V q)const{
  V n=m.v;for(int i=0;i<4;i++,n=n.turn())one(p,n,n.dot(q)-wide);
 }
 void exclude(Poly&p,V q)const{
  if(p.empty())return;
  Cut cs[8];int j=0;
  for(auto a:{l,r}){
   Z w=W(H)*a.v.dot(m.v)/m.d;V n=a.v;
   for(int i=0;i<4;i++,n=n.turn())cs[j++]={n,n.dot(q)+w};
  }trim(p,cs);
 }
 void nearest(Poly&p,V a,V b)const{
  if(p.empty())return;
  Poly all;V v=l.v,vv=r.v;
  for(int j=0;j<4;j++,v=v.turn(),vv=vv.turn()){
   if(max(v.dot(b-a),vv.dot(b-a))<0)continue;
   Poly s=p;V w=v,ww=vv;
   for(int k=0;k<3 && s.size();k++){
    w=w.turn();ww=ww.turn();
    Cut cs[]={{w-v,w.dot(a)-v.dot(b)},{ww-vv,ww.dot(a)-vv.dot(b)}};
    trim(s,cs);
   }
   if(s==p)return;
   append(all,s);
  }
  p=hull(move(all));
 }
};
struct Grid{
 int g;bool mapped; vector<Bin> bins;vector<V> normals;
 vector<vector<Z>> val;
 Grid(int n):g(n),mapped(g%120==0){
  for(int k=0;k<g;k++){bins.emplace_back(k,g,mapped);normals.push_back(bins.back().l.v);}
  for(auto&b:bins){
   vector<Z> a;
   for(auto r:normals)a.push_back(min(support(b.l,r),support(b.r,r)));
   val.push_back(move(a));
  }
 }
 Z owner(int k,int j)const{
  Ray m=bins[k].m;V n=normals[j];
  if(j==0&&k==g-1)n=n.turn();
  return W(H)*n.dot(m.v)/m.d;
 }
};
const Grid& grid(int n){
 thread_local map<int,Grid> grids;
 return grids.try_emplace(n,n).first->second;
}
using Tile=vector<Poly>;
struct Limits{
 Z l=L,r=0,a=0,b=L;
 void use(const Poly& p,int d,Z rad){
  for(V v:p){
   Z x=v.get(d);l=min(l,x);r=max(r,x);a=max(a,x-rad);b=min(b,x+rad);
  }
 }
};
struct Input{
 int idx[2][20],mask[2];V pts[2][22];bool nb[20][20]{};
 Input(string row){
  istringstream s(row);char sep;int label;string junk;
  require((s>>mask[0]>>sep>>mask[1])&&sep=='_');
  int t=0,b=0;
  for(int x=5;x<50;x+=5)for(int y=(x%10?17:9);y<=41;y+=16){
   pts[0][b]={U*x/10,U*y/10};pts[1][b]={L-U*y/10,U*x/10};
   if((mask[0]>>b)&1){
    require(t<20);idx[0][t++]=b;
   }b++;
  }
  require(t==20&&b==22&&mask[0]>=0&&mask[0]<(1<<22));
  int used=0;for(int&i:idx[1]){
   require((s>>i)&&0<=i&&i<22&&!(used>>i&1));used|=1<<i;
  }
  require(used==mask[1]&&(s>>label)&&!(s>>junk));
  for(int i=0;i<20;i++)for(int j=0;j<20;j++){
   nb[i][j]=(i!=j);
   for(int c:{0,1}){
    V d=at(c,i)-at(c,j);if(d.dot(d)>4*U*U)nb[i][j]=false;
   }
  }
 }
 V at(int c,int i)const{return pts[c][idx[c][i]];}
 Tile start(int g,int i)const{
  int parts=g<=64?6:2;Tile t(g);bool f=grid(g).mapped;
  vector<V> avoid;
  vector<pair<V,V>> rivals;
  for(int c:{0,1})for(int j=0;j<22;j++)if(j!=idx[c][i]){
   V q=pts[c][j],a=at(c,i),d=q-a;
   if(d.dot(d)>2*U*U)continue;
   if(mask[c]>>j&1)avoid.push_back(q);
   else rivals.emplace_back(a,q);
  }
  for(int k=0;k<g;k++){
   Poly h;
   for(int j=0;j<parts;j++){
    Bin z(k*parts+j,g*parts,f);Z l=z.board,r=L-l;
    Poly p{{l,l},{r,l},{r,r},{l,r}};
    for(int c:{0,1})z.mark(p,at(c,i));
    for(auto q:avoid)z.exclude(p,q);
    for(auto [a,b]:rivals)z.nearest(p,a,b);
    append(h,p);
   }
   t[k]=hull(move(h));
  }
  return t;
 }
};
bool live(const Tile&t){for(auto&p:t)if(!p.empty())return true;return false;}
struct Stats{int req=0,empty=0,paths=0,gaps=0,qs=0;};
struct Profile{
 // All source projections and those for which the source owns the normal.
 vector<array<Z,4>> all,owns;
 vector<int> rays; vector<array<Z,4>> same;
 Profile(const Grid& g,const Tile&t):all(g.g,{inf,inf,inf,inf}),owns(all),same(2*g.g,{inf,inf,inf,inf}){
  int n=g.g;
  for(int k=0;k<n;k++)if(!t[k].empty()){
   for(int j=0;j<n;j++){
    V v=g.normals[j];Z u=inf,b=-inf,l=inf,r=-inf;
    for(auto p:t[k]){
     Z x=v.dot(p),y=v.cross(p);
     u=min(u,x);b=max(b,x);l=min(l,y);r=max(r,y);
    }
    Z w=g.val[k][j];
    array<Z,4> d{u,l,-b,-r};
    for(int f=0;f<4;f++)all[j][f]=min(all[j][f],d[f]+w);
    if(k==j||(k+1)%n==j){
     Z h=g.owner(k,j);
     for(int f=0;f<4;f++){owns[j][f]=min(owns[j][f],d[f]+h); same[2*k+(j!=k)][f]=d[f]+2*h;}
    }
   }
  }
  for(int j=0;j<n;j++)if(owns[j][0]<inf)rays.push_back(j);
 }
 bool apply(const Grid& g,Tile& t)const{
  bool change=false;vector<Cut> cs;cs.reserve(4*(2+rays.size()));
  for(int k=0;k<g.g;k++){
   auto&p=t[k];if(p.empty())continue;
   cs.clear();int end=(k+1)%g.g;
   // At a target endpoint include both possible owners. With coincident
   // bins the owner-owning version has both midpoint lower bounds.
   bool done=false;
   for(int j:{k,end}){
    V v=g.normals[j];Z h=g.owner(k,j);
    for(int f=0;f<4;f++,v=v.turn()){
     Z rhs=min({all[j][f]+h,owns[j][f]+g.val[k][j],same[2*k+(j!=k)][f]});
     if(v.dot(p.front())>=rhs){
      bool pass=true;for(V a:p)if(v.dot(a)<rhs){pass=false;break;}
      if(pass){done=true;break;}
     }
     cs.push_back({v,rhs});
    }
    if(done)break;
   }
   if(done)continue;
   for(int j:rays)if(j!=k&&j!=end){
    V v=g.normals[j];Z h=g.val[k][j];
    for(int f=0;f<4;f++,v=v.turn())cs.push_back({v,owns[j][f]+h});
   }
   change|=trim(p,cs);
  }
  return change;
 }
};
struct State{
 const Input* data;
 int n;
 array<Tile,20> t;
 State(const Input& a,int g):data(&a),n(g){
  for(int i=0;i<20;i++)t[i]=a.start(g,i);
 }
 bool dead()const{for(auto&u:t)if(!live(u))return true;return false;}
 Limits limits(int i,int d)const{
  Limits x;auto&b=grid(n).bins;
  for(int k=0;k<n;k++)x.use(t[i][k],d,b[k].radius);
  return x;
 }
 void contradiction(){for(auto&p:t[0])p.clear();}
 void restrict(int i,int lo,int hi){
  for(int k=0;k<n;k++)if(k<lo||k>=hi)t[i][k].clear();
 }
 void slice(int i,int d,int s,Z x){
  if(d==2)restrict(i,s==1?x:0,s==1?n:x);
  else for(auto&p:t[i])half(p,d,s,x);
 }
 bool line(int d,bool variable){
  auto&bins=grid(n).bins;bool changed=false;
  Limits w[20];vector<Z> lines;
  if(variable)for(int j=1;j<50;j++)lines.push_back(j*U/10);
  for(int i=0;i<20;i++){
   w[i]=limits(i,d);
   if(w[i].a<=w[i].b){
    lines.push_back(w[i].a);
    if(variable)lines.push_back(w[i].b);
   }
  }
  sort(lines.begin(),lines.end());lines.erase(unique(lines.begin(),lines.end()),lines.end());
  V v=unit(d),neg=v.turn().turn();
  for(Z pos:lines){
   Z len[20]{},sum=0,right=pos;
   if(!variable)right=L;
   for(int i=0;i<20;i++){
    if(!variable){
     if(w[i].a<=pos&&pos<=w[i].b)len[i]=U,right=min(right,w[i].b);
    }else{
     if(w[i].l-pos>7071068||pos-w[i].r>7071068)continue;
     len[i]=inf;
     for(int k=0;k<n&&len[i];k++){
      auto&p=t[i][k];if(p.empty())continue;
      Z dmax=0;for(auto u:p)dmax=max(dmax,abs(u.get(d)-pos));
      len[i]=min(len[i],bins[k].chord(dmax));
     }
    }
    sum+=len[i];
   }
   if(sum>=L){contradiction();return true;}
   if(sum<L-14142136)continue;
   for(int i=0;i<20;i++){
    Z room=L-sum+len[i];
    if(room>14142136||w[i].l-right>H||pos-w[i].r>H)continue;
    for(int k=0;k<n;k++){
     auto&p=t[i][k];if(p.empty())continue;
     Z r=variable?bins[k].strip(room):bins[k].radius;
     if(r<0)continue;
     Cut c[]={{neg,r-pos},{v,right+r}};
     changed|=trim(p,c);
    }
    if(!live(t[i]))return true;
   }
  }return changed;
 }
 bool lines(bool var){
  bool a=line(0,var);if(dead())return true;return line(1,var)||a;
 }
 bool moves(){
  auto&bins=grid(n).bins;bool changed=false;
  for(int c:{0,1})for(int i=0;i<20;i++){
   int m=data->idx[c][i];if(m>1&&m<20)continue;
   V base=data->pts[0][m];
   vector<V> shifted,miss;
   for(auto d:Poly{{5000,0},{4500,-500},{4500,500},{4000,-1000},{4000,1000},{1215,-1215},{1215,1215}}){
    V q{base.x+(base.x==H?1000:-1000)*d.x,base.y+1000*d.y};
    shifted.push_back(c?V{L-q.y,q.x}:q);
   }
   for(int j=0;j<22;j++)if(!(data->mask[c]>>j&1))miss.push_back(data->pts[c][j]);
   bool must=true;
   for(int k=0;k<n;k++){
    Poly&p=t[i][k];if(p.empty())continue;
    Poly h;
    for(auto q:miss){
     V dif=q-data->at(c,i);if(dif.dot(dif)>2*U*U)continue;
     auto r=p;bins[k].mark(r,q);if(r.size())must=false;append(h,r);
    }
    auto r=p;for(auto q:shifted)bins[k].mark(r,q);
    append(h,r);h=hull(move(h));if(h!=p)p=move(h),changed=true;
   }
   if(!live(t[i]))return true;
   if(must)for(int j=0;j<20;j++)if(i!=j){
    for(auto q:shifted){
     V dif=q-data->at(c,j);if(dif.dot(dif)>2*U*U)continue;
     for(int k=0;k<n;k++)if(t[j][k].size()){
      auto p=t[j][k];bins[k].exclude(p,q);
      if(p!=t[j][k])t[j][k]=move(p),changed=true;
     }
    }
    if(!live(t[j]))return true;
   }
  }return changed;
 }
 void run(int rounds){
  const auto&g=grid(n);
  if(dead())return;
  for(int r=1;r<=rounds;r++){
   bool change=lines(false);if(dead())return;
   if(!(r%2)){change|=lines(true);if(dead())return;}
   for(int j=0;j<20;j++){
    Profile src(g,t[j]);
    for(int i=0;i<20;i++)if(data->nb[i][j]){
     if(src.apply(g,t[i])){change=true;if(!live(t[i]))return;}
    }
   }
   if(r%3==1){change|=moves();if(dead())return;}
   if(!change&&r>=4)return;
  }
 }
 void refine(int m){
  const auto&a=grid(n);const auto&b=grid(m);
  for(int i=0;i<20;i++){
   Tile u(m);for(int k=0;k<m;k++){
    auto &c=b.bins[k];Poly h;
    for(int j=0;j<n;j++)if(!t[i][j].empty()&&
      a.bins[j].l.v.cross(c.r.v)>0&&c.l.v.cross(a.bins[j].r.v)>0)append(h,t[i][j]);
    auto p=hull(move(h));if(p.empty())continue;
    for(int d:{0,1}){
     half(p,d,1,c.board);half(p,d,-1,L-c.board);c.mark(p,data->at(d,i));
    }u[k]=move(p);
   }t[i]=move(u);
  }n=m;
 }
 void exportbox(ostream& o)const{
  o<<n<<'\n';
  for(auto&u:t){
   for(int k=0;k<n;k++)if(u[k].size()){
    Limits x,y;x.use(u[k],0,0);y.use(u[k],1,0);
    o<<k<<' '<<x.l<<' '<<x.r<<' '<<y.l<<' '<<y.r<<' ';
   }
   o<<-1<<'\n';
  }
 }
};
struct Reader{
 int id;istringstream s;ostringstream out;Stats stats;
 Reader(int i,string proof):id(i),s(proof){}
 int num(int low=0,int high=100000000){
  int x;require((s>>x)&&x>=low&&x<=high,"integer range at "+to_string((long long)s.tellg()));return x;
 }
 int tile(){return num(0,19);}
 void path(State& a){
  int count=num(1,2);
  if(a.dead()){for(int k=0;k<count*9;k++)num(-1,19);stats.empty++;return;}
  out<<"P "<<count;
  for(int k=0;k<count*9;k++)out<<' '<<num(-1,19);
  out<<'\n';a.exportbox(out);stats.paths++;
 }
 void gap(State& a,bool old){
  require(!a.dead());int d=num(0,1);vector<int> list;
  for(int l=0;l<5;l++)list.push_back(tile());
  require(set<int>(list.begin(),list.end()).size()==5);
  for(int i:list)for(int j:list)if(i!=j){
   Z hi=a.limits(i,d).a,lo=a.limits(j,d).b;
   if(hi<=lo)continue;
   State b=a;
   for(int k=0;k<a.n;k++){
    Z r=grid(a.n).bins[k].radius;
    half(b.t[i][k],d,1,lo+r);half(b.t[j][k],d,-1,hi-r);
   }
   stats.gaps++;
   if(old)small(b);else large(b);
  }
 }
 void split(State&a,bool old){
  int i=tile(),d=num(0,1),x=num(0,L);
  for(int sign:{-1,1}){
   State b=a;b.slice(i,d,sign,x);
   if(old)small(b);else large(b);
  }
 }
 void small(State& a){
  int target=num(0,22);auto&g=grid(a.n);
  while(!a.dead()){
   if(target<20 && (s>>ws).eof()){stats.req++;a.run(12);require(a.dead(),"last empty remains live");break;}
   int op=num(0,405);
   if(op<400){
    int i=op%20,j=op/20;require(i!=j);
    Profile(g,a.t[j]).apply(g,a.t[i]);
   }else if(op<402)a.lines(op==401);
   else if(op==404)a.moves();
   else if(op==402&&target==20){path(a);return;}
   else if(op==403&&target==21){split(a,true);return;}
   else if(op==405&&target==22){gap(a,true);return;}
   else throw runtime_error("wrong opcode");
  }
  require(target<20,"early death before split/path");
  stats.empty++;
 }
 void large(State& a){
  for(;;){
   string cmd;require(bool(s>>cmd),"missing child");
   if(cmd=="E"){
    if(!a.dead()){stats.req++;a.run(12);}
    require(a.dead(),"E alive at "+to_string((long long)s.tellg()));
    stats.empty++;return;
   }
   if(cmd=="P"){path(a);return;}
   if(cmd=="Q"){
    require(!a.dead());out<<"Q\n";a.exportbox(out);stats.qs++;return;
   }
   if(cmd=="R"){a.run(num(1,100));continue;}
   if(cmd=="F"||cmd=="B"){
    int n=cmd=="B"?num(256,256):2*a.n;require(n<=512);a.refine(n);continue;
   }
   if(cmd=="A"){
    int i=tile(),l=num(0,a.n-1),h=num(l+1,a.n),r=num(1,100);
    State b=a;b.restrict(i,l,h);b.run(r);bool kill=b.dead();
    for(int k=l;k<h;k++){
     if(kill)a.t[i][k].clear();else a.t[i][k]=move(b.t[i][k]);
    }
   }else if(cmd=="M"){
    int i=tile(),d=num(0,2),x=num(0,d==2?a.n:L),r=num(1,100);
    State b=a;b.slice(i,d,-1,x);a.slice(i,d,1,x);
    a.run(r);b.run(r);
    if(a.dead())a=move(b);
    else if(!b.dead())for(int j=0;j<20;j++)for(int k=0;k<a.n;k++){
     auto&p=a.t[j][k];auto&q=b.t[j][k];
     if(p!=q){append(p,q);p=hull(move(p));}
    }
   }else if(cmd=="S"){split(a,false);return;}
   else if(cmd=="G"){gap(a,false);return;}
   else if(cmd=="T"){
    int i=tile(),count=num(2,a.n);vector<int> ix{0};
    for(int k=1;k<count;k++)ix.push_back(num(ix.back()+1,a.n-1));
    ix.push_back(a.n);
    for(int k=0;k<count;k++){
     State b=a;b.restrict(i,ix[k],ix[k+1]);large(b);
    }
    return;
   }else throw runtime_error("unknown command "+cmd);
  }
 }
 void solve(const Input& input,bool first){
  int n=num(32,256);require(set<int>{32,40,64,120,128,240,256}.count(n));
  State a(input,n);
  if(first)small(a);else large(a);
  string junk;require(!(s>>junk),"trailing input "+junk);
  ofstream f("out/"+to_string(id)+".box");f<<out.str()<<"END\n";f.close();require(f.good());
 }
};
vector<string> lines(string path){
 ifstream f(path);require(f.good(),path);vector<string> v;string s;
 while(getline(f,s))v.push_back(s);
 require(f.eof());return v;
}
int main(int argc,char**argv){
 vector<int> batch;map<int,pair<string,string>> jobs;map<int,bool> small;
 auto rows=lines("spec/v3/assignments.txt");require(rows.size()==8400);
 map<string,int> ids;
 for(int i=0;i<8400;i++){
  Input a(rows[i]);require(ids.emplace(rows[i].substr(0,rows[i].find_last_of(' ')),i+1).second);
 }
 auto carry=rows;
 for(string folder:{"v3","37-cases","11-cases"}){
  string path="spec/"+folder+"/";
  auto seq=lines(path+"assignments.txt"),proofs=lines(path+"proofs.txt");
  require(seq==carry&&seq.size()==proofs.size());carry.clear();
  for(int i=0;i<int(seq.size());i++){
   int id=ids.at(seq[i].substr(0,seq[i].find_last_of(' ')));
   if(proofs[i]=="-"){carry.push_back(seq[i]);continue;}
   jobs[id]={seq[i],proofs[i]};small[id]=folder=="v3";
  }
 }
 require(carry.empty()&&jobs.size()==8400);
 if(argc==1)for(auto [k,v]:jobs)batch.push_back(k);
 else for(int i=1;i<argc;i++)batch.push_back(stoi(argv[i]));
 atomic<int> errors=0;
 const auto&tasks=as_const(jobs);const auto&kinds=as_const(small);
 #pragma omp parallel for schedule(dynamic)
 for(size_t u=0;u<batch.size();u++){
  int id=batch[u];auto start=chrono::steady_clock::now();
  try{
   auto& [row,program]=tasks.at(id);
   Reader r(id,program);
   r.solve(Input(row),kinds.at(id));
   auto& z=r.stats;
   double sec=chrono::duration<double>(chrono::steady_clock::now()-start).count();
   printf("%d OK %d %d %d %d %.3f %d\n",id,z.empty,z.paths,z.gaps,z.qs,sec,z.req);fflush(stdout);
  }catch(const exception&e){printf("%d FAIL %s\n",id,e.what());fflush(stdout);errors++;}
 }
 return errors?1:0;
}
