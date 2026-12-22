namespace quad{


struct Oct {
 int x0,x1,y0,y1,a0,a1,b0,b1;
 static Oct from(const Poly &p){
  auto q=bbox(p);
  Oct a={q.x0,q.x1,q.y0,q.y1,2*U+1,-1,U+1,-U-1};
  for(auto z:p){
   a.a0=min(a.a0,z.x+z.y);a.a1=max(a.a1,z.x+z.y);
   a.b0=min(a.b0,z.x-z.y);a.b1=max(a.b1,z.x-z.y);
  }
  return a;
 }
 Oct rot()const{
  return {U-y1,U-y0,x0,x1,U+b0,U+b1,U-a1,U-a0};
 }
 bool meets(const Oct&o)const{
  return x0<=o.x1&&x1>=o.x0&&y0<=o.y1&&y1>=o.y0&&a0<=o.a1&&a1>=o.a0&&b0<=o.b1&&b1>=o.b0;
 }
};
struct Work{bits pos[3];};
Work memo[N];
vector<bits> allowed;

// Root enclosures for alternative views. Recompute the same guarded
// rules without any owner reflection cut. Within one view take the
// union over all possible masks and matching edges before clipping.

struct View {
 bits w,live[N]{};
 Oct o[N][B];
};
bits neighbor[3][N];
ll cuts=0,steps=0,hits=0,trials=0, passTicks=0, reductions=0;
// These are algorithm settings, shared by every job in a batch.
constexpr int period=2,maxiter=4,cutvariant=1,ar=13,admit=3000;
int group=1;
struct Group{
 vector<bits> labels;
 View aux[3];
};
vector<unique_ptr<View>> cache;
vector<bits> built;
vector<unique_ptr<Group>> groups;
// Both paths collect the same clipping information. For longer prefixes,
// use common bounds to avoid repeating the same interval comparisons.
bool shared;
struct Hulls{
 bits live[N];
 Oct outer[N][B],inner[N][B];
} pre[3];
bits valid[3][N][N];
Pt moved[4][N];
Oct enclose(Oct x,Oct y){
 return {min(x.x0,y.x0),max(x.x1,y.x1),min(x.y0,y.y0),max(x.y1,y.y1),min(x.a0,y.a0),max(x.a1,y.a1),min(x.b0,y.b0),max(x.b1,y.b1)};
}
Oct common(Oct x,Oct y){
 return {max(x.x0,y.x0),min(x.x1,y.x1),max(x.y0,y.y0),min(x.y1,y.y1),max(x.a0,y.a0),min(x.a1,y.a1),max(x.b0,y.b0),min(x.b1,y.b1)};
}
// Include every half-tick point. The lower half-sums are rounded down
// for nonnegative input, and bounded by X,Y >= 0 for negative input.
Box tight(Oct z){
 auto [X,u,Y,v1,P,p,Q,q]=z;
 return {max({X,P-v1,Q+Y,(P+Q)/2}),min({u,p-Y,q+v1,(p+q+1)/2}),
         max({Y,P-u,X-q,(P-q)/2}),min({v1,p-X,u-Q,(p-Q+1)/2})};
}
bool live(Box b){return b.x0<=b.x1&&b.y0<=b.y1;}
void prep(bits w){
 built.push_back(w);
 State state{};
 for(int j=0;j<N;j++)state[j]=initial+j;
 auto&s=space[90];s.start(state);mask=w;
 if(marks(s)||reduce(s,mask,ar)){
  cache.emplace_back(nullptr);return;
 }
 cache.push_back(make_unique<View>());auto&v=*cache.back();v.w=w;
 each(j,w){
  auto&t=*s.t[j];v.live[j]=t.live;
  each(k,t.live)v.o[j][k]=Oct::from(t.p[k]);
 }
}
void init(int idx){
 ifstream f("order");
 auto masks=::masks();
 vector<int> used(masks.size(),0);
 int i,count=0;
 bool before=true;allowed.clear();
 while(f>>i){
  if(used.at(i)++)throw runtime_error("order");
  ++count;
  if(before){
   bits w=masks.at(i),rev=0;
   each(j,w)rev|=bit(30-3*(j/3)+j%3);
   allowed.push_back(w);
   if(w!=rev)allowed.push_back(rev);
  }
  if(i==idx)before=false;
 }
 if(!f.eof()||before||count!=int(masks.size()))throw runtime_error("order length");
 group=1;
 if(!period)return;
 if(group<1||ar<1||ar>100)throw runtime_error("settings");
 bits actual=mask;
 while(cache.size()<allowed.size())prep(allowed[cache.size()]);
 group=max(group,(int(allowed.size())+1023)/1024);
 groups.clear();
 for(int start=0;start<int(allowed.size());start+=group){
   auto one=make_unique<Group>();
   for(int z=start;z<int(allowed.size())&&z<start+group;z++){
    if(allowed[z]!=built.at(z))throw runtime_error("order changed");
    if(!cache[z])continue;
    auto&v=*cache[z];
    if(allowed[z]!=v.w)throw runtime_error("bad cache");
    one->labels.push_back(v.w);
    each(j,v.w)each(k,v.live[j]){
      Oct x=v.o[j][k];
      for(int a=0;a<3;a++){
        x=x.rot();
        auto&u=one->aux[a];
        if(u.live[j]&bit(k))u.o[j][k]=enclose(u.o[j][k],x);
        else{u.live[j]|=bit(k);u.o[j][k]=x;}
        u.w|=bit(j);
      }
    }
   }
   if(!one->labels.empty())groups.emplace_back(move(one));
 }
 shared=gap==0 || allowed.size()>64;
 if(shared)for(int a=0;a<3;a++){
  auto&c=pre[a];fill_n(c.live,N,0);
  for(auto&gp:groups){
   auto&v=gp->aux[a];
   each(j,v.w)each(k,v.live[j]){
    auto&x=v.o[j][k];
    if(c.live[j]&bit(k)){
     c.outer[j][k]=enclose(c.outer[j][k],x);
     c.inner[j][k]=common(c.inner[j][k],x);
    }else{
     c.outer[j][k]=c.inner[j][k]=x;
     c.live[j]|=bit(k);
    }
   }
  }
 }
 for(int j=0;j<N;j++){
  Pt p=mark[j];moved[0][j]=p;
  for(int a=0;a<3;a++){
   p={U-p.y,p.x};moved[a+1][j]=p;
   for(int i=0;i<N;i++){
    auto z=p-mark[i];
    if(dot(z,z)>2LL*D*D)continue;
    neighbor[a][i]|=bit(j);
    for(int k=0;k<B;k++){
     auto l=frame(cut[k],G),r=frame(cut[k+1],G);
     // If the same signed component exceeds the side at both endpoints,
     // it exceeds the side throughout the angular interval.
     if((dot(l.v,z)>ll(D)*l.den&&dot(r.v,z)>ll(D)*r.den)||
        (dot(l.v,z)<-ll(D)*l.den&&dot(r.v,z)<-ll(D)*r.den)||
        (det(l.v,z)>ll(D)*l.den&&det(r.v,z)>ll(D)*r.den)||
        (det(l.v,z)<-ll(D)*l.den&&det(r.v,z)<-ll(D)*r.den))continue;
     valid[a][i][j]|=bit(k);
    }
   }
  }
 }
 if(getenv("COUNTS"))cerr<<"allowed "<<allowed.size()<<" groups "<<groups.size()<<" ar "<<ar<<"\n";
 mask=actual;bands=emptyN=0;
}
// In one rotated view keep only edges that can occur in a perfect
// matching for at least one of the classes being considered.
struct Matching {
 bits edges[N], seen;
 int owner[N], mate[N];
 bool augment(int i){
  bits q=edges[i]&~seen;
  while(q){
   int j=__builtin_ctzll(q);
   seen|=bit(j);
   if(owner[j]<0||augment(owner[j])){
    owner[j]=i;mate[i]=j;return true;
   }
   q&=~seen;
  }
  return false;
 }
 bool solve(int a,bits w,bits *keep){
  fill_n(owner,N,-1);
  each(i,mask){
   edges[i]=memo[i].pos[a]&w;
   if(!edges[i])return false;
  }
  each(i,mask){
   seen=0;
   if(!augment(i))return false;
  }
  // Direct each matched mark to all choices of its owner.
  // A candidate edge belongs to a permutation iff it closes a cycle.
  bits reach[N];
  each(j,w)reach[j]=edges[owner[j]];
  each(j,w)each(k,w)if(reach[k]&bit(j))reach[k]|=reach[j];
  each(i,mask)each(j,edges[i]){
   if(reach[j]&bit(mate[i]))keep[i]|=bit(j);
  }
  return true;
 }
};

struct Option{int id;bits w;};
vector<Option> candidates[100][3];
template<bool aggregate>
bool passImpl(Layer&s,int d,bits&todo){
 static Oct now[N][B];static Box join[N][B];
 static bits bins[N][N];
 static bits unionBin[N],saturated[N];
 static bits always[N][N],conditional[N][N];
 ++steps;
 for(int a=0;a<3;a++){
  each(i,mask){
   auto&t=*s.t[i];unionBin[i]=saturated[i]=0;
   each(k,t.live)now[i][k]=Oct::from(t.p[k]);
   auto&c=pre[a];
   if(aggregate)each(j,neighbor[a][i]){
    bits sure=0,maybe=0;
    each(k,t.live&c.live[j]&valid[a][i][j]){
     auto&p=now[i][k];
     if(!p.meets(c.outer[j][k]))continue;
     // This is a conjunction of eight inequalities against extrema.
     // It is valid even if the inner bounds themselves are inconsistent.
     if(p.meets(c.inner[j][k]))sure|=bit(k);
     else maybe|=bit(k);
    }
    always[i][j]=sure;conditional[i][j]=maybe;
   }
  }
  auto &cand=candidates[d][a];int m=0;
  for(int off=0;off<int(cand.size());){
    int id=cand[off].id,top=off;
    while(top<int(cand.size())&&cand[top].id==id)top++;
    auto&v=groups[id]->aux[a];
    bits touched=0;bool bad=false;
    each(i,mask){
     auto&t=*s.t[i];bits adj=0;
     each(j,neighbor[a][i]&v.w){
      bits b=aggregate?(always[i][j]&v.live[j]):0;
      bits test=aggregate?conditional[i][j]:(t.live&valid[a][i][j]);
      each(k,v.live[j]&test){
       auto &p=now[i][k];auto&q=v.o[j][k];
       if(p.meets(q))b|=bit(k);
      }
      if(b){adj|=bit(j);bins[i][j]=b;}
     }
     if(!adj){bad=true;break;}
     touched|=adj;
     memo[i].pos[a]=adj;
    }
    int first=m;
    bits kept[N]{};
    for(int z=off;z<top;z++){
      ++trials;bits w=cand[z].w;Matching match;
      if(bad||(w&~touched)||!match.solve(a,w,kept)){++hits;continue;}
      cand[m++]=cand[z];
    }
    off=top;if(first==m)continue;
    each(i,mask)each(j,kept[i]){
     each(k,bins[i][j]&~saturated[i]){
      auto &x=join[i][k];auto&y=v.o[j][k];auto&t=now[i][k];
      Box b={y.x0,y.x1,y.y0,y.y1};
      if(cutvariant)b=tight(common(t,y));
      if(!live(b))continue;
      if(unionBin[i]&bit(k)){
       x.x0=min(x.x0,b.x0);x.x1=max(x.x1,b.x1);
       x.y0=min(x.y0,b.y0);x.y1=max(x.y1,b.y1);
      }else{x=b;unionBin[i]|=bit(k);}
      if(aggregate&&x.x0<=t.x0&&x.x1>=t.x1&&x.y0<=t.y0&&x.y1>=t.y1)saturated[i]|=bit(k);
     }
    }
  }
  cand.resize(m);if(!m){++cuts;return true;}
  each(i,mask){
   Tile&t=*s.t[i];bool dirty=false;int amt=0;
   each(k,t.live){
    if(!(unionBin[i]&bit(k))){s.edit(i).p[k].clear();dirty=true;amt=D;continue;}
    const Box&b=join[i][k];auto x=t.bounds[k];
    if(b.x0>x.x0||b.x1<x.x1||b.y0>x.y0||b.y1<x.y1){
     auto&p=s.edit(i).p[k];
     amt=max({amt,b.x0-x.x0,x.x1-b.x1,b.y0-x.y0,x.y1-b.y1});
     dirty|=crop(p,1,b.x0);dirty|=crop(p,0,b.x1);
     dirty|=crop(p,3,b.y0);dirty|=crop(p,2,b.y1);
    }
   }
   if(dirty){
    auto&u=*s.t[i];u.refresh();
    if(!u.live){++cuts;return true;}
    if(amt>=admit)todo|=bit(i);
   }
  }
 }
 return false;
}
bool pass(Layer&s,int d,bits&todo){
 return shared?passImpl<true>(s,d,todo):passImpl<false>(s,d,todo);
}
bool filter(Layer&s,int d){
 if(!period)return false;
 for(int a=0;a<3;a++){
  if(d)candidates[d][a]=candidates[d-1][a];
  else{
   candidates[d][a].clear();
   for(int j=0;j<int(groups.size());j++)for(bits w:groups[j]->labels)candidates[d][a].push_back({j,w});
  }
 }
 if(d%period!=0)return false;
 for(int r=0;r<(d?1:maxiter);r++){
  bits todo=0;
  auto t=clock();bool bad=pass(s,d,todo);passTicks+=clock()-t;
  if(getenv("TRACE"))cerr<<"trace "<<nodes<<" "<<d<<" "<<candidates[d][0].size()<<" "<<candidates[d][1].size()<<" "<<candidates[d][2].size()<<" "<<bad<<" "<<__builtin_popcountll(todo)<<"\n";
  if(bad){bands++;return true;}
  if(!todo)break;
  ++reductions;
  if(reduce(s,todo,d?3:rootRounds))return true;
 }
 return false;
}
}
