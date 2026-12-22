// Derived from original/controls.cc, original/audit.cc and original/check.cc (MIT).
// The tests and the checker use the same compiled functions in separate processes.
#define main case_entry
#include "direct.cc"
#undef main

static void check(bool ok, const char* label) {
    if (!ok) throw runtime_error(label);
}

static bool containsPoint(const Poly& p, Pt x) {
    if (p.empty()) return false;
    auto b=bbox(p);
    if (x.x<b.x0||x.x>b.x1||x.y<b.y0||x.y>b.y1) return false;
    for (size_t j=0;j<p.size();j++) {
        Pt a=p[j],v=p[(j+1)%p.size()];
        if(det(v-a,x-a)<0) return false;
    }
    return true;
}

static void knownPacking() {
    // Side 1 at spacing 1.1. The closed unit squares are strictly apart.
    mask=0;
    State base{};
    Pt actual[N];
    for(int i=0;i<N;i++)base[i]=initial+i;
    for(int u=0;u<5;u++)for(int v=0;v<5;v++){
        Pt x={800000+1100000*u,800000+1100000*v};
        int best=U,id=-1;
        for(int j=0;j<N;j++){
            Pt delta=x-mark[j];
            int dist=max(abs(delta.x),abs(delta.y));
            if(dist<best){best=dist;id=j;}
        }
        check(id>=0&&best<=D/2&&!(mask&bit(id)),"positive owner");
        mask|=bit(id);actual[id]=x;
    }
    auto& s=space[0];s.start(base);
    auto test=[&](){
        each(j,mask) check(containsPoint(s.t[j]->p[0],actual[j]),"lost feasible centre");
    };
    test();
    check(!reduce(s,mask,12),"feasible packing rejected");
    test();
    for(int turns=0;turns<4;turns++){
        int ax=turns%2,v=(turns<2?1100000:4200000);
        bits dirty=0;
        each(j,mask){
            int coord=ax?actual[j].y:actual[j].x;
            int side=(coord<=v-h[0]+1)?-1:(coord>=v+h[0]-1)?1:0;
            if(bandCut(s,j,ax,v,side))dirty|=bit(j);
            check(s.t[j]->live,"lost positive tile");
        }
        check(!reduce(s,dirty,4),"positive chord control");
        test();
    }
    check(__builtin_popcountll(mask)==25,"count");
    cout<<"PASS 25 feasible centres retained through propagation and four line restrictions\n";
}

static void lineTests(){
    State base{};
    Tile t[6];
    mask=63;
    for(int j=0;j<6;j++){
        t[j].p[0]={{D,500000+j*D}};t[j].refresh();base[j]=t+j;
    }
    auto&s=space[1];s.start(base);bits todo=0;
    check(cap5(s,todo),"six common intervals missed");
    t[5].p[0]={{D+2*h[0],5500000}};t[5].refresh();s.start(base);
    check(!cap5(s,todo),"endpoint-only contact counted as strict");
    t[5].p[0]={{D+2*h[0]-1,5500000}};t[5].refresh();s.start(base);
    check(cap5(s,todo),"one-unit overlap missed");
    cout<<"PASS strict chord bounds, tied endpoints and one-unit overlap\n";
}

static void crossingTests(){
    Poly box={{0,0},{9,0},{9,9},{0,9}}, result;
    Ban b{};b.n=1;b.f[0]={{2,0},9};
    check(b.remove(box,result),"no clipping");
    check(containsPoint(result,{4,0})&&containsPoint(result,{9,9})&&!containsPoint(result,{3,0}),"outward rounding");
    b.f[0].c=18;
    check(b.remove(box,result)&&result.size()==2&&containsPoint(result,{9,5}),"lost boundary");
    b.f[0].c=19;
    check(b.remove(box,result)&&result.empty(),"empty case");
    cout<<"PASS rational exit, boundary segment and empty polygon\n";
}

static void directions_and_radii(){
 ll samples=0,radii=0;
 for(int k=0;k<B;k++)for(int j=16*cut[k];j<=16*cut[k+1];j++){
   ll x=4096LL*4096-ll(j)*j,y=8192LL*j,d=4096LL*4096+ll(j)*j;
   check(1000LL*min(x,y)<=signpath::slope[k]*max(x,y),"nearest slope bound");
   for(int a=0;a<4;a++){
     int p=(k+a*B)%R,q=(p+1)%R;
     bool line=(x>=y)^(a%2==1);
     check(axischoice::keep[!line][p]&&axischoice::keep[!line][q],"lost axis endpoint");
   }
   for(int s=0;s+1<bends::M;s++)for(int t=0;t<=5;t++){
     int z=(5-t)*bends::knot[s]+t*bends::knot[s+1];
     ll direct=ll(D)*(abs(5000*x+z*y)+abs(5000*y-z*x));
     ll prop=(5-t)*bends::baseH[k][s]+t*bends::baseH[k][s+1];
     check(prop*d<=direct,"width bound at sample slope");
     samples++;
   }
   for(int v=0;v<=D;v+=2000){
     int r=markband::radius(k,v,v);
     auto has=[&](int dy){
       return 2*abs(r*x+dy*y)<=D*d&&2*abs(-r*y+dy*x)<=D*d;
     };
     check(has(-v)||has(D-v),"lost integer mark at line radius");
     radii++;
   }
 }
 cout<<"PASS "<<samples<<" projected widths and "<<radii<<" mark radii at rational angles\n";
}
struct AxisFrame{ll c,s,d;};
static int witness(AxisFrame a,AxisFrame b,Pt w){
 auto ab=[](wide x){return x<0?-x:x;};
 for(int r=0;r<2;r++){
    wide h=ab(wide(a.c)*b.c+wide(a.s)*b.s)+ab(wide(a.c)*b.s-wide(a.s)*b.c);
    wide q=2*ab(wide(a.c)*w.x+wide(a.s)*w.y)*b.d;
    if(q>wide(D)*(wide(a.d)*b.d+h))return abs(a.c)>=abs(a.s)?0:1;
    ll c=a.c;a.c=-a.s;a.s=c;
 }
 return -1;
}
void test29(){
 State base{};for(int i=0;i<N;i++)base[i]=initial+i;
 for(int perm=0;perm<8;perm++){
  mask=0;Pt loc[N];int bin[N];AxisFrame axes[N];
  for(int z=0;z<29;z++){
   Pt x;ll j,g;
   if(!(cin>>x.x>>x.y>>j>>g))throw runtime_error("truncated control");
   if(j<0||j>g||g>150000||!g||x.x<0||x.x>U||x.y<0||x.y>U)throw runtime_error("invalid control");
   ll c=g*g-j*j,si=2*g*j,small=INF;int id=-1;
   for(int i=0;i<N;i++){
    auto p=x-mark[i];
    ll d=max(abs(c*p.x+si*p.y),abs(c*p.y-si*p.x));
    if(d<small){small=d;id=i;}
   }
   if(id<0||small>D/2*(g*g+j*j)||(mask&bit(id)))throw runtime_error("control mark");
   mask|=bit(id);loc[id]=x;axes[id]={c,si,g*g+j*j};
   int k=0;while(k+1<B&&cut[k+1]*g<j*G)k++;
   bin[id]=k;
  }
  auto &s=space[0];s.start(base);memset(s.denied,0,sizeof(s.denied));
  auto test=[&](){
   each(i,mask)check(containsPoint(s.t[i]->p[bin[i]],loc[i]),"29 lost center");
  };
  searchMode=454405;test();
  check(!marks(s)&&!reduce(s,mask,12),"rejected feasible 29");test();
  bits change0=0;
  each(i,mask)each(j,mask)if(i<j){
    int a=witness(axes[i],axes[j],loc[i]-loc[j]);
    if(a<0)a=witness(axes[j],axes[i],loc[i]-loc[j]);
    check(a>=0,"control pair not strictly disjoint");
    if(!(bit(j)&nearBy[i]))continue;
    s.denied[1-a][i]|=bit(j);s.denied[1-a][j]|=bit(i);
    check(!axischoice::trim(s,i,j,a,change0)&&!axischoice::trim(s,j,i,a,change0),"29 axis restriction");
  }
  test();
  for(int it=0;it<10;it++){
   Target tar=linePick(s);bits change=0;
   if(tar.axis>=0)for(auto r:tar.rank){
    int i=r.i;int a=tar.axis?loc[i].y:loc[i].x;
    int side=a<=tar.v-s.t[i]->pos[tar.axis][bin[i]]+1?-1:(a>=tar.v+s.t[i]->neg[tar.axis][bin[i]]-1)?1:0;
    if(bandCut(s,i,tar.axis,tar.v,side))change|=bit(i);
   }
   int delta=200000>>it;
   each(i,mask){
    int ax=it%2,v=ax?loc[i].y:loc[i].x;
    if(s.cut({int(i),2*ax,v-delta},1))change|=bit(i);
    if(s.cut({int(i),2*ax,v+delta},0))change|=bit(i);
   }
   check(!reduce(s,change,6),"29 lost band");test();
   bits work=0;
   check(!armPass(s,work),"29 wall");test();
   check(!slabs::visit(s,work),"29 slab");test();
   check(!markband::hall(s,0,work)&&!markband::hall(s,1,work),"29 Hall scan");test();
   check(!signpath::Check{}.check(s),"29 chain");
   check(!bends::Solver{}.check(s,work),"29 profile");test();
  }
  each(i,mask){
   Tile&z=s.edit(i);
   each(k,z.live)if(abs(int(k)-bin[i])>2)z.p[k].clear();
   z.refresh();
  }
  test();
  check(!fine::tighten(s,9,10),"29 fine");test();
  check(!reduce(s,mask,18),"29 final");test();
  check(!signpath::Check{}.check(s),"29 final chain");
  bits edits=0;
  check(!bends::Solver{}.check(s,edits),"29 final profile");test();
 }
 cout<<"PASS 8 rigid motions of a strict 29-square packing retained in the coarse, fine, wall and slab tests plus the old and new chain tests\n";
}

// A level crossing with room for an excursion in just one sign.
// The two local rows fit the common reference-height test.
static void chainTests(){
    using namespace signpath;
    Check c{};
    c.ax=0;
    for(int i=0;i<6;i++){
        c.seq[i]=i;c.E[i]=100;c.signs[i]=2;
        int y=i==0?1000000:i==5?1950000:1450000;
        c.b[i]={i*D,i*D,y,y};
        c.Y[i]=y-2500;c.Z[i]=y+2500;
    }
    check(c.blocked(),"negative sign missed");
    for(int i=0;i<6;i++)c.signs[i]=1;
    check(!c.blocked(),"positive excursion ignored");
    check(c.twoarm(),"two arms missed");
    c.Z[5]=2000000;
    check(!c.twoarm(),"missing reference height overlooked");
    c.Z[5]=1952500;c.ax=1;
    for(int i=0;i<6;i++){
        Box& p=c.b[i];swap(p.x0,p.y0);swap(p.x1,p.y1);
    }
    check(c.blocked(),"axis exchange");
    check(c.twoarm(),"two arms axis exchange");
    cout<<"PASS signed excursions, common height and exchanged axes\n";
}

#ifdef RANK_SPAN
void rank_controls(){
    auto save=mask;mask=bit(30)-1;
    Layer state;
    unsigned seed=781235;
    auto random_bound=[&](int n){
       seed=seed*1664525u+1013904223u;
       return int((seed>>2)%unsigned(n));
    };
    ll cases=0,inside=0;
    for(int rep=0;rep<180;rep++){
      for(int i=0;i<30;i++){
         int x=i/5*D+D/2,y=(i%6)*D+D/2;
         int rx=110000+random_bound(160000),ry=110000+random_bound(160000);
         auto&t=state.storage[i];state.t[i]=&t;
         t.total={x-random_bound(rx),x+random_bound(rx),y-random_bound(ry),y+random_bound(ry)};
      }
      rankcut::Interval test[N][2]{};
      for(int a:{0,1}){
         rankcut::bounds(state,a,test);
         for(int i=0;i<30;i++){
           auto b=state.t[i]->total;int l=lo(b,a),r=hi(b,a);
           auto [u,v]=test[i][a];
           for(int t:{l,r,(l+r)/2,u-1,u,u+1,v-1,v,v+1}){
             if(t<l||t>r)continue;
             int low[30],high[30];
             for(int j=0;j<30;j++){
               low[j]=i==j?t:lo(state.t[j]->total,a);
               high[j]=i==j?t:hi(state.t[j]->total,a);
             }
             sort(low,low+30);sort(high,high+30);
             bool narrow=true;
             for(int h=0;h<30;h+=5)narrow&=high[h+4]-low[h]<=rankcut::W;
             check(narrow==(u<=t&&t<=v),"conditional rank interval");
             inside+=narrow;cases++;
           }
         }
      }
    }
    check(inside>0&&inside<cases,"rank examples");
    cout<<"PASS "<<cases<<" rank interval checks against full sorting, "<<inside<<" narrow\n";
    mask=save;
}
#endif
void check_controls(){
    gap=0;
    init();armInit();slabs::init();signpath::init();bends::setup();
    auto all=masks();
    int fixed=0;
    for(auto m:all){mask=m;fixed+=symmetry()>=0;}
    check(fixed==45,"mirror count");
    cout<<"PASS 2751 classes, including 45 extra reflection cuts\n";
    knownPacking();lineTests();crossingTests();chainTests();
    markband::enabled=true;axischoice::init();markband::prep();
    directions_and_radii();
    for(auto&t:initial)t.refresh();
    test29();
    #ifdef RANK_SPAN
    rank_controls();
    #endif
}


void insist(bool ok,const char* why){if(!ok)throw runtime_error(why);}

// Sample angle values with denominator 4096. Check supports by direct products,
// without calling the endpoint or diagonal minimum or maximum functions.
void angular(){
 ll frames=0,normals=0,shifts=0;
 for(int k=0;k<B;k++){
  for(int j=16*cut[k];j<=16*cut[k+1];j++){
   ll x=4096LL*4096-ll(j)*j,y=8192LL*j,d=4096LL*4096+ll(j)*j;
   ll w=x+y,c=max(x,y),s=min(x,y);
   insist(wide(2)*radiusMin[k]*d<=wide(D)*w,"wall radius");
   insist(wide(2)*slabs::rad[k]*d>=wide(D)*w,"outer radius");
   insist(wide(2)*h[k]*d*d<=wide(D)*(d*d+w*d-w*w),"chord depth");
   for(int a:{0,1,12345,200000,499999,500000}){
    int r=reach(k,a);
    insist(wide(2)*r*d<=wide(D)*w && wide(2)*r*c<=wide(D)*d+wide(2)*s*a,"reach");
    shifts++;
   }
   for(int n=0;n<R;n++){
    Pt e=norm[n];
    ll p=x*e.x+y*e.y,q=x*e.y-y*e.x;
    insist(wide(2)*lam[k][n]*d<=wide(D)*(abs(p)+abs(q)),"support");
    normals++;
   }
   frames++;
  }
 }
 cout<<"Angle and endpoint checks "<<frames<<", supports "<<normals<<", reach bounds "<<shifts<<"\n";
}

// Construct the complete list from the rule for one ordered pair of bins.
// For a source with several bins, intersect their forbidden regions. The
// direct list has no redundant-plane filtering or vector prefilter.
void compare_removal(){
 ll n=0,ncut=0,ngone=0;
 for(int j=0;j<N;j++)for(int scenario=0;scenario<3;scenario++){
  Tile s=initial[j];
  if(scenario==2){
   for(int l=0;l<B;l++)s.p[l].clear();
   s.p[0]={mark[j]};s.refresh();
  }else if(scenario==1) {
   for(int l=0;l<B;l++)if(((l*13+j*3)%11)>=4)s.p[l].clear();
   s.refresh();
  }
  insist(s.live,"test source");
  ll m[B][R];
  each(l,s.live)for(int r=0;r<R;r++){
   m[l][r]=INF;
   for(Pt v:s.p[l])m[l][r]=min(m[l][r],dot(norm[r],v));
  }
  arcs.start(s);arcs.coarse();
  for(int k=0;k<B;k++){
   ll rhs[R];fill_n(rhs,R,INF);
   each(l,s.live)for(int a=0;a<4;a++)for(int e=0;e<2;e++){
    int u=(l+a*B+e)%R,v=(k+a*B+e)%R;
    rhs[u]=min(rhs[u],m[l][u]+mid[l][e]+lam[k][u]);
    rhs[v]=min(rhs[v],m[l][v]+mid[k][e]+lam[l][v]);
    if(int(l)==k)rhs[u]=min(rhs[u],m[l][u]+2*mid[k][e]);
   }
   HP f[R];int nf=0;
   for(int r=0;r<R;r++)if(rhs[r]<INF)f[nf++]={norm[r],rhs[r]};
   insist(nf>=8,"empty reference list");
   arcs.make(k);
   auto&op=arcs.bans[k];
   for(int i=0;i<N;i++)if(i!=j||scenario==2){
    const Poly &p=initial[i].p[k];
    if(p.empty())continue;
    Box b=bbox(p);
    Poly a,z;
    bool ref=Ban::apply(p,a,f,nf);
    bits env[4];
    bool fast=arcs.envelope(initial[i].total,env)&&arcs.possible(k,b)&&op.possible(b)&&op.remove(p,z,b,env);
    insist(ref==fast && (!ref||a==z),"optimized clipping disagrees");
    n++;ncut+=ref;ngone+=ref&&a.empty();
   }
  }
 }

 cout<<"Direct vs optimized clipping "<<n<<", changed "<<ncut<<", emptied "<<ngone<<"\n";
 insist(ncut>0 && ngone>0 && ncut<n,"trivial tests");
}

void slabs_and_walls(){
 // Three centres on a common line. The first two unit chords force a
 // rectangle close to x=1.6. A fourth tile at x=1.6 and disjoint from
 // that common band must be left alone. Test all four directions.
 for(int axis=0;axis<2;axis++)for(int rev=0;rev<2;rev++){
  auto pt=[&](int a,int b){if(rev)a=U-a;return axis?Pt{b,a}:Pt{a,b};};
  Tile a[4]; State q{};
  mask=15;
  for(int i=0;i<4;i++){
   a[i].p[0]={pt(i==0?550000:i==1?1600000:i==2?2700000:1600000,i<3?1400000:2900000)};
   a[i].refresh();q[i]=a+i;
  }
  Layer s{};s.start(q);bits work=0;
  insist(!armPass(s,work)&&!slabs::sweep(s,axis,rev,work),"feasible strip");
  for(int i=0;i<4;i++)insist(s.t[i]->p[0]==a[i].p[0],"feasible centre changed");
  // Move tile 4 into the rectangle, but don't include it in the band
  // group. The forced-group test acts on this deliberately impossible state.
  auto &bad=s.edit(3);bad.p[0]={pt(1620000,1400000)};bad.refresh();
  Box box;
  auto l=pt(1570000,1300000),r=pt(2000000,1500000);
  box={min(l.x,r.x),max(l.x,r.x),min(l.y,r.y),max(l.y,r.y)};
  insist(slabs::draw(s,3,box,work),"missed occupied rectangle");
  s.start(q);work=0;
  auto &t=s.edit(2);
  t.p[0]={pt(2250000,1400000),pt(2800000,1400000)};t.refresh();
  insist(!armPass(s,work)&&s.t[2]->live,"lost feasible wall interval");
  int edge=rev?U-hi(s.t[2]->total,axis):lo(s.t[2]->total,axis);
  insist(edge==2*D+gap+D/2,"wall cut position");
 }
 cout<<"Occupied rectangle and wall controls in four directions\n";
}
void check_audit(){
 cout<<unitbuf;
 gap=10000;
 init();armInit();slabs::init();
 angular();compare_removal();slabs_and_walls();
 cout<<"PASS additional checks on mesh "<<B<<"\n";
}

// Compare the new fine update to the original literal evaluator.
namespace fine{
bool reference_use(const List&src,List&tgt,int& score){
 HP lin[RMAX];int ids[RMAX];
 int sz=0;
 for(auto&z:src)if(!z.p.empty()){
  for(int j:{0,1}){
   Pt n=z.e[j].v;
   for(int a=0;a<4;a++,n=rot(n)){
    if(sz>=RMAX)throw runtime_error("fine source");
    lin[sz]={n,small(n,z)+z.w[j]};ids[sz]=2*z.g+j;sz++;
   }
  }
 }
 if(!sz)throw runtime_error("fine source");
 static Poly out;
 bool alive=false;
 for(auto&z:tgt)if(!z.p.empty()){
  auto t=bbox(z.p);
  HP h[8+RMAX];int count=0;
  auto keep=[&](Pt a,ll c){
   if(dot(a,{a.x>0?t.x1:t.x0,a.y>0?t.y1:t.y0})>=c)h[count++]={a,c};
  };
  for(int j:{0,1}){
   Pt n=z.e[j].v;
   for(int a=0;a<4;a++,n=rot(n)){
    ll c=INF;
    for(auto &s:src)if(!s.p.empty()){
     ll b=small(n,s);
     c=min(c,b+z.w[j]+(s.g==z.g?z.w[j]:val(2*z.g+j,s,n)));
    }
    keep(n,c);
   }
  }
  for(int k=0;k<sz;k++)keep(lin[k].a,lin[k].c+val(ids[k],z,lin[k].a));
  if(!count){z.p.clear();score+=40000;}
  else if(Ban::apply(z.p,out,h,count)&&out!=z.p){
   z.p.swap(out);
   if(z.p.empty())score+=40000;
   else{
    auto b=bbox(z.p);score+=max(0,b.x0-t.x0+t.x1-b.x1+b.y0-t.y0+t.y1-b.y1);
   }
  }
  if(!z.p.empty())alive=true;
 }
 return alive;
}

void differential(){
 int comparisons=0,changed=0;
 for(int i=0;i<N;i++)each(j,nearBy[i]){
  List src,tgt;
  auto sample=[](int index,List&g,int step){
   const auto& t=initial[index];
   each(k,t.live)if((index+int(k))%step==0){
    for(int u=0;u<parts(k);u++){
     g.emplace_back();g.back().init(k,u,t.p[k]);
     if(g.back().p.empty())g.pop_back();
    }
   }
  };
  sample(i,src,6);sample(int(j),tgt,7);
  if(src.empty()||tgt.empty())continue;
  auto copy=tgt;
  int pre=0,post=0;
  bool left=reference_use(src,copy,pre),right=use(src,tgt,post);
  insist(left==right&&pre==post&&copy.size()==tgt.size(),"different fine outcome");
  for(size_t u=0;u<tgt.size();u++)insist(tgt[u].p==copy[u].p,"different fine polygon");
  comparisons++; changed+=(pre>0);
 }
 insist(changed>0&&comparisons>changed,"insufficient fine checks");
 cout<<"PASS original vs optimized fine updates on "<<comparisons<<" pairs, "<<changed<<" positive scores\n";
}
}
int main(int argc,char** argv){
 if(argc==2&&string(argv[1])=="controls"){check_controls();return 0;}
 if(argc==2&&string(argv[1])=="audit"){check_audit();fine::differential();return 0;}
 return case_entry(argc,argv);
}
