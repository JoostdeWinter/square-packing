// Targeted tests reuse the production update functions. No previous verdict is input.
#define main case_entry
#include "check.cc"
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

void test29(){
 State base{};for(int i=0;i<N;i++)base[i]=initial+i;
 for(int perm=0;perm<8;perm++){
  mask=0;Pt loc[N];int bin[N];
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
   mask|=bit(id);loc[id]=x;
   int k=0;while(k+1<B&&cut[k+1]*g<j*G)k++;
   bin[id]=k;
  }
  auto &s=space[0];s.start(base);
  auto test=[&](){
   each(i,mask)check(containsPoint(s.t[i]->p[bin[i]],loc[i]),"29 lost center");
  };
  searchMode=61189;test();
  check(!marks(s)&&!reduce(s,mask,12),"rejected feasible 29");test();
  for(int it=0;it<10;it++){
   Target tar=linePick(s);bits change=0;
   if(tar.axis>=0)for(auto r:tar.rank){
    int i=r.i;int a=tar.axis?loc[i].y:loc[i].x;
    int side=a<=tar.v-h[bin[i]]+1?-1:(a>=tar.v+h[bin[i]]-1)?1:0;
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
   check(!signpath::Check{}.check(s),"29 chain");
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
 }
 cout<<"PASS 8 rigid motions of a strict 29-square packing retained in the coarse, fine, wall and slab tests plus both chains\n";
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

int main(){
    gap=10000;
    init();armInit();slabs::init();signpath::init();
    auto all=masks();
    int fixed=0;
    for(auto m:all){mask=m;fixed+=symmetry()>=0;}
    check(fixed==45,"mirror count");
    cout<<"PASS 2751 classes, including 45 extra reflection cuts\n";
    knownPacking();lineTests();crossingTests();chainTests();test29();
}
