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
    // Side 1.1 at spacing 1.1. The closed unit squares are strictly apart.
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

int main(){
    init();
    auto all=masks();
    int fixed=0;
    for(auto m:all){mask=m;fixed+=symmetry()>=0;}
    check(fixed==18,"mirror count");
    cout<<"PASS 273 classes, including 18 fixed by reflection\n";
    knownPacking();lineTests();crossingTests();
}
