// Targeted checks for plus.cc. Build with GCC 14.2 and C++17.
#define main packing_driver_main
#include "plus.cc"
#undef main
#include <random>
static void require(bool b,const char* why){if(!b)throw runtime_error(why);}
static void compare_crossing(Pt a,Pt b,ll u,ll v){
    tmp.clear();crossing(a,b,u,v);
    auto bounds=[&](int x,int y){
        wide p=wide(x)*(v-u)+wide(y)*u;
        return pair<int,int>(int(p/v),int((p+v-1)/v));
    };
    auto [x,X]=bounds(a.x,b.x);
    auto [y,Y]=bounds(a.y,b.y);
    set<Pt> oracle={{x,y},{x,Y},{X,y},{X,Y}};
    require(oracle==set<Pt>(tmp.begin(),tmp.end()),"rational crossing");
}
static void setup(signpath::Check& c,const int y[6],int E,int ax,int rev){
    c.ax=ax;
    for(int i=0;i<6;i++){
        c.seq[i]=i;c.E[i]=E;c.signs[i]=3;
        int w=rev ? U-y[i] : y[i];
        c.b[i]={i*D,i*D,w,w};
        if(ax) {swap(c.b[i].x0,c.b[i].y0);swap(c.b[i].x1,c.b[i].y1);}
        c.Y[i]=w-(E*E+3)/4;c.Z[i]=w+(E*E+3)/4;
    }
}
int main(){
    geom();signpath::init();
    mt19937 gen(37);
    int count=0;
    for(ll u:{1LL,(1LL<<40)-1,1LL<<40,(1LL<<40)+1,26000000000000LL}){
        for(int i=0;i<4000;i++){
            auto coord=[&](){return int(gen()%(U+1));};
            Pt a={coord(),coord()},b={coord(),coord()};
            if(i%8==0){a.x=U;b.x=0;}
            if(i%8==1){a.y=0;b.y=U;}
            if(i%8==2)b.y=a.y;
            ll v=u+1+gen()%1000000;
            if(i%5==0)v=u;
            compare_crossing(a,b,u,v);++count;
        }
    }
    cout<<"PASS "<<count<<" outward crossing enclosures\n";
    int tall[6]={1000000,1000000,1000000,2100000,2100000,2100000};
    int arcs[6]={1000000,1080000,1080000,1950000,1950000,2050000};
    for(int ax:{0,1})for(int rev:{0,1}){
        signpath::Check c{};
        setup(c,tall,100,ax,rev);
        gap=5250;searchMode=61189;
        require(!c.twoarm(),"original exclusion before margin test");
        searchMode|=131072;
        require(c.twoarm(),"margin equality");
        gap=5249;require(!c.twoarm(),"margin short by one");
        setup(c,arcs,100,ax,rev);
        // Only the middle split qualifies. A[4] = 55000, all others 0.
        // Endpoint-weighted trapezoid sum = 55000 + 2*17400 = 89800.
        gap=225;require(c.twoarm(),"trapezoid first passing integer margin");
        gap=224;require(!c.twoarm(),"trapezoid last failing integer margin");
        gap=0;require(!c.twoarm(),"trapezoid at zero margin");
        // Compare rate to a quotient computed after reducing 1/1000 units.
        for(int e=0;e<=620;e++){
            int k=int(2000000000LL*(1000-e)/(2000000+e*e)+1000000000LL*e/(4000000+e*e));
            // Exact inequality (1+2 e K)^2(1+e^2) <= (1+2e-e^2)^2.
            wide left=1000000000LL+2LL*e*k,right=1000000+2000*e-e*e;
            require(left*left*(1000000+e*e)<=right*right*1000000000000LL,"rate upper");
            for(int d:{0,1}){
                int y[6];
                for(int i=0;i<6;i++)y[i]=D+(k+d)*i/5;
                setup(c,y,e,ax,rev);searchMode=61189|262144;
                require(c.blocked()==(d==0),"rate threshold");
            }
        }
    }
    cout<<"PASS 24 two-arm boundary checks, 4968 signed-path comparisons across axes and height reflections\n";
}
