// Standalone tests for the mandatory-level cut. Compile beside plus.cc.
// Synthetic chains exercise the local decision, without assuming a packing.
#define main packing_driver_main
#include "plus.cc"
#undef main
#include <random>

namespace test_mandatory {
void require(bool ok,const char* why){if(!ok)throw runtime_error(why);}

int lower[B],upper[B];
vector<int> usable;
void angles(){
    // Outward bounds by rational endpoint values, plus any interior maximum.
    for(int k=0;k<B;k++){
        lower[k]=1000;
        for(int p:{cut[k],cut[k+1]}){
            ll x=ll(G-p)*(G+p),y=2LL*p*G;
            ll a=1000*min(x,y),b=max(x,y);
            lower[k]=min(lower[k],int(a/b));
            upper[k]=max(upper[k],int(a/b+(a%b!=0)));
        }
        auto diagonal=[](int p){return (G+p)*(G+p)-2*G*G;};
        if(diagonal(cut[k])<=0 && diagonal(cut[k+1])>=0)upper[k]=1000;
        require(lower[k]==signpath::lowSlope[k] && upper[k]==signpath::slope[k],"bin bounds");
        if(upper[k]<=440)usable.push_back(k);
    }
    require(lower[2]==15 && upper[2]==24 && lower[3]==23,"reference knots");
}

// Use nonconsecutive marker indices and reflect or transpose the boxes.
using Six=array<int,6>;
struct Chain{
    int m,ax,rev,deficit;
    Six y,dx{},dy{};
    array<bits,6> bins={bit(2),bit(2),bit(2),bit(2),bit(2),bit(2)};
    signpath::Check build() const {
        signpath::Check c{};
        c.ax=ax;
        const Six ids={32,0,9,15,28,5};
        for(int p=0;p<6;p++){
            int u=c.seq[p]=ids[p];
            c.live[u]=bins[p];
            for(int k=0;k<B;k++)if(bins[p]&bit(k))c.E[u]=max(c.E[u],upper[k]);
            int x=D/2+p*D-(p>=m?deficit:0),w=rev?U-y[p]:y[p];
            Box b{x-dx[p],x+dx[p],w-dy[p],w+dy[p]};
            // Uniform conservative padding for slopes at most .440.
            c.Y[u]=b.y0-50000;c.Z[u]=b.y1+50000;
            if(ax){swap(b.x0,b.y0);swap(b.x1,b.y1);}
            c.b[u]=b;
        }
        return c;
    }
    int e() const {
        int result=0;
        for(int k=0;k<B;k++)if((bins[m-1]|bins[m])&bit(k))result=max(result,upper[k]);
        return result;
    }
    // Return -1 for no surviving bin, 0 to decline the cut.
    int a() const {
        int shortfall=deficit-dx[m-1]-dx[m];
        if(shortfall<=0)return 0;
        int transverse=abs(y[m]-y[m-1])+dy[m]+dy[m-1];
        if(!transverse)return -1;
        ll first=1000LL*shortfall/transverse;
        int result=1001;
        for(int j:{m-1,m})for(int k=0;k<B;k++)
            if((bins[j]&bit(k)) && upper[k]>first)
                result=min(result,max(lower[k],int(first)));
        return result==1001?-1:result;
    }
};

int decisions=0;
void expect(const Chain& f,int margin,bool expected){
    auto c=f.build();gap=margin;
    require(c.mandatory(f.m,f.e())==expected,"mandatory decision");
    ++decisions;
}

void boundaries(int ax,int rev){
    Chain f{3,ax,rev,0,{D,D,D,2100000,2100000,2100000}};
    expect(f,5000,false);                 // X = D, decline even with ample margin
    f.deficit=1100*24;
    expect(f,0,true);                     // equality cannot separate strictly
    --f.deficit;
    expect(f,2399,false);                 // A[0] = 200000, e = 24
    expect(f,2400,true);
    f.deficit=1;
    f.bins[2]=bit(0);
    expect(f,5000,false);                 // floor lower bound 0, decline
    f.y.fill(D);
    expect(f,0,true);                     // zero transverse displacement

    // A[4] = 37600 dominates through s=20, where s is in thousandths.
    // The integral over [0,20] vanishes and the optional part adds zero.
    Chain h{3,ax,rev,10752,{D,1200000,1200000,1737600,1737600,1937600}};
    require(h.a()==20,"terminal slope 20");
    expect(h,0,true);
    auto c=h.build();
    searchMode=454405;
    require(!c.twoarm(),"control mode at zero gap");
    searchMode=978693;
    require(c.twoarm(),"mandatory mode at zero gap");
    --h.deficit;
    require(h.a()==19,"terminal slope 19");
    expect(h,17,false);                   // signed loss 35.72
    expect(h,18,true);
    h.deficit=5376;                       // geometric lower bound 10
    h.bins[2]=bit(0);h.bins[3]=bit(3);
    require(h.a()==23,"bin exclusion");
    expect(h,0,true);
    swap(h.bins[2],h.bins[3]);
    expect(h,0,true);
    h.bins[3]|=bit(2);
    require(h.a()==15,"union of live bins");
    expect(h,0,false);
}

// Independent integral oracle. Retain every cross-arm pair in both directions.
// For slope s in thousandths, a line is c - 940 n s. All intersections
// are integers in x=Q s because Q=940*lcm(1,2,3,4).
constexpr ll Q=11280;
struct Line{int c,n;};
struct Area{wide exact,trap;}; // common denominator 2 * 1000 * Q^2
Area integrate(const vector<Line>& lines,int begin,int end){
    const ll left=begin*Q,right=end*Q;
    vector<ll> nodes={left,right};
    for(auto u:lines)for(auto v:lines)if(u.n>v.n){
        ll x=(u.c-v.c)*(Q/(940*(u.n-v.n)));
        if(left<x && x<right)nodes.push_back(x);
    }
    sort(nodes.begin(),nodes.end());
    auto value=[&](ll x){
        ll y=-INF;
        for(auto u:lines)y=max(y,Q*u.c-940LL*u.n*x);
        return y;
    };
    auto area=[&](const vector<ll>& knots){
        wide s=0;
        for(size_t i=1;i<knots.size();i++){
            ll l=knots[i-1],r=knots[i];
            s+=wide(value(l)+value(r))*(r-l);
        }
        return s;
    };
    wide exact=area(nodes);
    nodes.clear();
    for(int i=0;i<=10;i++)nodes.push_back(((10-i)*left+i*right)/10);
    wide trap=area(nodes);
    require(trap>=exact,"trapezoids must bound exact area from above");
    return {exact,trap};
}

void oracle(){
    mt19937 gen(978693);
    auto pick=[&](int limit){return int(gen()%limit);};
    int empty=0,declined=0,signedPart=0,optionalPart=0,strict=0,integrated=0;
    for(int test=0;test<4096;test++){
        Chain f{1+test%5,pick(2),pick(2),pick(140001),{}};
        int offset=650000+pick(500001);
        for(int j=0;j<6;j++){
            f.y[j]=D+pick(220001)+(j>=f.m?offset:0);
            f.dx[j]=pick(5001);f.dy[j]=pick(15001);
            f.bins[j]=0;
            int count=1+pick(3);
            while(count--)f.bins[j]|=bit(usable[pick(int(usable.size()))]);
        }
        int a=f.a(),e=f.e();
        if(a<0){++empty;expect(f,0,true);continue;}
        if(!a){++declined;expect(f,500000,false);continue;}
        require(a<=e && e<=440,"slope interval");
        vector<Line> lines;
        for(int p=0;p<f.m;p++)for(int q=f.m;q<6;q++){
            int pad=f.dy[p]+f.dy[q]+100000;
            for(int s:{-1,1})lines.push_back({s*(f.y[q]-f.y[p])+pad-D,q-p-1});
        }
        Area early=integrate(lines,0,a);
        lines.push_back({0,0});
        Area late=integrate(lines,a,e);
        ++integrated;
        signedPart+=early.exact<0;
        optionalPart+=late.exact>0;
        strict+=early.trap+late.trap>early.exact+late.exact;
        wide total=early.trap+late.trap,unit=4000LL*Q*Q;
        int first=total<=0?0:int((total+unit-1)/unit);
        expect(f,first,true);
        require(early.exact+late.exact<=unit*first,"passing gap underpays exact envelope");
        if(first)expect(f,first-1,false);
    }
    require(empty && declined && signedPart && optionalPart && strict,"missing oracle coverage");
    cout<<"PASS "<<integrated<<" exact envelope comparisons, "<<strict
        <<" strict overestimates, "<<signedPart<<" negative mandatory areas, "
        <<optionalPart<<" positive optional areas, "<<empty<<" empty, "<<declined<<" declined\n";
}
} // namespace test_mandatory

int main(){
    geom();signpath::init();
    test_mandatory::angles();
    for(int ax:{0,1})for(int rev:{0,1})test_mandatory::boundaries(ax,rev);
    cout<<"PASS "<<B<<" bin bounds, "<<test_mandatory::decisions<<" boundary decisions, 8 mode comparisons\n";
    test_mandatory::oracle();
    cout<<"PASS "<<test_mandatory::decisions<<" mandatory decisions in all\n";
}
