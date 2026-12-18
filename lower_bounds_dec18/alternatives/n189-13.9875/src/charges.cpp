// Derived from de Winter #1290, analytical/shifted/cover.cpp.
// Changes for this release by OpenAI ChatGPT and Codex
//   * integer and shortened sides in one program, several grid resolutions
//   * exact charge accounting on every supported grid
//   * widened interpolants and selector coordinate range
//   * optional disjoint partitions of the root list
// See CHARGES.md and the notices in ../credits.
// Check line and directional selector charges for shortened square boards.
// See README.md for the geometry and arithmetic bounds. Prepared with OpenAI ChatGPT and Codex.
// Signed 128-bit arithmetic and assertions required.
#ifdef NDEBUG
#error Enable assertions
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <iostream>

#include <string>
#include <vector>
using namespace std;
using I = int64_t;
using W = __int128_t;
constexpr I G = RESOLUTION<=10 ? 1000000000 : 997920000;
constexpr I H = G / 2, M = G * G, D = 1 << 24, E = G / RESOLUTION;

// The driver supplies the integer reference side, the shortening and the count.
constexpr int side=BOARD, tiles=TILES, unit=RESOLUTION, half_steps=unit*side/2, steps=2*half_steps;
constexpr I shrink=SHORTEN, N=side*G-shrink;
static_assert(side>=6 && side<=18 && tiles>=1 && tiles<=324);
static_assert(unit>=8 && unit<=20 && unit%2==0 && G%unit==0);
static_assert(shrink==0 || (shrink>=G/128 && shrink<=G/12 && shrink%40==0));
// A shortened grid can create adjacent center cuts only E - shrink apart.
constexpr bool wide=shrink>=G/64 && (shrink>=E || E-shrink>=G/128);
constexpr I small_tilt=shrink==0?D/64:(wide?D/128:D/256);
static vector<I> cuts;
constexpr I X(I k){return k*E-(k<half_steps?0:k==half_steps?shrink/2:shrink);}
static void partition(){
    assert(N%20==0 && X(steps)==N && unit*E==G);
    cuts={H,N/2};
    for(int i=0;i<=steps;i++)for(I y:{X(i)-H,X(i)+H})
        if(H<=y&&y<=N/2)cuts.push_back(y);
    sort(cuts.begin(),cuts.end());
    cuts.erase(unique(cuts.begin(),cuts.end()),cuts.end());
    assert(cuts.size()<201);
    for(int i=0;i+1<int(cuts.size());i++)
        assert((cuts[i+1]-cuts[i])*D>=small_tilt*G);
}
using std::max;
using std::min;
struct Line {
    I l, r, w;
};
struct Axis {
    I q, z;
}; // value (q+z*t)/G
struct Band {
    Axis a, b;
};
struct Box {
    Band x, y;
    I a, b;
    int depth;
};
struct Atom {
    W v[8];
};
static vector<Line> lines[steps+1];
static I base[steps+1][steps],credit[201][201];
static I fdiv(W n, I d) {
    assert(d > 0);
    return I(n < 0 ? -((-n + d - 1) / d) : n / d);
}
static I cdiv(W n, I d) { return -fdiv(-n, d); }
static I sqroot(I n) {
    I r = sqrt(double(n));
    while ((r + 1) * (r + 1) <= n)
        ++r;
    while (r * r > n)
        --r;
    return r;
}
static I down(I n) { return n >= 0 ? n / D : -((-n + D - 1) / D); }

static I low(Axis x, I t) { return x.q + down(x.z * t); }
static I high(Axis x, I t) { return x.q - down(-x.z * t); }
static Axis neg(Axis x) { return {-x.q, -x.z}; }
// Endpoints of the tilt t=tan(theta), in units 1/D. Output lengths use 1/G.
// s, w, f, r round down, R rounds up. f is the tangent under 1/t.
struct Params {
    I t[2], s[2], w[2], f[2], r[2], R[2], delta;
    Params(I a, I b) : t{a, b}, delta(b - a) {
        for (int i = 0; i < 2; ++i) {
            I j = t[i];
            s[i] = sqroot(M + I((W(M) * j * j) >> 48));
            w[i] = I(W(G) * G * j / (2 * D * (G + s[i] + 1)));
            f[i] = a == 0 ? I((W(2 * b - j) * G * D) / (b * b))
                          : I((W(4) * G * D * t[1 - i]) / ((a + b) * (a + b)));
            r[i] = I((W(G) * G * (D + j)) / (2 * D * (s[i] + 1)));
            R[i] = cdiv(W(G) * G * (D + j), 2 * D * s[i]);
        }
    }
};
// Affine lower bound for the signed right endpoint relative to the center.
// At either tilt endpoint i, take the smaller of the two lower affine cut values.
static I right(const Params &p, Axis y, I h, int i) {
    I t = p.t[i], z = H + h - y.q;
    I A = p.s[i] / 2 + down((low(y, t) - h) * t) -
          I((W(max<I>(y.z + G / 4, 0)) * p.delta * p.delta + (W(1) << 50) - 1) >> 50);
    assert(z >= 0 || p.t[0] > 0);
    I B = p.w[i] - y.z + (z >= 0 ? I(W(z) * p.f[i] / G) : fdiv(z * D, t));
    return min(A, B);
}
// All entries use mass units 1/G^2. One signed term per subset, counted at
// all eight vertices or dropped at all eight. Dropping nonnegative true mass is safe.
struct Sums {
    W total[8] = {};
    vector<Atom> maybe;
    void put(const Atom &a) {
        bool pos = false, neg = false;
        for (int k = 0; k < 8; k++) {
            pos |= a.v[k] > 0;
            neg |= a.v[k] < 0;
        }
        if (!neg) {
            for (int k = 0; k < 8; k++)
                total[k] += a.v[k];
        } else if (pos)
            maybe.push_back(a);
    }
    W lower(W target) {
        W m = *min_element(total, total + 8);
        while (m < target && !maybe.empty()) {
            int k = min_element(total, total + 8) - total;
            int at = -1;
            for (int j = 0; j < int(maybe.size()); j++) {
                auto &e = maybe[j];
                if (total[k] + e.v[k] <= m)
                    continue;
                W a = total[0] + e.v[0];
                for (int l = 1; l < 8; l++)
                    a = min(a, total[l] + e.v[l]);
                if (a > m) {
                    m = a;
                    at = j;
                }
            }
            if (at < 0)
                break;
            for (int k = 0; k < 8; k++)
                total[k] += maybe[at].v[k];
            maybe[at] = maybe.back();
            maybe.pop_back();
        }
        return m;
    }
};
struct Range {
    Axis a[2];
    I lo, hi;
    Range(Band b, const Params &p) : a{b.a, b.b} {
        lo = min(low(b.a, p.t[0]), low(b.a, p.t[1]));
        hi = max(high(b.b, p.t[0]), high(b.b, p.t[1]));
    }
};
// u is a lower estimate of the upper endpoint and v an upper estimate of
// the lower endpoint. Preserve reversed chords as signed terms.
struct Chord {
    I u[8], v[8], umax, vmin;
    bool build(const Params &p, const Range &x, const Range &y, I h, bool vert) {
        if (!p.t[0] && (max(y.a[0].q, y.a[1].q) > h + H || min(y.a[0].q, y.a[1].q) < h - H))
            return false;
        umax = -G * 100;
        vmin = G * 100;
        bool any = false;
        for (int i = 0; i < 2; i++)
            for (int j = 0; j < 2; j++) {
                Axis Y = y.a[j];
                I a = right(p, Y, h, i), b = right(p, neg(Y), -h, i);
                if (vert)
                    swap(a, b);
                for (int k = 0; k < 2; k++) {
                    int m = i * 4 + (vert ? 2 * j + k : 2 * k + j);
                    u[m] = low(x.a[k], p.t[i]) + a;
                    v[m] = high(x.a[k], p.t[i]) - b;
                    umax = max(umax, u[m]);
                    vmin = min(vmin, v[m]);
                    any |= u[m] > v[m];
                }
            }
        return any;
    }
};
static void scan(Sums &sum, const Params &p, const Range &x, const Range &y, bool vert) {
    int lo = int(max<I>(0, y.lo - p.R[1] + E - 1) / E), hi = int(min<I>(steps, (y.hi+p.R[1]+shrink)/E));
    for (int h = lo; h <= hi; h++) {
        if (lines[h].empty())
            continue;
        Chord c{};
        if (!c.build(p, x, y, X(h), vert))
            continue;
        for (auto r : lines[h]) {
            if (r.l >= c.umax)
                break;
            if (r.r <= c.vmin)
                continue;
            Atom a;
            for (int k = 0; k < 8; k++)
                a.v[k] = W(min(r.r, c.u[k]) - max(r.l, c.v[k])) * r.w;
            sum.put(a);
        }
    }
}
struct Q {
    I v[12],w;
};
static constexpr I knots[]={-20,-7,-2,0,2,7,20};
static vector<Q> active[21][21];
static I loadselectors(const char *file){
    ifstream in(file);
    int n;
    if(!(in>>n)||n<0||n>15000)abort();
    I cost=0;
    for(int id=0;id<n;id++){
        Q q;
        if(!(in>>q.w)||q.w<0||q.w>G)abort();
        for(I& x:q.v)if(!(in>>x)||x< -40*G||x>40*G)abort();
        cost+=8*q.w;
        for(int swapxy:{0,1})for(int rx:{0,1})for(int ry:{0,1}){
            Q r;r.w=q.w;
            for(int j=0;j<12;j++){
                I a=j<6?20:-knots[j-6], b=j<6?knots[j]:20;
                I z=(N/20)*(a*rx+b*ry);
                if(rx)a=-a;
                if(ry)b=-b;
                if(swapxy)swap(a,b);
                bool axis=abs(a)==20 && a*b<400;
                I sign=(axis?a:b)/20;
                I k=sign*(axis?b:-a);
                int p=0;while(p<6&&knots[p]!=k)++p;
                assert(p<6);
                I v=z+sign*q.v[p+(axis?0:6)];
                assert(abs(v)<=40*G);
                r.v[j]=v;
            }
            for(int u=0;u<=20;u++)for(int v=0;v<=20;v++){
                I dx=r.v[3]-u*H,dy=r.v[9]-v*H;
                if(min(dx,dy)>=-8*E && max(dx,dy)<=H+9*E)active[u][v].push_back(r);
            }
        }
    }
    string extra;if(in>>extra)abort();
    return cost;
}
struct Rail {
    int k;
    I a,b,xl,xh,yl,yh;
    void init(I t,I radius,const Range&x,const Range&y){
        k=0;
        while(k+1<6&&knots[k+1]*D<20*t)++k;
        I d=knots[k+1]-knots[k];
        a=knots[k+1]*D-20*t;
        b=20*t-knots[k]*D;
        xl=((x.hi-radius)*D+t*y.hi)*d;
        xh=((x.lo+radius)*D+t*y.lo)*d;
        yl=((y.hi-radius)*D-t*x.lo)*d;
        yh=((y.lo+radius)*D-t*x.hi)*d;
    }
    bool pass(const Q&q)const{
        W x=W(q.v[k])*a+W(q.v[k+1])*b;
        if(x<xl||x>xh)return false;
        W y=W(q.v[k+6])*a+W(k==5?-q.v[0]:q.v[k+7])*b;
        return y>=yl&&y<=yh;
    }
};
struct Context {
    I fee=0;
    vector<const Q*> pending;
};
static Context stackQ[65];
struct Quick {
    I lo[12],hi[12],outLo[12],outHi[12];
    Rail rails[2];
    void init(const Params&p,const Range&x,const Range&y){
        for(int j=0;j<6;j++){
            I z=knots[j],radius=100*G,num=0;
            bool cross=z*D>=20*p.t[0]&&z*D<=20*p.t[1];
            for(int i:{0,1}){
                I t=p.t[i],v=20*D+z*t+abs(z*D-20*t);
                num=max(num,v);
                radius=min(radius,I(W(M)*v/(2*D*(p.s[i]+1))));
            }
            if(cross)radius=min(radius,20*(p.s[0]/2));
            I outer=cdiv(W(M)*num,2*D*p.s[0]);
            I a=20*x.hi+z*(z>=0?y.hi:y.lo);
            I b=20*x.lo+z*(z>=0?y.lo:y.hi);
            I c=20*y.hi-z*(z>=0?x.lo:x.hi);
            I d=20*y.lo-z*(z>=0?x.hi:x.lo);
            lo[j]=a-radius;hi[j]=b+radius;
            lo[j+6]=c-radius;hi[j+6]=d+radius;
            outLo[j]=b-outer;outHi[j]=a+outer;
            outLo[j+6]=d-outer;outHi[j+6]=c+outer;
        }
        for(int i:{0,1})rails[i].init(p.t[i],p.s[0]/2,x,y);
    }
    int state(const Q&q)const{
        bool inside=true;
        for(int j:{3,9,0,6,5,11,1,7,2,8,4,10}){
            I u=q.v[j]*20;
            if(u<outLo[j]||u>outHi[j])return -1;
            inside &= u>=lo[j]&&u<=hi[j];
        }
        return inside && rails[0].pass(q)&&rails[1].pass(q);
    }
};
static I fees(const Params&p,const Range&x,const Range&y,int level){
    Context& now=stackQ[level];Context& parent=stackQ[level?level-1:64];
    now.fee=parent.fee;
    now.pending.clear();
    if(!level||!parent.pending.empty()){
        Quick z;z.init(p,x,y);
        auto visit=[&](const Q&q){
            int status=z.state(q);
            if(status>0)now.fee+=q.w;
            if(!status)now.pending.push_back(&q);
        };
        if(level)for(auto q:parent.pending)visit(*q);
        else for(auto&q:active[x.lo/H][y.lo/H])visit(q);
    }
    return now.fee;
}
static I nodes;
// check() returns before either recursive call. Reuse its allocation for later boxes.
static Sums scratch;
static I check(const Box &b,I T,int &maxd,const Params &p){
    nodes++;maxd=max(maxd,b.depth);
    Range x(b.x,p),y(b.y,p);
    for(Band u:{b.x,b.y})for(I t:{b.a,b.b})
        assert((u.b.q-u.a.q)*D+(u.b.z-u.a.z)*t>=0);
    if(x.hi<p.r[0] || y.hi<p.r[0])return T;
    I inherited=b.depth ? stackQ[b.depth-1].fee : 0;
    if(inherited>=T)return T;
    Sums &sums=scratch;
    for(W &v:sums.total)v=0;
    sums.maybe.clear();
    scan(sums,p,x,y,false);
    scan(sums,p,y,x,true);
    W m=sums.lower(W(T-inherited)*G);
    assert(m>=0 && m<W(1000)*M);
    I value=I(m/G);
    if(value+inherited>=T)return T;
    return value+fees(p,x,y,b.depth);
}

static I width(Band b) { return b.b.q - b.a.q + abs(b.b.z - b.a.z) / 8; }

static bool prove(Box b,I T,int &md){
    Params p(b.a,b.b);
    if (b.b <= D / 16) {
        I s = p.s[1] + 1;
        I cut = I(W(G) * G * (G + s - cdiv(b.b * G, D)) / (2 * s * (G + s)));
        for (Band *r : {&b.x, &b.y}) {
            if (r->a.q == H)
                r->a.z = max(r->a.z, cut);
            if (r->b.q == N-H)
                r->b.z = min(r->b.z, -cut);
            if (r->a.q == r->b.q && r->a.z > r->b.z)
                return true;
        }
    } else {
        for (Band *r : {&b.x, &b.y}) {
            if (!r->a.z && !r->b.z) {
                r->a.q = max(r->a.q, p.r[0]); r->b.q=min(r->b.q, N-p.r[0]);
                if (r->a.q > r->b.q)
                    return true;
            }
        }
    }
    I m=check(b,T,md,p);
    if(m>=T)return true;
    if(b.depth>=51 || b.b-b.a<=1 || nodes>=2000000)return false;
    Box c = b;
    b.depth++;
    c.depth++;
    I wx = width(b.x), wy = width(b.y);
    I wt = (b.b - b.a) * G / D;
    if (b.a >= D / 16)
        wt += wt * D / (4 * b.a);
    if (wt >= max(wx, wy)) {
        c.a = b.b = (b.a + b.b) / 2;
    } else {
        Band &a = wx > wy ? b.x : b.y, &z = wx > wy ? c.x : c.y;
        Axis mid = {(a.a.q + a.b.q) / 2, (a.a.z + a.b.z) / 2};
        a.b = z.a = mid;
    }
    return prove(b, T, md) && prove(c, T, md);
}
static vector<Band> bands(int i, bool small) {
    I x = cuts[i], y = cuts[i+1];
    if (!small)
        return {{{x, 0}, {y, 0}}};
    return {{{x, 0}, {x, H}}, {{x, H}, {y, -H}}, {{y, -H}, {y, 0}}};
}
static bool root(int x, int y, int k, I T, int &md) {
    static const I t[] = {0, small_tilt, D / 32, D / 16, D / 8, D / 4, D / 2, D};
    auto moving = [&](int i){return t[k+1]<=D/16 && t[k+1]*G<=(cuts[i+1]-cuts[i])*D;};
    for (auto X : bands(x, moving(x)))
        for (auto Y : bands(y, moving(y))) {
            if (!prove({X, Y, t[k], t[k + 1], 0}, T, md))
                return false;
        }
    return true;
}
// Factor a row into overlapping constant segments with nonnegative weights.
static void add(int i,int a,int b,I level){
    if(a>=b)return;
    auto r=base[i];
    int j=int(min_element(r+a,r+b)-r);
    I x=r[j];
    if(x>level)lines[i].push_back({X(a),X(b),unit*(x-level)});
    add(i,a,j,x);add(i,j+1,b,x);
}
static void prepare(){
    for(int i=0;i<=steps;i++){
       auto& seg=lines[i];
       add(i,0,steps,0);
       sort(seg.begin(),seg.end(),[](auto a,auto b){return a.l<b.l;});
       I recovered[steps]={};
       for(auto e:seg)for(int j=0;j<steps;j++)if(X(j)>=e.l&&X(j)<e.r)recovered[j]+=e.w;
       for(int j=0;j<steps;j++)assert(recovered[j]==unit*base[i][j]);
    }
}
static I loadbase(const char *file){
   ifstream in(file);
   I cost=0;
   for(int i=0;i<=steps;i++)for(int j=0;j<steps;j++){
      I x;
      if(!(in>>x)||x<0||x>G)abort();
      base[i][j]=x;cost+=2*cdiv(W(x)*unit*(X(j+1)-X(j)),G);
   }
   for(int i=0;i<=steps;i++)for(int j=0;j<steps;j++)
      assert(base[i][j]==base[steps-i][j]&&base[i][j]==base[i][steps-1-j]);
   string extra;if(in>>extra)abort();
   return cost;
}
static I loadpoints(const char *file,I &T){
    ifstream in(file);
    int n;
    if(!(in>>n>>T)||n<0||n>10000||T<G*9/10||T>G*11/10)abort();
    I cost=0;
    for(int i=0;i<n;i++){
        I x,y,w;
        if(!(in>>x>>y>>w)||x<0||y<x||y>N/2||w<0||w>G)abort();
        cost+=8*w;
        for(int t:{0,1})for(int a:{0,1})for(int b:{0,1}){
            I u=t?y:x,v=t?x:y;
            if(a)u=N-u;
            if(b)v=N-v;
            for(int j=0;j+1<int(cuts.size());j++)for(int k=0;k+1<int(cuts.size());k++){
                I p=max(abs(u-cuts[j]),abs(u-cuts[j+1]));
                I q=max(abs(v-cuts[k]),abs(v-cuts[k+1]));
                if(W(p)*p+W(q)*q<=W(H)*H)credit[j][k]+=w;
            }
        }
    }
    string extra;if(in>>extra)abort();
    return cost;
}
int main(int argc,char **argv){
    if(argc!=6)return 2;
    int offset=std::stoi(argv[4]), stride=std::stoi(argv[5]);
    assert(1<=stride && stride<=64 && 0<=offset && offset<stride);
    partition();
    I T=0;
    I L=loadbase(argv[1]),S=loadselectors(argv[2]),P=loadpoints(argv[3],T);
    cout<<"Lines "<<L<<" selectors "<<S<<" points "<<P<<" threshold "<<T<<endl;
    I margin=tiles*T-L-S-P;
    assert(margin>0);
    I total=0;int md=0,count=0;
    prepare();
    int cells=int(cuts.size())-1;
    for(int x=0;x<cells;x++)for(int y=0;y<cells;y++)for(int a=0;a<7;a++){
        if(((x*cells+y)*7+a)%stride!=offset)continue;
        nodes=0;
        I need=T-credit[x][y];
        if(need>0&&!root(x,y,a,need,md)){
            cerr<<"UNDECIDED "<<x<<" "<<y<<" "<<a<<endl;
            return 1;
        }
        total+=nodes;count++;
    }
    assert(count==(7*cells*cells-1-offset)/stride+1);
    cout<<"PASS "<<tiles<<" part "<<offset<<" of "<<stride<<" margin "<<margin<<" roots "<<count<<" nodes "<<total<<" depth "<<md<<" CPU "<<double(clock())/CLOCKS_PER_SEC<<endl;
}
