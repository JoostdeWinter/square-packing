// Adapted for parameterized line-only certificates from Joost de Winter,
// lower_bounds_dec18/src/charges.cpp, MIT license. No selectors or point masses.
// Changed limits, runtime dimensions and partition checks. Optional diagnostics.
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
I G;
constexpr I D=1<<24;
I H,M,E;
int side,tiles,unit,half_steps,steps;
I shrink,N,small_tilt;
static vector<I> cuts;
static I knot[721];
I X(I k){return knot[k];}
static void partition(){
    assert(N%20==0 && X(steps)==N && unit*E==G);
    cuts={H,N/2};
    for(int i=0;i<=steps;i++)for(I y:{X(i)-H,X(i)+H})
        if(H<=y&&y<=N/2)cuts.push_back(y);
    sort(cuts.begin(),cuts.end());
    cuts.erase(unique(cuts.begin(),cuts.end()),cuts.end());
    assert(cuts.size()<=361);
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
static vector<Line> lines[721];
static I base[721][720];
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
static I down(I n) { static_assert((-1LL >> 24)==-1); return n >> 24; }

static I low(Axis x, I t) { return x.q + down(x.z * t); }
static I high(Axis x, I t) { return x.q - down(-x.z * t); }
static Axis neg(Axis x) { return {-x.q, -x.z}; }
// Endpoints of the tilt t=tan(theta), in units 1/D. Output lengths use 1/G.
// s, w, f, r round down, R rounds up. f is the tangent under 1/t.
struct Params {
    I t[2], s[2], w[2], f[2], r[2], R[2], delta, loss[2];
    Params(I a, I b) : t{a, b}, delta(b - a) {
        loss[0]=I((W(G/4)*delta*delta+(W(1)<<50)-1)>>50);
        loss[1]=I((W(G/4+H)*delta*delta+(W(1)<<50)-1)>>50);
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
static inline __attribute__((always_inline)) I right(const Params &p, Axis y, I h, int i) {
    I t = p.t[i], z = H + h - y.q;
    I A = p.s[i] / 2 + down((low(y, t) - h) * t);
    if(y.z==0) A-=p.loss[0];
    else if(y.z==H) A-=p.loss[1];
    else if(y.z>-G/4) A-=I((W(y.z+G/4)*p.delta*p.delta+(W(1)<<50)-1)>>50);
    assert(z >= 0 || p.t[0] > 0);
    I c=p.w[i]-y.z;
    if(z<0) return min(A,c-1-((-z*D-1)/t));
    W a=W(z)*p.f[i];
    if(a>=W(A-c)*G) return A;
    return c+I(a/G);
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
                for (int l = 1; l < 8 && a>m; l++)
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
static vector<Line> windows[721][36];
static void index_lines() {
    for(int h=0;h<=steps;h++) for(auto r:lines[h])
        for(int j=0;j<36;j++)
            if (r.r>j*1000000000LL && r.l<(j+4)*1000000000LL)
                windows[h][j].push_back(r);
}
// Keep the original 128-bit accumulators for mixed-sign contributions.
// For an all-positive contribution, 32x32 bits suffice when both factors fit.
// The carry lanes let the positive subtotal exceed 64 bits without losing a bit.

#ifdef __AVX512F__
#include <immintrin.h>
struct Batch {
    __m512i sums = _mm512_setzero_si512();
    __m512i carries = _mm512_setzero_si512();
    void add(Sums &s,const Chord &c,const Line &r) {
        __m512i d=_mm512_sub_epi64(
            _mm512_min_epi64(_mm512_set1_epi64(r.r), _mm512_loadu_si512(c.u)),
            _mm512_max_epi64(_mm512_set1_epi64(r.l), _mm512_loadu_si512(c.v)));
        if(!_mm512_cmpgt_epi64_mask(d,_mm512_setzero_si512())) return;
        if(r.w<=UINT32_MAX && !_mm512_cmpgt_epu64_mask(d,_mm512_set1_epi64(UINT32_MAX))) {
            __m512i prod=_mm512_mul_epu32(d,_mm512_set1_epi64(r.w));
            sums=_mm512_add_epi64(sums,prod);
            carries=_mm512_mask_add_epi64(carries,_mm512_cmplt_epu64_mask(sums,prod),carries,_mm512_set1_epi64(1));
        } else {
            I x[8]; _mm512_storeu_si512(x,d);
            Atom a;
            for(int i=0;i<8;i++) a.v[i]=W(x[i])*r.w;
            if (_mm512_cmplt_epi64_mask(d,_mm512_setzero_si512())) s.maybe.push_back(a); else s.put(a);
        }
    }
    void flush(Sums &s) {
        uint64_t lo[8],hi[8];
        _mm512_storeu_si512(lo,sums);_mm512_storeu_si512(hi,carries);
        for(int k=0;k<8;k++) s.total[k]+= (W(hi[k])<<64) + lo[k];
    }
};
#else
struct Batch {
    using U=uint64_t;
    U sums[8]={},carries[8]={};
    void add(Sums &s,const Chord &c,const Line &r) {
        I d[8];
        I hi=0,lo=INT64_MAX;
        for(int k=0;k<8;k++) {
            d[k]=min(r.r,c.u[k])-max(r.l,c.v[k]);
            hi=max(hi,d[k]); lo=min(lo,d[k]);
        }
        if(hi<=0) return;
        if(lo>=0 && hi<=UINT32_MAX && r.w<=UINT32_MAX) {
            for(int k=0;k<8;k++) {
                U prod=U(uint32_t(d[k]))*uint32_t(r.w);
                sums[k]+=prod;
                carries[k]+=sums[k]<prod;
            }
        } else {
            Atom a;
            for(int k=0;k<8;k++) a.v[k]=W(d[k])*r.w;
            if (lo<0) s.maybe.push_back(a); else s.put(a);
        }
    }
    void flush(Sums &s) {
        for(int k=0;k<8;k++) s.total[k]+= (W(carries[k])<<64) + sums[k];
    }
};
#endif
static void scan(Batch &batch, Sums &sum, const Params &p, const Range &x, const Range &y, bool vert) {
    int lo = int(lower_bound(knot,knot+steps+1,y.lo-p.R[1])-knot);
    int hi = int(upper_bound(knot,knot+steps+1,y.hi+p.R[1])-knot)-1;
    for (int h = lo; h <= hi; h++) {
        if (lines[h].empty())
            continue;
        Chord c{};
        if (!c.build(p, x, y, X(h), vert))
            continue;
        // For each cell-sized window use a filtered copy, in the same order.
        I bin=max<I>(0,c.vmin)/1000000000;
        bool local=bin<36 && c.umax<=(bin+4)*1000000000LL;
        const auto &list=local ? windows[h][bin] : lines[h];
        for (const Line &r : list) {
            if (r.l >= c.umax) break;
            if (r.r <= c.vmin) continue;
            batch.add(sum,c,r);
        }
    }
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
    I inherited=0;
    if(inherited>=T)return T;
    Sums &sums=scratch;
    for(W &v:sums.total)v=0;
    sums.maybe.clear();
    Batch batch;
    scan(batch,sums,p,x,y,false);
    scan(batch,sums,p,y,x,true);
    batch.flush(sums);
    W m=sums.lower(W(T-inherited)*G);
    assert(m>=0 && m<W(1000)*M);
    if(m>=W(T-inherited)*G)return T;
    I value=I(m/G);
    return value;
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
    if(b.depth>=51 || b.b-b.a<=1 || nodes>=2000000){
#ifdef DIAG
        for(I t:{b.a,b.b}){
          Range rx(b.x,p),ry(b.y,p);
          cerr<<"pose "<<(rx.lo+rx.hi)*0.5/G<<" "<<(ry.lo+ry.hi)*0.5/G<<" "<<max(t,I(1))*1./D<<" "<<m*1./G<<" "<<b.depth<<"\n";
        }
#endif
        return false;
    }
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
       I recovered[720]={};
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
int main(int argc,char**argv){
    if(argc!=9)return 2;
    side=stoi(argv[1]); unit=stoi(argv[2]); tiles=stoi(argv[3]); shrink=stoll(argv[4]);
    I T=stoll(argv[5]);int offset=stoi(argv[7]),stride=stoi(argv[8]);
    G=unit<=10?1000000000:997920000;H=G/2;M=G*G;E=G/unit;
    assert(6<=side&&side<=34&&unit>=8&&unit<=20&&unit%2==0&&G%unit==0);
    steps=(unit+1)*side-1; half_steps=steps/2;
    assert(steps<=380 && shrink%unit==0 && shrink>0 && shrink<E);
    for(int q=0;q<=steps;q++){
       knot[q]=G*(q/(unit+1))+(q%(unit+1))*((G-shrink)/unit);
       if(q)assert(knot[q]>knot[q-1]);
    }
    assert(tiles>=1&&tiles<=side*side&&T>=G*9/10&&T<=G*11/10);
    assert(shrink>=0&&shrink<2*E&&shrink%40==0);
    N=side*G-shrink;
    for(int q=0;q<=steps;q++)assert(knot[q]+knot[steps-q]==N);
    small_tilt=shrink?D/128:D/64;
    assert(1<=stride&&stride<=64&&0<=offset&&offset<stride);
    if(shrink){I gap=min({shrink/2,E-shrink/2,abs(E-shrink)});
       if(!gap)gap=E/2;
       while(small_tilt*G>gap*D)small_tilt/=2;
       assert(small_tilt>16);}
    vector<I> z{H,N/2};
    for(int q=0;q<=steps;q++)for(auto t:{X(q)-H,X(q)+H})if(t>H&&t<N/2)z.push_back(t);
    sort(z.begin(),z.end());
    for(size_t j=1;j<z.size();j++)if(z[j]>z[j-1])while((z[j]-z[j-1])*D<small_tilt*G)small_tilt/=2;
    assert(small_tilt>=64);
    partition();I L=loadbase(argv[6]);
    I margin=tiles*T-L;
    assert(margin>0);
    I total=0;int md=0,count=0,fail=0;
    prepare();index_lines();cerr.precision(13);
    int cells=int(cuts.size())-1;
    for(int x=0;x<cells;x++)for(int y=0;y<cells;y++)for(int a=0;a<7;a++){
        if(((x*cells+y)*7+a)%stride!=offset)continue;
        nodes=0;
        if(!root(x,y,a,T,md)){
           cerr<<"UNDECIDED "<<x<<" "<<y<<" "<<a<<endl;
           fail++;
#ifndef DIAG
           return 1;
#endif
        }
        total+=nodes;count++;
    }
    assert(count==(7*cells*cells-1-offset)/stride+1);
    cout<<(fail?"FAIL ":"PASS ")<<tiles<<" part "<<offset<<" of "<<stride<<" threshold "<<T<<" cost "<<L<<" margin "<<margin<<" roots "<<count<<" nodes "<<total<<" depth "<<md<<" failures "<<fail<<" CPU "<<double(clock())/CLOCKS_PER_SEC<<endl;
    return fail?1:0;
}
