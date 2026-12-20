// Fast path, 20 Dec 2026. Use verify.py. Keeps every leaf test and skips failed parent evaluations.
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
// right(p,Y,h,i) uses Y.q only as the signed distance Y.q-h.
// Full-key comparison makes a collision an ordinary recomputation.
struct Reach { I a0,b0,a1,b1; };
struct alignas(64) Entry {
    I t0,t1,q,z;
    Reach value;
};
static Entry entries[4096];
static inline Reach reach(const Params &p,Axis y,I h){
    I q=y.q-h;
    uint64_t k=(uint64_t(q)*113+uint64_t(y.z)*431+uint64_t(p.t[0])*1000003+uint64_t(p.t[1])*103)*11400714819323198485ULL;
    Entry &e=entries[k>>52];
    if(e.t0==p.t[0]&&e.t1==p.t[1]&&e.q==q&&e.z==y.z)
        return e.value;
    Reach v={right(p,y,h,0),right(p,neg(y),-h,0),right(p,y,h,1),right(p,neg(y),-h,1)};
    e={p.t[0],p.t[1],q,y.z,v};
    return v;
}
struct Centers {
    I l[8],r[8];
    Centers(const Params &p,const Range &x,bool vert){
        for(int m=0;m<8;m++){
            int k=vert ? (m&1) : ((m>>1)&1);
            l[m]=low(x.a[k],p.t[m/4]);
            r[m]=high(x.a[k],p.t[m/4]);
        }
    }
};
struct Chord {
    I u[8], v[8], umax, vmin;
    template<bool vert>
    bool build(const Params &p, const Centers &x, const Range &y, I h) {
        if (!p.t[0] && (max(y.a[0].q, y.a[1].q) > h + H || min(y.a[0].q, y.a[1].q) < h - H))
            return false;
        Reach a=reach(p,y.a[0],h),b=reach(p,y.a[1],h);
        I f[4]={a.a0,b.a0,a.a1,b.a1};
        I g[4]={a.b0,b.b0,a.b1,b.b1};
        umax=-G*100; vmin=G*100;
        bool any=false;
        for(int m=0;m<8;m++){
            int i=vert?m/2:(m/4)*2+(m&1);
            u[m]=x.l[m]+(vert?g[i]:f[i]);
            v[m]=x.r[m]-(vert?f[i]:g[i]);
            umax=max(umax,u[m]);
            vmin=min(vmin,v[m]);
            any|=u[m]>v[m];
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

#if defined(__AVX512F__) || defined(__AVX2__)
#include <immintrin.h>
#endif
// Fast path for signed contributions whose two factors fit 32 bits.
// The product is in [-2^62,2^62]. Before each round we check every
// running total is nonnegative and < 2^62. If any check fails we continue
// with signed 128-bit arithmetic, preserving the remaining candidate order.
struct alignas(64) Small { I v[8]; };
static vector<Small> choices;
struct ShortList {
    bool wide = false;
    ShortList(){ choices.clear(); }
    void widen(Sums &s){
        for(const Small &z:choices) {
            Atom e;
            for(int i=0;i<8;i++) e.v[i]=z.v[i];
            s.maybe.push_back(e);
        }
        choices.clear();
        wide=true;
    }
    void mixed(Sums &s,const I d[8],I w){
        if(!wide && w<=INT32_MAX){
            bool fits=true;
            for(int i=0;i<8;i++) fits&=(d[i]>=INT32_MIN && d[i]<=INT32_MAX);
            if(fits){
                Small a;
                for(int i=0;i<8;i++)a.v[i]=I(int32_t(d[i]))*int32_t(w);
                choices.push_back(a);
                return;
            }
        }
        if(!wide)widen(s);
        Atom a;
        for(int i=0;i<8;i++)a.v[i]=W(d[i])*w;
        s.maybe.push_back(a);
    }
    W lower(Sums &s,W target) {
        if(wide)return s.lower(target);
        constexpr I cap=I(1)<<62;
        Small x;
        for(int i=0;i<8;i++){
            if(s.total[i]>=cap){
                widen(s);
                return s.lower(target);
            }
            x.v[i]=I(s.total[i]);
        }
        I m=*min_element(x.v,x.v+8);
        while(m<target && !choices.empty()){
            int at=-1;
#ifdef __AVX512F__
            __m512i base=_mm512_load_si512(x.v);
            for(int j=0;j<int(choices.size());j++){
                __m512i z=_mm512_add_epi64(base,_mm512_load_si512(choices[j].v));
                if(_mm512_cmpgt_epi64_mask(z,_mm512_set1_epi64(m))==255){
                    m=_mm512_reduce_min_epi64(z);
                    at=j;
                }
            }
#elif defined(__AVX2__)
            __m256i a=_mm256_load_si256((const __m256i*)x.v);
            __m256i b=_mm256_load_si256((const __m256i*)(x.v+4));
            for(int j=0;j<int(choices.size());j++){
                auto d=(const __m256i*)choices[j].v;
                __m256i u=_mm256_add_epi64(a,_mm256_load_si256(d));
                __m256i v=_mm256_add_epi64(b,_mm256_load_si256(d+1));
                __m256i best=_mm256_set1_epi64x(m);
                if(_mm256_movemask_epi8(_mm256_and_si256(_mm256_cmpgt_epi64(u,best),_mm256_cmpgt_epi64(v,best)))==-1){
                    I z=x.v[0]+choices[j].v[0];
                    for(int i=1;i<8;i++)z=min(z,x.v[i]+choices[j].v[i]);
                    m=z;
                    at=j;
                }
            }
#else
            int k=int(min_element(x.v,x.v+8)-x.v);
            for(int j=0;j<int(choices.size());j++){
                const Small &e=choices[j];
                if(x.v[k]+e.v[k]<=m)continue;
                I z=x.v[0]+e.v[0];
                for(int i=1;i<8 && z>m;i++)z=min(z,x.v[i]+e.v[i]);
                if(z>m){m=z;at=j;}
            }
#endif
            if(at<0)break;
            bool large=false;
            for(int i=0;i<8;i++){
                x.v[i]+=choices[at].v[i];
                large |= x.v[i]>=cap;
            }
            choices[at]=choices.back();
            choices.pop_back();
            if(large){
                for(int i=0;i<8;i++)s.total[i]=x.v[i];
                widen(s);
                return s.lower(target);
            }
        }
        return m;
    }
};

#ifdef __AVX512F__
struct Batch : ShortList {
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
            if(!wide && r.w<=INT32_MAX &&
               !_mm512_cmpgt_epu64_mask(_mm512_add_epi64(d,_mm512_set1_epi64(1LL<<31)),_mm512_set1_epi64(UINT32_MAX))){
                Small a;
                _mm512_store_si512(a.v,_mm512_mul_epi32(d,_mm512_set1_epi64(r.w)));
                choices.push_back(a);
            } else {
                I x[8]; _mm512_storeu_si512(x,d);
                if(_mm512_cmplt_epi64_mask(d,_mm512_setzero_si512())) mixed(s,x,r.w);
                else {
                    Atom a;
                    for(int i=0;i<8;i++)a.v[i]=W(x[i])*r.w;
                    s.put(a);
                }
            }
        }
    }
    void flush(Sums &s) {
        uint64_t lo[8],hi[8];
        _mm512_storeu_si512(lo,sums);_mm512_storeu_si512(hi,carries);
        for(int k=0;k<8;k++) s.total[k]+= (W(hi[k])<<64) + lo[k];
    }
};
#else
struct Batch : ShortList {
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
            if(lo<0) mixed(s,d,r.w);
            else for(int k=0;k<8;k++) s.total[k]+=W(d[k])*r.w;
        }
    }
    void flush(Sums &s) {
        for(int k=0;k<8;k++) s.total[k]+= (W(carries[k])<<64) + sums[k];
    }
};
#endif
template<bool vert> static void scan(Batch &batch, Sums &sum, const Params &p, const Range &x, const Range &y) {
    const Centers c0(p,x,vert);
    int lo = int(lower_bound(knot,knot+steps+1,y.lo-p.R[1])-knot);
    int hi = int(upper_bound(knot,knot+steps+1,y.hi+p.R[1])-knot)-1;
    for (int h = lo; h <= hi; h++) {
        if (lines[h].empty())
            continue;
        Chord c;
        if (!c.build<vert>(p,c0,y,X(h)))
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
    scan<false>(batch,sums,p,x,y);
    scan<true>(batch,sums,p,y,x);
    batch.flush(sums);
    W m=batch.lower(sums,W(T-inherited)*G);
    assert(m>=0 && m<W(1000)*M);
    if(m>=W(T-inherited)*G)return T;
    I value=I(m/G);
    return value;
}

static I width(Band b) { return b.b.q - b.a.q + abs(b.b.z - b.a.z) / 8; }

// One hint per nonempty node. A branch bit is only a request to
// check both children. No part of the proof follows from a stored bit.
static unsigned char hints[4000000];
static int cursor=0, hintlen=0;
static I verified=0;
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
    assert(cursor<hintlen);
    if(hints[cursor++]){
        ++verified;
        return check(b,T,md,p)>=T;
    }
    ++nodes;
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
    if(argc!=10)return 2;
    hintlen=int(fread(hints,1,sizeof(hints),stdin));
    assert(!ferror(stdin)&&feof(stdin)&&hintlen>0);
    for(int j=0;j<hintlen;j++)assert(hints[j]<=1);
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
    I margin=tiles*T-L; // Reference balance only. The driver checks the full budget.
    I total=0;int md=0,count=0,fail=0;
    prepare();index_lines();cerr.precision(13);
    int cells=int(cuts.size())-1;
    vector<I> fees(cells*cells*7); int paid=0;
    ifstream in(argv[9]); assert(in.good());
    int xi,yi,ai; I coins;
    while(in>>xi>>yi>>ai>>coins){
       assert(xi>=0 && xi<cells && yi>=0 && yi<cells && ai>=0 && ai<7);
       I &v=fees[(xi*cells+yi)*7+ai];
       assert(v==0 && 0<coins && coins<T);v=coins;
    }
    assert(in.eof());

    for(int x=0;x<cells;x++)for(int y=0;y<cells;y++)for(int a=0;a<7;a++){
        if(((x*cells+y)*7+a)%stride!=offset)continue;
        nodes=0;
        I debit=fees[(x*cells+y)*7+a];
        paid+=(debit!=0);
        if(!root(x,y,a,T-debit,md)){
           cerr<<"UNDECIDED "<<x<<" "<<y<<" "<<a<<endl;
           fail++;
#ifndef DIAG
           return 1;
#endif
        }
        total+=nodes;count++;
    }
    assert(count==(7*cells*cells-1-offset)/stride+1);
    assert(cursor==hintlen && total==hintlen);
    cerr<<"leaf checks "<<verified<<endl;
    cout<<(fail?"FAIL ":"GEOMETRY_PASS ")<<tiles<<" part "<<offset<<" of "<<stride<<" threshold "<<T<<" cost "<<L<<" base_balance "<<margin<<" adjusted_regions "<<paid<<" roots "<<count<<" nodes "<<total<<" depth "<<md<<" failures "<<fail<<" CPU "<<double(clock())/CLOCKS_PER_SEC<<endl;
    return fail?1:0;
}
