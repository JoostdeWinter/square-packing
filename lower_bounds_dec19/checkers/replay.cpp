// Further modifications, December 2026. Runtime integer-board selection,
// exact level and cut caches, row index and optional vector arithmetic.
// The original angle bands, signed subset rule and accounting are retained.
// Board limit enlarged for the new line certificates.
// Derived from Hakan Karakuş, six-deletions/nine/cross.cpp (Apache-2.0).
// Changes for this release by OpenAI ChatGPT and Codex
//   * line charges on larger integer boards, no selectors
//   * configurable grid spacing and integer threshold
//   * explicit symmetry, root and accounting checks
//   * interval splits and signed subset selection differ from charges.cpp
// Both implementations use de Winter's chord interpolation estimates.
#ifdef NDEBUG
#error Assertions required
#endif
#include <algorithm>
#include <array>
#include <cstdint>
#ifdef __AVX512F__
#include <immintrin.h>
#endif
#include <cassert>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using Z = long long;
using Big = __int128_t;
constexpr int unit=RESOLUTION;
int steps,cells,board,tiles;
constexpr Z G = unit<=10 ? 1000000000LL : 997920000LL;
constexpr Z H = G/2, E = G/unit;
static_assert(unit%2==0 && G%unit==0 && unit>=8 && unit<=20);

constexpr Z P = 40LL * 262144;
// Use moving rails on every initial slope interval up through 3/40 strictly
// below the grid spacing, leaving room for integer rounding of splits.
constexpr int moving=unit<=12 ? 3 : unit<20 ? 2 : 1;
constexpr Z railLimit=moving==3 ? 3*P/40 : moving==2 ? P/20 : P/40;
static_assert(railLimit*unit<P);
Z T;
struct Piece {
    Z l, r, w;
};
vector<Piece> grid[681];
Z raw[681][680];
Z floorq(Big a, Z b) {
    assert(b > 0);
    Big u = a / b - (a < 0 && a % b != 0);
    assert(-Big(1000000000000000000LL) < u && u < Big(1000000000000000000LL));
    return Z(u);
}
struct Level {
    Z t, s, span, halfangle;
    Level() : t(-1),s(0),span(0),halfangle(0) {}
    Level(Z t) : t(t) {
        Big m = Big(G) * G * (P * P + t * t);
        Z a = G, b = 2 * G;
        while (b - a > 1) {
            Z r = (a + b) / 2;
            if (Big(r) * r * P * P <= m)
                a = r;
            else
                b = r;
        }
        s = a;
        span = Z(Big(G) * G * (P + t) / (2 * P * b));
        halfangle = Z(Big(G) * G * t / (2 * P * (G + b)));
    }
};
struct Rail {
    Z c, b;
    Z lo(Z t) const { Z u=b*t; return c + u/P - (u<0 && u%P); }
    Z hi(Z t) const { Z u=b*t; return c + u/P + (u>0 && u%P); }
};
struct Strip {
    Rail l, r;
};
struct Rectangle {
    Strip side[2];
    Z a, b;
};
struct Bounds {
    Z l[2], r[2];
    Bounds(const Rectangle &box) {
        for (int j = 0; j < 2; j++) {
            auto z = box.side[j];
            l[j] = min(z.l.lo(box.a), z.l.lo(box.b));
            r[j] = max(z.r.hi(box.a), z.r.hi(box.b));
        }
    }
};

// Produce a horizontal right or negated-left endpoint, using signed
// normal displacement (line height minus the normal coordinate).
Z reachBound(const Level &v, Z d, Z slope, Z sec, Z tanFloor, const Z loss[2]) {
    // Round slope times tilt down before using it for the first cut.
    Z u=slope*v.t;
    Z f=(u/P-(u<0 && u%P)-d)*v.t;
    Z e=v.s/2+f/P-(f<0 && f%P);
    if (slope > -G / 4)
        e += slope==0 ? loss[0] : slope==G/2 ? loss[1]
              : floorq(-Big(slope + G / 4) * sec, 4 * P * P);
    Z k = H + d;
    Z g = k >= 0 ? Z(Big(k) * tanFloor / G) : floorq(k * P, v.t);
    return min(e, v.halfangle - slope + g);
}
using Cost = array<Big, 8>;
// Evaluate each level once per cache hit. The original integer bisection
// still determines the square root on every miss.
static Level levelAt(Z t) {
    static array<Level,256> table;
    auto &v=table[(uint64_t(t)*11400714819323198485ULL)>>56];
    if(v.t!=t) v=Level(t);
    return v;
}
// One process checks a single grid. The four key fields fix both levels,
// the curvature correction and both arguments to reachBound.
struct alignas(64) CutPair {
    Z a,b,d,slope;
    Z l[2],r[2];
};
static CutPair cutTable[4096];
static inline CutPair cutsFor(const Level (&v)[2],Z d,Z slope,Z sec,
                              const Z (&f)[2], const Z (&loss)[2]){
    uint64_t k=(uint64_t(d)*191+uint64_t(slope)*401+uint64_t(v[0].t)*71+uint64_t(v[1].t)*823)*11400714819323198485ULL;
    CutPair &pair=cutTable[k>>52];
    if(pair.a!=v[0].t || pair.b!=v[1].t || pair.d!=d || pair.slope!=slope) {
        pair.a=v[0].t;pair.b=v[1].t;pair.d=d;pair.slope=slope;
        for(int i=0;i<2;i++){
            pair.l[i]=reachBound(v[i],-d,-slope,sec,f[i],loss);
            pair.r[i]=reachBound(v[i],d,slope,sec,f[i],loss);
        }
    }
    return pair;
}
struct Charges {
#ifdef __AVX512F__
    __m512i lo=_mm512_setzero_si512(),hi=_mm512_setzero_si512();
#endif
    void include(Cost &total,const Piece &s,const Z *right,const Z *left){
#ifdef __AVX512F__
        __m512i x=_mm512_sub_epi64(
            _mm512_min_epi64(_mm512_set1_epi64(s.r),_mm512_loadu_si512(right)),
            _mm512_max_epi64(_mm512_set1_epi64(s.l),_mm512_loadu_si512(left)));
        if(!_mm512_cmpgt_epi64_mask(x,_mm512_setzero_si512()))return;
        // Eight signed 32-bit values sum exactly in one 64-bit lane.
        if(s.w<=INT32_MAX && !_mm512_cmpgt_epu64_mask(
                _mm512_add_epi64(x,_mm512_set1_epi64(1LL<<31)),_mm512_set1_epi64(UINT32_MAX))){
            auto negative=_mm512_cmplt_epi64_mask(x,_mm512_setzero_si512());
            if(negative && _mm512_reduce_add_epi64(x)<=0)return;
            __m512i z=_mm512_mul_epi32(x,_mm512_set1_epi64(s.w));
            lo=_mm512_add_epi64(lo,z);
            hi=_mm512_mask_add_epi64(hi,_mm512_cmplt_epu64_mask(lo,z),hi,_mm512_set1_epi64(1));
            // Sign extension of a negative product contributes -1 to the high word.
            hi=_mm512_mask_sub_epi64(hi,_mm512_cmplt_epi64_mask(z,_mm512_setzero_si512()),hi,_mm512_set1_epi64(1));
            return;
        }
#endif
        Z val[8];Big net=0;
        for(int i=0;i<8;i++){
            val[i]=min(s.r,right[i])-max(s.l,left[i]);
            net+=val[i];
        }
        if(net>0)
            for(int i=0;i<8;i++) total[i]+=Big(s.w)*val[i];
    }
    void finish(Cost &total){
#ifdef __AVX512F__
        uint64_t low[8];Z high[8];
        _mm512_storeu_si512(low,lo);_mm512_storeu_si512(high,hi);
        for(int i=0;i<8;i++)total[i]+=Big(high[i])*(Big(1)<<64)+low[i];
#endif
    }
};
static vector<Piece> local[681][35];

void lines(const Rectangle &box, const Bounds &h, const Level (&v)[2], Cost &total) {
    Charges add;
    Z dt = box.b - box.a, sec = dt * dt;
    Z mid2 = box.a ? box.a + box.b : 2 * box.b;
    Z tanFloor[2];
    for (int w = 0; w < 2; w++)
        tanFloor[w] = Z(Big(4) * P * G * (mid2 - v[w].t) / (mid2 * mid2));
    Z loss[2] = {floorq(-Big(G)*sec,16*P*P),floorq(-Big(3)*G*sec,16*P*P)};
    for (int j = 0; j < 2; j++) {
        int t = 1 - j;
        int begin = max<Z>(0, (h.l[j] - 710000000) / E);
        int last = min<Z>(steps, (h.r[j] + 710000000) / E);
        Z centersLo[8],centersHi[8];
        for(int z=0;z<8;z++){
            Rail x=(z>>t)&1 ? box.side[t].r : box.side[t].l;
            centersLo[z]=x.lo(v[z/4].t); centersHi[z]=x.hi(v[z/4].t);
        }
        for (int row = begin; row <= last; row++) {
            if (grid[row].empty())
                continue;
            Z l = row * E;
            Strip n = box.side[j];
            if (box.a == 0 && (n.l.c < l - H || n.r.c > l + H))
                continue;
            Z left[8], right[8];
            Z high = -100 * G, low = 100 * G;
            bool nonempty = false;
            CutPair edge[2];
            for(int c=0;c<2;c++){
                Rail y=c?n.r:n.l;
                Z d=(j?1:-1)*(l-y.c),slope=(j?1:-1)*y.b;
                edge[c]=cutsFor(v,d,slope,sec,tanFloor,loss);
            }
            for(int z=0;z<8;z++){
                const auto &e=edge[(z>>j)&1];
                left[z]=centersHi[z]-e.l[z/4];
                right[z]=centersLo[z]+e.r[z/4];
                high=max(high,right[z]);
                low=min(low,left[z]);
                nonempty|=right[z]>left[z];
            }
            if(!nonempty)continue;
            Z i=max<Z>(0,low)/G;
            const auto &pieces=(i<35&&high<=(i+4)*G)?local[row][i]:grid[row];
            for(const auto &s:pieces){
                if(s.l>=high)break;
                if(s.r<=low)continue;
                add.include(total,s,right,left);
            }
        }
    }
    add.finish(total);
}

Z countBoxes = 0, leaves = 0, empties = 0;
int deepest = 0;
bool visit(Rectangle box, int depth) {
    deepest = max(deepest, depth);
    countBoxes++;
    Level s[2] = {levelAt(box.a), levelAt(box.b)};
    for (Strip &st : box.side) {
        if (box.b <= railLimit) {
            if (st.l.c == H) {
                Z v = s[1].s + 1;
                Z m = Z(Big(G) * G * (G + v - (G * box.b + P - 1) / P) / (2 * v * (G + v)));
                st.l.b = max(st.l.b, m);
            }
        } else {
            assert(!st.l.b && !st.r.b);
            st.l.c = max(st.l.c, s[0].span);
        }
        if (st.l.c > st.r.c || (st.l.c == st.r.c && st.l.b > st.r.b)) {
            assert((st.l.c - st.r.c) * P + (st.l.b - st.r.b) * box.a >= 0);
            assert((st.l.c - st.r.c) * P + (st.l.b - st.r.b) * box.b > 0);
            empties++;
            return true;
        }
        for (auto &k : s)
            assert((st.r.c - st.l.c) * P + (st.r.b - st.l.b) * k.t >= 0);
    }
    Bounds d(box);
    Cost total{};
    lines(box, d, s, total);
    auto base = *min_element(total.begin(), total.end());
    if (base >= Big(G) * T) {
        leaves++;
        return true;
    }
    if (depth >= 54 || box.b - box.a < 2)
        return false;
    Rectangle left = box, right = box;
    Z widest = -1;
    int j = 0;
    for (int i = 0; i < 2; i++) {
        auto a = box.side[i];
        Z size = (a.r.c - a.l.c) * P + abs(a.r.b - a.l.b) * (P / 10);
        if (size > widest)
            widest = size, j = i;
    }
    Z dt = box.b - box.a;
    Z penalty = dt * G;
    if (box.a >= railLimit)
        penalty += Z(Big(dt) * G * P / (5 * box.a));
    if (penalty >= widest) {
        left.b = right.a = (box.b + box.a) / 2;
    } else {
        auto z = box.side[j];
        Rail m = {(z.l.c + z.r.c) / 2, (z.l.b + z.r.b) / 2};
        left.side[j].r = m;
        right.side[j].l = m;
    }
    return visit(left, depth + 1) && visit(right, depth + 1);
}
// Layer decomposition via a monotone stack of heights.
void factor(int i, istream &in, Z &cost) {
    vector<pair<int, Z>> heights{{0, 0}};
    array<Z,680> data{}, recovered{};
    for (int j = 0; j <= steps; j++) {
        Z newHeight = 0;
        if (j < steps) {
            assert(in >> newHeight);
            assert(0 <= newHeight && newHeight <= G);
            data[j] = raw[i][j] = newHeight;
            cost += 2 * newHeight;
        }
        int pos = j;
        while (heights.back().second > newHeight) {
            auto [k, v] = heights.back();
            heights.pop_back();
            Z w = v - max(newHeight, heights.back().second);
            grid[i].push_back({k * E, j * E, unit * w});
            for (int a = k; a < j; a++)
                recovered[a] += w;
            pos = k;
        }
        if (heights.back().second < newHeight)
            heights.emplace_back(pos, newHeight);
    }
    assert(data == recovered);
    sort(grid[i].begin(), grid[i].end(),
         [](auto a, auto b) { return a.l != b.l ? a.l < b.l : a.r < b.r; });
}
int main(int argc, char **argv) {
    if (argc != 7)return 1;
    board=stoi(argv[5]);tiles=stoi(argv[6]);
    assert(8<=board && board<=34 && tiles==board*board-7);
    steps=board*unit;cells=(board-1)*unit/2;
    ifstream in(argv[1]), points(argv[2]);
    int offset = stoi(argv[3]), stride = stoi(argv[4]);
    assert(0 <= offset && offset < stride && stride <= 64);
    Z cost = 0, countPoints;
    assert(points >> countPoints >> T);
    assert(countPoints == 0 && T > 0 && T <= G);
    for (int i = 0; i <= steps; i++) factor(i, in, cost);
    for (int i = 0; i <= steps; i++) for (int j = 0; j < steps; j++)
        assert(raw[i][j]==raw[steps-i][j] && raw[i][j]==raw[i][steps-1-j]);
    string extra;
    assert(!(in >> extra) && !(points >> extra));
    assert(cost < tiles * T);
    for(int row=0;row<=steps;row++)for(const Piece &r:grid[row])
        for(int i=0;i<35;i++)
            if(r.l<(i+4)*G && r.r>i*G)local[row][i].push_back(r);
    const Z angle[9] = {0, P / 40, P / 20, 3 * P / 40, P / 5, 7 * P / 20, P / 2, 3 * P / 4, P};
    int count = 0;
    for (int idx = offset; idx < cells*cells; idx += stride) {
        int x = unit/2 + idx % cells, y = unit/2 + idx / cells;
        for (int a = 0; a < 8; a++) {
            vector<Strip> bands[2];
            for (int j = 0; j < 2; j++) {
                Z base = (j ? y : x) * E;
                Rail p{base, 0}, q{base, H}, r{base + E, -H}, s{base + E, 0};
                if (a < moving)
                    bands[j] = {{p, q}, {q, r}, {r, s}};
                else
                    bands[j] = {{p, s}};
            }
            for (auto i : bands[0])
                for (auto j : bands[1]) {
                    if (!visit({{i, j}, angle[a], angle[a + 1]}, 0)) {
                        cerr << "undecided " << x << " " << y << " " << a << endl;
                        return 1;
                    }
                    count++;
                }
        }
    }
    assert(count == (8+8*moving) * ((cells*cells-1-offset) / stride + 1));
    assert(2 * (leaves + empties) == countBoxes + count);
    cout << "PASS " << offset << " " << count << " " << countBoxes << " " << leaves << " "
         << empties << " " << deepest << " " << cost << " " << tiles * T - cost << endl;
#ifdef SQUAREMATH_TEST
    return 0; // Test harness renames main, so the implicit return no longer applies.
#endif
}
