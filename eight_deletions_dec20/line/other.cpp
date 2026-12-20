// 20 Dec 2026. Accelerated second implementation. Exact reach cache,
// local segment lists, and common improvements to signed subsets.
// Specialized for 316 with a threshold per center cell. No point payments.
// Removed the selector code. Retains the second line interpolation,
// slope partitions, stack decomposition and signed-width summation.
// Changes for this proof in December 2026 by OpenAI Codex.
// Includes selector routines from Hakan Karakuş, six-deletions/nine/cross.cpp
// at a0a6adbc963ba07b7c18cc302a6dae1e37911ae8 (Apache License 2.0).
// Here the Python caller expands the images, the C++ checker accepts two
// integer side lengths and five shortened boards. Slope intervals have
// boundaries at every nonnegative selector knot.
// Derived from JoostdeWinter/square-packing, lower_bounds_dec18/src/.
// Modified for this package by OpenAI ChatGPT under the direction of Joost de Winter.
// Increased size limits, extended supported board parameters and changed
// the set of allowable counts. See SOURCES.md and PROOF.md.
// Derived from Hakan Karakuş, six-deletions/nine/cross.cpp (Apache-2.0).
// Changes for this release by OpenAI ChatGPT and Codex
//   * variable line spacing, assertions and different slope cuts
//   * configurable grid spacing and integer threshold
//   * explicit symmetry, root and accounting checks
//   * interval splits and signed subset selection differ from charges.cpp
// Both implementations use de Winter's chord interpolation estimates.
#ifdef NDEBUG
#error Assertions required
#endif
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdint>
#include <cassert>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using Z = long long;
using Big = __int128_t;
// The optional 162-tile supplement has a different rational mesh.
#ifndef REPEAT_GRID
#define REPEAT_GRID 0
#endif
constexpr bool periodic = REPEAT_GRID;
constexpr int unit=RESOLUTION, steps=BOARD*unit + (periodic ? BOARD-1 : 0);
constexpr Z G = unit<=10 ? 1000000000LL : 997920000LL;
constexpr Z H = G/2, E = G/unit;
static_assert(unit%2==0 && G%unit==0 && unit>=8 && unit<=20);
static_assert(BOARD>=6 && BOARD<=32 && 1<=TILES && TILES<=1024);
constexpr Z P = 40LL * 2097152;
// Use moving rails on every initial slope interval up through 3/40 strictly
// below the grid spacing, leaving room for integer rounding of splits.
constexpr Z cut=SHORTEN;
static_assert(cut >= 0 && cut % 40 == 0 && cut*unit<2*G && 8*cut<=G);
constexpr int moving=(cut ? 1 : 0)+(unit<=12 ? 3 : unit<20 ? 2 : 1);
static_assert(!periodic || (cut>0 && cut*unit<G && cut%unit==0 && BOARD==18 && TILES==316));
constexpr Z position(int i) {
    if (periodic) return (i/(unit+1))*G + (i%(unit+1))*((G-cut)/unit);
    return i*E - (2*i<steps ? 0 : 2*i==steps ? cut/2 : cut);
}
constexpr Z railLimit=unit<=12 ? 3*P/40 : unit<20 ? P/20 : P/40;
static_assert(railLimit*unit<P);
static_assert(BOARD==18 && TILES==316 && unit==10 && SHORTEN==25000000);
Z T;
struct Piece {
    Z l, r, w;
};
vector<Piece> grid[steps+1];
Z raw[steps+1][steps];
Z floorq(Big a, Z b) {
    assert(b > 0);
    Big u = a / b - (a < 0 && a % b != 0);
    assert(-Big(1000000000000000000LL) < u && u < Big(1000000000000000000LL));
    return Z(u);
}
struct Level {
    Z t, s, span, halfangle;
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
// Exact same slope and intercept pair implies identical two endpoint
// computations. Collisions just repeat them.
struct Ranges {Z left[2],right[2];};
struct alignas(64) Record { Z a,b,d,m; Ranges hit; };
static Record store[8192];
static Ranges getReach(const Rectangle &box, const Level (&v)[2], Z d, Z slope, Z sec, const Z tf[2],const Z z[2]) {
    uint64_t k=(uint64_t(box.a)*1091+uint64_t(box.b)*12345+uint64_t(d)*133+uint64_t(slope)*547)*0x9e3779b97f4a7c15ULL;
    Record &r=store[k>>51];
    if(r.a==box.a&&r.b==box.b&&r.d==d&&r.m==slope)return r.hit;
    Ranges x;
    for(int i=0;i<2;++i){
        x.left[i]=reachBound(v[i],-d,-slope,sec,tf[i],z);
        x.right[i]=reachBound(v[i],d,slope,sec,tf[i],z);
    }
    r={box.a,box.b,d,slope,x};
    return x;
}
using Cost = array<Big, 8>;
static vector<Cost> adjustments;
static vector<Piece> local[steps+1][20];
void lines(const Rectangle &box, const Bounds &h, const Level (&v)[2], Cost &total) {
    adjustments.clear();
    Z dt = box.b - box.a, sec = dt * dt;
    Z mid2 = box.a ? box.a + box.b : 2 * box.b;
    Z tanFloor[2];
    for (int w = 0; w < 2; w++)
        tanFloor[w] = Z(Big(4) * P * G * (mid2 - v[w].t) / (mid2 * mid2));
    Z loss[2] = {floorq(-Big(G)*sec,16*P*P),floorq(-Big(3)*G*sec,16*P*P)};
    for (int j = 0; j < 2; j++) {
        int t = 1 - j;
        int begin = max<Z>(0, (h.l[j] - 710000000) / E);
        int last = min<Z>(steps, (h.r[j] + cut + 710000000) / E);
        if (periodic) {
            begin=int(max<Z>(0,h.l[j]-710000000)/G)*(unit+1);
            last=min(steps,int((h.r[j]+710000000)/G+1)*(unit+1));
            while(begin<last && position(begin)<h.l[j]-710000000) ++begin;
            while(last>begin && position(last)>h.r[j]+710000000) --last;
        }
        for (int row = begin; row <= last; row++) {
            if (grid[row].empty())
                continue;
            Z l = position(row);
            Strip n = box.side[j];
            if (box.a == 0 && (n.l.c < l - H || n.r.c > l + H))
                continue;
            Z left[8], right[8];
            Z high = -100 * G, low = 100 * G;
            bool nonempty = false;
            for (int c=0;c<2;++c) {
                Rail y=c?n.r:n.l;
                Z d=(j?1:-1)*(l-y.c),b=(j?1:-1)*y.b;
                const Ranges g=getReach(box,v,d,b,sec,tanFloor,loss);
                for(int i=0;i<2;i++) for(int k=0;k<2;k++){
                    Rail x=k?box.side[t].r:box.side[t].l;
                    int z=4*i+(c<<j)+(k<<t);
                    left[z]=x.hi(v[i].t)-g.left[i];
                    right[z]=x.lo(v[i].t)+g.right[i];
                    high=max(high,right[z]); low=min(low,left[z]);
                    nonempty |= right[z]>left[z];
                }
            }
            if (!nonempty)
                continue;
            Z q=max<Z>(0,low)/G;
            const auto &list=(q<20 && high<=(q+3)*G)?local[row][q]:grid[row];
            for (auto &s : list) {
                if (s.l >= high)
                    break;
                if (s.r <= low)
                    continue;
                Z val[8],mn=G*100,mx=-G*100;
                for(int i=0;i<8;i++){
                    val[i]=min(s.r,right[i])-max(s.l,left[i]);
                    mn=min(mn,val[i]); mx=max(mx,val[i]);
                }
                if(mx<=0)continue;
                if(mn>=0){
                    for(int i=0;i<8;i++)total[i]+=Big(s.w)*val[i];
                }else{
                    Cost e;
                    Big net=0; for(Z t:val)net+=t;
                    for(int i=0;i<8;i++)e[i]=Big(s.w)*val[i];
                    if(net>0){
                        for(int i=0;i<8;i++){total[i]+=e[i];e[i]=-e[i];}
                    }
                    adjustments.push_back(e);
                }
            }
        }
    }
}

Z countBoxes = 0, leaves = 0, empties = 0;
int deepest = 0;
static unsigned char suggested[16000000];
static int used_hints=0, nhints=0;

bool visit(Rectangle box, int depth) {
    deepest = max(deepest, depth);
    countBoxes++;
    Level s[2] = {Level(box.a), Level(box.b)};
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
    assert(used_hints<nhints);
    if (suggested[used_hints++]) {
        Bounds d(box);
        Cost total{};
        lines(box, d, s, total);
        auto base = *min_element(total.begin(), total.end());
        // A replacement is made simultaneously at all eight corners.
        // Once toggled, an interval is removed from the candidate list.
        while(base<Big(G)*T && !adjustments.empty()){
            int q=min_element(total.begin(),total.end())-total.begin();
            int at=-1;
            for(int p=0;p<int(adjustments.size());p++){
                const auto &change=adjustments[p];
                Big m=total[q]+change[q];if(m<=base)continue;
                for(int j=0;j<8&&m>base;j++)m=min(m,total[j]+change[j]);
                if(m>base){base=m;at=p;}
            }
            if(at<0)break;
            for(int j=0;j<8;j++)total[j]+=adjustments[at][j];
            adjustments[at]=adjustments.back();adjustments.pop_back();
        }
        assert(base==*min_element(total.begin(),total.end()));
        if (base >= Big(G) * T) {
            leaves++;
            return true;
        }
        return false; // The proposed leaf failed its geometric test.
    }
    if (depth >= 69 || box.b - box.a < 2)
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
    array<Z, steps> data{}, recovered{};
    for (int j = 0; j <= steps; j++) {
        Z newHeight = 0;
        if (j < steps) {
            assert(in >> newHeight);
            assert(0 <= newHeight && newHeight <= G);
            data[j] = raw[i][j] = newHeight;
            cost += 2 * Z((Big(newHeight) * unit * (position(j+1)-position(j)) + G - 1) / G);
        }
        int pos = j;
        while (heights.back().second > newHeight) {
            auto [k, v] = heights.back();
            heights.pop_back();
            Z w = v - max(newHeight, heights.back().second);
            grid[i].push_back({position(k), position(j), unit * w});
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
    nhints=int(fread(suggested,1,sizeof(suggested),stdin));
    assert(nhints>0 && feof(stdin) && !ferror(stdin));
    for(int i=0;i<nhints;i++)assert(suggested[i]<=1);
    if (argc != 5)
        return 1;
    ifstream in(argv[1]), points(argv[2]);
    int offset = stoi(argv[3]), stride = stoi(argv[4]);
    assert(0 <= offset && offset < stride && stride <= 64);
    Z cost = 0, countPoints;
    assert(points >> T);countPoints=0;
    Z cap=T;
    assert(countPoints == 0 && 9*G <= 10*T && 10*T <= 11*G);
    for (int i = 0; i <= steps; i++) factor(i, in, cost);
    for (int i = 0; i <= steps; i++) for (int j = 0; j < steps; j++)
        assert(raw[i][j]==raw[steps-i][j] && raw[i][j]==raw[i][steps-1-j]);
    for(int i=0;i<=steps;i++)for(auto piece:grid[i])for(int j=0;j<20;j++)
        if(piece.r>j*G && piece.l<(j+3)*G)local[i][j].push_back(piece);
    string extra; assert(!(in>>extra));
    Z fees[93][93]={}; int x0,y0,k; Z d;
    while(points>>x0>>y0>>k>>d){
        assert(0<=x0 && x0<93 && 0<=y0 && y0<93 && 0<=k && k<7 && 0<d && d<cap);
        fees[x0][y0]=max(fees[x0][y0],d);
    }
    assert(points.eof());
    assert(cost < TILES * T);
    vector<Z> angle = {0, P/40, P/20, 3*P/40, P/10, P/5, 7*P/20, P/2, 3*P/4, P};
    if (cut) angle.insert(angle.begin()+1, P/320);
    assert(angle[moving]==railLimit);
    const int intervals = int(angle.size())-1;
    const Z half = position(steps)/2;
    vector<Z> edge = {H, half};
    for (int i=0; i<=steps; ++i) {
        assert(position(i)+position(steps-i)==2*half);
        if (i) assert(position(i)>position(i-1));
        for (Z shift : {-H,H}) {
            Z loc=position(i)+shift;
            if (loc>H && loc<half) edge.push_back(loc);
        }
    }
    sort(edge.begin(),edge.end());
    edge.erase(unique(edge.begin(),edge.end()),edge.end());
    const int cells=int(edge.size())-1;
    for(int h=0; h<cells; ++h) assert((edge[h+1]-edge[h])*P>G*angle[1]);
    assert((edge[1]-H)*P>G*railLimit);
    auto sliding = [&](int a,int h) {
        return a<moving && (edge[h+1]-edge[h])*P>G*angle[a+1];
    };
    int count = 0, expected = 0; assert(cells==93);
    for (int idx = offset; idx < cells*cells; idx += stride) {
        int x = idx % cells, y = idx / cells;
        T=cap-fees[x][y];
        for (int a = 0; a < intervals; a++) {
            vector<Strip> bands[2];
            for (int j = 0; j < 2; j++) {
                int l=j ? y : x;
                Rail p{edge[l], 0}, q{edge[l], H}, r{edge[l+1], -H}, s{edge[l+1], 0};
                if (sliding(a,l))
                    bands[j] = {{p, q}, {q, r}, {r, s}};
                else
                    bands[j] = {{p, s}};
            }
            expected += (sliding(a,x)?3:1)*(sliding(a,y)?3:1);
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
    assert(used_hints==nhints && used_hints==countBoxes-empties);
    assert(count == expected);
    assert(2 * (leaves + empties) == countBoxes + count);
    cout << "CROSS " << offset << " " << count << " " << countBoxes << " " << leaves << " "
         << empties << " " << deepest << " " << cost << " " << TILES * cap - cost << endl;
}
