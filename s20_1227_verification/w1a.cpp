// W1a independent coverage verifier for twenty unit squares.
// Exact integer arithmetic; see plan.md and proofs.md.
#include <bits/stdc++.h>
#ifndef MAINNAME
#define MAINNAME main
#endif
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace std;
typedef long long ll;
typedef __int128 i128;

static const ll U0 = 100000;
static ll W = 5 * U0;   // board side in integer units (5U0 in production)
static int MUT = 0;     // deliberate invalid changes for controls only (0 = none)

static void die(const char* m) { fprintf(stderr, "FATAL %s\n", m); fflush(stderr); exit(3); }
static inline i128 cmul(i128 a, i128 b) { i128 r; if (__builtin_mul_overflow(a, b, &r)) die("mul overflow"); return r; }
static inline i128 cadd(i128 a, i128 b) { i128 r; if (__builtin_add_overflow(a, b, &r)) die("add overflow"); return r; }
static inline i128 fdiv(i128 a, i128 b) {  // mathematical floor
    if (b == 0) die("div0");
    if (b < 0) { a = -a; b = -b; }
    i128 q = a / b; if (a % b != 0 && a < 0) q--; return q;
}
static inline i128 cdiv(i128 a, i128 b) { return -fdiv(-a, b); }

struct Pt { ll x, y;
    bool operator<(const Pt& o) const { return x < o.x || (x == o.x && y < o.y); }
    bool operator==(const Pt& o) const { return x == o.x && y == o.y; } };
typedef vector<Pt> Poly;

static inline void guard(const Pt& p) {
    if (p.x < -U0 || p.x > 6 * U0 || p.y < -U0 || p.y > 6 * U0) die("coordinate guard");
}
static inline void nguard(ll nx, ll ny) { if (llabs(nx) > 7 * U0 || llabs(ny) > 7 * U0) die("normal guard"); }
// With |coord| <= 6U0 and |normal| <= 7U0, |n.x| <= 2*7U0*6U0 = 8.4e11 < 2^63.
static inline ll dot(ll nx, ll ny, const Pt& p) { return nx * p.x + ny * p.y; }
static inline i128 crs(const Pt& o, const Pt& a, const Pt& b) {
    return (i128)(a.x - o.x) * (b.y - o.y) - (i128)(a.y - o.y) * (b.x - o.x);
}
static Poly hull(vector<Pt> p) {
    sort(p.begin(), p.end()); p.erase(unique(p.begin(), p.end()), p.end());
    int n = p.size(); if (n <= 2) return p;
    vector<Pt> h(2 * n); int k = 0;
    for (int i = 0; i < n; i++) { while (k >= 2 && crs(h[k - 2], h[k - 1], p[i]) <= 0) k--; h[k++] = p[i]; }
    for (int i = n - 2, t = k + 1; i >= 0; i--) { while (k >= t && crs(h[k - 2], h[k - 1], p[i]) <= 0) k--; h[k++] = p[i]; }
    h.resize(k - 1); return h;
}
// enclose a + (b-a)*num/den by its grid cell corners
static void addCross(vector<Pt>& out, const Pt& a, const Pt& b, i128 num, i128 den) {
    if (den < 0) { num = -num; den = -den; }
    i128 nx = cmul(b.x - a.x, num), ny = cmul(b.y - a.y, num);
    i128 qx = fdiv(nx, den), qy = fdiv(ny, den);
    bool ex = cmul(qx, den) == nx, ey = cmul(qy, den) == ny;
    ll x0 = a.x + (ll)qx, y0 = a.y + (ll)qy;
    for (int dx = 0; dx <= (ex ? 0 : 1); dx++) for (int dy = 0; dy <= (ey ? 0 : 1); dy++) {
        Pt q{x0 + dx, y0 + dy}; guard(q); out.push_back(q); }
}
// outer enclosure of P ∩ {n.x >= thr}
static Poly clip(const Poly& P, ll nx, ll ny, ll thr) {
    int m = P.size(); if (!m) return P;
    nguard(nx, ny);
    ll d[4096]; if (m > 4096) die("poly too big");
    vector<Pt> out; int cnt = 0;
    for (int i = 0; i < m; i++) { d[i] = dot(nx, ny, P[i]) - thr; if (d[i] >= 0) { out.push_back(P[i]); cnt++; } }
    if (cnt == m) return P;
    if (cnt == 0) return {};
    int E = m >= 3 ? m : 1;
    for (int e = 0; e < E; e++) { int i = e, j = (e + 1) % m;
        if ((d[i] >= 0) != (d[j] >= 0)) addCross(out, P[i], P[j], d[i], (i128)d[i] - d[j]); }
    return hull(out);
}
// outer enclosure of P ∩ (union_n {n.x >= thr_n})
static Poly trim(const Poly& P, const vector<Pt>& ns, const vector<ll>& th) {
    int m = P.size(); if (!m) return P;
    int R = ns.size();
    vector<char> f(m, 0); int cnt = 0;
    for (int i = 0; i < m; i++) { for (int r = 0; r < R; r++) if (dot(ns[r].x, ns[r].y, P[i]) >= th[r]) { f[i] = 1; break; } cnt += f[i]; }
    if (cnt == m) return P;
    if (cnt == 0) return {};
    vector<Pt> out; for (int i = 0; i < m; i++) if (f[i]) out.push_back(P[i]);
    int E = m >= 3 ? m : 1;
    for (int e = 0; e < E; e++) { int i = e, j = (e + 1) % m;
        if (f[i] == f[j]) continue;
        const Pt& o = f[i] ? P[i] : P[j]; const Pt& in = f[i] ? P[j] : P[i];
        i128 bn = -1, bd = 1;
        for (int r = 0; r < R; r++) { ll so = dot(ns[r].x, ns[r].y, o); if (so < th[r]) continue;
            ll si = dot(ns[r].x, ns[r].y, in); if (si >= th[r]) die("trim: inside vertex admissible");
            i128 num = (i128)so - th[r], den = (i128)so - si;
            if (bn < 0 || cmul(num, bd) > cmul(bn, den)) { bn = num; bd = den; } }
        if (bn < 0) die("trim: no half-plane at outside vertex");
        addCross(out, o, in, bn, bd); }
    return hull(out);
}
static Poly boxPoly(ll x0, ll y0, ll x1, ll y1) {
    if (x0 > x1 || y0 > y1) return {};
    return hull({{x0, y0}, {x1, y0}, {x1, y1}, {x0, y1}});
}
// outer enclosure of A ∩ B
static Poly intersectP(const Poly& A, const Poly& B) {
    if (A.empty() || B.empty()) return {};
    Poly P = A;
    if (B.size() >= 3) { int m = B.size();
        for (int i = 0; i < m && !P.empty(); i++) { const Pt& a = B[i]; const Pt& b = B[(i + 1) % m];
            ll nx = -(b.y - a.y), ny = b.x - a.x; P = clip(P, nx, ny, dot(nx, ny, a)); } }
    else { ll x0 = LLONG_MAX, x1 = LLONG_MIN, y0 = LLONG_MAX, y1 = LLONG_MIN;
        for (auto& q : B) { x0 = min(x0, q.x); x1 = max(x1, q.x); y0 = min(y0, q.y); y1 = max(y1, q.y); }
        P = clip(P, 1, 0, x0); P = clip(P, -1, 0, -x1); P = clip(P, 0, 1, y0); P = clip(P, 0, -1, -y1); }
    return P;
}
// exact closed containment (degenerate polygons included)
static bool contains(const Poly& P, const Pt& q) {
    int m = P.size(); if (!m) return false;
    if (m == 1) return P[0] == q;
    if (m == 2) { if (crs(P[0], P[1], q) != 0) return false;
        return min(P[0].x, P[1].x) <= q.x && q.x <= max(P[0].x, P[1].x) && min(P[0].y, P[1].y) <= q.y && q.y <= max(P[0].y, P[1].y); }
    for (int i = 0; i < m; i++) if (crs(P[i], P[(i + 1) % m], q) < 0) return false;
    return true;
}
static inline Pt rot(Pt p, int q) { q &= 3; for (int i = 0; i < q; i++) p = Pt{-p.y, p.x}; return p; }

// ---------------- marks ----------------
static Pt RED[22], BLUE[22];
static void initMarks() {
    vector<Pt> v;
    for (int y : {9, 25, 41}) for (int x : {10, 20, 30, 40}) v.push_back({x * 10000LL, y * 10000LL});
    for (int y : {17, 33}) for (int x : {5, 15, 25, 35, 45}) v.push_back({x * 10000LL, y * 10000LL});
    sort(v.begin(), v.end());
    if (v.size() != 22) die("marks");
    for (int i = 0; i < 22; i++) { RED[i] = v[i]; BLUE[i] = Pt{5 * U0 - v[i].y, v[i].x}; }
}
static inline ll d2(const Pt& a, const Pt& b) { ll dx = a.x - b.x, dy = a.y - b.y; return dx * dx + dy * dy; }

// ---------------- symmetry ----------------
// g(x,y) for the 8 board isometries; returns colour flip flag
static Pt isoApply(int g, Pt p) {
    ll x = p.x, y = p.y, S = 5 * U0;
    switch (g) { case 0: return {x, y}; case 1: return {S - x, y}; case 2: return {x, S - y}; case 3: return {S - x, S - y};
        case 4: return {y, x}; case 5: return {S - y, x}; case 6: return {y, S - x}; default: return {S - y, S - x}; }
}
static int idxOf(const Pt* arr, Pt p) { for (int i = 0; i < 22; i++) if (arr[i] == p) return i; return -1; }
// perm[g][c][i]: image of mark i of colour c (0 red,1 blue) -> (colour', index)
static int PERMC[8][2][22], PERMI[8][2][22];
static bool FLIP[8];
static void initSym() {
    for (int g = 0; g < 8; g++) for (int c = 0; c < 2; c++) for (int i = 0; i < 22; i++) {
        Pt q = isoApply(g, c ? BLUE[i] : RED[i]);
        int r = idxOf(RED, q), b = idxOf(BLUE, q);
        if (r >= 0 && b >= 0) die("mark in both colours");
        if (r < 0 && b < 0) die("isometry does not preserve mark set");
        PERMC[g][c][i] = r >= 0 ? 0 : 1; PERMI[g][c][i] = r >= 0 ? r : b; }
    for (int g = 0; g < 8; g++) { FLIP[g] = PERMC[g][0][0] == 1;
        for (int c = 0; c < 2; c++) for (int i = 0; i < 22; i++) if (PERMC[g][c][i] != (FLIP[g] ? 1 - c : c)) die("mixed colour map"); }
}
static unsigned mapMask(int g, int c, unsigned m) { unsigned r = 0; for (int i = 0; i < 22; i++) if (m >> i & 1) r |= 1u << PERMI[g][c][i]; return r; }
static pair<unsigned, unsigned> mapPair(int g, unsigned a, unsigned b) {
    unsigned ra = mapMask(g, 0, a), rb = mapMask(g, 1, b);
    return FLIP[g] ? make_pair(rb, ra) : make_pair(ra, rb);
}
static vector<unsigned> allMasks() { vector<unsigned> v; unsigned full = (1u << 22) - 1;
    for (int i = 0; i < 22; i++) for (int j = i + 1; j < 22; j++) v.push_back(full & ~(1u << i) & ~(1u << j));
    sort(v.begin(), v.end()); return v; }
struct Asg { unsigned a, b; vector<int> r, j; };  // tile t: red r[t] (increasing), blue j[t]
static Asg mapAsg(int g, const Asg& A) {
    vector<pair<int, int>> t;
    for (size_t k = 0; k < A.r.size(); k++) { int r2 = PERMI[g][0][A.r[k]], j2 = PERMI[g][1][A.j[k]];
        if (FLIP[g]) t.push_back({j2, r2}); else t.push_back({r2, j2}); }
    sort(t.begin(), t.end()); Asg B; auto pr = mapPair(g, A.a, A.b); B.a = pr.first; B.b = pr.second;
    for (size_t k = 0; k < t.size(); k++) { B.r.push_back(t[k].first); B.j.push_back(t[k].second); }
    return B;
}

// ---------------- angular geometry ----------------
struct Geo {
    int N; vector<Pt> d; vector<ll> L;      // endpoints e = 0..N
    vector<Pt> ray; vector<ll> rayL;        // 4N rays
    vector<vector<ll>> bsc;                 // [k][m] scaled half-width lower bound, floored
    vector<ll> boxlo;                       // [k]
    vector<array<Pt, 8>> sqN; vector<array<ll, 8>> sqH;   // assigned-mark normals, offsets
    vector<vector<Pt>> omN; vector<vector<ll>> omC;       // other-mark normals, floored thresholds
};
static ll floorDiv(i128 a, i128 b) { return (ll)fdiv(a, b); }
static Geo makeGeo(int N) {
    if (N < 4 || N > 80) die("N range");
    Geo G; G.N = N; ll NN = (ll)N * N;
    for (int e = 0; e <= N; e++) { G.d.push_back({NN - (ll)e * e, 2LL * N * e}); G.L.push_back(NN + (ll)e * e); }
    for (int q = 0; q < 4; q++) for (int k = 0; k < N; k++) { G.ray.push_back(rot(G.d[k], q)); G.rayL.push_back(G.L[k]); }
    int R = 4 * N; G.bsc.assign(N, vector<ll>(R));
    for (int k = 0; k < N; k++) for (int m = 0; m < R; m++) {
        int km = m % N; Pt r = G.ray[m]; ll Lr = G.rayL[m];
        if (km == k || km == (k + 1) % N) {
            if (MUT == 2) G.bsc[k][m] = floorDiv((i128)Lr * U0, 2);   // invalid: ignores the cos(delta/2) factor
            else G.bsc[k][m] = floorDiv((i128)Lr * U0 * (2 * NN - 1), 4 * NN);
        } else { ll best = LLONG_MAX;
            for (int e : {k, k + 1}) { Pt de = G.d[e];
                i128 dt = (i128)r.x * de.x + (i128)r.y * de.y, cr = (i128)r.x * de.y - (i128)r.y * de.x;
                if (dt < 0) dt = -dt; if (cr < 0) cr = -cr;
                ll v = floorDiv(cmul(U0, dt + cr), 2 * G.L[e]); best = min(best, v); }
            G.bsc[k][m] = best; } }
    for (int k = 0; k < N; k++) {
        ll lo = LLONG_MAX;
        for (int e : {k, k + 1}) lo = min(lo, floorDiv((i128)U0 * (G.d[e].x + G.d[e].y), 2 * G.L[e]));
        G.boxlo.push_back(lo);
        ll N2 = 2 * N, kk = 2 * k + 1; Pt mv{N2 * N2 - kk * kk, 2 * N2 * kk}; ll Lm = N2 * N2 + kk * kk;
        array<Pt, 8> nn; array<ll, 8> hh;
        for (int q = 0; q < 4; q++) { Pt r = rot(mv, q); i128 best = 0;
            for (int e : {k, k + 1}) { Pt de = G.d[e];
                i128 dt = (i128)r.x * de.x + (i128)r.y * de.y, cr = (i128)r.x * de.y - (i128)r.y * de.x;
                if (dt < 0) dt = -dt; if (cr < 0) cr = -cr;
                // compare U0*(dt+cr)/(2L_e) as fractions; keep ceiling of max
                i128 v = cdiv(cmul(U0, dt + cr), 2 * G.L[e]); best = max(best, v); }
            nn[q] = r; hh[q] = (ll)best; }
        Pt g{mv.x - mv.y, mv.y + mv.x};  // mv + rot(mv)
        for (int q = 0; q < 4; q++) { nn[4 + q] = rot(g, q); hh[4 + q] = Lm * U0; }
        G.sqN.push_back(nn); G.sqH.push_back(hh);
        vector<Pt> on; vector<ll> oc;
        for (int q = 0; q < 4; q++) for (int e : {k, k + 1}) { Pt r = rot(G.d[e], q); on.push_back(r);
            oc.push_back(floorDiv((i128)G.L[e] * U0 * (2 * NN - 1), 4 * NN)); }
        G.omN.push_back(on); G.omC.push_back(oc); }
    return G;
}

// base polygon: walls, assigned mark, nearest-mark rule against all marks of the colour
// co = 0 for red, 1 for blue: axis labels are counted from the quarter-turned frame for blue, so that the sequence
// of outer clips for blue is exactly the quarter-turn of the sequence for red (makes the colour-exchange control exact).
static Poly basePoly(const Geo& G, const Pt* M, int pi, int k) {
    int co = (M == BLUE) ? 1 : 0;
    ll lo = G.boxlo[k]; Poly P = boxPoly(lo, lo, W - lo, W - lo);
    Pt p = M[pi];
    for (int i0 = 0; i0 < 8 && !P.empty(); i0++) { int i = (i0 & 4) | ((i0 + co) & 3); Pt n = G.sqN[k][i]; P = clip(P, n.x, n.y, dot(n.x, n.y, p) - G.sqH[k][i]); }
    for (int qi = 0; qi < 22 && !P.empty(); qi++) { if (qi == pi) continue; Pt q = M[qi];
        if (d2(p, q) > 4 * U0 * U0) continue;
        vector<Pt> acc;
        for (int qu0 = 0; qu0 < 4; qu0++) { int qu = (qu0 + co) & 3; Poly Q = P; bool ok = true;
            for (int qv0 = 0; qv0 < 4 && ok; qv0++) { int qv = (qv0 + co) & 3;
                if (qv == qu) { bool any = false;
                    for (int e : {k, k + 1}) { Pt U = rot(G.d[e], qu); if (dot(U.x, U.y, Pt{q.x - p.x, q.y - p.y}) >= 0) any = true; if (MUT == 1) break; }
                    if (!any) ok = false; continue; }
                vector<Pt> pts;
                for (int e : {k, k + 1}) { Pt U = rot(G.d[e], qu), V = rot(G.d[e], qv);
                    ll nx = V.x - U.x, ny = V.y - U.y; ll thr = dot(V.x, V.y, p) - dot(U.x, U.y, q);
                    Poly c = clip(Q, nx, ny, thr); pts.insert(pts.end(), c.begin(), c.end());
                    if (MUT == 1) break; }   // invalid: drops the second endpoint alternative
                Q = hull(pts); if (Q.empty()) ok = false; }
            if (ok) acc.insert(acc.end(), Q.begin(), Q.end()); }
        P = hull(acc); }
    return P;
}
// a selected mark p2 of another tile lies outside this tile
static Poly otherMark(const Geo& G, const Poly& P, int k, const Pt& p2) {
    const auto& ns = G.omN[k]; vector<ll> th(8);
    for (int i = 0; i < 8; i++) th[i] = dot(ns[i].x, ns[i].y, p2) + G.omC[k][i];
    return trim(P, ns, th);
}

// ---------------- tile sets and sweeps ----------------
typedef vector<Poly> Tile;   // [bin]
static bool alive(const Tile& T) { for (auto& p : T) if (!p.empty()) return true; return false; }
static vector<ll> profile(const Geo& G, const Tile& F) {
    int R = 4 * G.N; vector<ll> lo(R, LLONG_MAX);
    for (int j = 0; j < G.N; j++) { const Poly& P = F[j]; if (P.empty()) continue;
        for (int m = 0; m < R; m++) { ll mn = LLONG_MAX; for (auto& v : P) mn = min(mn, dot(G.ray[m].x, G.ray[m].y, v));
            lo[m] = min(lo[m], mn + G.bsc[j][m]); } }
    return lo;
}
static void separate(const Geo& G, Tile& T, const vector<ll>& lo) {
    int R = 4 * G.N; vector<ll> th(R);
    for (int k = 0; k < G.N; k++) { if (T[k].empty()) continue;
        for (int m = 0; m < R; m++) th[m] = lo[m] + G.bsc[k][m];
        T[k] = trim(T[k], G.ray, th); }
}
// one sweep; order: increasing on odd sweeps (sw odd), decreasing on even
static bool sweep(const Geo& G, vector<Tile>& tiles, const vector<vector<int>>& nb, int sw, vector<vector<ll>>& prof) {
    int n = tiles.size();
    for (int s = 0; s < n; s++) { int t = (sw % 2 == 1) ? s : n - 1 - s;
        for (int f : nb[t]) separate(G, tiles[t], prof[f]);
        if (!alive(tiles[t])) return false;
        prof[t] = profile(G, tiles[t]); }
    return true;
}

// ---------------- chords ----------------
static ll SQ2NUM = 141422, SQ2DEN = 100000;
struct ChordBin { ll Amax_num, Amax_den; ll Slo_n, Slo_d, Shi_n, Shi_d; };
static vector<ChordBin> chordGeo(const Geo& G) {
    vector<ChordBin> v;
    for (int k = 0; k < G.N; k++) { ChordBin c; c.Amax_num = 0; c.Amax_den = 1;
        // Amax = max over endpoints of max(cos,sin) = max(dx,dy)/L
        for (int e : {k, k + 1}) { ll a = max(G.d[e].x, G.d[e].y), L = G.L[e];
            if ((i128)a * c.Amax_den > (i128)c.Amax_num * L) { c.Amax_num = a; c.Amax_den = L; } }
        ll s0 = G.d[k].x + G.d[k].y, L0 = G.L[k], s1 = G.d[k + 1].x + G.d[k + 1].y, L1 = G.L[k + 1];
        if ((i128)s0 * L1 <= (i128)s1 * L0) { c.Slo_n = s0; c.Slo_d = L0; c.Shi_n = s1; c.Shi_d = L1; }
        else { c.Slo_n = s1; c.Slo_d = L1; c.Shi_n = s0; c.Shi_d = L0; }
        bool c45 = (G.d[k].x >= G.d[k].y) && (G.d[k + 1].x <= G.d[k + 1].y);
        if (c45) { c.Shi_n = SQ2NUM; c.Shi_d = SQ2DEN; }
        v.push_back(c); }
    return v;
}
// floor(U0*lambda) guaranteed chord for max centre distance D (scaled) in bin
static ll lamBin(const ChordBin& c, ll D) {
    i128 best = fdiv((i128)U0 * c.Amax_den, c.Amax_num);
    for (int s = 0; s < 2; s++) { ll sN = s ? c.Shi_n : c.Slo_n, sD = s ? c.Shi_d : c.Slo_d;
        i128 v1 = (i128)sN * U0 - (i128)2 * D * sD;   // (S-2d)*sD*U0
        if (v1 < 0) return 0;
        i128 q = (i128)sN * sN - (i128)sD * sD;        // (S^2-1)*sD^2
        if (q == 0) continue;
        if (q < 0) die("S<1");
        best = min(best, fdiv(cmul(v1, sD), q)); }
    return (ll)max<i128>(best, 0);
}
// floor of forbidden strip radius for threshold T (scaled), or -1 if none
static ll stripR(const ChordBin& c, ll T) {
    if ((i128)T * c.Amax_num > (i128)U0 * c.Amax_den) return -1;   // tau > 1/Amax
    i128 best = -1; bool first = true;
    for (int s = 0; s < 2; s++) { ll sN = s ? c.Shi_n : c.Slo_n, sD = s ? c.Shi_d : c.Slo_d;
        i128 num = cmul((i128)U0 * sN, sD) - cmul(T, (i128)sN * sN - (i128)sD * sD);
        i128 r = fdiv(num, cmul(2, (i128)sD * sD));
        if (first || r < best) best = r; first = false; }
    return best < 0 ? -1 : (ll)best;
}
static bool chords(const Geo& G, const vector<ChordBin>& CB, vector<Tile>& tiles) {
    int n = tiles.size();
    for (int dir = 0; dir < 2; dir++) for (ll c = 2500; c < W; c += 2500) {
        vector<ll> lam(n); ll sum = 0;
        for (int t = 0; t < n; t++) { ll lt = LLONG_MAX;
            for (int k = 0; k < G.N; k++) { const Poly& P = tiles[t][k]; if (P.empty()) continue;
                ll D = 0; for (auto& v : P) D = max(D, llabs((dir ? v.x : v.y) - c));
                lt = min(lt, lamBin(CB[k], D)); }
            lam[t] = lt; sum += lt; }
        if (sum >= W) return false;
        for (int t = 0; t < n; t++) { ll T = W - (sum - lam[t]);
            for (int k = 0; k < G.N; k++) { Poly& P = tiles[t][k]; if (P.empty()) continue;
                ll R = stripR(CB[k], T); if (R < 0) continue;
                ll mx = LLONG_MIN, mn = LLONG_MAX; for (auto& v : P) { ll z = dir ? v.x : v.y; mx = max(mx, z); mn = min(mn, z); }
                bool up = mx >= c + R, dn = mn <= c - R;
                if (up && dn) continue;
                if (up) P = dir ? clip(P, 1, 0, c + R) : clip(P, 0, 1, c + R);
                else if (dn) P = dir ? clip(P, -1, 0, -(c - R)) : clip(P, 0, -1, -(c - R));
                else P.clear(); }
            if (!alive(tiles[t])) return false; } }
    return true;
}

// ---------------- single-colour pass ----------------
struct Single { bool ok; vector<Tile> tiles; };  // tiles indexed by mark index 0..21 (unselected empty)
static Single singleColour(const Geo& G, const Pt* M, const vector<vector<Poly>>& base, unsigned mask, int nsweeps) {
    Single S; S.ok = true; S.tiles.assign(22, Tile());
    vector<int> sel; for (int i = 0; i < 22; i++) if (mask >> i & 1) sel.push_back(i);
    int n = sel.size(); vector<Tile> T(n, Tile(G.N));
    for (int t = 0; t < n; t++) for (int k = 0; k < G.N; k++) { Poly P = base[sel[t]][k];
        for (int u = 0; u < n && !P.empty(); u++) if (u != t && d2(M[sel[t]], M[sel[u]]) <= 4 * U0 * U0) P = otherMark(G, P, k, M[sel[u]]);
        T[t][k] = P; }
    for (int t = 0; t < n; t++) if (!alive(T[t])) { S.ok = false; return S; }
    vector<vector<int>> nb(n);
    for (int t = 0; t < n; t++) for (int u = 0; u < n; u++) if (u != t && d2(M[sel[t]], M[sel[u]]) <= 4 * U0 * U0) nb[t].push_back(u);
    vector<vector<ll>> prof(n); for (int t = 0; t < n; t++) prof[t] = profile(G, T[t]);
    for (int sw = 1; sw <= nsweeps; sw++) if (!sweep(G, T, nb, sw, prof)) { S.ok = false; return S; }
    for (int t = 0; t < n; t++) S.tiles[sel[t]] = T[t];
    return S;
}

// ---------------- joint pass ----------------
struct JointCtx { const Geo* G; vector<ChordBin> CB; vector<vector<int>> nb; int Jsweeps; };
static bool jointSweeps(const JointCtx& C, vector<Tile>& T, int nsw) {
    int n = T.size(); vector<vector<ll>> prof(n); for (int t = 0; t < n; t++) prof[t] = profile(*C.G, T[t]);
    for (int sw = 1; sw <= nsw; sw++) {
        if (!sweep(*C.G, T, C.nb, sw, prof)) return false;
        if (sw % 3 == 0) { if (!chords(*C.G, C.CB, T)) return false;
            for (int t = 0; t < n; t++) prof[t] = profile(*C.G, T[t]); } }
    return true;
}
static long long SPLITLEAVES = 0;
static bool splitSolve(const JointCtx& C, vector<Tile>& T, int depth) {
    if (depth == 0) return true;
    int bt = -1, bdir = 0; ll bw = -1, blo = 0, bhi = 0;
    for (int t = 0; t < (int)T.size(); t++) for (int dir = 0; dir < 2; dir++) { ll lo = LLONG_MAX, hi = LLONG_MIN;
        for (auto& P : T[t]) for (auto& v : P) { ll z = dir ? v.y : v.x; lo = min(lo, z); hi = max(hi, z); }
        if (hi - lo > bw) { bw = hi - lo; bt = t; bdir = dir; blo = lo; bhi = hi; } }
    ll mid = (ll)fdiv((i128)blo + bhi, 2);
    for (int side = 0; side < 2; side++) { vector<Tile> Ch = T;
        for (auto& P : Ch[bt]) { if (P.empty()) continue;
            if (side == 0) P = bdir ? clip(P, 0, -1, -mid) : clip(P, -1, 0, -mid);
            else P = bdir ? clip(P, 0, 1, mid) : clip(P, 1, 0, mid); }
        if (!alive(Ch[bt])) continue;
        if (!jointSweeps(C, Ch, 6)) continue;
        if (splitSolve(C, Ch, depth - 1)) return true; }
    return false;
}
struct Book { map<unsigned, Single> red, blue; };
static bool jointAssign(const Geo& G, const vector<ChordBin>& CB, const Book& B, const Asg& A, int Jsweeps, int depth) {
    const Single& SR = B.red.at(A.a); const Single& SB = B.blue.at(A.b);
    if (!SR.ok || !SB.ok) return false;
    int n = A.r.size(); vector<Tile> T(n, Tile(G.N));
    for (int t = 0; t < n; t++) { for (int k = 0; k < G.N; k++) {
            Poly P = intersectP(SR.tiles[A.r[t]][k], SB.tiles[A.j[t]][k]);
            // cross-colour: the other tile's marks of either colour lie outside this tile
            for (int u = 0; u < n && !P.empty(); u++) if (u != t) {
                if (d2(RED[A.r[t]], BLUE[A.j[u]]) <= 4 * U0 * U0) P = otherMark(G, P, k, BLUE[A.j[u]]);
                if (d2(BLUE[A.j[t]], RED[A.r[u]]) <= 4 * U0 * U0) P = otherMark(G, P, k, RED[A.r[u]]); }
            T[t][k] = P; }
        if (!alive(T[t])) return false; }
    JointCtx C; C.G = &G; C.CB = CB; C.nb.assign(n, {}); C.Jsweeps = Jsweeps;
    for (int t = 0; t < n; t++) for (int u = 0; u < n; u++) if (u != t) {
        ll sx = RED[A.r[t]].x + BLUE[A.j[t]].x - RED[A.r[u]].x - BLUE[A.j[u]].x;
        ll sy = RED[A.r[t]].y + BLUE[A.j[t]].y - RED[A.r[u]].y - BLUE[A.j[u]].y;
        if ((i128)sx * sx + (i128)sy * sy <= (i128)11 * U0 * U0) C.nb[t].push_back(u); }
    if (!jointSweeps(C, T, Jsweeps)) return false;
    return splitSolve(C, T, depth);
}

// ---------------- matching ----------------
static long long enumMatch(const vector<vector<int>>& adj, int i, unsigned used, vector<int>& cur, const function<void(const vector<int>&)>& emit, bool omitLast = false) {
    if (i == (int)adj.size()) { emit(cur); return 1; }
    long long c = 0; int lim = adj[i].size(); if (omitLast && lim > 0) lim--;
    for (int q = 0; q < lim; q++) { int j = adj[i][q]; if (used >> j & 1) continue;
        cur[i] = j; c += enumMatch(adj, i + 1, used | 1u << j, cur, emit, omitLast); }
    return c;
}

// ---------------- I/O ----------------
static bool parseRow(const string& s, Asg& A) {
    istringstream is(s); string ab; if (!(is >> ab)) return false;
    size_t us = ab.find('_'); if (us == string::npos) die("bad row");
    A.a = stoul(ab.substr(0, us)); A.b = stoul(ab.substr(us + 1));
    vector<int> r; for (int i = 0; i < 22; i++) if (A.a >> i & 1) r.push_back(i);
    if (r.size() != 20) die("mask a popcount");
    unsigned seen = 0;
    A.r.resize(20); A.j.resize(20);
    for (int t = 0; t < 20; t++) { int j; if (!(is >> j)) die("short row"); A.r[t] = r[t]; A.j[t] = j;
        if (j < 0 || j > 21 || !(A.b >> j & 1) || (seen >> j & 1)) die("blue index invalid for mask b"); seen |= 1u << j; }
    if (seen != A.b) die("blue indices do not cover mask b");
    string extra; if (is >> extra) die("long row");
    return true;
}
static string rowStr(const Asg& A) { string s = to_string(A.a) + "_" + to_string(A.b); for (size_t t = 0; t < A.j.size(); t++) s += " " + to_string(A.j[t]); return s; }

static vector<vector<Poly>> allBase(const Geo& G, const Pt* M) {
    vector<vector<Poly>> base(22, vector<Poly>(G.N));
#pragma omp parallel for schedule(dynamic)
    for (int x = 0; x < 22 * G.N; x++) base[x / G.N][x % G.N] = basePoly(G, M, x / G.N, x % G.N);
    return base;
}
static map<unsigned, Single> singles(const Geo& G, const Pt* M, const set<unsigned>& masks, int ns) {
    auto base = allBase(G, M); vector<unsigned> v(masks.begin(), masks.end()); vector<Single> out(v.size());
#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < (int)v.size(); i++) out[i] = singleColour(G, M, base, v[i], ns);
    map<unsigned, Single> r; for (size_t i = 0; i < v.size(); i++) r[v[i]] = out[i]; return r;
}

static void census(vector<pair<unsigned, unsigned>>* repsOut) {
    auto M = allMasks(); map<int, long long> osz; long long pairs = 0, reps = 0;
    for (unsigned a : M) for (unsigned b : M) { pairs++;
        set<pair<unsigned, unsigned>> orb; for (int g = 0; g < 8; g++) orb.insert(mapPair(g, a, b));
        for (auto& p : orb) if (__builtin_popcount(p.first) != 20 || __builtin_popcount(p.second) != 20) die("orbit popcount");
        if (*orb.begin() == make_pair(a, b)) { reps++; osz[orb.size()]++; if (repsOut) repsOut->push_back({a, b}); } }
    printf("census: masks per colour %zu, pairs %lld, representatives %lld\n", M.size(), pairs, reps);
    for (auto& kv : osz) printf("  orbit size %d: %lld representatives\n", kv.first, kv.second);
}

int MAINNAME(int argc, char** argv) {
    initMarks(); initSym();
    if (getenv("W1A_W")) W = atoll(getenv("W1A_W"));
    if (getenv("W1A_MUT")) MUT = atoi(getenv("W1A_MUT"));
    if (argc < 2) { fprintf(stderr, "usage: w1a census | passA N S out counts | pass N S J D in out counts | asg N S J D (row on stdin)\n"); return 1; }
    string cmd = argv[1];
    if (cmd == "census") { census(nullptr); return 0; }
    if (cmd == "marks") { for (int i = 0; i < 22; i++) printf("%d red (%lld,%lld) blue (%lld,%lld)\n", i, RED[i].x, RED[i].y, BLUE[i].x, BLUE[i].y);
        for (int g = 0; g < 8; g++) { printf("g%d flip=%d red->", g, (int)FLIP[g]); for (int i = 0; i < 22; i++) printf(" %d", PERMI[g][0][i]); printf("\n"); } return 0; }
    if (cmd == "passA") {
        int N = atoi(argv[2]), S = atoi(argv[3]); string out = argv[4], cnt = argv[5];
        Geo G = makeGeo(N); vector<pair<unsigned, unsigned>> reps; census(&reps);
        auto Ms = allMasks(); set<unsigned> ms(Ms.begin(), Ms.end());
        auto R = singles(G, RED, ms, S), B = singles(G, BLUE, ms, S);
        int deadR = 0, deadB = 0; for (auto& kv : R) deadR += !kv.second.ok; for (auto& kv : B) deadB += !kv.second.ok;
        printf("passA N=%d sweeps=%d: dead red masks %d, dead blue masks %d (of %zu)\n", N, S, deadR, deadB, ms.size());
        FILE* fo = fopen(out.c_str(), "w"); FILE* fc = fopen(cnt.c_str(), "w"); long long total = 0, maxc = 0;
        vector<long long> cnts(reps.size()); vector<string> buf(reps.size());
#pragma omp parallel for schedule(dynamic)
        for (int ri = 0; ri < (int)reps.size(); ri++) { unsigned a = reps[ri].first, b = reps[ri].second;
            const Single& SR = R.at(a); const Single& SB = B.at(b); long long c = 0; string s;
            if (SR.ok && SB.ok) {
                vector<int> rs, bs; for (int i = 0; i < 22; i++) { if (a >> i & 1) rs.push_back(i); if (b >> i & 1) bs.push_back(i); }
                vector<vector<int>> adj(20);
                for (int t = 0; t < 20; t++) for (int j : bs) { if (d2(RED[rs[t]], BLUE[j]) > 2 * U0 * U0) continue;
                    bool hit = false; for (int k = 0; k < N && !hit; k++) hit = !intersectP(SR.tiles[rs[t]][k], SB.tiles[j][k]).empty();
                    if (hit) adj[t].push_back(j); }
                vector<int> cur(20);
                c = enumMatch(adj, 0, 0, cur, [&](const vector<int>& m) { Asg A; A.a = a; A.b = b; A.r = rs; A.j = m; s += rowStr(A) + "\n"; }); }
            cnts[ri] = c; buf[ri] = s; }
        for (size_t ri = 0; ri < reps.size(); ri++) { fputs(buf[ri].c_str(), fo); fprintf(fc, "%u_%u %lld\n", reps[ri].first, reps[ri].second, cnts[ri]);
            total += cnts[ri]; maxc = max(maxc, cnts[ri]); }
        fclose(fo); fclose(fc); printf("passA survivors %lld (max per representative %lld)\n", total, maxc); return 0; }
    if (cmd == "pass" || cmd == "asg") {
        int N = atoi(argv[2]), S = atoi(argv[3]), J = atoi(argv[4]), D = atoi(argv[5]);
        vector<Asg> in; vector<string> rows;
        if (cmd == "pass") { ifstream f(argv[6]); string s; while (getline(f, s)) { Asg A; if (parseRow(s, A)) { in.push_back(A); rows.push_back(s); } } }
        else { string s; while (getline(cin, s)) { Asg A; if (parseRow(s, A)) { in.push_back(A); rows.push_back(s); } } }
        { set<string> u(rows.begin(), rows.end()); if (u.size() != rows.size()) printf("WARNING duplicates in input: %zu\n", rows.size() - u.size()); }
        Geo G = makeGeo(N); auto CB = chordGeo(G);
        set<unsigned> ma, mb; for (auto& A : in) { ma.insert(A.a); mb.insert(A.b); }
        Book Bk; Bk.red = singles(G, RED, ma, S); Bk.blue = singles(G, BLUE, mb, S);
        vector<char> keep(in.size());
        auto t0 = chrono::steady_clock::now(); atomic<long long> done{0};
#pragma omp parallel for schedule(dynamic)
        for (int i = 0; i < (int)in.size(); i++) { keep[i] = jointAssign(G, CB, Bk, in[i], J, D);
            long long dn = ++done; if (dn % 1000 == 0) { double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                fprintf(stderr, "progress %lld/%zu %.0fs\n", dn, in.size(), el); } }
        long long nk = 0;
        if (cmd == "pass") { FILE* fo = fopen(argv[7], "w"); map<string, long long> pc;
            for (size_t i = 0; i < in.size(); i++) { string key = to_string(in[i].a) + "_" + to_string(in[i].b); pc[key] += 0;
                if (keep[i]) { fputs((rows[i] + "\n").c_str(), fo); nk++; pc[key]++; } }
            fclose(fo); FILE* fc = fopen(argv[8], "w"); for (auto& kv : pc) fprintf(fc, "%s %lld\n", kv.first.c_str(), kv.second); fclose(fc); }
        else for (size_t i = 0; i < in.size(); i++) { printf("%s -> %s\n", rows[i].c_str(), keep[i] ? "KEEP" : "REJECT"); nk += keep[i]; }
        printf("pass N=%d S=%d J=%d D=%d: input %zu, survivors %lld\n", N, S, J, D, in.size(), nk); return 0; }
    fprintf(stderr, "unknown command\n"); return 1;
}
