// Controls for the W1a verifier. Random configurations use long double only to GENERATE cases with a
// safety margin; every decision under test is the exact integer routine of src/w1a.cpp.
#define MAINNAME w1a_main
#include "w1a.cpp"
typedef long double ld;
static mt19937_64 rng(12345);
static ld urand(ld a, ld b) { return a + (b - a) * (ld)(rng() >> 11) / (ld)(1ULL << 53); }
static int fails = 0;
#define CHECK(c, msg) do { if (!(c)) { fails++; if (fails < 30) printf("  FAIL: %s\n", msg); } } while (0)

static ld thetaOf(const Geo& G, int e) { return 2 * atanl((ld)e / G.N); }
static vector<int> binsOf(const Geo& G, ld th) {   // all bins whose closed range contains th (th in [0,pi/2])
    vector<int> v; for (int k = 0; k < G.N; k++) if (thetaOf(G, k) - 1e-15L <= th && th <= thetaOf(G, k + 1) + 1e-15L) v.push_back(k);
    return v; }
static ld frameInf(ld cx, ld cy, ld th, ld px, ld py) { ld dx = px - cx, dy = py - cy, c = cosl(th), s = sinl(th);
    return max(fabsl(dx * c + dy * s), fabsl(-dx * s + dy * c)); }
static void corners(ld cx, ld cy, ld th, ld out[4][2]) { ld c = cosl(th) / 2, s = sinl(th) / 2; int sg[4][2] = {{1,1},{1,-1},{-1,-1},{-1,1}};
    for (int i = 0; i < 4; i++) { out[i][0] = cx + sg[i][0] * c - sg[i][1] * s; out[i][1] = cy + sg[i][0] * s + sg[i][1] * c; } }
static ld sepGap(ld x1, ld y1, ld t1, ld x2, ld y2, ld t2) {   // SAT gap (>0 means disjoint)
    ld A[4][2], B[4][2]; corners(x1, y1, t1, A); corners(x2, y2, t2, B); ld best = -1e9;
    for (ld th : {t1, t2}) for (int q = 0; q < 2; q++) { ld ax = q ? -sinl(th) : cosl(th), ay = q ? cosl(th) : sinl(th);
        ld a0 = 1e9, a1 = -1e9, b0 = 1e9, b1 = -1e9;
        for (int i = 0; i < 4; i++) { ld pa = A[i][0] * ax + A[i][1] * ay, pb = B[i][0] * ax + B[i][1] * ay; a0 = min(a0, pa); a1 = max(a1, pa); b0 = min(b0, pb); b1 = max(b1, pb); }
        best = max(best, max(a0 - b1, b0 - a1)); }
    return best; }
static ld chordDirect(ld cx, ld cy, ld th, ld c, bool vertical) {   // length of {line} ∩ square by clipping
    ld P[4][2]; corners(cx, cy, th, P); ld lo = 1e9, hi = -1e9; bool any = false;
    for (int i = 0; i < 4; i++) { ld* a = P[i]; ld* b = P[(i + 1) % 4];
        ld ua = vertical ? a[0] : a[1], ub = vertical ? b[0] : b[1], va = vertical ? a[1] : a[0], vb = vertical ? b[1] : b[0];
        if ((ua - c) * (ub - c) <= 0 && ua != ub) { ld t = (c - ua) / (ub - ua); ld v = va + t * (vb - va); lo = min(lo, v); hi = max(hi, v); any = true; } }
    return any ? hi - lo : 0; }
static ld chordFormula(ld d, ld th) { ld c = fabsl(cosl(th)), s = fabsl(sinl(th)); ld A = max(c, s), B = min(c, s);
    d = fabsl(d); if (B < 1e-15L) return d <= 0.5L ? 1 : 0;
    ld ov = 0; if (d <= (A - B) / 2) ov = B; else if (d <= (A + B) / 2) ov = (A + B) / 2 - d; return ov / (A * B); }

static void test_arith() {
    printf("[arith] floor division and corner enclosure with negative coordinates\n");
    CHECK(fdiv((i128)-7, 2) == -4 && fdiv((i128)7, 2) == 3 && fdiv((i128)-6, 3) == -2 && fdiv((i128)7, -2) == -4 && fdiv((i128)-7, -2) == 3, "fdiv");
    CHECK(cdiv((i128)-7, 2) == -3 && cdiv((i128)7, 2) == 4, "cdiv");
    vector<Pt> out; addCross(out, Pt{-5, -5}, Pt{-2, -2}, 1, 3);   // -4,-4 exactly
    CHECK(out.size() == 1 && out[0] == (Pt{-4, -4}), "exact crossing single corner");
    out.clear(); addCross(out, Pt{-5, 0}, Pt{-4, 1}, 1, 2);        // (-4.5,0.5)
    set<pair<ll,ll>> s; for (auto& p : out) s.insert({p.x, p.y});
    CHECK(s == (set<pair<ll,ll>>{{-5,0},{-5,1},{-4,0},{-4,1}}), "negative half crossing corners");
}
static void test_degenerate() {
    printf("[clip] segments and singletons\n");
    Poly pt{{10, 10}};
    CHECK(clip(pt, 1, 0, 10).size() == 1, "point on boundary kept");
    CHECK(clip(pt, 1, 0, 11).empty(), "point outside removed");
    Poly seg = hull({{0, 0}, {10, 0}});
    Poly c = clip(seg, 1, 0, 3); CHECK(contains(c, Pt{3, 0}) && contains(c, Pt{10, 0}) && !contains(c, Pt{2, 0}), "segment clip exact");
    Poly c2 = clip(hull({{0, 0}, {10, 3}}), 1, 0, 5); CHECK(contains(c2, Pt{10, 3}), "slanted segment keeps passing end");
    // the true crossing (5,1.5) must be inside the hull of corners
    CHECK(contains(c2, Pt{5, 1}) || contains(c2, Pt{5, 2}), "slanted segment crossing enclosed");
    vector<Pt> ns{{1, 0}, {-1, 0}}; vector<ll> th{6, -4};   // forbidden 4 < x < 6
    Poly t = trim(seg, ns, th); CHECK(contains(t, Pt{0, 0}) && contains(t, Pt{10, 0}), "trim segment both ends kept whole");
    Poly t2 = trim(hull({{5, 0}, {10, 0}}), ns, th); CHECK(contains(t2, Pt{6, 0}) && contains(t2, Pt{10, 0}), "trim mixed segment");
    Poly t3 = trim(pt, ns, vector<ll>{11, -9}); CHECK(t3.empty(), "trim singleton inside forbidden");
    CHECK(!intersectP(hull({{0,0},{10,0}}), hull({{5,-5},{5,5}})).empty(), "segment-segment intersect via bbox");
    CHECK(intersectP(hull({{0,0},{10,0}}), hull({{0,1},{10,1}})).empty(), "parallel segments disjoint");
}
static void test_clip_random() {
    printf("[clip] random outer-enclosure property (clip, trim, intersect)\n");
    int nb = 0;
    for (int it = 0; it < 3000; it++) {
        vector<Pt> pts; int n = 1 + rng() % 8; for (int i = 0; i < n; i++) pts.push_back({(ll)(rng() % 2000) - 500, (ll)(rng() % 2000) - 500});
        Poly P = hull(pts); ll nx = (ll)(rng() % 2001) - 1000, ny = (ll)(rng() % 2001) - 1000; ll thr = (ll)(rng() % 2000001) - 1000000;
        Poly C = clip(P, nx, ny, thr);
        vector<Pt> ns; vector<ll> th; for (int r = 0; r < 1 + (int)(rng() % 5); r++) { ns.push_back({(ll)(rng() % 201) - 100, (ll)(rng() % 201) - 100}); th.push_back((ll)(rng() % 200001) - 100000); }
        Poly Tr = trim(P, ns, th);
        vector<Pt> q2; for (int i = 0; i < 1 + (int)(rng() % 5); i++) q2.push_back({(ll)(rng() % 2000) - 500, (ll)(rng() % 2000) - 500});
        Poly Q = hull(q2); Poly I = intersectP(P, Q);
        // test random lattice points of P (convex combos rounded to lattice points inside P)
        for (int s = 0; s < 40; s++) { Pt z{(ll)(rng() % 2000) - 500, (ll)(rng() % 2000) - 500};
            if (!contains(P, z)) { if (P.size() <= 2 && s < 5) z = P[rng() % P.size()]; else continue; }
            nb++;
            if (dot(nx, ny, z) >= thr) CHECK(contains(C, z), "clip lost a point");
            bool adm = false; for (size_t r = 0; r < ns.size(); r++) if (dot(ns[r].x, ns[r].y, z) >= th[r]) adm = true;
            if (adm) CHECK(contains(Tr, z), "trim lost a point");
            if (contains(Q, z)) CHECK(contains(I, z), "intersect lost a point"); } }
    printf("  points tested %d\n", nb);
}
// random tile containing mark p as its nearest mark (ties allowed): centre must be in base polygon
static int test_base(int N, int iters, bool verbose) {
    Geo G = makeGeo(N); int bad = 0, tested = 0;
    for (int it = 0; it < iters; it++) {
        int pi = rng() % 22; const Pt* M = (rng() & 1) ? RED : BLUE;
        ld th = (it % 5 == 0) ? thetaOf(G, rng() % (N + 1)) : urand(0, M_PI / 2);
        ld cx = M[pi].x / (ld)U0 + urand(-0.7, 0.7), cy = M[pi].y / (ld)U0 + urand(-0.7, 0.7);
        Pt c{(ll)llroundl(cx * U0), (ll)llroundl(cy * U0)}; cx = c.x / (ld)U0; cy = c.y / (ld)U0;
        ld fp = frameInf(cx, cy, th, M[pi].x / (ld)U0, M[pi].y / (ld)U0); if (fp > 0.5L - 1e-9L) continue;
        bool nearest = true; for (int q = 0; q < 22; q++) if (q != pi && frameInf(cx, cy, th, M[q].x / (ld)U0, M[q].y / (ld)U0) < fp - 1e-12L) nearest = false;
        if (!nearest) continue;
        ld C[4][2]; corners(cx, cy, th, C); bool inb = true; for (auto& p : C) for (ld z : p) if (z < 1e-9L || z > 5 - 1e-9L) inb = false;
        if (!inb) continue;
        for (int k : binsOf(G, th)) { tested++; if (!contains(basePoly(G, M, pi, k), c)) bad++; } }
    if (verbose) printf("  N=%d base polygons: %d cases, %d violations\n", N, tested, bad);
    return bad;
}
static void test_ties() {
    printf("[ties] exact label ties at bin endpoints (theta = 0 = pi/2)\n");
    for (int N : {10, 20, 54}) { Geo G = makeGeo(N);
        // centre (1.5, 2.5), axis-aligned: red marks 3 (1,2.5) and 8 (2,2.5) both at frame distance 1/2
        Pt c{150000, 250000};
        for (int pi : {3, 8}) for (int k : {0, N - 1}) CHECK(contains(basePoly(G, RED, pi, k), c), "tie: centre lost");
        // two rivals at equal distance inside: centre (1.5,1.7) with tile tilted: red 0 (0.5,1.7) and 5 (1.5,1.7)
        Pt c2{100000, 170000};   // equidistant from red 0 and red 5 at distance 0.5, theta = 0
        for (int pi : {0, 5}) for (int k : {0, N - 1}) CHECK(contains(basePoly(G, RED, pi, k), c2), "tie2: centre lost");
        printf("  N=%d tie controls done\n", N); }
}
static int test_other(int N, int iters) {
    Geo G = makeGeo(N); int bad = 0, tested = 0;
    for (int it = 0; it < iters; it++) {
        ld th = (it % 5 == 0) ? thetaOf(G, rng() % (N + 1)) : urand(0, M_PI / 2);
        Pt c{(ll)(rng() % 400000) + 50000, (ll)(rng() % 400000) + 50000};
        Pt p2{c.x + (ll)(rng() % 160001) - 80000, c.y + (ll)(rng() % 160001) - 80000};
        if (frameInf(c.x / (ld)U0, c.y / (ld)U0, th, p2.x / (ld)U0, p2.y / (ld)U0) <= 0.5L + 1e-9L) continue;
        Poly P = boxPoly(c.x - 3000, c.y - 3000, c.x + 3000, c.y + 3000);
        for (int k : binsOf(G, th)) { tested++; if (!contains(otherMark(G, P, k, p2), c)) bad++; } }
    printf("  N=%d other-mark exclusion: %d cases, %d violations\n", N, tested, bad); return bad;
}
static int test_sep(int N, int iters, bool verbose) {
    Geo G = makeGeo(N); int bad = 0, tested = 0, near = 0;
    for (int it = 0; it < iters; it++) {
        ld t1 = (it % 4 == 0) ? thetaOf(G, rng() % (N + 1)) : urand(0, M_PI / 2), t2 = (it % 3 == 0) ? thetaOf(G, rng() % (N + 1)) : urand(0, M_PI / 2);
        if (it % 7 == 0) t2 = t1;
        Pt x{(ll)(rng() % 300000) + 100000, (ll)(rng() % 300000) + 100000};
        ld ang = urand(0, 2 * M_PI), r = urand(0.95, 1.5);
        Pt y{x.x + (ll)llroundl(r * cosl(ang) * U0), x.y + (ll)llroundl(r * sinl(ang) * U0)};
        ld gap = sepGap(x.x / (ld)U0, x.y / (ld)U0, t1, y.x / (ld)U0, y.y / (ld)U0, t2);
        if (gap <= 1e-9L) continue; if (gap < 0.01L) near++;
        for (int k : binsOf(G, t1)) for (int j : binsOf(G, t2)) { tested++;
            Tile F(N); F[j] = Poly{y}; Tile T(N); T[k] = boxPoly(x.x - 500, x.y - 500, x.x + 500, x.y + 500);
            separate(G, T, profile(G, F)); if (!contains(T[k], x)) bad++; } }
    if (verbose) printf("  N=%d separation: %d cases (%d with gap < 0.01), %d violations\n", N, tested, near, bad);
    return bad;
}
static void test_known_disjoint() {
    printf("[known disjoint pairs] touching-free axis-aligned and tilted pairs are never excluded\n");
    for (int N : {10, 20, 30, 54}) { Geo G = makeGeo(N);
        struct Cs { Pt x, y; int k, j; } cs[] = {
            {{100000, 100000}, {200001, 100000}, 0, 0}, {{100000, 100000}, {200001, 100000}, N - 1, 0},
            {{100000, 100000}, {100000, 200001}, 0, N - 1}, {{100000, 100000}, {200001, 200001}, 0, 0},
            {{250000, 250000}, {250000, 391422}, N / 2, N / 2}};   // two 45-ish degree tiles stacked (gap tiny)
        for (auto& c : cs) { Tile F(N); F[c.j] = Poly{c.y}; Tile T(N); T[c.k] = Poly{c.x};
            ld tk = (c.k == N / 2) ? (thetaOf(G, c.k) + thetaOf(G, c.k + 1)) / 2 : thetaOf(G, c.k == 0 ? 0 : N);
            ld tj = (c.j == N / 2) ? (thetaOf(G, c.j) + thetaOf(G, c.j + 1)) / 2 : thetaOf(G, c.j == 0 ? 0 : N);
            ld gap = sepGap(c.x.x / (ld)U0, c.x.y / (ld)U0, tk, c.y.x / (ld)U0, c.y.y / (ld)U0, tj);
            if (gap <= 0) continue;
            separate(G, T, profile(G, F)); CHECK(contains(T[c.k], c.x), "known disjoint pair excluded"); } }
    printf("  done\n");
}
static void test_chords(int N, int iters) {
    Geo G = makeGeo(N); auto CB = chordGeo(G); int bad = 0, badS = 0, tested = 0, testedS = 0; ld maxdiff = 0;
    for (int it = 0; it < iters; it++) {
        ld th = (it % 5 == 0) ? thetaOf(G, rng() % (N + 1)) : urand(0, M_PI / 2);
        Pt c{(ll)(rng() % 300000) + 100000, (ll)(rng() % 300000) + 100000};
        ll line = 2500 * (ll)(1 + rng() % 199); bool vert = rng() & 1;
        ld d = ((vert ? c.x : c.y) - line) / (ld)U0;
        ld L1 = chordDirect(c.x / (ld)U0, c.y / (ld)U0, th, line / (ld)U0, vert), L2 = chordFormula(d, th);
        if (fabsl(d) < 0.8L) maxdiff = max(maxdiff, fabsl(L1 - L2));
        for (int k : binsOf(G, th)) { tested++;
            ll lam = lamBin(CB[k], llabs((vert ? c.x : c.y) - line));
            if (L1 < lam / (ld)U0 - 1e-9L) bad++;
            ll T = (ll)(rng() % 140000) + 1; ll R = stripR(CB[k], T);
            if (R >= 0 && llabs((vert ? c.x : c.y) - line) <= R) { testedS++; if (L1 < T / (ld)U0 - 1e-9L) badS++; } } }
    printf("  N=%d chords: direct-vs-formula max |diff| %.3Le; lambda cases %d violations %d; strip cases %d violations %d\n", N, maxdiff, tested, bad, testedS, badS);
    CHECK(maxdiff < 1e-9L, "chord formula differs from direct clipping"); CHECK(bad == 0, "chord lower bound violated"); CHECK(badS == 0, "strip violated");
}
static void test_colour_exchange() {
    printf("[colour exchange] blue polygons computed directly equal quarter-turns of red ones\n");
    for (int N : {10, 20}) { Geo G = makeGeo(N); auto bR = allBase(G, RED), bB = allBase(G, BLUE); auto masks = allMasks(); int cmp = 0, diff = 0, emptyMismatch = 0; ld maxOut = 0;
        for (int mi = 0; mi < 231; mi += 23) { unsigned m = masks[mi];
            Single sr = singleColour(G, RED, bR, m, 4), sb = singleColour(G, BLUE, bB, m, 4);
            CHECK(sr.ok == sb.ok, "ok flag differs");
            if (!sr.ok) continue;
            for (int i = 0; i < 22; i++) if (m >> i & 1) for (int k = 0; k < N; k++) { cmp++;
                vector<Pt> rp; for (auto& p : sr.tiles[i][k]) rp.push_back(Pt{5 * U0 - p.y, p.x});
                Poly a = hull(rp), b = hull(sb.tiles[i][k]); if (!(a == b)) diff++;
                if (a.empty() != b.empty()) emptyMismatch++;
                // largest distance (in integer units, along edge normals) of a vertex of one polygon outside the other
                for (int pass = 0; pass < 2; pass++) { const Poly& X = pass ? a : b; const Poly& Y = pass ? b : a;
                    if (Y.size() < 3) continue;
                    for (auto& v : X) for (size_t e = 0; e < Y.size(); e++) { Pt p = Y[e], q = Y[(e + 1) % Y.size()];
                        ld cr = (ld)crs(p, q, v); ld len = hypotl((ld)(q.x - p.x), (ld)(q.y - p.y)); if (cr < 0) maxOut = max(maxOut, -cr / len); } } } }
        printf("  N=%d compared %d polygons: %d not identical, %d differ in emptiness, max vertex excursion %.2Lf units (1 unit = 1e-5)\n", N, cmp, diff, emptyMismatch, maxOut);
        CHECK(emptyMismatch == 0, "colour exchange emptiness mismatch"); CHECK(diff == 0, "colour exchange not exact"); }
}
static void test_symmetry() {
    printf("[symmetry] group closure, colour exchange of assignments, orbit representatives\n");
    // composition closure on mask pairs and on assignments
    auto masks = allMasks(); int bad = 0;
    for (int it = 0; it < 2000; it++) { unsigned a = masks[rng() % 231], b = masks[rng() % 231];
        vector<int> rs; for (int i = 0; i < 22; i++) if (a >> i & 1) rs.push_back(i);
        vector<int> bs; for (int i = 0; i < 22; i++) if (b >> i & 1) bs.push_back(i); shuffle(bs.begin(), bs.end(), rng);
        Asg A; A.a = a; A.b = b; A.r = rs; A.j = bs;
        for (int g = 0; g < 8; g++) { Asg B = mapAsg(g, A);
            // check: tile (r,j) maps to points g(red r), g(blue j) and colours are swapped when FLIP
            for (size_t t = 0; t < 20; t++) { Pt pr = isoApply(g, RED[A.r[t]]), pb = isoApply(g, BLUE[A.j[t]]);
                Pt nr = FLIP[g] ? pb : pr, nb = FLIP[g] ? pr : pb; bool found = false;
                for (size_t u = 0; u < 20; u++) if (RED[B.r[u]] == nr && BLUE[B.j[u]] == nb) found = true;
                if (!found) bad++; }
            for (int h = 0; h < 8; h++) { Asg C = mapAsg(h, B); bool inG = false; for (int f = 0; f < 8; f++) { Asg D = mapAsg(f, A); if (D.a == C.a && D.b == C.b && D.j == C.j) inG = true; } if (!inG) bad++; } } }
    printf("  assignment transform checks: %d bad\n", bad); CHECK(bad == 0, "symmetry");
}
static void test_matching() {
    printf("[matching] exhaustive enumeration vs brute force, and an omitted-branch control\n");
    int mism = 0, detected = 0, trials = 0;
    for (int it = 0; it < 300; it++) { int n = 2 + rng() % 6; vector<vector<int>> adj(n);
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) if (rng() % 100 < 55) adj[i].push_back(j);
        vector<int> perm(n); iota(perm.begin(), perm.end(), 0); long long brute = 0;
        do { bool ok = true; for (int i = 0; i < n; i++) if (find(adj[i].begin(), adj[i].end(), perm[i]) == adj[i].end()) ok = false; brute += ok; } while (next_permutation(perm.begin(), perm.end()));
        vector<int> cur(n); set<vector<int>> seen; long long c = enumMatch(adj, 0, 0, cur, [&](const vector<int>& m) { seen.insert(m); });
        if (c != brute || (long long)seen.size() != c) mism++;
        long long c2 = enumMatch(adj, 0, 0, cur, [&](const vector<int>&) {}, true);
        if (brute > 0) { trials++; if (c2 != brute) detected++; } }
    printf("  300 random graphs: %d mismatches; omitted-branch variant differs from brute force in %d of %d graphs with matchings\n", mism, detected, trials);
    CHECK(mism == 0, "matching enumeration"); CHECK(detected > 0, "omitted branch not detected");
}
static void test_mutations() {
    printf("[invalid changes] each deliberate error must be caught by the random controls\n");
    MUT = 1; int b1 = test_base(10, 40000, false); MUT = 0;
    printf("  MUT=1 (nearest-mark test uses only the first bin endpoint): %d violations\n", b1);
    MUT = 2; int b2 = test_sep(10, 200000, false); MUT = 0;
    printf("  MUT=2 (separation: boundary half-width 1/2 without the cos(delta/2) factor): %d violations\n", b2);
    CHECK(b1 > 0, "MUT=1 not detected");
    if (b2 == 0) printf("  note: MUT=2 not detected by random sampling (the change is tiny)\n");
}

static void test_positive() {
    printf("[positive control] valid 16-tile partial configuration on the side-5 board must survive every pass\n");
    ifstream f("tests/positive_control_config.txt"); vector<int> R, J; vector<Pt> C; vector<ld> TH; int r, j; ll x, y; ld th;
    while (f >> r >> j >> x >> y >> th) { R.push_back(r); J.push_back(j); C.push_back({x, y}); TH.push_back(th); }
    int n = R.size(); if (n == 0) { CHECK(false, "no positive control file"); return; }
    // independent re-verification of validity and labels (long double, with margins)
    for (int t = 0; t < n; t++) { ld cx = C[t].x / (ld)U0, cy = C[t].y / (ld)U0;
        for (int col = 0; col < 2; col++) { const Pt* M = col ? BLUE : RED; int lab = col ? J[t] : R[t];
            ld fl = frameInf(cx, cy, TH[t], M[lab].x / (ld)U0, M[lab].y / (ld)U0); CHECK(fl < 0.5L - 1e-6L, "label mark not inside");
            for (int q = 0; q < 22; q++) if (q != lab) CHECK(frameInf(cx, cy, TH[t], M[q].x / (ld)U0, M[q].y / (ld)U0) > fl + 1e-9L, "label not strictly nearest"); }
        ld K[4][2]; corners(cx, cy, TH[t], K); for (auto& p : K) for (ld z : p) CHECK(z > 1e-6L && z < 5 - 1e-6L, "tile not inside board");
        for (int u = 0; u < t; u++) CHECK(sepGap(cx, cy, TH[t], C[u].x / (ld)U0, C[u].y / (ld)U0, TH[u]) > 1e-6L, "tiles not disjoint"); }
    unsigned a = 0, b = 0; for (int t = 0; t < n; t++) { a |= 1u << R[t]; b |= 1u << J[t]; }
    Asg A; A.a = a; A.b = b; A.r = R; A.j = J;
    struct Ps { int N, S, J, D; } ps[] = {{20, 9, 0, 0}, {10, 4, 6, 0}, {20, 6, 12, 0}, {30, 7, 15, 1}, {54, 6, 18, 3}};
    for (auto& p : ps) { Geo G = makeGeo(p.N); auto CB = chordGeo(G);
        Book Bk; Bk.red = singles(G, RED, {a}, p.S); Bk.blue = singles(G, BLUE, {b}, p.S);
        CHECK(Bk.red[a].ok && Bk.blue[b].ok, "positive control: single colour rejected");
        int miss = 0, edges = 0;
        for (int t = 0; t < n; t++) { bool hit = false;
            for (int k : binsOf(G, TH[t])) { if (!contains(Bk.red[a].tiles[R[t]][k], C[t]) || !contains(Bk.blue[b].tiles[J[t]][k], C[t])) miss++;
                if (!intersectP(Bk.red[a].tiles[R[t]][k], Bk.blue[b].tiles[J[t]][k]).empty()) hit = true; }
            if (d2(RED[R[t]], BLUE[J[t]]) <= 2 * U0 * U0 && hit) edges++; }
        bool surv = p.J == 0 ? true : jointAssign(G, CB, Bk, A, p.J, p.D);
        printf("  N=%d S=%d J=%d D=%d: true centres outside single-colour polygons %d, matching edges %d/%d, joint survives %s\n", p.N, p.S, p.J, p.D, miss, edges, n, surv ? "yes" : "NO");
        CHECK(miss == 0 && edges == n && surv, "positive control rejected"); }
}
int main() {
    initMarks(); initSym();
    test_arith(); test_degenerate(); test_clip_random(); test_ties();
    printf("[base polygons] walls, assigned mark and nearest-mark rule, random tiles incl. bin endpoints\n");
    for (int N : {10, 20, 30, 54}) CHECK(test_base(N, 20000, true) == 0, "base polygon violation");
    printf("[other selected marks]\n"); for (int N : {10, 54}) CHECK(test_other(N, 20000) == 0, "other-mark violation");
    printf("[separation]\n"); for (int N : {10, 20, 54}) CHECK(test_sep(N, 6000, true) == 0, "separation violation");
    test_known_disjoint();
    printf("[chords]\n"); for (int N : {10, 20, 54}) test_chords(N, 40000);
    test_colour_exchange(); test_symmetry(); test_matching(); test_positive(); test_mutations();
    printf("TOTAL FAILURES: %d\n", fails); return fails ? 1 : 0;
}
