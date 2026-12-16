// Rigorous positive-angle line and patch integration. Geometry and conventions in proof.md.
// Fresh implementation for the side-12, side-13 and side-15 reductions of Vachharajani's grid.
// Designed with OpenAI ChatGPT and Codex. See README.md for attributions.
// Requires signed 128-bit integers and assertions. No floating point certificate tests.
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
constexpr I G = 1000000000, H = G / 2, M = G * G, P = 58 * (G / 10), D = 1 << 24, E = G / 10;
static I Q;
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
static vector<Line> lines[151];
static I val[151][150];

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
static W half_floor(W n) { return n >= 0 ? n / 2 : -((-n + 1) / 2); }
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
    int lo = int(max<I>(0, y.lo - p.R[1] + E - 1) / E), hi = int(min<I>(150, (y.hi + p.R[1]) / E));
    for (int h = lo; h <= hi; h++) {
        if (lines[h].empty())
            continue;
        Chord c{};
        if (!c.build(p, x, y, h * E, vert))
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
// Area with just one wall. Integrate along a coordinate in the moving square.
static void marginal(Sums &sum, const Params &p, const Range &x, bool vert) {
    I heights[32] = {-H, H};
    int n = 2;
    I B[2][2];
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++) {
            I f = low(x.a[j], p.t[i]) - P;
            I K = max<I>(0, x.hi - P) + 2 * abs(x.a[j].z);
            I b = H + fdiv(W(f) * (p.s[i] + (f < 0)), G) -
                  I((W(K) * p.delta * p.delta + (W(1) << 51) - 1) >> 51);
            B[i][j] = b;
            if (p.t[i] > 0)
                heights[n++] = clamp<I>((G - b) * D / p.t[i], -H, H);
        }
    I tm = (p.t[0] + p.t[1]) / 2;
    if (tm)
        heights[n++] = clamp<I>(-((B[0][0] + B[0][1] + B[1][0] + B[1][1]) / 4) * D / tm, -H, H);
    sort(heights, heights + n);
    for (int k = 1; k < n; k++) {
        I u = heights[k - 1], v = heights[k];
        if (u == v)
            continue;
        Atom a;
        for (int i = 0; i < 2; i++)
            for (int j = 0; j < 2; j++) {
                I b = B[i][j], l = min(G, b + down(u * p.t[i])), r = min(G, b + down(v * p.t[i]));
                for (int z = 0; z < 2; z++) {
                    a.v[i * 4 + (vert ? z * 2 + j : j * 2 + z)] = half_floor(W(l + r) * (v - u));
                }
            }
        sum.put(a);
    }
}
// A list of chosen heights suffices, as long as it stays inside the patch
// and is strictly increasing. Signed chord width is concave in height.
static void patch(Sums &sum, const Params &p, const Range &x, const Range &y) {
    if (x.hi + p.R[1] <= P || y.hi + p.R[1] <= P)
        return;
    if (x.lo - p.R[1] >= P && max(x.hi, y.hi) + p.R[1] <= Q) {
        marginal(sum, p, y, true);
        return;
    }
    if (y.lo - p.R[1] >= P && max(x.hi, y.hi) + p.R[1] <= Q) {
        marginal(sum, p, x, false);
        return;
    }
    I heights[48];
    int n = 0;
    I l = max(P, y.lo - p.R[1]), r = min(Q, y.hi + p.R[1]);
    if (!p.t[0]) {
        l = max(l, max(y.a[0].q, y.a[1].q) - H);
        r = min(r, min(y.a[0].q, y.a[1].q) + H);
    }
    if (l >= r)
        return;
    heights[n++] = l;
    heights[n++] = r;
    auto push = [&](I a) {
        if (l < a && a < r)
            heights[n++] = a;
    };
    for (int k = 0; k < 2; k++) {
        I t = p.t[k];
        for (auto q : y.a) {
            I ym = low(q, t);
            I q2 = G * (D - t) / D * G / (2 * p.s[k]);
            for (I sign : {1, -1}) {
                push(ym + sign * p.R[k]);
                push(ym + sign * q2);
            }
        }
        I ym = (low(y.a[0], t) + low(y.a[1], t)) / 2;
        I xm = (low(x.a[0], t) + low(x.a[1], t)) / 2;
        for (I sign : {1, -1}) {
            push(ym + sign * p.s[k] / 2 + down((P - xm) * t));
            if (t)
                push(ym + (sign * p.s[k] / 2 + xm - P) * D / t);
        }
    }
    for (int i = 1; i < 5; i++)
        push(l + (r - l) * i / 5);
    sort(heights, heights + n);
    n = int(unique(heights, heights + n) - heights);
    I prev[8] = {};
    bool last = false;
    for (int k = 0; k < n; k++) {
        Chord c{};
        if (!p.t[0])
            assert(max(y.a[0].q, y.a[1].q) <= heights[k] + H &&
                   min(y.a[0].q, y.a[1].q) >= heights[k] - H);
        c.build(p, x, y, heights[k], false);
        I cur[8];
        for (int i = 0; i < 8; i++)
            cur[i] = min(Q, c.u[i]) - max(P, c.v[i]);
        if (last) {
            Atom a;
            for (int j = 0; j < 8; j++)
                a.v[j] = half_floor(W(cur[j] + prev[j]) * (heights[k] - heights[k - 1]));
            sum.put(a);
        }
        last = true;
        copy(cur, cur + 8, prev);
    }
}
static I nodes;
static I check(const Box &b, I T, int &maxd) {
    nodes++;
    maxd = max(maxd, b.depth);
    Params p(b.a, b.b);
    Range x(b.x, p), y(b.y, p);
    for (Band u : {b.x, b.y})
        for (I t : {b.a, b.b})
            assert((u.b.q - u.a.q) * D + (u.b.z - u.a.z) * t >= 0);
    if (x.hi < p.r[0] || y.hi < p.r[0])
        return G;
    if (min(x.lo, y.lo) - p.R[1] >= P && max(x.hi, y.hi) + p.R[1] <= Q)
        return G;
    Sums sums;
    scan(sums, p, x, y, false);
    scan(sums, p, y, x, true);
    patch(sums, p, x, y);
    W m = sums.lower(W(T) * G);
    assert(m >= 0 && m < W(1000) * M);
    return I(m / G);
}
static I width(Band b) { return b.b.q - b.a.q + abs(b.b.z - b.a.z) / 8; }
static bool prove(Box b, I T, I &lb, int &md) {
    if (b.b <= D / 16) {
        Params par(b.a, b.b);
        I s = par.s[1] + 1;
        I cut = I(W(G) * G * (G + s - cdiv(b.b * G, D)) / (2 * s * (G + s)));
        for (Band *r : {&b.x, &b.y}) {
            if (r->a.q == H)
                r->a.z = max(r->a.z, cut);
            if (r->a.q == r->b.q && r->a.z > r->b.z)
                return true;
        }
    } else {
        Params p(b.a, b.b);
        for (Band *r : {&b.x, &b.y}) {
            if (!r->a.z && !r->b.z) {
                r->a.q = max(r->a.q, p.r[0]);
                if (r->a.q > r->b.q)
                    return true;
            }
        }
    }
    I m = check(b, T, md);
    if (m >= T) {
        lb = min(lb, m);
        return true;
    }
    if (b.depth >= 46 || nodes > 1000000 || b.b - b.a <= 1) {
        cerr << "FAIL " << b.x.a.q << " " << b.y.a.q << " " << b.a << " " << b.b << " " << m
             << endl;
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
    return prove(b, T, lb, md) && prove(c, T, lb, md);
}
static vector<Band> bands(int i, bool small) {
    I x = i * E;
    if (!small)
        return {{{x, 0}, {x + E, 0}}};
    return {{{x, 0}, {x, H}}, {{x, H}, {x + E, -H}}, {{x + E, -H}, {x + E, 0}}};
}
static bool root(int x, int y, int k, I T, I &lb, int &md) {
    static const I t[] = {0, D / 16, D / 8, D / 4, D / 2, D};
    for (auto X : bands(x, k == 0))
        for (auto Y : bands(y, k == 0)) {
            if (!prove({X, Y, t[k], t[k + 1], 0}, T, lb, md))
                return false;
        }
    return true;
}
// Factor a row into overlapping constant segments with nonnegative weights.
static void add(int i, int a, int b, I base) {
    if (a >= b)
        return;
    int j = int(min_element(val[i] + a, val[i] + b) - val[i]);
    I v = val[i][j];
    if (v > base)
        lines[i].push_back({a * E, b * E, 10 * (v - base)});
    add(i, a, j, v);
    add(i, j + 1, b, v);
}

static void load(const char *path, int k) {
    ifstream in(path);
    Q = k * G - P;
    I total = 0;
    for (int i = 0; i <= 150; i++) {
        lines[i].clear();
        for (int j = 0; j < 150; j++) {
            I v = 0;
            if (i <= k * 10 && j < k * 10) {
                if (!(in >> v) || v < 0 || v > G)
                    abort();
            }
            val[i][j] = v;
            total += v;
        }
        add(i, 0, 150, 0);
        sort(lines[i].begin(), lines[i].end(), [](auto a, auto b) { return a.l < b.l; });
        I restored[150] = {};
        for (auto r : lines[i])
            for (int j = r.l / E; j < r.r / E; j++)
                restored[j] += r.w;
        for (int j = 0; j < 150; j++)
            assert(restored[j] == 10 * val[i][j]);
    }
    string extra;
    if (in >> extra)
        abort();
    assert(total == (k == 15 ? 103646837526LL : k == 13 ? 80446835198LL : 68881656694LL));
}

static int verify(const char *label, int lowindex, int highindex, bool wall) {
    clock_t start = clock();
    I work = 0, least = G, base = wall ? 999970000 : 999475000;
    int count = 0, maxdepth = 0, discounted = 0;
    for (int x = 5; x < highindex; x++)
        for (int y = 5; y < highindex; y++) {
            if (max(x, y) < lowindex)
                continue;
            bool exception = (x == 15 && y == 30) || (x == 12 && y == 25);
            I bonus = exception ? 100000 : highindex == 60 && x == 55 && y == 5 ? 340000 : 0;
            I T = base - bonus;
            for (int k = 0; k < 5; k++) {
                I lb = G;
                nodes = 0;
                if (!root(x, y, k, T, lb, maxdepth) || lb < T) {
                    cerr << "Unresolved " << label << " cell " << x << " " << y << " tilt " << k
                         << endl;
                    exit(1);
                }
                count++;
                work += nodes;
                discounted += (bonus > 0);
                least = min(least, lb + bonus);
            }
        }
    assert(count == 5 * ((highindex - 5) * (highindex - 5) - (lowindex - 5) * (lowindex - 5)));
    cout << "PASS " << label << " roots " << count << " discounted " << discounted << " nodes "
         << work << " max_depth " << maxdepth << " least_with_point " << least << " cpu_seconds "
         << double(clock() - start) / CLOCKS_PER_SEC << endl;
    return count;
}
int main(int argc, char **argv) {
    if (argc != 4)
        return 2;
    load(argv[1], 15);
    int n = verify("corner15", 5, 70, false);
    n += verify("wall15", 70, 75, true);
    load(argv[2], 13);
    n += verify("edge13", 62, 65, false);
    assert(n == 26255);
    load(argv[3], 12);
    n += verify("edge12", 48, 60, false);
    assert(n == 32135);
    cout << "PASS positive_tilt_roots " << n << endl;
}
