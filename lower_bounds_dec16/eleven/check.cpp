// Positive-tilt coverage for 115. Adapted from analytical/eighteen/check.cpp.
// This case has a pure line measure with no area patch or point masses.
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
constexpr I G = 1000000000, H = G / 2, M = G * G, D = 1 << 24, E = G / 10;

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

    Sums sums;
    scan(sums, p, x, y, false);
    scan(sums, p, y, x, true);
    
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
    assert(k == 11 && 2 * total == 114999519768LL);
    for (int i = 0; i <= 110; i++)
        for (int j = 0; j < 110; j++) {
            assert(val[i][j] == val[110-i][j]);
            assert(val[i][j] == val[i][109-j]);
        }
}
int main(int argc, char **argv) {
    assert(argc == 2);
    load(argv[1], 11);
    I least = G, total = 0;
    int md = 0, count = 0;
    for (int x = 5; x < 55; x++)
        for (int y = 5; y < 55; y++)
            for (int a = 0; a < 5; a++) {
                I lower = G;
                nodes = 0;
                if (!root(x, y, a, G, lower, md) || lower < G)
                    return 1;
                total += nodes;
                count++;
                least = min(least, lower);
            }
    assert(count == 12500 && least >= G);
    cout << "PASS 115 roots " << count << " nodes " << total << " depth " << md
         << " least " << least << " CPU " << double(clock()) / CLOCKS_PER_SEC << endl;
}
