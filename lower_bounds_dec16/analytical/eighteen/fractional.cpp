// Crossing a compressed integer seam, interpolating in x, y, tan(theta) and delta.
// Proof and arithmetic are in fractional.md and proof.md. This code shares the
// integer checker's chord bounds. The source weights are Vachharajani's.
// Designed with OpenAI ChatGPT and Codex. See README.md for attributions.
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

constexpr int N = 20;
struct Line {
    int l, r;
    I w;
};
struct Axis {
    I q, z;
};
struct Band {
    Axis a, b;
};
struct Box {
    Band x[2], y;
    I a, b, d[2];
    int depth;
};
struct Atom {
    W v[16];
};
static vector<Line> Hlines[59], Vlines[2 * N + 1];
static I halign[59][2 * N], valign[2 * N + 1][58];
static I charges[58];
static I fdiv(W n, I d) {
    assert(d > 0);
    return I(n < 0 ? -((-n + d - 1) / d) : n / d);
}
static I cdiv(W n, I d) { return -fdiv(-n, d); }
static I sqroot(I n) {
    I r = I(sqrt(double(n)));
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
// all sixteen vertices or dropped at all sixteen. Dropping nonnegative true mass is safe.
struct Sums {
    W total[16] = {};
    vector<Atom> maybe;
    void put(const Atom &a) {
        bool pos = false, neg = false;
        for (int k = 0; k < 16; k++) {
            pos |= a.v[k] > 0;
            neg |= a.v[k] < 0;
        }
        if (!neg) {
            for (int k = 0; k < 16; k++)
                total[k] += a.v[k];
        } else if (pos)
            maybe.push_back(a);
    }
    W lower(W target) {
        W m = *min_element(total, total + 16);
        while (m < target && !maybe.empty()) {
            int least = int(min_element(total, total + 16) - total);
            int at = -1;
            for (int j = 0; j < int(maybe.size()); j++) {
                auto &e = maybe[j];
                if (total[least] + e.v[least] <= m)
                    continue;
                W a = total[0] + e.v[0];
                for (int l = 1; l < 16; l++)
                    a = min(a, total[l] + e.v[l]);
                if (a > m) {
                    m = a;
                    at = j;
                }
            }
            if (at < 0)
                break;
            for (int k = 0; k < 16; k++)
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
    void build(const Params &p, const Range &x, const Range &y, I h, bool vert) {
        assert(p.t[0] || (max(y.a[0].q, y.a[1].q) <= h + H && min(y.a[0].q, y.a[1].q) >= h - H));
        umax = -G * 100;
        vmin = G * 100;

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
                }
            }
    }
};

static W floord(W n, I d) { return n >= 0 ? n / d : -((-n + d - 1) / d); }
// Local tangential origin is N*E, the displaced seam itself.
static I xpos(int i, I d) {
    assert(d % 2 == 0);
    return i * E + (i == N ? 0 : i < N ? d / 2 : -d / 2);
}
static void scan(Sums &sum, const Params &p, const Range x[2], const Range &y, const I d[2],
                 bool vert) {
    int lo = vert ? 0 : int(max<I>(0, (y.lo - p.R[1] + E - 1) / E)),
        hi = vert ? 2 * N : int(min<I>(58, (y.hi + p.R[1]) / E));
    for (int h = lo; h <= hi; h++) {
        auto &ls = vert ? Vlines[h] : Hlines[h];
        if (ls.empty())
            continue;
        if (vert && ((xpos(h, d[0]) < x[0].lo - p.R[1] && xpos(h, d[1]) < x[1].lo - p.R[1]) ||
                     (xpos(h, d[0]) > x[0].hi + p.R[1] && xpos(h, d[1]) > x[1].hi + p.R[1])))
            continue;
        Chord c[2];
        bool skip = false;
        for (int i = 0; i < 2; i++) {
            auto &elev = vert ? x[i] : y;
            I height = vert ? xpos(h, d[i]) : h * E;
            if (!p.t[0] && (max(elev.a[0].q, elev.a[1].q) > height + H ||
                            min(elev.a[0].q, elev.a[1].q) < height - H)) {
                skip = true;
                break;
            }
            c[i].build(p, vert ? y : x[i], elev, height, vert);
        }
        if (skip)
            continue;
        for (auto r : ls) {
            I l[2], u[2];
            for (int i = 0; i < 2; i++) {
                l[i] = vert ? r.l * E : xpos(r.l, d[i]);
                u[i] = vert ? r.r * E : xpos(r.r, d[i]);
            }
            if (l[0] >= c[0].umax && l[1] >= c[1].umax)
                break;
            if (u[0] <= c[0].vmin && u[1] <= c[1].vmin)
                continue;
            Atom a;
            for (int i = 0; i < 2; i++)
                for (int k = 0; k < 8; k++)
                    a.v[i * 8 + k] = W(min(u[i], c[i].u[k]) - max(l[i], c[i].v[k])) * r.w;
            sum.put(a);
        }
        // Each extra segment on the seam has linear density charges[j]*delta/100.
        // Account for the product of interpolated charge and interpolated signed width.
        if (vert && h == N) {
            for (int j = 0; j < 58; j++)
                if (charges[j]) {
                    Atom a;
                    for (int k = 0; k < 8; k++) {
                        I w[2];
                        for (int i = 0; i < 2; i++)
                            w[i] = min((j + 1) * E, c[i].u[k]) - max(j * E, c[i].v[k]);
                        W penalty =
                            (W(max<I>(0, w[1] - w[0])) * (d[1] - d[0]) * charges[j] + 399) / 400;
                        for (int i = 0; i < 2; i++)
                            a.v[i * 8 + k] = floord(W(w[i]) * d[i] * charges[j], 100) - penalty;
                    }
                    sum.put(a);
                }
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
        copy(a.v, a.v + 8, a.v + 8);
        sum.put(a);
    }
}

static I nodes;
static I check(const Box &b, I T, int &maxd) {
    nodes++;
    maxd = max(maxd, b.depth);
    Params p(b.a, b.b);
    Range x[2]{Range(b.x[0], p), Range(b.x[1], p)}, y(b.y, p);
    for (Band u : {b.x[0], b.x[1], b.y})
        for (I t : {b.a, b.b})
            assert((u.b.q - u.a.q) * D + (u.b.z - u.a.z) * t >= 0);
    // A copy from either side remains valid across the seam up to
    // min(delta/2, 0.1-delta/2). Its boundary is piecewise affine in delta.
    bool left = true, right = true;
    for (int i = 0; i < 2; ++i) {
        I radius = min(b.d[i] / 2, E - b.d[i] / 2);
        left &= x[i].hi + p.R[1] <= N * E + radius;
        right &= x[i].lo - p.R[1] >= N * E - radius;
    }
    if (left || right)
        return G;
    if (y.hi < p.r[0] || y.lo - p.R[1] >= P)
        return G;
    Sums sums;
    scan(sums, p, x, y, b.d, false);
    scan(sums, p, x, y, b.d, true);
    marginal(sums, p, y, true);
    W m = sums.lower(W(T) * G);
    assert(m >= 0 && m < W(1000) * M);
    return I(m / G);
}
static I width(Band b) { return b.b.q - b.a.q + abs(b.b.z - b.a.z) / 8; }
static void bisect(Band &a, Band &z) {
    Axis mid = {(a.a.q + a.b.q) / 2, (a.a.z + a.b.z) / 2};
    a.b = z.a = mid;
}
static bool prove(Box b, I T, I &lb, int &md) {
    if (b.b <= D / 16) {
        Params par(b.a, b.b);
        I s = par.s[1] + 1;
        I cut = I(W(G) * G * (G + s - cdiv(b.b * G, D)) / (2 * s * (G + s)));
        Band *r = &b.y;
        if (r->a.q == H)
            r->a.z = max(r->a.z, cut);
        if (r->a.q == r->b.q && r->a.z > r->b.z)
            return true;
    } else {
        Params p(b.a, b.b);
        Band *r = &b.y;
        if (!r->a.z && !r->b.z) {
            r->a.q = max(r->a.q, p.r[0]);
            if (r->a.q > r->b.q)
                return true;
        }
    }
    I m = check(b, T, md);
    if (m >= T) {
        lb = min(lb, m);
        return true;
    }
    if (b.depth >= 55 || nodes > 1000000 || b.b - b.a <= 1) {
        cerr << "FAIL " << b.x[0].a.q << " " << b.y.a.q << " " << b.a << " " << b.b << " " << b.d[0]
             << " " << b.d[1] << " " << m << endl;
        return false;
    }
    Box c = b;
    ++b.depth;
    ++c.depth;
    I wx = max(width(b.x[0]), width(b.x[1])), wy = width(b.y);
    I wt = (b.b - b.a) * G / D;
    if (b.a >= D / 16)
        wt += wt * D / (4 * b.a);
    I wd = (b.d[1] - b.d[0]) / 10;
    // When cutting in delta, retain the whole interpolated interval on the cut.
    // Lower bases and slopes round down, upper bases and slopes round up.
    if (wd >= max({wx, wy, wt}) && b.d[1] - b.d[0] >= 4) {
        I x = b.d[0], y = b.d[1], z = ((x + y) / 4) * 2;
        assert(x < z && z < y);
        auto mid = [&](I left, I right, bool up) {
            W q = W(y - z) * left + W(z - x) * right;
            return up ? cdiv(q, y - x) : fdiv(q, y - x);
        };
        auto interp = [&](Axis left, Axis right, bool up) {
            return Axis{mid(left.q, right.q, up), mid(left.z, right.z, up)};
        };
        auto l = b.x[0], u = b.x[1];
        c.x[0] = b.x[1] = {interp(l.a, u.a, false), interp(l.b, u.b, true)};
        c.d[0] = b.d[1] = z;
    } else if (wt >= max(wx, wy))
        c.a = b.b = (b.a + b.b) / 2;
    else if (wx > wy) {
        for (int i = 0; i < 2; i++)
            bisect(b.x[i], c.x[i]);
    } else
        bisect(b.y, c.y);
    return prove(b, T, lb, md) && prove(c, T, lb, md);
}
// At delta = 0.1 an x interval can collapse. Represent all three children by that point there.
static Band band(I l, I r, int i) {
    if (i < 0 || l == r)
        return {{l, 0}, {r, 0}};
    assert((r - l) * 128 >= G);
    if (i == 0)
        return {{l, 0}, {l, H}};
    if (i == 1)
        return {{l, H}, {r, -H}};
    return {{r, -H}, {r, 0}};
}
using Cut = array<I, 2>;
static bool root(Cut l, Cut r, int y, int k, Cut d, I T, I &lb, int &md) {
    static I t[] = {0, D / 128, D / 16, D / 8, D / 4, D / 2, D};
    for (int i = k == 0 ? 0 : -1; i < (k == 0 ? 3 : 0); i++)
        for (int j = k < 2 ? 0 : -1; j < (k < 2 ? 3 : 0); j++) {
            if (!prove({{band(l[0], r[0], i), band(l[1], r[1], i)},
                        band(y * E, (y + 1) * E, j),
                        t[k],
                        t[k + 1],
                        {d[0], d[1]},
                        0},
                       T, lb, md))
                return false;
        }
    return true;
}
static void factor(vector<Line> &qs, I *v, int l, int r, I base) {
    if (l >= r)
        return;
    int j = int(min_element(v + l, v + r) - v);
    I w = v[j];
    if (w > base)
        qs.push_back({l, r, 10 * (w - base)});
    factor(qs, v, l, j, w);
    factor(qs, v, j + 1, r, w);
}
static void decode(vector<Line> &qs, I *v, int n) {
    factor(qs, v, 0, n, 0);
    sort(qs.begin(), qs.end(), [](auto a, auto b) { return a.l < b.l; });
    I w[60] = {};
    for (auto q : qs)
        for (int j = q.l; j < q.r; j++)
            w[j] += q.w;
    for (int j = 0; j < n; j++)
        assert(v[j] * 10 == w[j]);
}
static void load(const char *path) {
    ifstream in(path);
    static I A[141][140];
    for (auto &q : A)
        for (auto &u : q)
            if (!(in >> u) || u < 0 || u > G)
                abort();
    string s;
    if (in >> s)
        abort();
    for (int h = 0; h <= 58; h++) {
        for (int j = 0; j < 2 * N; j++)
            halign[h][j] = A[h][70 + j % 10];
        decode(Hlines[h], halign[h], 2 * N);
    }
    for (int i = 0; i <= 2 * N; i++) {
        for (int j = 0; j < 58; j++)
            valign[i][j] = A[70 + i % 10][j];
        decode(Vlines[i], valign[i], 58);
    }
    assert(!Vlines[N].empty());
    charges[11] = 2;
    charges[20] = 58;
    charges[49] = 32;
    charges[57] = 95;
}
static I verify(Cut d, I T) {
    vector<Cut> xs;
    I a = (N - 8) * E, b = (N + 8) * E;
    xs.push_back({a, a});
    xs.push_back({b, b});
    for (int h = 0; h <= 2 * N; h++)
        for (int s : {-1, 1}) {
            Cut u{xpos(h, d[0]) + s * H, xpos(h, d[1]) + s * H};
            if (max(u[0], u[1]) <= a || min(u[0], u[1]) >= b)
                continue;
            xs.push_back(u);
        }
    sort(xs.begin(), xs.end());
    xs.erase(unique(xs.begin(), xs.end()), xs.end());
    assert(xs.front()[0] == a && xs.front()[1] == a && xs.back()[0] == b && xs.back()[1] == b);
    I total = 0, least = G, miss = 0, count = 0;
    int md = 0;
    clock_t start = clock();
    for (int i = 1; i < int(xs.size()); i++) {
        for (int j = 0; j < 2; j++)
            assert(xs[i - 1][j] <= xs[i][j]);
        for (int y = 5; y < 66; y++)
            for (int k = 0; k < 6; k++) {
                I low = G;
                nodes = 0;
                if (!root(xs[i - 1], xs[i], y, k, d, T, low, md)) {
                    cout << "MISS " << i << " " << y << " " << k << endl;
                    if (++miss > 30)
                        exit(1);
                }
                total += nodes;
                count++;
                least = min(least, low);
            }
    }
    assert(count == 10614);
    cout << (miss ? "UNDECIDED" : "PASS") << " range " << d[0] << " " << d[1] << " roots " << count
         << " nodes " << total << " max_depth " << md << " least " << least << " cpu_seconds "
         << double(clock() - start) / CLOCKS_PER_SEC << endl;
    return miss || least < T;
}
int main(int argc, char **argv) {
    if (argc != 2)
        return 2;
    load(argv[1]);
    if (verify({16000000, 100000000}, 999970000))
        return 1;
    if (verify({100000000, 180000000}, 999970000))
        return 1;
    cout << "PASS fractional positive_tilt_roots 21228" << endl;
}
