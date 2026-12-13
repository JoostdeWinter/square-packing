#pragma once

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace s20 {

using i64 = int64_t;
using i128 = __int128_t;

// Coordinate scale: 1 original unit = SCALE integer grid units.
// Board [0, 5]^2 -> [0, 500000]^2; unit tile side = 100000, half-side = 50000.
constexpr i64 SCALE = 100000;
constexpr i64 BOARD_S = 5 * SCALE;    // 500,000
constexpr i64 TILE_L = SCALE;         // 100,000
constexpr i64 TILE_H = SCALE / 2;     //  50,000

// Safety bounds to guarantee zero __int128 overflow in all predicates.
constexpr i64 MAX_COORD = 2000000;        // 2e6 (21 bits)
constexpr i64 MAX_HP_NORM = 10000000;     // 1e7 (24 bits)
constexpr i64 MAX_HP_RHS = 100000000000000LL; // 1e14 (47 bits)

inline void check_abort(bool cond, const char* msg) {
    if (!cond) {
        std::cerr << "FATAL ARITHMETIC/INVARIANT VIOLATION: " << msg << "\n";
        std::abort();
    }
}

inline i64 i64_abs(i64 x) { return x < 0 ? -x : x; }

inline i128 i128_abs(i128 x) { return x < 0 ? -x : x; }

// Exact floor(a / b) for b > 0 (fast int64 path when a fits in int64!)
inline i64 floor_div_pos(i128 a, i128 b) {
    check_abort(b > 0, "floor_div_pos requires b > 0");
    if (a >= std::numeric_limits<i64>::min() && a <= std::numeric_limits<i64>::max() &&
        b <= std::numeric_limits<i64>::max()) {
        i64 a64 = static_cast<i64>(a);
        i64 b64 = static_cast<i64>(b);
        i64 q = a64 / b64;
        i64 r = a64 % b64;
        if (r < 0) q -= 1;
        check_abort(q >= -MAX_HP_RHS && q <= MAX_HP_RHS, "floor_div_pos range");
        return q;
    }
    i128 q = a / b;
    i128 r = a % b;
    if (r < 0) q -= 1;
    check_abort(q >= -MAX_HP_RHS && q <= MAX_HP_RHS, "floor_div_pos range");
    return static_cast<i64>(q);
}

// Exact ceil(a / b) for b > 0 (fast int64 path when a fits in int64!)
inline i64 ceil_div_pos(i128 a, i128 b) {
    check_abort(b > 0, "ceil_div_pos requires b > 0");
    if (a >= std::numeric_limits<i64>::min() && a <= std::numeric_limits<i64>::max() &&
        b <= std::numeric_limits<i64>::max()) {
        i64 a64 = static_cast<i64>(a);
        i64 b64 = static_cast<i64>(b);
        i64 q = a64 / b64;
        i64 r = a64 % b64;
        if (r > 0) q += 1;
        check_abort(q >= -MAX_HP_RHS && q <= MAX_HP_RHS, "ceil_div_pos range");
        return q;
    }
    i128 q = a / b;
    i128 r = a % b;
    if (r > 0) q += 1;
    check_abort(q >= -MAX_HP_RHS && q <= MAX_HP_RHS, "ceil_div_pos range");
    return static_cast<i64>(q);
}

// Exact floor(a / b) and ceil(a / b) for any nonzero b
inline i64 floor_div(i128 a, i128 b) {
    check_abort(b != 0, "floor_div zero denominator");
    if (b < 0) { a = -a; b = -b; }
    return floor_div_pos(a, b);
}

inline i64 ceil_div(i128 a, i128 b) {
    check_abort(b != 0, "ceil_div zero denominator");
    if (b < 0) { a = -a; b = -b; }
    return ceil_div_pos(a, b);
}

struct Pt {
    i64 x = 0;
    i64 y = 0;

    bool operator==(const Pt& o) const { return x == o.x && y == o.y; }
    bool operator!=(const Pt& o) const { return !(*this == o); }
    bool operator<(const Pt& o) const { return x != o.x ? x < o.x : y < o.y; }
    Pt operator+(const Pt& o) const { return {x + o.x, y + o.y}; }
    Pt operator-(const Pt& o) const { return {x - o.x, y - o.y}; }
    Pt operator-() const { return {-x, -y}; }
};

// Exact 64-bit cross and dot products (safe: |coord| <= MAX_COORD = 2e6 => |cross| <= 3.2e13 << 9.2e18!)
inline i64 cross(const Pt& a, const Pt& b) {
    return a.x * b.y - a.y * b.x;
}

inline i64 cross(const Pt& o, const Pt& a, const Pt& b) {
    return (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
}

inline i64 dot(const Pt& a, const Pt& b) {
    return a.x * b.x + a.y * b.y;
}

// Half-plane: a*x + b*y <= c (or < c for open forbidden regions)
// Safe in int64: |a|,|b| <= 1e7, |x|,|y| <= 2e6, |c| <= 1e14 => |eval| <= 1.4e14 << 9.2e18!
struct HalfPlane {
    i64 a = 0;
    i64 b = 0;
    i64 c = 0;

    i64 eval(const Pt& p) const {
        return a * p.x + b * p.y - c;
    }

    void check_bounds() const {
        check_abort(i64_abs(a) <= MAX_HP_NORM && i64_abs(b) <= MAX_HP_NORM, "HalfPlane normal bound");
        check_abort(i64_abs(c) <= MAX_HP_RHS, "HalfPlane rhs bound");
    }
};

// Normalize a half-plane by dividing by gcd(|a|, |b|) if gcd > 1,
// rounding c safely depending on mode:
// - for_outer = true (enlarging a*x + b*y <= c): c_new = ceil(c / g)? Wait:
//   a*x + b*y <= c  <=>  (a/g)*x + (b/g)*y <= floor(c / g) for integer (x,y),
//   BUT for real (x,y) in continuous space, we MUST NOT tighten!
//   So for continuous outer enclosure: use ceil(c / g) (relaxes <=).
//   For continuous inner subset: use floor(c / g) (tightens <=).
//   For open forbidden region (a*x + b*y < c), shrinking forbidden region uses floor((c-1)/g) or just divide only if g divides c, or use floor(c/g) (since (a/g)x+(b/g)y < floor(c/g) <= c/g => ax+by < c!).
inline HalfPlane make_hp_exact_div(i128 a, i128 b, i128 c, bool relax_le) {
    check_abort(a != 0 || b != 0, "degenerate zero normal half-plane");
    i128 ga = a < 0 ? -a : a;
    i128 gb = b < 0 ? -b : b;
    // Euclidean gcd for i128
    i128 g = ga;
    i128 t = gb;
    while (t != 0) {
        i128 r = g % t;
        g = t;
        t = r;
    }
    if (g > 1) {
        a /= g;
        b /= g;
        i128 q = c / g;
        i128 r = c % g;
        if (relax_le) {
            if (r > 0) q += 1; // ceil(c / g)
        } else {
            if (r < 0) q -= 1; // floor(c / g)
        }
        c = q;
    }
    check_abort(i128_abs(a) <= MAX_HP_NORM && i128_abs(b) <= MAX_HP_NORM, "make_hp normal overflow");
    check_abort(i128_abs(c) <= MAX_HP_RHS, "make_hp rhs overflow");
    return {static_cast<i64>(a), static_cast<i64>(b), static_cast<i64>(c)};
}

struct AABB {
    i64 min_x = 0, max_x = -1;
    i64 min_y = 0, max_y = -1;

    bool empty() const { return min_x > max_x || min_y > max_y; }
    bool overlaps(const AABB& o) const {
        if (empty() || o.empty()) return false;
        return min_x <= o.max_x && o.min_x <= max_x &&
               min_y <= o.max_y && o.min_y <= max_y;
    }
};

// Convex polygon with integer vertices in strict CCW order (no duplicate or collinear boundary vertices).
// May have 0 (empty), 1 (point), 2 (segment), or >= 3 vertices.
struct Poly {
    std::vector<Pt> v;
    AABB box;

    bool empty() const { return v.empty(); }
    size_t size() const { return v.size(); }

    void update_box() {
        if (v.empty()) {
            box = {0, -1, 0, -1};
            return;
        }
        box.min_x = box.max_x = v[0].x;
        box.min_y = box.max_y = v[0].y;
        for (size_t i = 1; i < v.size(); ++i) {
            if (v[i].x < box.min_x) box.min_x = v[i].x;
            if (v[i].x > box.max_x) box.max_x = v[i].x;
            if (v[i].y < box.min_y) box.min_y = v[i].y;
            if (v[i].y > box.max_y) box.max_y = v[i].y;
        }
    }

    bool operator==(const Poly& o) const { return v == o.v; }
    bool operator!=(const Poly& o) const { return v != o.v; }
};

inline Poly make_box_poly(i64 x0, i64 y0, i64 x1, i64 y1) {
    Poly p;
    if (x0 > x1 || y0 > y1) return p;
    if (x0 == x1 && y0 == y1) {
        p.v = {{x0, y0}};
    } else if (x0 == x1) {
        p.v = {{x0, y0}, {x0, y1}};
    } else if (y0 == y1) {
        p.v = {{x0, y0}, {x1, y0}};
    } else {
        p.v = {{x0, y0}, {x1, y0}, {x1, y1}, {x0, y1}};
    }
    p.update_box();
    return p;
}

inline Poly make_point_poly(Pt pt) {
    Poly p;
    p.v = {pt};
    p.update_box();
    return p;
}

inline Poly translate_poly(const Poly& p, Pt offset) {
    Poly r;
    r.v.reserve(p.v.size());
    for (const auto& pt : p.v) {
        Pt q = pt + offset;
        check_abort(i64_abs(q.x) <= MAX_COORD && i64_abs(q.y) <= MAX_COORD, "translate_poly range");
        r.v.push_back(q);
    }
    r.update_box();
    return r;
}

// Rotate polygon 90 degrees CCW about board centre (BOARD_S/2, BOARD_S/2): (x, y) -> (BOARD_S - y, x)
inline Poly rotate90_board(const Poly& p) {
    Poly r;
    r.v.reserve(p.v.size());
    for (const auto& pt : p.v) {
        r.v.push_back({BOARD_S - pt.y, pt.x});
    }
    // Rotation by +90 deg preserves CCW orientation!
    // Canonicalize starting vertex to lexicographically smallest for deterministic equality.
    if (r.v.size() >= 2) {
        auto it = std::min_element(r.v.begin(), r.v.end());
        std::rotate(r.v.begin(), it, r.v.end());
    }
    r.update_box();
    return r;
}

// Fast stack-based convex hull from raw pointer range (avoids heap allocations!)
inline Poly convex_hull_span(Pt* pts, size_t m) {
    Poly res;
    if (m == 0) return res;
    std::sort(pts, pts + m);
    m = static_cast<size_t>(std::unique(pts, pts + m) - pts);
    if (m <= 2) {
        res.v.assign(pts, pts + m);
        res.update_box();
        return res;
    }
    Pt h_stack[256];
    std::vector<Pt> h_heap;
    Pt* h = h_stack;
    if (m * 2 > 256) {
        h_heap.resize(m * 2);
        h = h_heap.data();
    }
    size_t k = 0;
    for (size_t i = 0; i < m; ++i) {
        const Pt& p = pts[i];
        while (k >= 2 && cross(h[k - 2], h[k - 1], p) <= 0) --k;
        h[k++] = p;
    }
    size_t lower_sz = k;
    for (size_t i = m - 1; i > 0; --i) {
        const Pt& p = pts[i - 1];
        while (k > lower_sz && cross(h[k - 2], h[k - 1], p) <= 0) --k;
        h[k++] = p;
    }
    --k; // duplicate of h[0]
    res.v.assign(h, h + k);
    res.update_box();
    return res;
}

// Convex hull in strict CCW order, canonicalized to start at lexicographically smallest vertex.
inline Poly convex_hull(std::vector<Pt> pts) {
    if (pts.empty()) return Poly{};
    return convex_hull_span(pts.data(), pts.size());
}

// Self-certifying INNER polygon simplifier: greedily drops vertices of smallest triangle area
// until size <= max_verts. Dropping a vertex strictly shrinks the convex hull (100% sound for inner sets).
inline Poly simplify_inner_poly(Poly P, size_t max_verts) {
    if (P.size() <= max_verts || max_verts < 3) return P;
    while (P.v.size() > max_verts) {
        size_t n = P.v.size();
        size_t best_i = 0;
        i64 best_a = -1;
        for (size_t i = 0; i < n; ++i) {
            i64 a = cross(P.v[(i + n - 1) % n], P.v[i], P.v[(i + 1) % n]);
            if (best_a < 0 || a < best_a) {
                best_a = a;
                best_i = i;
            }
        }
        P.v.erase(P.v.begin() + static_cast<std::ptrdiff_t>(best_i));
    }
    P.update_box();
    return P;
}

// Self-certifying OUTER polygon simplifier: ranks edges in O(n) by added triangle area,
// then performs exact __int128 outer-vertex verification ONLY on the smallest-area candidate(s).
inline Poly simplify_outer_poly(Poly P, size_t max_verts,
                                AABB clamp_box = {-MAX_COORD, MAX_COORD, -MAX_COORD, MAX_COORD}) {
    if (P.size() <= max_verts || max_verts < 4) return P;
    struct Cand {
        size_t i;
        double est_area;
        i64 det, t_num;
    };
    std::vector<Cand> cands;
    cands.reserve(P.size());

    while (P.v.size() > max_verts) {
        size_t n = P.v.size();
        cands.clear();
        for (size_t i = 0; i < n; ++i) {
            const Pt& u = P.v[(i + n - 1) % n];
            const Pt& a = P.v[i];
            const Pt& b = P.v[(i + 1) % n];
            const Pt& w = P.v[(i + 2) % n];
            Pt d1 = a - u;
            Pt d2 = w - b;
            i64 det = cross(d1, d2);
            if (det <= 0) continue;
            Pt ba = b - a;
            i64 t_num = cross(ba, d2);
            i64 s_num = cross(d1, ba);
            if (t_num < 0 || s_num < 0) continue;
            double est = (static_cast<double>(t_num) * static_cast<double>(s_num)) / static_cast<double>(det);
            cands.push_back({i, est, det, t_num});
        }
        if (cands.empty()) break;
        std::sort(cands.begin(), cands.end(), [](const Cand& x, const Cand& y) {
            return x.est_area < y.est_area;
        });

        bool merged = false;
        for (const auto& cd : cands) {
            size_t bi = cd.i;
            size_t bi1 = (bi + 1) % n;
            const Pt& u = P.v[(bi + n - 1) % n];
            const Pt& a = P.v[bi];
            const Pt& b = P.v[bi1];
            const Pt& w = P.v[(bi + 2) % n];
            Pt d1 = a - u;

            i128 px_num = static_cast<i128>(a.x) * cd.det + static_cast<i128>(cd.t_num) * d1.x;
            i128 py_num = static_cast<i128>(a.y) * cd.det + static_cast<i128>(cd.t_num) * d1.y;
            i64 fx = floor_div_pos(px_num, cd.det);
            i64 fy = floor_div_pos(py_num, cd.det);
            if (fx < clamp_box.min_x - 2 || fx > clamp_box.max_x + 2 ||
                fy < clamp_box.min_y - 2 || fy > clamp_box.max_y + 2) continue;

            Pt chosen{};
            i64 chosen_a2 = -1;
            for (i64 dx = 0; dx <= 1; ++dx) {
                for (i64 dy = 0; dy <= 1; ++dy) {
                    Pt cand{fx + dx, fy + dy};
                    if (cand.x < clamp_box.min_x || cand.x > clamp_box.max_x ||
                        cand.y < clamp_box.min_y || cand.y > clamp_box.max_y) continue;
                    if (cross(u, cand, a) >= 0 && cross(u, cand, b) >= 0 &&
                        cross(cand, w, a) >= 0 && cross(cand, w, b) >= 0 &&
                        cross(u, cand, w) > 0) {
                        i64 a2 = cross(a, cand, b);
                        if (a2 >= 0 && (chosen_a2 < 0 || a2 < chosen_a2)) {
                            chosen_a2 = a2;
                            chosen = cand;
                        }
                    }
                }
            }
            if (chosen_a2 < 0) {
                // Widen search to [-1, 2] only if tight 2x2 failed
                for (i64 dx = -1; dx <= 2; ++dx) {
                    for (i64 dy = -1; dy <= 2; ++dy) {
                        if (dx >= 0 && dx <= 1 && dy >= 0 && dy <= 1) continue;
                        Pt cand{fx + dx, fy + dy};
                        if (cand.x < clamp_box.min_x || cand.x > clamp_box.max_x ||
                            cand.y < clamp_box.min_y || cand.y > clamp_box.max_y) continue;
                        if (cross(u, cand, a) >= 0 && cross(u, cand, b) >= 0 &&
                            cross(cand, w, a) >= 0 && cross(cand, w, b) >= 0 &&
                            cross(u, cand, w) > 0) {
                            i64 a2 = cross(a, cand, b);
                            if (a2 >= 0 && (chosen_a2 < 0 || a2 < chosen_a2)) {
                                chosen_a2 = a2;
                                chosen = cand;
                            }
                        }
                    }
                }
            }
            if (chosen_a2 >= 0) {
                Pt buf[128];
                std::vector<Pt> heap_buf;
                Pt* out_p = buf;
                if (n > 128) { heap_buf.resize(n); out_p = heap_buf.data(); }
                size_t cnt = 0;
                for (size_t k = 0; k < n; ++k) {
                    if (k == bi || k == bi1) continue;
                    out_p[cnt++] = P.v[k];
                }
                out_p[cnt++] = chosen;
                Poly next_P = convex_hull_span(out_p, cnt);
                if (next_P.size() < P.size()) {
                    P = std::move(next_P);
                    merged = true;
                    break;
                }
            }
        }
        if (!merged) break;
    }
    return P;
}

// Twice the signed area (>= 0 for CCW polygon)
inline i128 poly_area2(const Poly& p) {
    if (p.v.size() < 3) return 0;
    i128 s = 0;
    for (size_t i = 1; i + 1 < p.v.size(); ++i) {
        s += cross(p.v[0], p.v[i], p.v[i + 1]);
    }
    check_abort(s >= 0, "poly_area2 negative");
    return s;
}

inline i64 poly_box_span(const Poly& p) {
    if (p.empty()) return -1;
    return (p.box.max_x - p.box.min_x) + (p.box.max_y - p.box.min_y);
}

// Exact point-in-closed-convex-polygon test (handles 0, 1, 2, >= 3 vertices)
inline bool point_in_poly(const Pt& pt, const Poly& p) {
    size_t n = p.v.size();
    if (n == 0) return false;
    if (pt.x < p.box.min_x || pt.x > p.box.max_x ||
        pt.y < p.box.min_y || pt.y > p.box.max_y) {
        return false;
    }
    if (n == 1) return pt == p.v[0];
    if (n == 2) {
        if (cross(p.v[0], p.v[1], pt) != 0) return false;
        return dot(pt - p.v[0], pt - p.v[1]) <= 0;
    }
    for (size_t i = 0; i < n; ++i) {
        const Pt& a = p.v[i];
        const Pt& b = p.v[(i + 1) % n];
        if (cross(a, b, pt) < 0) return false;
    }
    return true;
}

// Exact closed-segment intersection test (returns true if segments [a,b] and [c,d] share any point)
inline bool segments_intersect(const Pt& a, const Pt& b, const Pt& c, const Pt& d) {
    if (std::max(a.x, b.x) < std::min(c.x, d.x) ||
        std::max(c.x, d.x) < std::min(a.x, b.x) ||
        std::max(a.y, b.y) < std::min(c.y, d.y) ||
        std::max(c.y, d.y) < std::min(a.y, b.y)) {
        return false;
    }
    i128 o1 = cross(a, b, c);
    i128 o2 = cross(a, b, d);
    i128 o3 = cross(c, d, a);
    i128 o4 = cross(c, d, b);
    auto sgn = [](i128 x) -> int { return (x > 0) - (x < 0); };
    int s1 = sgn(o1), s2 = sgn(o2), s3 = sgn(o3), s4 = sgn(o4);
    if (s1 * s2 < 0 && s3 * s4 < 0) return true;
    auto on_seg = [](const Pt& p, const Pt& q, const Pt& r) {
        return r.x >= std::min(p.x, q.x) && r.x <= std::max(p.x, q.x) &&
               r.y >= std::min(p.y, q.y) && r.y <= std::max(p.y, q.y);
    };
    if (s1 == 0 && on_seg(a, b, c)) return true;
    if (s2 == 0 && on_seg(a, b, d)) return true;
    if (s3 == 0 && on_seg(c, d, a)) return true;
    if (s4 == 0 && on_seg(c, d, b)) return true;
    return false;
}

// Exact test whether two closed convex polygons intersect (share at least one point).
inline bool polys_intersect(const Poly& A, const Poly& B) {
    if (A.empty() || B.empty()) return false;
    if (!A.box.overlaps(B.box)) return false;
    for (const auto& p : A.v) {
        if (point_in_poly(p, B)) return true;
    }
    for (const auto& p : B.v) {
        if (point_in_poly(p, A)) return true;
    }
    if (A.size() < 2 || B.size() < 2) return false;
    size_t na = A.size();
    size_t nb = B.size();
    size_t ea_cnt = (na == 2) ? 1 : na;
    size_t eb_cnt = (nb == 2) ? 1 : nb;
    for (size_t i = 0; i < ea_cnt; ++i) {
        const Pt& a1 = A.v[i];
        const Pt& a2 = A.v[(i + 1) % na];
        for (size_t j = 0; j < eb_cnt; ++j) {
            const Pt& b1 = B.v[j];
            const Pt& b2 = B.v[(j + 1) % nb];
            if (segments_intersect(a1, a2, b1, b2)) return true;
        }
    }
    return false;
}

// Add the 4 surrounding integer grid points of rational point (num_x / den, num_y / den) with den > 0,
// clamped to [lo_x, hi_x] x [lo_y, hi_y].
inline void push_outer_grid_box(std::vector<Pt>& out, i128 num_x, i128 num_y, i128 den,
                                i64 lo_x, i64 hi_x, i64 lo_y, i64 hi_y) {
    check_abort(den != 0, "push_outer_grid_box zero den");
    if (den < 0) { num_x = -num_x; num_y = -num_y; den = -den; }
    i64 x0 = std::clamp(floor_div_pos(num_x, den), lo_x, hi_x);
    i64 x1 = std::clamp(ceil_div_pos(num_x, den), lo_x, hi_x);
    i64 y0 = std::clamp(floor_div_pos(num_y, den), lo_y, hi_y);
    i64 y1 = std::clamp(ceil_div_pos(num_y, den), lo_y, hi_y);
    out.push_back({x0, y0});
    if (x1 != x0) out.push_back({x1, y0});
    if (y1 != y0) out.push_back({x0, y1});
    if (x1 != x0 && y1 != y0) out.push_back({x1, y1});
}

// Exact outer integer convex hull of A \cap B (100% sound for 0, 1, 2, >= 3 vertices, including boundary touches).
// Stack-allocated to eliminate heap allocations in hot loops.
inline Poly intersect_polys_outer(const Poly& A, const Poly& B) {
    Poly empty;
    if (A.empty() || B.empty()) return empty;
    if (!A.box.overlaps(B.box)) return empty;

    i64 lo_x = std::max(A.box.min_x, B.box.min_x);
    i64 hi_x = std::min(A.box.max_x, B.box.max_x);
    i64 lo_y = std::max(A.box.min_y, B.box.min_y);
    i64 hi_y = std::min(A.box.max_y, B.box.max_y);

    Pt pts_stack[256];
    std::vector<Pt> pts_heap;
    size_t pts_cnt = 0;
    auto push_pt = [&](Pt p) {
        if (pts_heap.empty() && pts_cnt < 256) {
            pts_stack[pts_cnt++] = p;
        } else {
            if (pts_heap.empty()) pts_heap.assign(pts_stack, pts_stack + pts_cnt);
            pts_heap.push_back(p);
        }
    };

    for (const auto& p : A.v) {
        if (point_in_poly(p, B)) push_pt(p);
    }
    for (const auto& p : B.v) {
        if (point_in_poly(p, A)) push_pt(p);
    }

    size_t na = A.size();
    size_t nb = B.size();
    if (na >= 2 && nb >= 2) {
        size_t ea_cnt = (na == 2) ? 1 : na;
        size_t eb_cnt = (nb == 2) ? 1 : nb;
        for (size_t i = 0; i < ea_cnt; ++i) {
            const Pt& p1 = A.v[i];
            const Pt& p2 = A.v[(i + 1) % na];
            Pt da = p2 - p1;
            i64 a_min_x = std::min(p1.x, p2.x), a_max_x = std::max(p1.x, p2.x);
            i64 a_min_y = std::min(p1.y, p2.y), a_max_y = std::max(p1.y, p2.y);
            for (size_t j = 0; j < eb_cnt; ++j) {
                const Pt& q1 = B.v[j];
                const Pt& q2 = B.v[(j + 1) % nb];
                if (a_max_x < std::min(q1.x, q2.x) || std::max(q1.x, q2.x) < a_min_x ||
                    a_max_y < std::min(q1.y, q2.y) || std::max(q1.y, q2.y) < a_min_y) {
                    continue;
                }
                Pt db = q2 - q1;
                i64 den = cross(da, db);
                if (den == 0) continue;
                Pt qp = q1 - p1;
                i64 t_num = cross(qp, db);
                i64 u_num = cross(qp, da);
                if (den < 0) {
                    den = -den;
                    t_num = -t_num;
                    u_num = -u_num;
                }
                if (t_num >= 0 && t_num <= den && u_num >= 0 && u_num <= den) {
                    i128 ix_num = static_cast<i128>(p1.x) * den + static_cast<i128>(t_num) * da.x;
                    i128 iy_num = static_cast<i128>(p1.y) * den + static_cast<i128>(t_num) * da.y;
                    i64 x0 = std::clamp(floor_div_pos(ix_num, den), lo_x, hi_x);
                    i64 x1 = std::clamp(ceil_div_pos(ix_num, den), lo_x, hi_x);
                    i64 y0 = std::clamp(floor_div_pos(iy_num, den), lo_y, hi_y);
                    i64 y1 = std::clamp(ceil_div_pos(iy_num, den), lo_y, hi_y);
                    push_pt({x0, y0});
                    if (x1 != x0) push_pt({x1, y0});
                    if (y1 != y0) push_pt({x0, y1});
                    if (x1 != x0 && y1 != y0) push_pt({x1, y1});
                }
            }
        }
    }

    size_t total = pts_heap.empty() ? pts_cnt : pts_heap.size();
    if (total == 0) return empty;
    Poly res = pts_heap.empty()
        ? convex_hull_span(pts_stack, pts_cnt)
        : convex_hull_span(pts_heap.data(), pts_heap.size());
    if (res.size() > 16) {
        res = simplify_outer_poly(std::move(res), 12, {lo_x, hi_x, lo_y, hi_y});
    }
    return res;
}

// Convert a convex integer polygon P (with >= 3 vertices) into its exact outward-normal half-planes:
// a*x + b*y <= c.
// For CCW edge p1 -> p2, outward normal is (p2.y - p1.y, p1.x - p2.x).
inline std::vector<HalfPlane> poly_to_halfplanes(const Poly& P) {
    std::vector<HalfPlane> hps;
    size_t n = P.size();
    check_abort(n >= 3, "poly_to_halfplanes requires >= 3 vertices");
    hps.reserve(n);
    for (size_t i = 0; i < n; ++i) {
        const Pt& p1 = P.v[i];
        const Pt& p2 = P.v[(i + 1) % n];
        i64 a = p2.y - p1.y;
        i64 b = p1.x - p2.x;
        i128 c = static_cast<i128>(a) * p1.x + static_cast<i128>(b) * p1.y;
        // Exact division by gcd(a, b) is exact here because c = a*p1.x + b*p1.y is divisible by gcd(a, b)!
        hps.push_back(make_hp_exact_div(a, b, c, false));
    }
    return hps;
}

// Exact Minkowski sum of two non-empty integer convex polygons A and B.
inline Poly minkowski_sum(const Poly& A, const Poly& B) {
    check_abort(!A.empty() && !B.empty(), "minkowski_sum empty input");
    if (A.size() == 1) return translate_poly(B, A.v[0]);
    if (B.size() == 1) return translate_poly(A, B.v[0]);

    // For small polygons (our polygons typically have <= 24 vertices),
    // edge-merging in O(|A| + |B|) is exact and fast; to handle 2-vertex segments uniformly
    // with zero edge-case risk, when |A| * |B| <= 256, pairwise sums + convex_hull is also super fast,
    // OR we can handle 2-vertex explicitly and merge for >= 3.
    if (A.size() <= 4 || B.size() <= 4) {
        std::vector<Pt> pts;
        pts.reserve(A.size() * B.size());
        for (const auto& pa : A.v) {
            for (const auto& pb : B.v) {
                pts.push_back(pa + pb);
            }
        }
        return convex_hull(std::move(pts));
    }

    // Standard CCW Minkowski sum starting at lowest (min_y, then min_x) vertex of each polygon.
    auto find_bottom = [](const Poly& P) -> size_t {
        size_t idx = 0;
        for (size_t i = 1; i < P.size(); ++i) {
            if (P.v[i].y < P.v[idx].y || (P.v[i].y == P.v[idx].y && P.v[i].x < P.v[idx].x)) {
                idx = i;
            }
        }
        return idx;
    };
    size_t ia0 = find_bottom(A);
    size_t ib0 = find_bottom(B);
    size_t na = A.size();
    size_t nb = B.size();

    std::vector<Pt> res;
    res.reserve(na + nb);
    size_t i = 0, j = 0;
    while (i < na || j < nb) {
        const Pt& pa = A.v[(ia0 + i) % na];
        const Pt& pb = B.v[(ib0 + j) % nb];
        res.push_back(pa + pb);
        Pt ea = A.v[(ia0 + i + 1) % na] - pa;
        Pt eb = B.v[(ib0 + j + 1) % nb] - pb;
        i128 cr = cross(ea, eb);
        if (i == na) {
            ++j;
        } else if (j == nb) {
            ++i;
        } else if (cr > 0) {
            ++i;
        } else if (cr < 0) {
            ++j;
        } else {
            ++i;
            ++j;
        }
    }
    return convex_hull(std::move(res));
}

// Clip outer polygon D by a single closed half-plane: a*x + b*y <= c.
// Returns an outer integer convex hull enclosing D \cap {a*x + b*y <= c}.
inline Poly clip_poly_halfplane_outer(const Poly& D, const HalfPlane& hp) {
    if (D.empty()) return D;
    size_t n = D.size();
    std::vector<i128> vals(n);
    bool all_in = true;
    bool all_out = true;
    for (size_t i = 0; i < n; ++i) {
        vals[i] = hp.eval(D.v[i]);
        if (vals[i] > 0) all_in = false;
        if (vals[i] <= 0) all_out = false;
    }
    if (all_in) return D;
    if (all_out) return Poly{};

    std::vector<Pt> pts;
    pts.reserve(n + 8);
    for (size_t i = 0; i < n; ++i) {
        if (vals[i] <= 0) pts.push_back(D.v[i]);
    }
    size_t edge_cnt = (n == 2) ? 1 : n;
    for (size_t i = 0; i < edge_cnt; ++i) {
        size_t j = (i + 1) % n;
        if ((vals[i] < 0 && vals[j] > 0) || (vals[i] > 0 && vals[j] < 0)) {
            // Intersection at t = -vals[i] / (vals[j] - vals[i])
            i128 den = vals[j] - vals[i];
            i128 num_x = static_cast<i128>(D.v[i].x) * vals[j] - static_cast<i128>(D.v[j].x) * vals[i];
            i128 num_y = static_cast<i128>(D.v[i].y) * vals[j] - static_cast<i128>(D.v[j].y) * vals[i];
            push_outer_grid_box(pts, num_x, num_y, den,
                                D.box.min_x, D.box.max_x, D.box.min_y, D.box.max_y);
        }
    }
    if (pts.empty()) return Poly{};
    return convex_hull(std::move(pts));
}

// Stack-buffered outer subtraction of OPEN convex forbidden region F from outer polygon D.
// Uses significant-shrink threshold (default 0.5% area drop, or empty) so fixed-point propagation
// converges in 2-3 rounds instead of nibbling 1-pixel corners for 15 rounds! (100% sound!)
inline bool subtract_convex_outer(Poly& D, const std::vector<HalfPlane>& F, bool tight = false) {
    if (D.empty() || F.empty()) return false;
    size_t n = D.size();

    uint8_t in_F_stack[64];
    std::vector<uint8_t> in_F_heap;
    uint8_t* in_F = in_F_stack;
    if (n > 64) {
        in_F_heap.assign(n, 1);
        in_F = in_F_heap.data();
    } else {
        for (size_t i = 0; i < n; ++i) in_F[i] = 1;
    }

    size_t num_in_F = n;
    for (const auto& hp : F) {
        bool all_ge = true;
        for (size_t i = 0; i < n; ++i) {
            i64 val = hp.eval(D.v[i]);
            if (val >= 0) {
                if (in_F[i]) {
                    in_F[i] = 0;
                    --num_in_F;
                }
            } else {
                all_ge = false;
            }
        }
        if (all_ge || num_in_F == 0) {
            return false;
        }
    }

    // Stack buffer for collected surviving points (avoids heap alloc in 99.99% of calls!)
    Pt pts_stack[256];
    std::vector<Pt> pts_heap;
    size_t pts_cnt = 0;
    auto push_pt = [&](Pt p) {
        if (pts_heap.empty() && pts_cnt < 256) {
            pts_stack[pts_cnt++] = p;
        } else {
            if (pts_heap.empty()) {
                pts_heap.assign(pts_stack, pts_stack + pts_cnt);
            }
            pts_heap.push_back(p);
        }
    };

    for (size_t i = 0; i < n; ++i) {
        if (!in_F[i]) push_pt(D.v[i]);
    }

    size_t edge_cnt = (n == 2) ? 1 : (n == 1 ? 0 : n);
    i64 vals_stack[64];
    std::vector<i64> vals_heap;
    i64* vals = vals_stack;
    if (n > 64) {
        vals_heap.resize(n);
        vals = vals_heap.data();
    }

    for (const auto& hp : F) {
        bool has_pos = false, has_neg = false;
        for (size_t i = 0; i < n; ++i) {
            vals[i] = hp.eval(D.v[i]);
            if (vals[i] > 0) has_pos = true;
            else if (vals[i] < 0) has_neg = true;
        }
        if (!has_pos || !has_neg) continue;
        for (size_t i = 0; i < edge_cnt; ++i) {
            size_t j = (i + 1) % n;
            if ((vals[i] > 0 && vals[j] < 0) || (vals[i] < 0 && vals[j] > 0)) {
                i64 den = vals[j] - vals[i];
                i128 num_x = static_cast<i128>(D.v[i].x) * vals[j] - static_cast<i128>(D.v[j].x) * vals[i];
                i128 num_y = static_cast<i128>(D.v[i].y) * vals[j] - static_cast<i128>(D.v[j].y) * vals[i];
                if (den < 0) { den = -den; num_x = -num_x; num_y = -num_y; }
                i64 x0 = std::clamp(floor_div_pos(num_x, den), D.box.min_x, D.box.max_x);
                i64 x1 = std::clamp(ceil_div_pos(num_x, den), D.box.min_x, D.box.max_x);
                i64 y0 = std::clamp(floor_div_pos(num_y, den), D.box.min_y, D.box.max_y);
                i64 y1 = std::clamp(ceil_div_pos(num_y, den), D.box.min_y, D.box.max_y);
                push_pt({x0, y0});
                if (x1 != x0) push_pt({x1, y0});
                if (y1 != y0) push_pt({x0, y1});
                if (x1 != x0 && y1 != y0) push_pt({x1, y1});
            }
        }
    }

    size_t total_pts = pts_heap.empty() ? pts_cnt : pts_heap.size();
    if (total_pts == 0) {
        D = Poly{};
        return true;
    }

    Poly D_new = pts_heap.empty()
        ? convex_hull_span(pts_stack, pts_cnt)
        : convex_hull_span(pts_heap.data(), pts_heap.size());

    i128 old_a = poly_area2(D);
    i128 new_a = poly_area2(D_new);

    // Check significant shrink BEFORE simplifying (avoids wasted simplification!)
    bool accept = false;
    if (old_a > 0) {
        if (old_a <= 50000) {
            accept = (new_a < old_a);
        } else if (tight) {
            accept = (new_a * 1000 < old_a * 999);
        } else {
            accept = (new_a * 200 < old_a * 199); // >= 0.5% area reduction
        }
    } else {
        accept = (poly_box_span(D_new) < poly_box_span(D));
    }
    if (!accept) return false;

    if (D_new.size() > 16) {
        Poly D_simp = simplify_outer_poly(D_new, 12, D.box);
        if (old_a > 0 ? (poly_area2(D_simp) < old_a) : (poly_box_span(D_simp) < poly_box_span(D))) {
            D_new = std::move(D_simp);
        }
    }

    D = std::move(D_new);
    return true;
}

// ============================================================================
// Exact __int128 Half-Plane Intersection for Bounded Convex Polygons
// Used for:
//   - constructing U_int(b) (outer)
//   - constructing K_int(b) (inner, self-certified)
//   - computing C_j = \bigcap G_j[b] (inner, self-certified)
// ============================================================================

struct RatPt {
    i128 num_x;
    i128 num_y;
    i128 den; // always > 0
};

namespace detail {

// Half-plane a*x + b*y <= c. Outward normal is (a, b).
// Left-of directed line representation: direction vector d = (-b, a).
// Then a*x + b*y <= c  <=>  cross(d, p) <= c (wait: cross((-b,a), (x,y)) = -b*y - a*x = -(a*x + b*y) >= -c!).
// Let's keep directly outward normal n = (a, b) sorted CCW by angle of (a, b) in [0, 2*pi).
inline int half_plane_quad(const HalfPlane& h) {
    // upper half-plane (b > 0 || (b == 0 && a > 0)) -> 0, else 1
    return (h.b > 0 || (h.b == 0 && h.a > 0)) ? 0 : 1;
}

inline i128 normal_cross(const HalfPlane& h1, const HalfPlane& h2) {
    return static_cast<i128>(h1.a) * h2.b - static_cast<i128>(h1.b) * h2.a;
}

// Compare h1 and h2 with SAME normal direction (normal_cross == 0, dot > 0).
// Returns true if h1 is TIGHTER (smaller c / |n|) than h2.
inline bool hp_tighter_same_dir(const HalfPlane& h1, const HalfPlane& h2) {
    if (h1.a != 0) {
        // h1.a and h2.a have same sign.
        // c1 / |a1| < c2 / |a2|
        i128 lhs = static_cast<i128>(h1.c) * i64_abs(h2.a);
        i128 rhs = static_cast<i128>(h2.c) * i64_abs(h1.a);
        return lhs < rhs;
    } else {
        i128 lhs = static_cast<i128>(h1.c) * i64_abs(h2.b);
        i128 rhs = static_cast<i128>(h2.c) * i64_abs(h1.b);
        return lhs < rhs;
    }
}

// Check if two opposite-direction half-planes (normal_cross == 0, dot < 0) are strictly contradictory.
inline bool hp_opposite_contradict(const HalfPlane& h1, const HalfPlane& h2) {
    // h1: a1*x + b1*y <= c1, h2: a2*x + b2*y <= c2 with (a2,b2) = -k*(a1,b1), k > 0.
    // Contradiction iff c1/|n1| + c2/|n2| < 0.
    if (h1.a != 0) {
        i128 s = static_cast<i128>(h1.c) * i64_abs(h2.a) + static_cast<i128>(h2.c) * i64_abs(h1.a);
        return s < 0;
    } else {
        i128 s = static_cast<i128>(h1.c) * i64_abs(h2.b) + static_cast<i128>(h2.c) * i64_abs(h1.b);
        return s < 0;
    }
}

// Intersection of boundary lines of h1 and h2 assuming normal_cross(h1, h2) > 0.
// a1*x + b1*y = c1, a2*x + b2*y = c2
// det = a1*b2 - a2*b1 > 0
// x = (c1*b2 - c2*b1) / det
// y = (a1*c2 - a2*c1) / det
inline RatPt intersect_lines(const HalfPlane& h1, const HalfPlane& h2) {
    i128 det = normal_cross(h1, h2);
    check_abort(det != 0, "intersect_lines parallel");
    i128 nx = static_cast<i128>(h1.c) * h2.b - static_cast<i128>(h2.c) * h1.b;
    i128 ny = static_cast<i128>(h1.a) * h2.c - static_cast<i128>(h2.a) * h1.c;
    if (det < 0) {
        det = -det;
        nx = -nx;
        ny = -ny;
    }
    return {nx, ny, det};
}

// Returns true if rational point p STRICTLY violates h (i.e., h.a * x + h.b * y > h.c).
// Safe against overflow: |a|,|b| <= 1e7 (24b), |nx|,|ny| <= 2e21? Wait:
// |c| <= 1e14, |a|,|b| <= 1e7 -> |nx|,|ny| <= 2e21 (71b), |det| <= 2e14 (48b).
// a * nx <= 2e28 (95 bits) << 1.7e38 (127 bits)! Total sum <= 6e28 (96 bits)!
// Completely overflow-free in __int128!
inline bool rat_violates(const RatPt& p, const HalfPlane& h) {
    i128 lhs = static_cast<i128>(h.a) * p.num_x + static_cast<i128>(h.b) * p.num_y;
    i128 rhs = static_cast<i128>(h.c) * p.den;
    return lhs > rhs;
}

inline bool rat_violates_or_on(const RatPt& p, const HalfPlane& h) {
    i128 lhs = static_cast<i128>(h.a) * p.num_x + static_cast<i128>(h.b) * p.num_y;
    i128 rhs = static_cast<i128>(h.c) * p.den;
    return lhs >= rhs;
}

} // namespace detail

// Exact bounded half-plane intersection returning exact rational vertices (in CCW order).
// Assumes input half-planes include a bounding box (or caller guarantees boundedness).
// Note: if the intersection has zero area (a single point or 1D segment), the deque algorithm
// with strict violation checks may either return the degenerate vertices or empty;
// therefore:
// - for INNER sets (guaranteed cores), this is ALWAYS followed by an explicit verifier loop!
// - for OUTER sets, use only when a non-degenerate interior is known, or use clip_poly_halfplane_outer!
inline std::vector<RatPt> intersect_halfplanes_exact(std::vector<HalfPlane> hps) {
    if (hps.empty()) return {};
    for (const auto& h : hps) h.check_bounds();

    // Sort by CCW angle of outward normal (a, b); ties broken by tighter half-plane first.
    std::sort(hps.begin(), hps.end(), [](const HalfPlane& h1, const HalfPlane& h2) {
        int q1 = detail::half_plane_quad(h1);
        int q2 = detail::half_plane_quad(h2);
        if (q1 != q2) return q1 < q2;
        i128 cr = detail::normal_cross(h1, h2);
        if (cr != 0) return cr > 0;
        return detail::hp_tighter_same_dir(h1, h2);
    });

    // Deduplicate parallel same-direction half-planes, keeping only the tightest (first).
    std::vector<HalfPlane> uniq;
    uniq.reserve(hps.size());
    for (const auto& h : hps) {
        if (!uniq.empty() &&
            detail::half_plane_quad(uniq.back()) == detail::half_plane_quad(h) &&
            detail::normal_cross(uniq.back(), h) == 0) {
            continue;
        }
        uniq.push_back(h);
    }

    // Deque of active half-planes
    std::vector<HalfPlane> dq(uniq.size() + 4);
    int head = 0, tail = 0;

    for (const auto& h : uniq) {
        while (tail - head >= 2 &&
               detail::normal_cross(dq[tail - 2], dq[tail - 1]) > 0 &&
               detail::rat_violates(detail::intersect_lines(dq[tail - 2], dq[tail - 1]), h)) {
            --tail;
        }
        while (tail - head >= 2 &&
               detail::normal_cross(dq[head], dq[head + 1]) > 0 &&
               detail::rat_violates(detail::intersect_lines(dq[head], dq[head + 1]), h)) {
            ++head;
        }
        if (tail > head) {
            i128 cr = detail::normal_cross(dq[tail - 1], h);
            if (cr <= 0) {
                if (cr == 0 && detail::hp_opposite_contradict(dq[tail - 1], h)) {
                    return {};
                }
                if (cr < 0) return {};
            }
        }
        dq[tail++] = h;
    }

    // Clean wrap-around
    bool changed = true;
    while (changed && tail - head >= 3) {
        changed = false;
        while (tail - head >= 3 &&
               detail::normal_cross(dq[tail - 2], dq[tail - 1]) > 0 &&
               detail::rat_violates(detail::intersect_lines(dq[tail - 2], dq[tail - 1]), dq[head])) {
            --tail;
            changed = true;
        }
        while (tail - head >= 3 &&
               detail::normal_cross(dq[head], dq[head + 1]) > 0 &&
               detail::rat_violates(detail::intersect_lines(dq[head], dq[head + 1]), dq[tail - 1])) {
            ++head;
            changed = true;
        }
    }

    int m = tail - head;
    if (m < 3) return {};

    // Check every adjacent pair has strictly positive cross product (bounded CCW cycle)
    std::vector<RatPt> verts;
    verts.reserve(m);
    for (int i = 0; i < m; ++i) {
        const auto& h1 = dq[head + i];
        const auto& h2 = dq[head + ((i + 1) % m)];
        i128 cr = detail::normal_cross(h1, h2);
        if (cr <= 0) return {};
        RatPt rp = detail::intersect_lines(h1, h2);
        verts.push_back(rp);
    }

    // Verify all vertices against all active half-planes to catch zero-area/contradictory polygons cleanly
    for (const auto& rp : verts) {
        for (int i = 0; i < m; ++i) {
            if (detail::rat_violates(rp, dq[head + i])) return {};
        }
    }
    return verts;
}

// Self-certifying INNER integer convex polygon contained inside { p : forall h in hps, h.eval(p) <= 0 }.
// Every vertex of the returned polygon is EXPLICITLY verified against EVERY half-plane in hps!
inline Poly halfplanes_to_inner_int_poly(const std::vector<HalfPlane>& hps,
                                         i64 lo_x = -MAX_COORD, i64 hi_x = MAX_COORD,
                                         i64 lo_y = -MAX_COORD, i64 hi_y = MAX_COORD) {
    if (hps.empty()) return Poly{};

    // Add bounding box half-planes so intersection is guaranteed bounded
    std::vector<HalfPlane> bounded = hps;
    bounded.push_back({1, 0, hi_x});
    bounded.push_back({-1, 0, -lo_x});
    bounded.push_back({0, 1, hi_y});
    bounded.push_back({0, -1, -lo_y});

    auto verify_pt = [&](const Pt& p) -> bool {
        if (p.x < lo_x || p.x > hi_x || p.y < lo_y || p.y > hi_y) return false;
        for (const auto& h : hps) {
            if (h.eval(p) > 0) return false;
        }
        return true;
    };

    std::vector<Pt> certified;

    auto collect_from_verts = [&](const std::vector<RatPt>& verts) {
        if (verts.empty()) return;
        // Also compute an approximate integer centroid of the rational vertices
        i128 sum_x = 0, sum_y = 0;
        for (const auto& rp : verts) {
            i64 fx = floor_div_pos(rp.num_x, rp.den);
            i64 fy = floor_div_pos(rp.num_y, rp.den);
            sum_x += fx;
            sum_y += fy;
            for (i64 dx = 0; dx <= 1; ++dx) {
                for (i64 dy = 0; dy <= 1; ++dy) {
                    Pt cand{fx + dx, fy + dy};
                    if (verify_pt(cand)) certified.push_back(cand);
                }
            }
        }
        Pt cen{static_cast<i64>(sum_x / static_cast<i128>(verts.size())),
               static_cast<i64>(sum_y / static_cast<i128>(verts.size()))};
        if (verify_pt(cen)) certified.push_back(cen);
    };

    // Pass 1: original exact rational vertices
    auto v1 = intersect_halfplanes_exact(bounded);
    if (v1.empty()) return Poly{};
    collect_from_verts(v1);

    // Pass 2: slightly shrunk half-planes (by |a| + |b| so every rational vertex's 4 grid corners lie strictly inside!)
    std::vector<HalfPlane> shrunk;
    shrunk.reserve(bounded.size());
    for (const auto& h : bounded) {
        i128 margin = static_cast<i128>(i64_abs(h.a)) + static_cast<i128>(i64_abs(h.b));
        i128 c_new = static_cast<i128>(h.c) - margin;
        if (i128_abs(c_new) <= MAX_HP_RHS) {
            shrunk.push_back({h.a, h.b, static_cast<i64>(c_new)});
        }
    }
    auto v2 = intersect_halfplanes_exact(shrunk);
    collect_from_verts(v2);

    if (certified.empty()) return Poly{};
    return convex_hull(std::move(certified));
}

// Compute exact OUTER integer convex polygon enclosing { p : forall h in hps, h.eval(p) <= 0 } \cap box.
// Uses sequential clip_poly_halfplane_outer starting from the box so degenerate/empty/touching cases
// are 100% sound (never falsely empty!).
inline Poly halfplanes_to_outer_int_poly(const std::vector<HalfPlane>& hps,
                                         i64 lo_x, i64 hi_x, i64 lo_y, i64 hi_y) {
    Poly p = make_box_poly(lo_x, lo_y, hi_x, hi_y);
    for (const auto& h : hps) {
        p = clip_poly_halfplane_outer(p, h);
        if (p.empty()) return p;
    }
    return p;
}

} // namespace s20
