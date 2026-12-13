#pragma once

#include "geom.hpp"

#include <array>
#include <cmath>
#include <numeric>
#include <vector>

namespace s20 {

struct RatVec {
    i64 x = 0;
    i64 y = 0;
    i64 d = 1; // denominator > 0; actual vector is (x/d, y/d)

    RatVec rot90() const { return {-y, x, d}; }
    RatVec neg() const { return {-x, -y, d}; }
};

inline RatVec make_rat_vec(i64 x, i64 y, i64 d) {
    check_abort(d > 0, "RatVec denom must be > 0");
    i64 g = std::gcd(std::gcd(i64_abs(x), i64_abs(y)), d);
    if (g > 1) { x /= g; y /= g; d /= g; }
    check_abort(i64_abs(x) <= 200000 && i64_abs(y) <= 200000 && d <= 200000, "RatVec bound");
    return {x, y, d};
}

// Rational vector u(t) = ((q^2 - p^2)/(q^2 + p^2), 2pq/(q^2 + p^2)) for t = p / q
inline RatVec u_from_t(i64 p, i64 q) {
    check_abort(q > 0 && p >= 0 && p <= q, "u_from_t range");
    return make_rat_vec(q * q - p * p, 2 * p * q, q * q + p * p);
}

// Tangent intersection u_tan(t0, t1) for t0 = p0/q, t1 = p1/q:
// ((q^2 - p0*p1)/(q^2 + p0*p1), q*(p0 + p1)/(q^2 + p0*p1))
inline RatVec u_tan_from_t(i64 p0, i64 p1, i64 q) {
    check_abort(q > 0 && p0 >= 0 && p0 < p1 && p1 <= q, "u_tan_from_t range");
    return make_rat_vec(q * q - p0 * p1, q * (p0 + p1), q * q + p0 * p1);
}

struct OriBin {
    int idx = 0;
    i64 p0 = 0, p1 = 1, q = 1; // t in [p0/q, p1/q]

    RatVec u0, u1, utan;
    RatVec v0, v1, vtan;

    Poly board_box;                   // Outer enclosure of valid centres inside [0, BOARD_S]^2
    Poly K_int;                       // 90-deg symmetric certified INNER polygon \subseteq \bigcap_{t in I} Q(t)
    std::vector<HalfPlane> K_hps;     // Outward half-planes of K_int (a*x + b*y <= c)
    Poly U_int;                       // 90-deg symmetric certified OUTER polygon \supseteq \bigcup_{t in I} Q(t)

    // Precomputed P_{alpha, *} = K_int(alpha) + K_disk
    Poly P_disk;
    std::vector<HalfPlane> P_disk_hps;
};

struct BinSet {
    int B = 0;
    Poly K_disk;                      // 90-deg symmetric certified INNER polygon \subseteq B(0, TILE_H)
    std::vector<OriBin> bins;
    // Precomputed P[a][b] = K_int(a) + K_int(b) half-planes
    std::vector<std::vector<std::vector<HalfPlane>>> P_pair_hps;

    explicit BinSet(int num_bins) : B(num_bins) {
        check_abort(B >= 1 && B <= 256, "BinSet B out of range");
        init_K_disk();
        bins.resize(B);
        for (int b = 0; b < B; ++b) {
            init_bin(b);
        }
        init_pair_minkowski();
    }

    static Pt rot90_origin(Pt p) { return {-p.y, p.x}; }

    static Poly symmetrize_90(const Poly& p) {
        std::vector<Pt> pts;
        pts.reserve(p.size() * 4);
        for (const auto& pt : p.v) {
            Pt r0 = pt;
            Pt r1 = rot90_origin(r0);
            Pt r2 = rot90_origin(r1);
            Pt r3 = rot90_origin(r2);
            pts.push_back(r0);
            pts.push_back(r1);
            pts.push_back(r2);
            pts.push_back(r3);
        }
        return convex_hull(std::move(pts));
    }

    void init_K_disk() {
        // Construct a certified 90-deg symmetric 12-gon inside the circle x^2 + y^2 <= TILE_H^2.
        // Floating point suggests integer coordinates; exact __int128 arithmetic certifies every vertex!
        std::vector<Pt> pts;
        const int K = 3; // 3 steps per quadrant -> 12-gon
        constexpr double PI = 3.14159265358979323846;
        for (int k = 0; k < K; ++k) {
            double ang = (PI / 2.0) * static_cast<double>(k) / static_cast<double>(K);
            i64 x = static_cast<i64>(std::floor(static_cast<double>(TILE_H) * std::cos(ang)));
            i64 y = static_cast<i64>(std::floor(static_cast<double>(TILE_H) * std::sin(ang)));
            while (static_cast<i128>(x) * x + static_cast<i128>(y) * y >
                   static_cast<i128>(TILE_H) * TILE_H) {
                if (x >= y && x > 0) --x;
                else if (y > 0) --y;
            }
            Pt r0{x, y};
            for (int r = 0; r < 4; ++r) {
                check_abort(static_cast<i128>(r0.x) * r0.x + static_cast<i128>(r0.y) * r0.y <=
                            static_cast<i128>(TILE_H) * TILE_H,
                            "K_disk vertex outside inscribed circle");
                pts.push_back(r0);
                r0 = rot90_origin(r0);
            }
        }
        K_disk = convex_hull(std::move(pts));
        check_abort(K_disk.size() == 12, "K_disk expected 12 vertices");
        for (const auto& pt : K_disk.v) {
            check_abort(static_cast<i128>(pt.x) * pt.x + static_cast<i128>(pt.y) * pt.y <=
                        static_cast<i128>(TILE_H) * TILE_H,
                        "K_disk certification failed");
        }
    }

    void init_bin(int b) {
        OriBin& bin = bins[b];
        bin.idx = b;
        bin.p0 = b;
        bin.p1 = b + 1;
        bin.q = B;

        bin.u0 = u_from_t(bin.p0, bin.q);
        bin.u1 = u_from_t(bin.p1, bin.q);
        bin.utan = u_tan_from_t(bin.p0, bin.p1, bin.q);
        bin.v0 = bin.u0.rot90();
        bin.v1 = bin.u1.rot90();
        bin.vtan = bin.utan.rot90();

        // Self-verify exact tangent identities: u0 . utan == 1 and u1 . utan == 1
        check_abort(static_cast<i128>(bin.u0.x) * bin.utan.x + static_cast<i128>(bin.u0.y) * bin.utan.y ==
                    static_cast<i128>(bin.u0.d) * bin.utan.d, "u0 . utan != 1");
        check_abort(static_cast<i128>(bin.u1.x) * bin.utan.x + static_cast<i128>(bin.u1.y) * bin.utan.y ==
                    static_cast<i128>(bin.u1.d) * bin.utan.d, "u1 . utan != 1");
        // Verify u0, u1 lie in first quadrant and CCW order (u0 x u1 > 0)
        check_abort(static_cast<i128>(bin.u0.x) * bin.u1.y - static_cast<i128>(bin.u0.y) * bin.u1.x > 0,
                    "u0 x u1 not positive");

        // 1. Exact outer board containment box:
        // cos(theta) + sin(theta) is concave on [0, pi/2], so min is attained at endpoint t0 or t1.
        i64 m0 = floor_div_pos(static_cast<i128>(TILE_H) * (bin.u0.x + bin.u0.y), bin.u0.d);
        i64 m1 = floor_div_pos(static_cast<i128>(TILE_H) * (bin.u1.x + bin.u1.y), bin.u1.d);
        i64 m_min = std::min(m0, m1);
        check_abort(m_min >= TILE_H, "board margin < TILE_H");
        bin.board_box = make_box_poly(m_min, m_min, BOARD_S - m_min, BOARD_S - m_min);

        // 2. Certified 90-deg symmetric INNER core K_int \subseteq K_12(b) \subseteq \bigcap_{t in I} Q(t)
        std::vector<HalfPlane> k12_hps;
        const RatVec k_dirs[6] = {bin.u0, bin.u1, bin.utan, bin.v0, bin.v1, bin.vtan};
        for (const auto& w : k_dirs) {
            i128 rhs = static_cast<i128>(TILE_H) * w.d;
            k12_hps.push_back(make_hp_exact_div(w.x, w.y, rhs, false));
            k12_hps.push_back(make_hp_exact_div(-w.x, -w.y, rhs, false));
        }
        Poly raw_k = halfplanes_to_inner_int_poly(k12_hps, -2 * TILE_H, 2 * TILE_H, -2 * TILE_H, 2 * TILE_H);
        // Keep K_int compact (<= 12 vertices) while preserving 90-deg symmetry:
        // Pick up to 3 vertices in the first quadrant (x > 0 && y >= 0), then 4-fold symmetrize!
        Poly sym_k = symmetrize_90(raw_k);
        if (sym_k.size() > 12) {
            std::vector<Pt> q1;
            for (const auto& pt : sym_k.v) {
                if (pt.x > 0 && pt.y >= 0) q1.push_back(pt);
            }
            // Greedily drop q1 points with smallest triangle area on sym_k until q1.size() <= 3
            while (q1.size() > 3) {
                size_t best_idx = 0;
                i128 best_a = -1;
                for (size_t i = 0; i < q1.size(); ++i) {
                    Pt prev = (i > 0) ? q1[i - 1] : Pt{q1.back().y, -q1.back().x};
                    Pt next = (i + 1 < q1.size()) ? q1[i + 1] : Pt{-q1.front().y, q1.front().x};
                    i128 a = cross(prev, q1[i], next);
                    if (best_a < 0 || a < best_a) { best_a = a; best_idx = i; }
                }
                q1.erase(q1.begin() + static_cast<std::ptrdiff_t>(best_idx));
            }
            Poly q1_poly;
            q1_poly.v = std::move(q1);
            sym_k = symmetrize_90(q1_poly);
        }
        bin.K_int = std::move(sym_k);
        check_abort(bin.K_int.size() >= 4 && bin.K_int.size() <= 12, "K_int vertex count");
        // Explicitly certify every vertex of K_int satisfies all 12 exact inequalities of K_12(b)
        for (const auto& pt : bin.K_int.v) {
            for (const auto& w : k_dirs) {
                i128 val = static_cast<i128>(w.x) * pt.x + static_cast<i128>(w.y) * pt.y;
                i128 lim = static_cast<i128>(TILE_H) * w.d;
                check_abort(i128_abs(val) <= lim, "K_int vertex certification failed");
            }
        }
        bin.K_hps = poly_to_halfplanes(bin.K_int);

        // 3. Certified 90-deg symmetric OUTER enclosure U_int \supseteq \bigcup_{t in I} Q(t)
        // Use 8 symmetric directions (+/-utan, +/-vtan, +/-(utan+vtan), +/-(utan-vtan)) -> compact 8-gon!
        std::vector<Pt> u_normals = {
            {bin.utan.x, bin.utan.y},
            {bin.vtan.x, bin.vtan.y},
            {bin.utan.x + bin.vtan.x, bin.utan.y + bin.vtan.y},
            {bin.utan.x - bin.vtan.x, bin.utan.y - bin.vtan.y}
        };
        std::vector<HalfPlane> u_hps;
        const RatVec tri[3] = {bin.u0, bin.u1, bin.utan};
        for (const auto& n : u_normals) {
            if (n.x == 0 && n.y == 0) continue;
            i64 max_rhs = 0;
            for (const auto& u : tri) {
                RatVec v = u.rot90();
                i128 d1 = static_cast<i128>(n.x) * (u.x + v.x) + static_cast<i128>(n.y) * (u.y + v.y);
                i128 d2 = static_cast<i128>(n.x) * (u.x - v.x) + static_cast<i128>(n.y) * (u.y - v.y);
                i128 num = static_cast<i128>(TILE_H) * std::max(i128_abs(d1), i128_abs(d2));
                i64 bound = ceil_div_pos(num, u.d);
                if (bound > max_rhs) max_rhs = bound;
            }
            u_hps.push_back(make_hp_exact_div(n.x, n.y, max_rhs, true));
            u_hps.push_back(make_hp_exact_div(-n.x, -n.y, max_rhs, true));
        }
        Poly raw_u = halfplanes_to_outer_int_poly(u_hps, -2 * TILE_H, 2 * TILE_H, -2 * TILE_H, 2 * TILE_H);
        bin.U_int = symmetrize_90(raw_u);
        if (bin.U_int.size() > 12) {
            bin.U_int = simplify_outer_poly(std::move(bin.U_int), 12);
            bin.U_int = symmetrize_90(bin.U_int);
        }
        check_abort(bin.U_int.size() >= 4, "U_int degenerate");

        // Self-check U_int contains all 4 corners of Q(t0), Q(t1), and Q((t0+t1)/2) in exact rational arithmetic
        auto verify_Q_in_U = [&](RatVec u) {
            RatVec v = u.rot90();
            auto u_poly_hps = poly_to_halfplanes(bin.U_int);
            const int signs[4][2] = {{1, 1}, {1, -1}, {-1, 1}, {-1, -1}};
            for (const auto& sg : signs) {
                i128 cx_num = static_cast<i128>(TILE_H) * (sg[0] * u.x + sg[1] * v.x);
                i128 cy_num = static_cast<i128>(TILE_H) * (sg[0] * u.y + sg[1] * v.y);
                for (const auto& hp : u_poly_hps) {
                    i128 lhs = static_cast<i128>(hp.a) * cx_num + static_cast<i128>(hp.b) * cy_num;
                    i128 rhs = static_cast<i128>(hp.c) * u.d;
                    check_abort(lhs <= rhs, "U_int failed to enclose Q(t) corner");
                }
            }
        };
        verify_Q_in_U(bin.u0);
        verify_Q_in_U(bin.u1);
        verify_Q_in_U(u_from_t(2 * bin.p0 + 1, 2 * bin.q));

        // 4. Precompute P_disk = K_int(b) + K_disk (kept compact as inner <= 16-gon)
        bin.P_disk = simplify_inner_poly(minkowski_sum(bin.K_int, K_disk), 16);
        bin.P_disk_hps = poly_to_halfplanes(bin.P_disk);
    }

    void init_pair_minkowski() {
        P_pair_hps.assign(B, std::vector<std::vector<HalfPlane>>(B));
        for (int a = 0; a < B; ++a) {
            for (int b = a; b < B; ++b) {
                Poly P = simplify_inner_poly(minkowski_sum(bins[a].K_int, bins[b].K_int), 16);
                auto hps = poly_to_halfplanes(P);
                P_pair_hps[a][b] = hps;
                if (a != b) P_pair_hps[b][a] = std::move(hps);
            }
        }
    }

    // Exact point-pair span check: can x and y lie in the SAME unit square at some t in bin b?
    // Necessary condition: ||x - y||^2 <= 2*L^2, and for each signed axis w in {+u, -u, +v, -v},
    // it is NOT the case that (x - y).w0 > L and (x - y).w1 > L.
    bool pair_fits_bin(const Pt& x, const Pt& y, int b) const {
        i128 dx = x.x - y.x;
        i128 dy = x.y - y.y;
        if (dx * dx + dy * dy > static_cast<i128>(2) * TILE_L * TILE_L) return false;

        const OriBin& bin = bins[b];
        i128 du0 = dx * bin.u0.x + dy * bin.u0.y;
        i128 du1 = dx * bin.u1.x + dy * bin.u1.y;
        i128 lim0 = static_cast<i128>(TILE_L) * bin.u0.d;
        i128 lim1 = static_cast<i128>(TILE_L) * bin.u1.d;
        if (du0 > lim0 && du1 > lim1) return false;
        if (du0 < -lim0 && du1 < -lim1) return false;

        i128 dv0 = dx * bin.v0.x + dy * bin.v0.y;
        i128 dv1 = dx * bin.v1.x + dy * bin.v1.y;
        if (dv0 > lim0 && dv1 > lim1) return false;
        if (dv0 < -lim0 && dv1 < -lim1) return false;

        return true;
    }

    // Check if an entire guaranteed polygon H can fit inside a single unit square in bin b.
    bool poly_fits_bin(const Poly& H, int b) const {
        for (size_t i = 0; i < H.size(); ++i) {
            for (size_t j = i + 1; j < H.size(); ++j) {
                if (!pair_fits_bin(H.v[i], H.v[j], b)) return false;
            }
        }
        return true;
    }

    // Enforce that guaranteed point x lies in tile in bin b:
    // 1. Intersect D with x + U_int(b)
    // 2. Subtract the 4 exact Master-Lemma containment wedges:
    //    { c : (c - x).w0 > h and (c - x).w1 > h } for w in {+u, -u, +v, -v}.
    bool enforce_point_in_tile(Poly& D, const Pt& x, int b) const {
        if (D.empty()) return false;
        const OriBin& bin = bins[b];
        bool changed = false;

        Poly u_shifted = translate_poly(bin.U_int, x);
        Poly D_int = intersect_polys_outer(D, u_shifted);
        if (D_int.empty()) {
            D = Poly{};
            return true;
        }
        i128 old_a = poly_area2(D), new_a = poly_area2(D_int);
        i64 old_s = poly_box_span(D), new_s = poly_box_span(D_int);
        if (new_a < old_a || (old_a == 0 && new_s < old_s)) {
            D = std::move(D_int);
            changed = true;
        }

        // Exact 2-halfplane wedges: (-w0).c < -(w0.x + h*d0) and (-w1).c < -(w1.x + h*d1)
        const std::pair<RatVec, RatVec> axes[4] = {
            {bin.u0, bin.u1},
            {bin.u0.neg(), bin.u1.neg()},
            {bin.v0, bin.v1},
            {bin.v0.neg(), bin.v1.neg()}
        };
        std::vector<HalfPlane> wedge(2);
        for (const auto& [w0, w1] : axes) {
            i128 c0 = -(static_cast<i128>(w0.x) * x.x + static_cast<i128>(w0.y) * x.y +
                        static_cast<i128>(TILE_H) * w0.d);
            i128 c1 = -(static_cast<i128>(w1.x) * x.x + static_cast<i128>(w1.y) * x.y +
                        static_cast<i128>(TILE_H) * w1.d);
            // Note: we want an INNER subset of the open forbidden region { (-w).c < c_exact },
            // which is exact without division! Since |w.x|, |w.y| <= 2e5 and |c| <= 2e11, fits bounds directly.
            wedge[0] = make_hp_exact_div(-w0.x, -w0.y, c0, false);
            wedge[1] = make_hp_exact_div(-w1.x, -w1.y, c1, false);
            if (subtract_convex_outer(D, wedge)) {
                changed = true;
                if (D.empty()) return true;
            }
        }
        return changed;
    }

    // Build exact nearest-mark forbidden regions for assigned mark p vs other mark r (same colour) in bin b,
    // appending each convex open forbidden region (as a vector<HalfPlane>) to `out`.
    void append_nearest_mark_regions(const Pt& p, const Pt& r, int b,
                                     std::vector<std::vector<HalfPlane>>& out) const {
        Pt delta = r - p;
        if (static_cast<i128>(delta.x) * delta.x + static_cast<i128>(delta.y) * delta.y >=
            static_cast<i128>(2) * TILE_L * TILE_L) {
            return;
        }
        const OriBin& bin = bins[b];

        i128 du0 = static_cast<i128>(delta.x) * bin.u0.x + static_cast<i128>(delta.y) * bin.u0.y;
        i128 du1 = static_cast<i128>(delta.x) * bin.u1.x + static_cast<i128>(delta.y) * bin.u1.y;
        i128 dv0 = static_cast<i128>(delta.x) * bin.v0.x + static_cast<i128>(delta.y) * bin.v0.y;
        i128 dv1 = static_cast<i128>(delta.x) * bin.v1.x + static_cast<i128>(delta.y) * bin.v1.y;

        auto push_sector = [&](const RatVec& w0, const RatVec& perp0,
                               const RatVec& w1, const RatVec& perp1) {
            std::vector<HalfPlane> F;
            F.reserve(6);
            auto add_end = [&](const RatVec& w, const RatVec& perp) {
                i128 pw = static_cast<i128>(p.x) * w.x + static_cast<i128>(p.y) * w.y;
                i128 rw = static_cast<i128>(r.x) * w.x + static_cast<i128>(r.y) * w.y;
                i128 pp = static_cast<i128>(p.x) * perp.x + static_cast<i128>(p.y) * perp.y;
                i128 rp = static_cast<i128>(r.x) * perp.x + static_cast<i128>(r.y) * perp.y;

                F.push_back(make_hp_exact_div(-2 * w.x, -2 * w.y, -(pw + rw), false));

                i128 mx1 = -(w.x - perp.x);
                i128 my1 = -(w.y - perp.y);
                i128 rhs1 = std::min(-(pw - pp), -(pw - rp));
                F.push_back(make_hp_exact_div(mx1, my1, rhs1, false));

                i128 mx2 = -(w.x + perp.x);
                i128 my2 = -(w.y + perp.y);
                i128 rhs2 = std::min(-(pw + pp), -(pw + rp));
                F.push_back(make_hp_exact_div(mx2, my2, rhs2, false));
            };
            add_end(w0, perp0);
            add_end(w1, perp1);
            out.push_back(std::move(F));
        };

        int su = (du0 > 0 && du1 > 0) ? 1 : ((du0 < 0 && du1 < 0) ? -1 : 0);
        int sv = (dv0 > 0 && dv1 > 0) ? 1 : ((dv0 < 0 && dv1 < 0) ? -1 : 0);

        if (su != 0 && sv != 0) {
            RatVec hu0 = (su > 0) ? bin.u0 : bin.u0.neg();
            RatVec hu1 = (su > 0) ? bin.u1 : bin.u1.neg();
            RatVec hv0 = (sv > 0) ? bin.v0 : bin.v0.neg();
            RatVec hv1 = (sv > 0) ? bin.v1 : bin.v1.neg();
            std::vector<HalfPlane> Fdiag;
            Fdiag.reserve(2);
            auto add_diag = [&](const RatVec& hu, const RatVec& hv) {
                i128 pu = static_cast<i128>(p.x) * hu.x + static_cast<i128>(p.y) * hu.y;
                i128 ru = static_cast<i128>(r.x) * hu.x + static_cast<i128>(r.y) * hu.y;
                i128 pv = static_cast<i128>(p.x) * hv.x + static_cast<i128>(p.y) * hv.y;
                i128 rv = static_cast<i128>(r.x) * hv.x + static_cast<i128>(r.y) * hv.y;
                i128 rhs = std::min(-(ru + pv), -(pu + rv));
                Fdiag.push_back(make_hp_exact_div(-(hu.x + hv.x), -(hu.y + hv.y), rhs, false));
            };
            add_diag(hu0, hv0);
            add_diag(hu1, hv1);
            out.push_back(std::move(Fdiag));
        }

        if (su > 0) {
            push_sector(bin.u0, bin.v0, bin.u1, bin.v1);
        } else if (su < 0) {
            push_sector(bin.u0.neg(), bin.v0, bin.u1.neg(), bin.v1);
        }
        if (sv > 0) {
            push_sector(bin.v0, bin.u0, bin.v1, bin.u1);
        } else if (sv < 0) {
            push_sector(bin.v0.neg(), bin.u0, bin.v1.neg(), bin.u1);
        }
    }

    bool enforce_nearest_mark(Poly& D, const Pt& p, const Pt& r, int b) const {
        if (D.empty()) return false;
        std::vector<std::vector<HalfPlane>> regs;
        append_nearest_mark_regions(p, r, b, regs);
        bool changed = false;
        for (const auto& F : regs) {
            if (subtract_convex_outer(D, F)) {
                changed = true;
                if (D.empty()) return true;
            }
        }
        return changed;
    }

    // Build half-planes of G_j(b) = \bigcap_{v in vert(D_j[b])} (v + K_int(b)):
    // For each half-plane a*x + b*y <= c of K_int(b), shift RHS by min_{v in D_j[b]} (a*v.x + b*v.y).
    void append_core_halfplanes(const Poly& D_b, int b, std::vector<HalfPlane>& out) const {
        if (D_b.empty()) return;
        const auto& khps = bins[b].K_hps;
        for (const auto& h : khps) {
            i128 min_val = static_cast<i128>(h.a) * D_b.v[0].x + static_cast<i128>(h.b) * D_b.v[0].y;
            for (size_t i = 1; i < D_b.v.size(); ++i) {
                i128 val = static_cast<i128>(h.a) * D_b.v[i].x + static_cast<i128>(h.b) * D_b.v[i].y;
                if (val < min_val) min_val = val;
            }
            i128 rhs = static_cast<i128>(h.c) + min_val;
            check_abort(i128_abs(rhs) <= MAX_HP_RHS, "append_core_halfplanes rhs overflow");
            out.push_back({h.a, h.b, static_cast<i64>(rhs)});
        }
    }

    // Build half-planes of direct Minkowski-difference forbidden region:
    // F = \bigcap_{v in vert(D_j)} (v + P_hps)
    // Sound whenever tile j's centre lies in D_j and tile i - tile j cannot lie in P.
    static std::vector<HalfPlane> build_minkowski_diff_forbidden(
        const Poly& D_j, const std::vector<HalfPlane>& P_hps) {
        std::vector<HalfPlane> F;
        F.reserve(P_hps.size());
        for (const auto& h : P_hps) {
            i128 min_val = static_cast<i128>(h.a) * D_j.v[0].x + static_cast<i128>(h.b) * D_j.v[0].y;
            for (size_t i = 1; i < D_j.v.size(); ++i) {
                i128 val = static_cast<i128>(h.a) * D_j.v[i].x + static_cast<i128>(h.b) * D_j.v[i].y;
                if (val < min_val) min_val = val;
            }
            i128 rhs = static_cast<i128>(h.c) + min_val;
            check_abort(i128_abs(rhs) <= MAX_HP_RHS, "minkowski_diff rhs overflow");
            F.push_back({h.a, h.b, static_cast<i64>(rhs)});
        }
        return F;
    }

    // Subtract H_j + K_int(b) from D_i[b].
    bool subtract_core_obstacle(Poly& D_i, const Poly& H_j, int b) const {
        if (D_i.empty() || H_j.empty()) return false;
        const OriBin& bin = bins[b];
        // Quick AABB reject
        AABB obs_box{H_j.box.min_x + bin.K_int.box.min_x, H_j.box.max_x + bin.K_int.box.max_x,
                     H_j.box.min_y + bin.K_int.box.min_y, H_j.box.max_y + bin.K_int.box.max_y};
        if (!D_i.box.overlaps(obs_box)) return false;

        if (H_j.size() == 1) {
            // Fast path: translate K_hps by H_j.v[0]
            Pt p = H_j.v[0];
            std::vector<HalfPlane> F;
            F.reserve(bin.K_hps.size());
            for (const auto& h : bin.K_hps) {
                i128 rhs = static_cast<i128>(h.c) + static_cast<i128>(h.a) * p.x + static_cast<i128>(h.b) * p.y;
                F.push_back({h.a, h.b, static_cast<i64>(rhs)});
            }
            return subtract_convex_outer(D_i, F);
        } else {
            Poly M = minkowski_sum(H_j, bin.K_int);
            auto F = poly_to_halfplanes(M);
            return subtract_convex_outer(D_i, F);
        }
    }

    // Subtract F_{j -> i}^{all}(b) = \bigcap_{v in vert(D_j_all)} (v + K_int(b) + K_disk) from D_i[b].
    bool subtract_centre_obstacle_disk(Poly& D_i, const Poly& D_j_all, int b) const {
        if (D_i.empty() || D_j_all.empty()) return false;
        const OriBin& bin = bins[b];
        // Quick check: if D_j_all width or height >= 2 * TILE_L, intersection is empty
        if (D_j_all.box.max_x - D_j_all.box.min_x >= 3 * TILE_L ||
            D_j_all.box.max_y - D_j_all.box.min_y >= 3 * TILE_L) {
            return false;
        }
        // Conservative AABB of intersection: [max_x - TILE_L, min_x + TILE_L] x [max_y - TILE_L, min_y + TILE_L]
        AABB fbox{D_j_all.box.max_x + bin.P_disk.box.min_x, D_j_all.box.min_x + bin.P_disk.box.max_x,
                  D_j_all.box.max_y + bin.P_disk.box.min_y, D_j_all.box.min_y + bin.P_disk.box.max_y};
        if (fbox.empty() || !D_i.box.overlaps(fbox)) return false;

        auto F = build_minkowski_diff_forbidden(D_j_all, bin.P_disk_hps);
        return subtract_convex_outer(D_i, F);
    }

    // Subtract bin-disjunctive obstacle from tile j (across all live bins of tile j) from D_i[alpha]:
    // Tile j is in SOME live bin beta, so tile i's centre in bin alpha MUST survive at least one beta:
    //   c_i in conv( \bigcup_{beta live} (D_i[alpha] \setminus F(beta, alpha)) )
    // where for each beta, c_i must avoid BOTH:
    //   (1) F_{j->i}(beta, alpha) = \bigcap_{v in vert(D_j[beta])} (v + K_int(alpha) + K_int(beta))
    //   (2) conv(H_j \cup G_j[beta]) + K_int(alpha)  (optional if G_j[beta] provided!)
    bool subtract_bin_disjunctive(Poly& D_i, int alpha,
                                  const std::vector<Poly>& D_j_bins,
                                  const std::vector<Poly>& G_j_bins) const {
        if (D_i.empty()) return false;
        std::vector<Pt> union_pts;
        bool any_survived = false;
        bool all_unchanged = true;
        for (int beta = 0; beta < B; ++beta) {
            if (D_j_bins[beta].empty()) continue;
            Poly sub = D_i;
            // (1) Direct Minkowski-difference F_{j->i}(beta, alpha)
            auto F_diff = build_minkowski_diff_forbidden(D_j_bins[beta], P_pair_hps[alpha][beta]);
            if (subtract_convex_outer(sub, F_diff)) all_unchanged = false;
            // (2) Bin core G_j[beta] + K_int(alpha)
            if (!sub.empty() && !G_j_bins[beta].empty()) {
                if (subtract_core_obstacle(sub, G_j_bins[beta], alpha)) all_unchanged = false;
            }
            if (!sub.empty()) {
                any_survived = true;
                for (const auto& pt : sub.v) union_pts.push_back(pt);
                // If sub == D_i for even one live beta, the union already contains all of D_i!
                if (sub == D_i) return false;
            }
        }
        if (!any_survived) {
            D_i = Poly{};
            return true;
        }
        if (all_unchanged) return false;
        Poly D_new = convex_hull(std::move(union_pts));
        i128 old_a = poly_area2(D_i), new_a = poly_area2(D_new);
        i64 old_s = poly_box_span(D_i), new_s = poly_box_span(D_new);
        if (new_a < old_a || (old_a == 0 && new_s < old_s)) {
            D_i = std::move(D_new);
            return true;
        }
        return false;
    }
};

} // namespace s20
