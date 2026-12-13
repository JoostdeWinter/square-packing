#pragma once

#include "pair_solver.hpp"

#include <algorithm>
#include <array>
#include <vector>

namespace s20 {

// ============================================================================
// Exact-Rational Positive-Clearance Chord-Length Filter (SPEC-v2.md Section 1)
//
// Soundness theorem:
//   Suppose 20 closed unit squares T_0, ..., T_19 lie strictly inside (0, S)^2
//   with pairwise positive clearance (T_i \cap T_j = \emptyset for i != j).
//   For any horizontal line y = y_0 (0 < y_0 < S) [or vertical line x = x_0],
//   the intersections T_i \cap {y = y_0} are pairwise disjoint closed intervals
//   strictly inside (0, S), hence:
//
//       sum_{i=0}^{19} len(T_i \cap {y = y_0}) < S.
//
//   For a unit square with centre c and orientation theta in [0, pi/2]
//   (Weierstrass t = tan(theta/2) in [0, 1], cos(theta) = (1-t^2)/(1+t^2),
//   sin(theta) = 2t/(1+t^2)), the exact chord length along y = y_0 at
//   d = |c_y - y_0| >= 0 is:
//     L(d, t) = 1 / max(c, s)                       if d <= |c - s| / 2,
//     L(d, t) = max(0, ((c + s)/2 - d) / (c * s))   if d >  |c - s| / 2.
//
//   Over a closed Weierstrass bin t in [p0/q, p1/q] subseteq [0, 1]:
//     1) c(t) + s(t) is concave in theta in [0, pi/2], so its exact minimum
//        on [t0, t1] is min_cs = min(c(t0)+s(t0), c(t1)+s(t1)).
//     2) c(t) * s(t) = (1/2) sin(2*theta) increases on [0, pi/4] and decreases
//        on [pi/4, pi/2], where t <= sqrt(2)-1 iff p^2 + 2pq - q^2 <= 0.
//        Hence max_prod = max_{t in [t0,t1]} c(t)*s(t) is exact rational.
//     3) M_flat = min_{t in [t0,t1]} 1/max(c(t), s(t)) >= 1 is exact rational.
//     4) For all c in convex polygon D_i(b), |c_y - y_0| <= d_max where
//        d_max = max(|D.box.min_y - y_0|, |D.box.max_y - y_0|).
//     5) Therefore, for every (c, t) in D_i(b) x [t0, t1]:
//          L(|c_y - y_0|, t) >= min(M_flat, max(0, (min_cs/2 - d_max) / max_prod)).
//        All bounds are computed in exact __int128 integer arithmetic with
//        floor division (guaranteed certified lower bounds, zero rounding up).
// ============================================================================

constexpr i64 CHORD_SCALE = 1000000; // 1.0 unit length = 1,000,000

struct ExactRat128 {
    i128 num = 0;
    i128 den = 1; // strictly > 0
};

inline ExactRat128 cs_sum_at(i64 p, i64 q) {
    i128 P = p, Q = q;
    return {Q * Q - P * P + 2 * P * Q, Q * Q + P * P};
}

inline ExactRat128 cs_prod_at(i64 p, i64 q) {
    i128 P = p, Q = q;
    i128 d = Q * Q + P * P;
    return {2 * P * Q * (Q * Q - P * P), d * d};
}

inline bool rat128_lt(const ExactRat128& a, const ExactRat128& b) {
    return a.num * b.den < b.num * a.den;
}

struct BinChordInfo {
    ExactRat128 min_cs;   // exact min_{t in [t0,t1]} (c(t) + s(t))
    ExactRat128 max_prod; // exact max_{t in [t0,t1]} (c(t) * s(t))
    i64 m_flat = CHORD_SCALE; // floor(CHORD_SCALE * min_{t in [t0,t1]} 1/max(c(t),s(t)))
};

inline std::vector<BinChordInfo> precompute_bin_chord_info(const BinSet& bins) {
    std::vector<BinChordInfo> out(bins.B);
    for (int b = 0; b < bins.B; ++b) {
        const auto& bin = bins.bins[b];
        check_abort(bin.q > 0 && bin.p0 >= 0 && bin.p0 < bin.p1 && bin.p1 <= bin.q,
                    "precompute_bin_chord_info: invalid bin range");
        ExactRat128 cs0 = cs_sum_at(bin.p0, bin.q);
        ExactRat128 cs1 = cs_sum_at(bin.p1, bin.q);
        out[b].min_cs = rat128_lt(cs0, cs1) ? cs0 : cs1;

        i128 P0 = bin.p0, P1 = bin.p1, Q = bin.q;
        i128 f0 = P0 * P0 + 2 * P0 * Q - Q * Q;
        i128 f1 = P1 * P1 + 2 * P1 * Q - Q * Q;

        if (f1 <= 0) {
            // Entire bin in [0, pi/4]: c >= s, c decreasing, c*s increasing
            out[b].max_prod = cs_prod_at(bin.p1, bin.q);
            i128 num = (Q * Q + P0 * P0) * CHORD_SCALE;
            i128 den = Q * Q - P0 * P0;
            out[b].m_flat = static_cast<i64>(num / den);
        } else if (f0 >= 0) {
            // Entire bin in [pi/4, pi/2]: s >= c, s increasing, c*s decreasing
            out[b].max_prod = cs_prod_at(bin.p0, bin.q);
            i128 num = (Q * Q + P1 * P1) * CHORD_SCALE;
            i128 den = 2 * P1 * Q;
            out[b].m_flat = static_cast<i64>(num / den);
        } else {
            // Bin straddles pi/4: max(c*s) = 1/2
            out[b].max_prod = {1, 2};
            i128 m0 = ((Q * Q + P0 * P0) * CHORD_SCALE) / (Q * Q - P0 * P0);
            i128 m1 = ((Q * Q + P1 * P1) * CHORD_SCALE) / (2 * P1 * Q);
            out[b].m_flat = static_cast<i64>(std::min(m0, m1));
        }
        check_abort(out[b].m_flat >= CHORD_SCALE, "m_flat must be >= 1.0");
    }
    return out;
}

// Certified lower bound (in CHORD_SCALE units) on the chord length of a tile in bin `b`
// with centre in non-empty convex polygon `D`, along horizontal (is_horiz=true) or
// vertical (is_horiz=false) line at `line_coord` (in SCALE units).
inline i64 exact_min_chord_bin(const Poly& D, const BinChordInfo& info, i64 line_coord, bool is_horiz) {
    check_abort(!D.empty(), "exact_min_chord_bin called on empty poly");
    i64 lo = is_horiz ? D.box.min_y : D.box.min_x;
    i64 hi = is_horiz ? D.box.max_y : D.box.max_x;
    i64 d_max = std::max(i64_abs(lo - line_coord), i64_abs(hi - line_coord));

    // min_cs / 2 - d_max / SCALE = (min_cs.num * SCALE - 2 * d_max * min_cs.den) / (2 * SCALE * min_cs.den)
    i128 num_diff = info.min_cs.num * SCALE - static_cast<i128>(2) * d_max * info.min_cs.den;
    if (num_diff <= 0) return 0;
    i128 den_diff = static_cast<i128>(2) * SCALE * info.min_cs.den;

    if (info.max_prod.num <= 0) return info.m_flat;

    i128 lhs = num_diff * info.max_prod.den;
    i128 rhs = den_diff * info.max_prod.num;
    if (lhs * CHORD_SCALE >= rhs * info.m_flat) return info.m_flat;
    return static_cast<i64>((lhs * CHORD_SCALE) / rhs); // exact floor >= 0
}

// Certified forbidden half-width d_forb >= 0 (in SCALE units) such that for EVERY
// centre c with |coord - line_coord| <= d_forb and EVERY t in [t0, t1],
// L(|coord - line_coord|, t) >= slack / CHORD_SCALE.
// Returns -1 if no such d_forb >= 0 is guaranteed.
inline i64 exact_forb_halfwidth(const BinChordInfo& info, i64 slack) {
    if (slack <= 0 || slack > info.m_flat) return -1;
    i128 A = info.min_cs.num * CHORD_SCALE * info.max_prod.den;
    i128 B = static_cast<i128>(2) * info.min_cs.den * slack * info.max_prod.num;
    if (A < B) return -1;
    i128 num = (A - B) * SCALE;
    i128 den = static_cast<i128>(2) * info.min_cs.den * CHORD_SCALE * info.max_prod.den;
    return static_cast<i64>(num / den); // exact floor >= 0
}

// Exact chord-length threshold in CHORD_SCALE units corresponding to board side `board_s` (in SCALE units).
// For BOARD_S = 500000 and SCALE = 100000, board_chord_limit = 5,000,000.
// Exact: ceil(board_s * CHORD_SCALE / SCALE) so any sum >= board_chord_limit proves sum >= S (contradicting < S).
inline i64 board_chord_limit(i64 board_s = BOARD_S) {
    i128 num = static_cast<i128>(board_s) * CHORD_SCALE + (SCALE - 1);
    return static_cast<i64>(num / SCALE);
}

// Iterative chord-length contradiction check + exact bin/strip pruning + re-propagation.
// Returns false iff provably impossible with positive clearance inside (0, board_s)^2.
inline bool chord_propagate_and_kill(
    const MarksAndSymmetry& ms,
    const BinSet& bins,
    const NearMarkCache& nmc,
    const std::vector<BinChordInfo>& cinfo,
    const std::array<int, NUM_TILES>& sel_r,
    const std::array<int, NUM_TILES>& sel_b,
    const std::array<int, NUM_TILES>& perm,
    std::array<std::vector<Poly>, NUM_TILES>& D,
    std::array<Poly, NUM_TILES>& H,
    bool use_disj,
    i64 board_s = BOARD_S) {

    const int B = bins.B;
    const i64 limit = board_chord_limit(board_s);

    for (int outer = 0; outer < 8; ++outer) {
        bool any_pruned = false;

        for (int dir = 0; dir < 2; ++dir) {
            bool is_horiz = (dir == 0);
            std::vector<i64> lines;
            lines.reserve(160);
            for (i64 c = 25000; c <= board_s - 25000; c += 5000) lines.push_back(c);
            for (int i = 0; i < NUM_TILES; ++i) {
                if (H[i].empty()) continue;
                i64 lo = is_horiz ? H[i].box.min_y : H[i].box.min_x;
                i64 hi = is_horiz ? H[i].box.max_y : H[i].box.max_x;
                i64 mid = (lo + hi) / 2;
                if (mid > 0 && mid < board_s) lines.push_back(mid);
            }

            i64 best_sum = 0;
            i64 best_line = board_s / 2;

            auto scan_line = [&](i64 c) -> int {
                std::array<i64, NUM_TILES> mn{};
                i64 sum = 0;
                for (int i = 0; i < NUM_TILES; ++i) {
                    i64 m = CHORD_SCALE * 10;
                    int live = 0;
                    for (int b = 0; b < B; ++b) {
                        if (D[i][b].empty()) continue;
                        ++live;
                        i64 v = exact_min_chord_bin(D[i][b], cinfo[b], c, is_horiz);
                        if (v < m) { m = v; if (m == 0) break; }
                    }
                    if (live == 0) return -1;
                    mn[i] = m;
                    sum += m;
                }
                if (sum >= limit) return -1;
                if (sum > best_sum) { best_sum = sum; best_line = c; }
                if (sum < limit - 1500000) return 0;

                bool pruned_here = false;
                for (int i = 0; i < NUM_TILES; ++i) {
                    i64 slack = limit - (sum - mn[i]);
                    if (slack > 1500000) continue;
                    int live = 0;
                    for (int b = 0; b < B; ++b) {
                        if (D[i][b].empty()) continue;
                        i64 v = exact_min_chord_bin(D[i][b], cinfo[b], c, is_horiz);
                        if (v >= slack) {
                            D[i][b] = Poly{};
                            pruned_here = true;
                            continue;
                        }
                        i64 d_forb = exact_forb_halfwidth(cinfo[b], slack);
                        if (d_forb >= 0) {
                            i64 lo = is_horiz ? D[i][b].box.min_y : D[i][b].box.min_x;
                            i64 hi = is_horiz ? D[i][b].box.max_y : D[i][b].box.max_x;
                            i64 f_lo = c - d_forb;
                            i64 f_hi = c + d_forb;
                            if (lo >= f_lo && hi <= f_hi) {
                                D[i][b] = Poly{};
                                pruned_here = true;
                                continue;
                            } else if (lo >= f_lo && lo < f_hi && hi > f_hi) {
                                HalfPlane hp = is_horiz ? HalfPlane{0, -1, -f_hi} : HalfPlane{-1, 0, -f_hi};
                                Poly cl = clip_poly_halfplane_outer(D[i][b], hp);
                                if (cl.empty()) { D[i][b] = Poly{}; pruned_here = true; continue; }
                                if (sig_smaller(D[i][b], cl)) { D[i][b] = std::move(cl); pruned_here = true; }
                            } else if (hi <= f_hi && hi > f_lo && lo < f_lo) {
                                HalfPlane hp = is_horiz ? HalfPlane{0, 1, f_lo} : HalfPlane{1, 0, f_lo};
                                Poly cl = clip_poly_halfplane_outer(D[i][b], hp);
                                if (cl.empty()) { D[i][b] = Poly{}; pruned_here = true; continue; }
                                if (sig_smaller(D[i][b], cl)) { D[i][b] = std::move(cl); pruned_here = true; }
                            }
                        }
                        if (!D[i][b].empty()) ++live;
                    }
                    if (live == 0) return -1;
                }
                return pruned_here ? 1 : 0;
            };

            for (i64 c : lines) {
                int r = scan_line(c);
                if (r == -1) return false;
                if (r == 1) any_pruned = true;
            }
            if (best_sum >= limit - 800000) {
                for (i64 c = std::max<i64>(1000, best_line - 5000);
                     c <= std::min<i64>(board_s - 1000, best_line + 5000); c += 500) {
                    int r = scan_line(c);
                    if (r == -1) return false;
                    if (r == 1) any_pruned = true;
                }
            }
        }

        if (!any_pruned) break;
        if (!verify_complete_assignment_at_bins(ms, bins, nmc, sel_r, sel_b, perm, D, H, use_disj, true)) {
            return false;
        }
    }
    return true;
}

// Exhaustive bounded bisection over orientation bins or spatial coordinates (both halves closed!).
// Never rejects on depth/budget exhaustion (returns true = surviving/unresolved).
// Returns false ONLY when EVERY branch is certified infeasible.
inline bool chord_branch_and_kill(
    const MarksAndSymmetry& ms,
    const BinSet& bins,
    const NearMarkCache& nmc,
    const std::vector<BinChordInfo>& cinfo,
    const std::array<int, NUM_TILES>& sel_r,
    const std::array<int, NUM_TILES>& sel_b,
    const std::array<int, NUM_TILES>& perm,
    std::array<std::vector<Poly>, NUM_TILES> D,
    std::array<Poly, NUM_TILES> H,
    int depth,
    int& budget,
    bool use_disj_on_split,
    i64 board_s = BOARD_S) {

    if (!chord_propagate_and_kill(ms, bins, nmc, cinfo, sel_r, sel_b, perm, D, H, false, board_s)) {
        return false;
    }
    if (depth <= 0 || budget <= 0) return true;

    int pick_tile = -1;
    bool split_ori = false;
    bool split_y = false;
    i64 split_coord = 0;
    int best_score = -1;

    // Heuristic: pick the tile near the tightest H/V chord line with largest chord variance or box span
    for (int dir = 0; dir < 2; ++dir) {
        bool is_horiz = (dir == 0);
        i64 best_s = 0, best_c = board_s / 2;
        for (i64 c = 25000; c <= board_s - 25000; c += 10000) {
            i64 s = 0;
            for (int i = 0; i < NUM_TILES; ++i) {
                i64 mn = CHORD_SCALE * 10;
                for (int b = 0; b < bins.B; ++b) {
                    if (D[i][b].empty()) continue;
                    i64 v = exact_min_chord_bin(D[i][b], cinfo[b], c, is_horiz);
                    if (v < mn) { mn = v; if (mn == 0) break; }
                }
                s += mn;
            }
            if (s > best_s) { best_s = s; best_c = c; }
        }
        for (int i = 0; i < NUM_TILES; ++i) {
            i64 mn = CHORD_SCALE * 10, mx = -1;
            int live = 0;
            i64 glo = board_s * 2, ghi = -board_s;
            for (int b = 0; b < bins.B; ++b) {
                if (D[i][b].empty()) continue;
                ++live;
                i64 v = exact_min_chord_bin(D[i][b], cinfo[b], best_c, is_horiz);
                if (v < mn) mn = v;
                if (v > mx) mx = v;
                i64 lo = is_horiz ? D[i][b].box.min_y : D[i][b].box.min_x;
                i64 hi = is_horiz ? D[i][b].box.max_y : D[i][b].box.max_x;
                glo = std::min(glo, lo);
                ghi = std::max(ghi, hi);
            }
            if (mn < CHORD_SCALE && (ghi - glo > 2000 || live >= 2) &&
                i64_abs((glo + ghi) / 2 - best_c) < 75000) {
                int sc = static_cast<int>((mx - mn) / 1000) + static_cast<int>((ghi - glo) / 100);
                if (sc > best_score) {
                    best_score = sc;
                    pick_tile = i;
                    split_ori = (mx - mn > 150000 && live >= 2);
                    split_y = is_horiz;
                    split_coord = (glo + ghi) / 2;
                }
            }
        }
    }

    // Fallback: split tile with largest spatial span (or largest live bin count)
    if (pick_tile == -1) {
        i64 best_sp = 0;
        for (int i = 0; i < NUM_TILES; ++i) {
            Poly u = union_hull_bins(D[i]);
            if (u.empty()) return false;
            i64 sx = u.box.max_x - u.box.min_x;
            i64 sy = u.box.max_y - u.box.min_y;
            if (sx > best_sp) {
                best_sp = sx; pick_tile = i; split_ori = false; split_y = false;
                split_coord = (u.box.min_x + u.box.max_x) / 2;
            }
            if (sy > best_sp) {
                best_sp = sy; pick_tile = i; split_ori = false; split_y = true;
                split_coord = (u.box.min_y + u.box.max_y) / 2;
            }
        }
        if (pick_tile == -1 || best_sp < 2000) return true;
    }

    --budget;
    auto D1 = D; auto H1 = H;
    auto D2 = D; auto H2 = H;

    if (split_ori) {
        std::vector<int> live_bs;
        for (int b = 0; b < bins.B; ++b) if (!D[pick_tile][b].empty()) live_bs.push_back(b);
        if (live_bs.size() < 2) return true;
        size_t half = live_bs.size() / 2;
        for (size_t k = 0; k < live_bs.size(); ++k) {
            if (k < half) D2[pick_tile][live_bs[k]] = Poly{};
            else D1[pick_tile][live_bs[k]] = Poly{};
        }
    } else {
        // Exhaustive closed split: coord <= split_coord AND coord >= split_coord
        HalfPlane hp1 = split_y ? HalfPlane{0, 1, split_coord} : HalfPlane{1, 0, split_coord};
        HalfPlane hp2 = split_y ? HalfPlane{0, -1, -split_coord} : HalfPlane{-1, 0, -split_coord};
        for (int b = 0; b < bins.B; ++b) {
            if (!D1[pick_tile][b].empty()) D1[pick_tile][b] = clip_poly_halfplane_outer(D1[pick_tile][b], hp1);
            if (!D2[pick_tile][b].empty()) D2[pick_tile][b] = clip_poly_halfplane_outer(D2[pick_tile][b], hp2);
        }
    }

    // Both branches must be certified impossible to return false!
    if (verify_complete_assignment_at_bins(ms, bins, nmc, sel_r, sel_b, perm, D1, H1, use_disj_on_split, true)) {
        if (chord_branch_and_kill(ms, bins, nmc, cinfo, sel_r, sel_b, perm,
                                  std::move(D1), std::move(H1), depth - 1, budget, use_disj_on_split, board_s)) {
            return true;
        }
    }
    if (verify_complete_assignment_at_bins(ms, bins, nmc, sel_r, sel_b, perm, D2, H2, use_disj_on_split, true)) {
        if (chord_branch_and_kill(ms, bins, nmc, cinfo, sel_r, sel_b, perm,
                                  std::move(D2), std::move(H2), depth - 1, budget, use_disj_on_split, board_s)) {
            return true;
        }
    }
    return false;
}

struct FollowupStats {
    int kill_stage = 0; // 0=survived, 1=prop64, 2=chord64, 3=disj64+chord, 4=branch64_disj, 5=unused
};

// Uniform certified positive-clearance filter applied identically to any complete assignment.
// Never uses L; returns true iff the assignment survives (not certified infeasible).
inline bool verify_assignment_positive_clearance(
    const MarksAndSymmetry& ms,
    const BinSet& bins64,
    const NearMarkCache& nmc64,
    const std::vector<BinChordInfo>& cinfo64,
    const Assignment& asgn,
    FollowupStats& st,
    int branch_depth = 4,
    int branch_budget = 6) {

    auto sel_r = MarksAndSymmetry::mask_bits(asgn.a);
    auto sel_b = MarksAndSymmetry::mask_bits(asgn.b);
    std::array<int, NUM_TILES> perm{};
    for (int i = 0; i < NUM_TILES; ++i) {
        int found = -1;
        for (int j = 0; j < NUM_TILES; ++j) {
            if (sel_b[j] == asgn.j[i]) { found = j; break; }
        }
        check_abort(found != -1, "verify_assignment_positive_clearance: blue mark not in mask");
        perm[i] = found;
    }

    std::array<std::vector<Poly>, NUM_TILES> D;
    std::array<Poly, NUM_TILES> H;
    for (int i = 0; i < NUM_TILES; ++i) {
        D[i].resize(bins64.B);
        H[i] = merge_hull(make_point_poly(ms.red[sel_r[i]]), make_point_poly(ms.blue[sel_b[perm[i]]]));
        for (int b = 0; b < bins64.B; ++b) D[i][b] = bins64.bins[b].board_box;
    }

    // Pass 1: fast 20-tile propagation at B=64
    if (!verify_complete_assignment_at_bins(ms, bins64, nmc64, sel_r, sel_b, perm, D, H, false, false)) {
        st.kill_stage = 1;
        return false;
    }

    // Pass 2: fast exact chord-length bin/strip propagation (disj=false)
    if (!chord_propagate_and_kill(ms, bins64, nmc64, cinfo64, sel_r, sel_b, perm, D, H, false)) {
        st.kill_stage = 2;
        return false;
    }

    // Pass 3: bin-disjunctive + chord-length propagation
    if (!verify_complete_assignment_at_bins(ms, bins64, nmc64, sel_r, sel_b, perm, D, H, true, true)) {
        st.kill_stage = 3;
        return false;
    }
    if (!chord_propagate_and_kill(ms, bins64, nmc64, cinfo64, sel_r, sel_b, perm, D, H, false)) {
        st.kill_stage = 3;
        return false;
    }

    // Pass 4: bounded exact bisection (disj=true once per split)
    if (branch_depth > 0 && branch_budget > 0) {
        int budget = branch_budget;
        if (!chord_branch_and_kill(ms, bins64, nmc64, cinfo64, sel_r, sel_b, perm,
                                   std::move(D), std::move(H), branch_depth, budget, true)) {
            st.kill_stage = 4;
            return false;
        }
    }

    st.kill_stage = 0;
    return true;
}

} // namespace s20
