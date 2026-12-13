#pragma once

#include "bins.hpp"
#include "marks_sym.hpp"

#include <array>
#include <vector>

namespace s20 {

struct CachedCoreObs {
    AABB box;
    std::vector<HalfPlane> hps;
};

struct SingleColorProfile {
    uint32_t mask = 0;
    bool feasible = true;
    int B = 0;
    std::array<int, NUM_TILES> sel{};
    std::array<std::vector<Poly>, NUM_TILES> D;
    std::array<std::vector<Poly>, NUM_TILES> G;
    std::array<Poly, NUM_TILES> D_all;
    std::array<Poly, NUM_TILES> H;

    int live_bins_count(int i) const {
        int c = 0;
        for (int b = 0; b < B; ++b) if (!D[i][b].empty()) ++c;
        return c;
    }
};

inline Poly union_hull_bins(const std::vector<Poly>& D_bins) {
    std::vector<Pt> pts;
    for (const auto& p : D_bins) {
        for (const auto& pt : p.v) pts.push_back(pt);
    }
    if (pts.empty()) return Poly{};
    return convex_hull(std::move(pts));
}

inline Poly merge_hull(const Poly& A, const Poly& B) {
    if (A.empty()) return B;
    if (B.empty()) return A;
    std::vector<Pt> pts;
    pts.reserve(A.size() + B.size());
    for (const auto& pt : A.v) pts.push_back(pt);
    for (const auto& pt : B.v) pts.push_back(pt);
    return convex_hull(std::move(pts));
}

struct NearMarkCache {
    int B = 0;
    // red_regs[mark][bin] = list of open convex forbidden regions for red mark `mark` against all 21 other red marks
    std::array<std::vector<std::vector<std::vector<HalfPlane>>>, NUM_MARKS> red_regs;
    std::array<std::vector<std::vector<std::vector<HalfPlane>>>, NUM_MARKS> blue_regs;

    NearMarkCache(const MarksAndSymmetry& ms, const BinSet& bins) : B(bins.B) {
        for (int p = 0; p < NUM_MARKS; ++p) {
            red_regs[p].resize(B);
            blue_regs[p].resize(B);
            for (int b = 0; b < B; ++b) {
                for (int r = 0; r < NUM_MARKS; ++r) {
                    if (r == p) continue;
                    bins.append_nearest_mark_regions(ms.red[p], ms.red[r], b, red_regs[p][b]);
                    bins.append_nearest_mark_regions(ms.blue[p], ms.blue[r], b, blue_regs[p][b]);
                }
            }
        }
    }

    bool apply_red(Poly& D, int mark, int b) const {
        if (D.empty()) return false;
        bool changed = false;
        for (const auto& F : red_regs[mark][b]) {
            if (subtract_convex_outer(D, F)) {
                changed = true;
                if (D.empty()) return true;
            }
        }
        return changed;
    }

    bool apply_blue(Poly& D, int mark, int b) const {
        if (D.empty()) return false;
        bool changed = false;
        for (const auto& F : blue_regs[mark][b]) {
            if (subtract_convex_outer(D, F)) {
                changed = true;
                if (D.empty()) return true;
            }
        }
        return changed;
    }
};

inline CachedCoreObs build_core_obs(const BinSet& bins, const Poly& H_j, int b) {
    CachedCoreObs obs;
    if (H_j.empty()) return obs;
    const OriBin& bin = bins.bins[b];
    if (H_j.size() == 1) {
        Pt p = H_j.v[0];
        obs.box = {p.x + bin.K_int.box.min_x, p.x + bin.K_int.box.max_x,
                   p.y + bin.K_int.box.min_y, p.y + bin.K_int.box.max_y};
        obs.hps.reserve(bin.K_hps.size());
        for (const auto& h : bin.K_hps) {
            i128 rhs = static_cast<i128>(h.c) + static_cast<i128>(h.a) * p.x + static_cast<i128>(h.b) * p.y;
            obs.hps.push_back({h.a, h.b, static_cast<i64>(rhs)});
        }
    } else {
        Poly M = simplify_inner_poly(minkowski_sum(H_j, bin.K_int), 16);
        obs.box = M.box;
        obs.hps = poly_to_halfplanes(M);
    }
    return obs;
}

inline CachedCoreObs build_disk_obs(const BinSet& bins, const Poly& D_j_all, int b) {
    CachedCoreObs obs;
    if (D_j_all.empty()) return obs;
    const OriBin& bin = bins.bins[b];
    if (D_j_all.box.max_x - D_j_all.box.min_x >= 3 * TILE_L ||
        D_j_all.box.max_y - D_j_all.box.min_y >= 3 * TILE_L) {
        return obs;
    }
    AABB fbox{D_j_all.box.max_x + bin.P_disk.box.min_x, D_j_all.box.min_x + bin.P_disk.box.max_x,
              D_j_all.box.max_y + bin.P_disk.box.min_y, D_j_all.box.min_y + bin.P_disk.box.max_y};
    if (fbox.empty()) return obs;
    obs.box = fbox;
    obs.hps = BinSet::build_minkowski_diff_forbidden(D_j_all, bin.P_disk_hps);
    return obs;
}

inline bool subtract_cached_obs(Poly& D_i, const CachedCoreObs& obs, bool tight = false) {
    if (D_i.empty() || obs.hps.empty()) return false;
    if (!D_i.box.overlaps(obs.box)) return false;
    return subtract_convex_outer(D_i, obs.hps, tight);
}

// Update unconditional H from all live bins of D_bins (fast: only 1 half-plane intersection!).
// Returns true if H grew.
inline bool update_unconditional_core(const BinSet& bins,
                                      const std::vector<Poly>& D_bins,
                                      Poly& H) {
    const int B = bins.B;
    std::vector<HalfPlane> all_hps;
    all_hps.reserve(static_cast<size_t>(B) * 12);

    int live = 0;
    for (int b = 0; b < B; ++b) {
        if (D_bins[b].empty()) continue;
        ++live;
        bins.append_core_halfplanes(D_bins[b], b, all_hps);
    }
    if (live == 0) return false;

    Poly c_int = halfplanes_to_inner_int_poly(all_hps, 0, BOARD_S, 0, BOARD_S);
    if (c_int.empty()) return false;
    c_int = simplify_inner_poly(std::move(c_int), 10);

    Poly H_new = merge_hull(H, c_int);
    if (H_new.size() > 14) H_new = simplify_inner_poly(std::move(H_new), 12);
    if (H_new != H) {
        H = std::move(H_new);
        return true;
    }
    return false;
}

// Compute per-bin guaranteed cores G_bins[b] = conv(H \cup G_raw[b]) lazily when needed.
inline void compute_per_bin_cores(const BinSet& bins,
                                  const std::vector<Poly>& D_bins,
                                  const Poly& H,
                                  std::vector<Poly>& G_bins) {
    const int B = bins.B;
    G_bins.resize(B);
    std::vector<HalfPlane> b_hps;
    b_hps.reserve(12);
    for (int b = 0; b < B; ++b) {
        if (D_bins[b].empty()) {
            G_bins[b] = Poly{};
            continue;
        }
        b_hps.clear();
        bins.append_core_halfplanes(D_bins[b], b, b_hps);
        Poly g_int = halfplanes_to_inner_int_poly(b_hps, 0, BOARD_S, 0, BOARD_S);
        if (g_int.size() > 10) g_int = simplify_inner_poly(std::move(g_int), 10);
        G_bins[b] = merge_hull(H, g_int);
        if (G_bins[b].size() > 12) G_bins[b] = simplify_inner_poly(std::move(G_bins[b]), 12);
    }
}

inline SingleColorProfile solve_single_color_mask(uint32_t mask,
                                                  const MarksAndSymmetry& ms,
                                                  const BinSet& bins,
                                                  const NearMarkCache& nmc,
                                                  bool use_bin_disjunctive = false) {
    SingleColorProfile prof;
    prof.mask = mask;
    prof.B = bins.B;
    prof.sel = MarksAndSymmetry::mask_bits(mask);

    const int B = bins.B;

    // Cache H[j] + K(b) and D_all[j] + K(b) + K_disk half-planes
    std::array<std::vector<CachedCoreObs>, NUM_TILES> core_obs, disk_obs;
    for (int j = 0; j < NUM_TILES; ++j) {
        prof.H[j] = make_point_poly(ms.red[prof.sel[j]]);
        core_obs[j].resize(B);
        disk_obs[j].resize(B);
        for (int b = 0; b < B; ++b) {
            core_obs[j][b] = build_core_obs(bins, prof.H[j], b);
        }
    }

    // Initialize D[i][b]
    for (int i = 0; i < NUM_TILES; ++i) {
        int mi = prof.sel[i];
        Pt pi = ms.red[mi];
        prof.D[i].resize(B);
        int live = 0;
        for (int b = 0; b < B; ++b) {
            Poly D = bins.bins[b].board_box;
            bins.enforce_point_in_tile(D, pi, b);
            if (!D.empty()) nmc.apply_red(D, mi, b);
            if (!D.empty()) {
                for (int j = 0; j < NUM_TILES; ++j) {
                    if (j == i) continue;
                    subtract_cached_obs(D, core_obs[j][b]);
                    if (D.empty()) break;
                }
            }
            if (!D.empty()) nmc.apply_red(D, mi, b);
            prof.D[i][b] = std::move(D);
            if (!prof.D[i][b].empty()) ++live;
        }
        if (live == 0) {
            prof.feasible = false;
            return prof;
        }
        prof.D_all[i] = union_hull_bins(prof.D[i]);
        for (int b = 0; b < B; ++b) disk_obs[i][b] = build_disk_obs(bins, prof.D_all[i], b);
    }

    // Cross-tile fixed-point propagation (Section 5.2)
    constexpr int MAX_ROUNDS = 12;
    std::array<bool, NUM_TILES> D_dirty;
    std::array<bool, NUM_TILES> H_dirty;
    D_dirty.fill(true);
    H_dirty.fill(true);
    bool did_disjunctive = false;

    for (int round = 0; round < MAX_ROUNDS; ++round) {
        bool any_change = false;
        std::array<bool, NUM_TILES> next_H_dirty;
        next_H_dirty.fill(false);

        // 1. Update cores H[i] only for tiles whose D changed
        for (int i = 0; i < NUM_TILES; ++i) {
            if (!D_dirty[i]) continue;
            bool h_grew = update_unconditional_core(bins, prof.D[i], prof.H[i]);
            if (h_grew) {
                any_change = true;
                next_H_dirty[i] = true;
                for (int b = 0; b < B; ++b) {
                    core_obs[i][b] = build_core_obs(bins, prof.H[i], b);
                }
                for (int j = 0; j < NUM_TILES; ++j) {
                    if (j == i) continue;
                    if (polys_intersect(prof.H[i], prof.H[j])) {
                        prof.feasible = false;
                        return prof;
                    }
                }
                int live = 0;
                for (int b = 0; b < B; ++b) {
                    if (prof.D[i][b].empty()) continue;
                    if (!bins.poly_fits_bin(prof.H[i], b)) {
                        prof.D[i][b] = Poly{};
                        continue;
                    }
                    for (const auto& pt : prof.H[i].v) {
                        bins.enforce_point_in_tile(prof.D[i][b], pt, b);
                        if (prof.D[i][b].empty()) break;
                    }
                    if (!prof.D[i][b].empty()) ++live;
                }
                if (live == 0) {
                    prof.feasible = false;
                    return prof;
                }
                prof.D_all[i] = union_hull_bins(prof.D[i]);
                for (int b = 0; b < B; ++b) disk_obs[i][b] = build_disk_obs(bins, prof.D_all[i], b);
            }
        }

        // 2. Prune D[i][b] using cached H[j]+K(b) and cached D_all[j]+K(b)+K_disk
        std::array<bool, NUM_TILES> next_D_dirty;
        next_D_dirty.fill(false);

        for (int i = 0; i < NUM_TILES; ++i) {
            bool tile_changed = false;
            int mi = prof.sel[i];
            int live = 0;
            for (int b = 0; b < B; ++b) {
                Poly& D = prof.D[i][b];
                if (D.empty()) continue;

                bool bin_changed = false;
                for (int j = 0; j < NUM_TILES; ++j) {
                    if (j == i) continue;
                    if (round > 0 && !D_dirty[i] && !D_dirty[j] && !H_dirty[j] && !next_H_dirty[j]) continue;
                    if (subtract_cached_obs(D, core_obs[j][b])) bin_changed = true;
                    if (D.empty()) break;
                    if (subtract_cached_obs(D, disk_obs[j][b])) bin_changed = true;
                    if (D.empty()) break;
                }
                if (bin_changed && !D.empty()) {
                    nmc.apply_red(D, mi, b);
                }
                if (bin_changed) tile_changed = true;
                if (!D.empty()) ++live;
            }
            if (live == 0) {
                prof.feasible = false;
                return prof;
            }
            if (tile_changed) {
                any_change = true;
                next_D_dirty[i] = true;
                prof.D_all[i] = union_hull_bins(prof.D[i]);
                for (int b = 0; b < B; ++b) disk_obs[i][b] = build_disk_obs(bins, prof.D_all[i], b);
            }
        }

        D_dirty = next_D_dirty;
        H_dirty = next_H_dirty;

        if (!any_change) {
            if (use_bin_disjunctive && !did_disjunctive) {
                did_disjunctive = true;
                for (int j = 0; j < NUM_TILES; ++j) {
                    compute_per_bin_cores(bins, prof.D[j], prof.H[j], prof.G[j]);
                }
                for (int i = 0; i < NUM_TILES; ++i) {
                    bool tile_changed = false;
                    int mi = prof.sel[i];
                    int live = 0;
                    for (int b = 0; b < B; ++b) {
                        Poly& D = prof.D[i][b];
                        if (D.empty()) continue;
                        bool bin_changed = false;
                        for (int j = 0; j < NUM_TILES; ++j) {
                            if (j == i) continue;
                            AABB near_box{prof.D_all[j].box.min_x - 2 * TILE_L,
                                          prof.D_all[j].box.max_x + 2 * TILE_L,
                                          prof.D_all[j].box.min_y - 2 * TILE_L,
                                          prof.D_all[j].box.max_y + 2 * TILE_L};
                            if (!D.box.overlaps(near_box)) continue;
                            if (bins.subtract_bin_disjunctive(D, b, prof.D[j], prof.G[j])) {
                                bin_changed = true;
                                if (D.empty()) break;
                            }
                        }
                        if (bin_changed && !D.empty()) {
                            nmc.apply_red(D, mi, b);
                        }
                        if (bin_changed) tile_changed = true;
                        if (!D.empty()) ++live;
                    }
                    if (live == 0) {
                        prof.feasible = false;
                        return prof;
                    }
                    if (tile_changed) {
                        any_change = true;
                        D_dirty[i] = true;
                        did_disjunctive = false;
                        prof.D_all[i] = union_hull_bins(prof.D[i]);
                    }
                }
                if (!any_change) break;
            } else {
                break;
            }
        }
    }

    for (int i = 0; i < NUM_TILES; ++i) {
        update_unconditional_core(bins, prof.D[i], prof.H[i]);
        prof.D_all[i] = union_hull_bins(prof.D[i]);
    }
    return prof;
}

inline SingleColorProfile rotate90_profile(const SingleColorProfile& red_prof) {
    SingleColorProfile blue_prof;
    blue_prof.mask = red_prof.mask;
    blue_prof.feasible = red_prof.feasible;
    blue_prof.B = red_prof.B;
    blue_prof.sel = red_prof.sel;
    if (!red_prof.feasible) return blue_prof;

    for (int i = 0; i < NUM_TILES; ++i) {
        blue_prof.D_all[i] = rotate90_board(red_prof.D_all[i]);
        blue_prof.H[i] = rotate90_board(red_prof.H[i]);
        blue_prof.D[i].resize(red_prof.B);
        for (int b = 0; b < red_prof.B; ++b) {
            blue_prof.D[i][b] = rotate90_board(red_prof.D[i][b]);
        }
        if (!red_prof.G[i].empty()) {
            blue_prof.G[i].resize(red_prof.B);
            for (int b = 0; b < red_prof.B; ++b) {
                blue_prof.G[i][b] = rotate90_board(red_prof.G[i][b]);
            }
        }
    }
    return blue_prof;
}

} // namespace s20
