#pragma once

#include "matching.hpp"
#include "single_color.hpp"

#include <array>
#include <atomic>
#include <cstdint>
#include <vector>

namespace s20 {

struct StageStats {
    uint64_t reps_total = 0;
    uint64_t reps_killed_single_color = 0;
    uint64_t reps_killed_init_matching = 0;
    uint64_t reps_killed_pair_prop = 0;
    uint64_t reps_entering_search = 0;
    uint64_t reps_with_survivors = 0;

    uint64_t bt_nodes = 0;
    uint64_t leaves_reached = 0;
    uint64_t leaves_killed_coarse = 0;
    uint64_t leaves_killed_fine = 0;
    uint64_t survivors_total = 0;

    void add(const StageStats& o) {
        reps_total += o.reps_total;
        reps_killed_single_color += o.reps_killed_single_color;
        reps_killed_init_matching += o.reps_killed_init_matching;
        reps_killed_pair_prop += o.reps_killed_pair_prop;
        reps_entering_search += o.reps_entering_search;
        reps_with_survivors += o.reps_with_survivors;
        bt_nodes += o.bt_nodes;
        leaves_reached += o.leaves_reached;
        leaves_killed_coarse += o.leaves_killed_coarse;
        leaves_killed_fine += o.leaves_killed_fine;
        survivors_total += o.survivors_total;
    }
};

struct EdgeState {
    int ri = -1;
    int bj = -1;
    bool alive = false;
    bool H_dirty = false;
    bool D_dirty = true;
    std::vector<Poly> D;
    Poly D_all;
    Poly H;
    std::vector<CachedCoreObs> core_obs;
    std::vector<CachedCoreObs> disk_obs;
    bool obs_valid = false;
};

inline bool sig_smaller(const Poly& old_p, const Poly& new_p) {
    if (new_p.empty()) return !old_p.empty();
    i128 old_a = poly_area2(old_p);
    i128 new_a = poly_area2(new_p);
    if (old_a > 0) {
        return (old_a <= 50000) ? (new_a < old_a) : (new_a * 200 < old_a * 199);
    }
    return poly_box_span(new_p) < poly_box_span(old_p);
}

// Full 20-tile exact geometric verification of a complete assignment (red sel_r[i] <-> blue sel_b[perm[i]]).
// When already_filtered_init == true (coarse leaf starting from already-filtered EdgeStates),
// skips redundant board_box/U_int/nmc initialization and immediately runs fast cross-tile propagation.
inline bool verify_complete_assignment_at_bins(
    const MarksAndSymmetry& ms,
    const BinSet& bins,
    const NearMarkCache& nmc,
    const std::array<int, NUM_TILES>& sel_r,
    const std::array<int, NUM_TILES>& sel_b,
    const std::array<int, NUM_TILES>& perm,
    std::array<std::vector<Poly>, NUM_TILES>& D,
    std::array<Poly, NUM_TILES>& H,
    bool run_bin_disjunctive,
    bool already_filtered_init) {

    const int B = bins.B;
    (void)ms;

    // Quick pairwise H intersection check
    for (int i = 0; i < NUM_TILES; ++i) {
        for (int j = i + 1; j < NUM_TILES; ++j) {
            if (polys_intersect(H[i], H[j])) return false;
        }
    }

    std::array<Poly, NUM_TILES> D_all;
    std::array<std::vector<Poly>, NUM_TILES> G;
    std::array<std::vector<CachedCoreObs>, NUM_TILES> core_obs, disk_obs;
    std::vector<uint8_t> bin_used(B, 0);

    // First filter bins (when refining to fine_bins, only enforce the 2 assigned marks p_i, q_j
    // plus exact poly_fits_bin(H[i], b), and track which bins are live across ANY tile!)
    for (int i = 0; i < NUM_TILES; ++i) {
        int mr = sel_r[i];
        int mb = sel_b[perm[i]];
        Pt pr = ms.red[mr];
        Pt pb = ms.blue[mb];
        if (!already_filtered_init) {
            int live = 0;
            for (int b = 0; b < B; ++b) {
                if (D[i][b].empty()) continue;
                if (!bins.poly_fits_bin(H[i], b)) {
                    D[i][b] = Poly{};
                    continue;
                }
                D[i][b] = intersect_polys_outer(D[i][b], bins.bins[b].board_box);
                if (!D[i][b].empty()) bins.enforce_point_in_tile(D[i][b], pr, b);
                if (!D[i][b].empty()) bins.enforce_point_in_tile(D[i][b], pb, b);
                if (!D[i][b].empty()) nmc.apply_red(D[i][b], mr, b);
                if (!D[i][b].empty()) nmc.apply_blue(D[i][b], mb, b);
                if (!D[i][b].empty()) { ++live; bin_used[b] = 1; }
            }
            if (live == 0) return false;
        } else {
            for (int b = 0; b < B; ++b) {
                if (!D[i][b].empty()) bin_used[b] = 1;
            }
        }
        D_all[i] = union_hull_bins(D[i]);
    }

    // Lazily build core_obs and disk_obs ONLY for bins that are live for at least one tile!
    for (int i = 0; i < NUM_TILES; ++i) {
        core_obs[i].resize(B);
        disk_obs[i].resize(B);
        for (int b = 0; b < B; ++b) {
            if (!bin_used[b]) continue;
            core_obs[i][b] = build_core_obs(bins, H[i], b);
            disk_obs[i][b] = build_disk_obs(bins, D_all[i], b);
        }
    }

    constexpr int MAX_ROUNDS = 16;
    std::array<bool, NUM_TILES> D_dirty, H_dirty;
    D_dirty.fill(true);
    H_dirty.fill(true);
    bool did_disjunctive = false;

    for (int round = 0; round < MAX_ROUNDS; ++round) {
        bool any_change = false;
        std::array<bool, NUM_TILES> next_H_dirty;
        next_H_dirty.fill(false);

        // 1. Update H[i] (skip round 0 if already_filtered_init since edges already updated H)
        if (round > 0 || !already_filtered_init) {
            for (int i = 0; i < NUM_TILES; ++i) {
                if (!D_dirty[i]) continue;
                if (update_unconditional_core(bins, D[i], H[i])) {
                    any_change = true;
                    next_H_dirty[i] = true;
                    for (int b = 0; b < B; ++b) if (bin_used[b]) core_obs[i][b] = build_core_obs(bins, H[i], b);
                    for (int j = 0; j < NUM_TILES; ++j) {
                        if (j != i && polys_intersect(H[i], H[j])) return false;
                    }
                    int live = 0;
                    for (int b = 0; b < B; ++b) {
                        if (D[i][b].empty()) continue;
                        if (!bins.poly_fits_bin(H[i], b)) {
                            D[i][b] = Poly{};
                            continue;
                        }
                        if (!D[i][b].empty()) ++live;
                    }
                    if (live == 0) return false;
                    D_all[i] = union_hull_bins(D[i]);
                    for (int b = 0; b < B; ++b) if (bin_used[b]) disk_obs[i][b] = build_disk_obs(bins, D_all[i], b);
                }
            }
        }

        // 2. Cross-tile pruning using cached core_obs and cached disk_obs
        std::array<bool, NUM_TILES> next_D_dirty;
        next_D_dirty.fill(false);

        for (int i = 0; i < NUM_TILES; ++i) {
            bool tile_changed = false;
            int mr = sel_r[i];
            int mb = sel_b[perm[i]];
            int live = 0;
            for (int b = 0; b < B; ++b) {
                Poly& Di = D[i][b];
                if (Di.empty()) continue;
                bool bin_changed = false;
                for (int j = 0; j < NUM_TILES; ++j) {
                    if (j == i) continue;
                    if (round > 0 && !D_dirty[i] && !D_dirty[j] && !H_dirty[j] && !next_H_dirty[j]) continue;
                    if (subtract_cached_obs(Di, core_obs[j][b], false)) bin_changed = true;
                    if (Di.empty()) break;
                    if (subtract_cached_obs(Di, disk_obs[j][b], false)) bin_changed = true;
                    if (Di.empty()) break;
                }
                if (bin_changed && !Di.empty()) {
                    nmc.apply_red(Di, mr, b);
                    if (!Di.empty()) nmc.apply_blue(Di, mb, b);
                }
                if (bin_changed) tile_changed = true;
                if (!Di.empty()) ++live;
            }
            if (live == 0) return false;
            if (tile_changed) {
                any_change = true;
                next_D_dirty[i] = true;
                D_all[i] = union_hull_bins(D[i]);
                for (int b = 0; b < B; ++b) if (bin_used[b]) disk_obs[i][b] = build_disk_obs(bins, D_all[i], b);
            }
        }

        D_dirty = next_D_dirty;
        H_dirty = next_H_dirty;

        if (!any_change) {
            if (run_bin_disjunctive && !did_disjunctive) {
                did_disjunctive = true;
                for (int j = 0; j < NUM_TILES; ++j) {
                    compute_per_bin_cores(bins, D[j], H[j], G[j]);
                }
                for (int i = 0; i < NUM_TILES; ++i) {
                    bool tile_changed = false;
                    int mr = sel_r[i];
                    int mb = sel_b[perm[i]];
                    int live = 0;
                    for (int b = 0; b < B; ++b) {
                        Poly& Di = D[i][b];
                        if (Di.empty()) continue;
                        bool bin_changed = false;
                        for (int j = 0; j < NUM_TILES; ++j) {
                            if (j == i) continue;
                            AABB near_box{D_all[j].box.min_x - 2 * TILE_L,
                                          D_all[j].box.max_x + 2 * TILE_L,
                                          D_all[j].box.min_y - 2 * TILE_L,
                                          D_all[j].box.max_y + 2 * TILE_L};
                            if (!Di.box.overlaps(near_box)) continue;
                            if (bins.subtract_bin_disjunctive(Di, b, D[j], G[j])) {
                                bin_changed = true;
                                if (Di.empty()) break;
                            }
                        }
                        if (bin_changed && !Di.empty()) {
                            nmc.apply_red(Di, mr, b);
                            if (!Di.empty()) nmc.apply_blue(Di, mb, b);
                        }
                        if (bin_changed) tile_changed = true;
                        if (!Di.empty()) ++live;
                    }
                    if (live == 0) return false;
                    if (tile_changed) {
                        any_change = true;
                        D_dirty[i] = true;
                        // Do NOT reset did_disjunctive: at most ONE bin-disjunctive pass per leaf!
                        D_all[i] = union_hull_bins(D[i]);
                        for (int b = 0; b < B; ++b) if (bin_used[b]) disk_obs[i][b] = build_disk_obs(bins, D_all[i], b);
                    }
                }
                if (!any_change) break;
            } else {
                break;
            }
        }
    }

    return true;
}

// Solve a single representative mask pair (rep.a, rep.b), appending all surviving assignments to `out`.
inline void solve_representative(
    const OrbitRep& rep,
    const MarksAndSymmetry& ms,
    const BinSet& bins,
    const NearMarkCache& nmc,
    const BinSet* fine_bins,
    const NearMarkCache* fine_nmc,
    const SingleColorProfile& red_prof,
    const SingleColorProfile& blue_prof,
    std::vector<Assignment>& out,
    StageStats& stats) {

    stats.reps_total += 1;
    if (!red_prof.feasible || !blue_prof.feasible) {
        stats.reps_killed_single_color += 1;
        return;
    }

    const int B = bins.B;
    const auto& sel_r = red_prof.sel;
    const auto& sel_b = blue_prof.sel;

    // Copy local mutable node states (keep cached single-colour profiles strictly immutable!)
    std::array<std::vector<Poly>, NUM_TILES> DR = red_prof.D;
    std::array<Poly, NUM_TILES> DR_all = red_prof.D_all;
    std::array<Poly, NUM_TILES> HR = red_prof.H;

    std::array<std::vector<Poly>, NUM_TILES> DB = blue_prof.D;
    std::array<Poly, NUM_TILES> DB_all = blue_prof.D_all;
    std::array<Poly, NUM_TILES> HB = blue_prof.H;

    std::array<std::vector<CachedCoreObs>, NUM_TILES> obsR, obsB, diskR, diskB;
    for (int i = 0; i < NUM_TILES; ++i) {
        obsR[i].resize(B);
        obsB[i].resize(B);
        diskR[i].resize(B);
        diskB[i].resize(B);
        for (int b = 0; b < B; ++b) {
            obsR[i][b] = build_core_obs(bins, HR[i], b);
            obsB[i][b] = build_core_obs(bins, HB[i], b);
            diskR[i][b] = build_disk_obs(bins, DR_all[i], b);
            diskB[i][b] = build_disk_obs(bins, DB_all[i], b);
        }
    }

    // Step 2.0: Build initial bipartite graph & edge states
    std::array<uint32_t, NUM_TILES> adj{};
    adj.fill(0);
    std::array<std::array<int, NUM_TILES>, NUM_TILES> edge_id;
    for (auto& row : edge_id) row.fill(-1);
    std::vector<EdgeState> edges;
    edges.reserve(96);

    for (int i = 0; i < NUM_TILES; ++i) {
        Pt pr = ms.red[sel_r[i]];
        for (int j = 0; j < NUM_TILES; ++j) {
            Pt pb = ms.blue[sel_b[j]];
            Pt diff = pr - pb;
            if (static_cast<i128>(diff.x) * diff.x + static_cast<i128>(diff.y) * diff.y >
                static_cast<i128>(2) * TILE_L * TILE_L) {
                continue;
            }
            if (!DR_all[i].box.overlaps(DB_all[j].box)) continue;

            Poly H0 = merge_hull(HR[i], HB[j]);
            bool h_bad = false;
            for (int k = 0; k < NUM_TILES; ++k) {
                if (k != i && polys_intersect(H0, HR[k])) { h_bad = true; break; }
                if (k != j && polys_intersect(H0, HB[k])) { h_bad = true; break; }
            }
            if (h_bad) continue;

            EdgeState es;
            es.ri = i;
            es.bj = j;
            es.H = std::move(H0);
            es.H_dirty = (es.H.size() > 2); // p_i and q_j are already enforced by DR[i] and DB[j]!
            es.D_dirty = true;
            es.D.resize(B);
            int live = 0;
            for (int b = 0; b < B; ++b) {
                if (DR[i][b].empty() || DB[j][b].empty()) continue;
                if (!bins.poly_fits_bin(es.H, b)) continue;
                Poly D_int = intersect_polys_outer(DR[i][b], DB[j][b]);
                if (!D_int.empty()) {
                    es.D[b] = std::move(D_int);
                    ++live;
                }
            }
            if (live > 0) {
                es.alive = true;
                es.D_all = union_hull_bins(es.D);
                int eid = static_cast<int>(edges.size());
                edges.push_back(std::move(es));
                edge_id[i][j] = eid;
                adj[i] |= (1u << j);
            }
        }
    }

    auto sync_edges_from_adj = [&]() {
        for (auto& e : edges) {
            if (e.alive && !((adj[e.ri] >> e.bj) & 1u)) {
                e.alive = false;
            }
        }
    };

    bool dm_changed = false;
    if (!BipartiteMatcher::dulmage_mendelsohn_prune(NUM_TILES, adj.data(), dm_changed)) {
        stats.reps_killed_init_matching += 1;
        return;
    }
    sync_edges_from_adj();

    std::vector<std::array<uint32_t, NUM_TILES>> compat_adj;

    // Step 2.1: Dirty-tracked Fixed-Point Propagation
    constexpr int MAX_PAIR_ROUNDS = 12;
    std::array<bool, NUM_TILES> R_dirty, B_dirty, HR_dirty, HB_dirty;
    R_dirty.fill(true);
    B_dirty.fill(true);
    HR_dirty.fill(true);
    HB_dirty.fill(true);
    bool did_sac_clean = false;

    for (int round = 0; round < MAX_PAIR_ROUNDS; ++round) {
        bool any_change = false;
        std::array<bool, NUM_TILES> next_R_dirty, next_B_dirty, next_HR_dirty, next_HB_dirty;
        next_R_dirty.fill(false);
        next_B_dirty.fill(false);
        next_HR_dirty.fill(false);
        next_HB_dirty.fill(false);

        // 1. Dulmage-Mendelsohn prune
        dm_changed = false;
        if (!BipartiteMatcher::dulmage_mendelsohn_prune(NUM_TILES, adj.data(), dm_changed)) {
            stats.reps_killed_pair_prop += 1;
            return;
        }
        if (dm_changed) {
            sync_edges_from_adj();
            any_change = true;
            did_sac_clean = false;
            R_dirty.fill(true);
            B_dirty.fill(true);
        }

        // 2. Unconditional non-edge cross-colour pruning (dirty-gated!)
        for (int i = 0; i < NUM_TILES; ++i) {
            bool r_changed = false;
            int mr = sel_r[i];
            int live = 0;
            for (int j = 0; j < NUM_TILES; ++j) {
                if ((adj[i] >> j) & 1u) continue;
                if ((round == 0 || HR_dirty[i] || HB_dirty[j]) && polys_intersect(HR[i], HB[j])) {
                    stats.reps_killed_pair_prop += 1;
                    return;
                }
            }
            for (int b = 0; b < B; ++b) {
                if (DR[i][b].empty()) continue;
                bool bc = false;
                for (int j = 0; j < NUM_TILES; ++j) {
                    if ((adj[i] >> j) & 1u) continue;
                    if (round > 0 && !R_dirty[i] && !B_dirty[j] && !HB_dirty[j]) continue;
                    if (subtract_cached_obs(DR[i][b], obsB[j][b])) bc = true;
                    if (DR[i][b].empty()) break;
                    if (subtract_cached_obs(DR[i][b], diskB[j][b])) bc = true;
                    if (DR[i][b].empty()) break;
                }
                if (bc && !DR[i][b].empty()) nmc.apply_red(DR[i][b], mr, b);
                if (bc) r_changed = true;
                if (!DR[i][b].empty()) ++live;
            }
            if (live == 0) { stats.reps_killed_pair_prop += 1; return; }
            if (r_changed) {
                any_change = true;
                next_R_dirty[i] = true;
                DR_all[i] = union_hull_bins(DR[i]);
                for (int b = 0; b < B; ++b) diskR[i][b] = build_disk_obs(bins, DR_all[i], b);
                if (update_unconditional_core(bins, DR[i], HR[i])) {
                    next_HR_dirty[i] = true;
                    for (int b = 0; b < B; ++b) obsR[i][b] = build_core_obs(bins, HR[i], b);
                }
            }
        }

        for (int j = 0; j < NUM_TILES; ++j) {
            bool b_changed = false;
            int mb = sel_b[j];
            int live = 0;
            for (int b = 0; b < B; ++b) {
                if (DB[j][b].empty()) continue;
                bool bc = false;
                for (int i = 0; i < NUM_TILES; ++i) {
                    if ((adj[i] >> j) & 1u) continue;
                    if (round > 0 && !B_dirty[j] && !R_dirty[i] && !HR_dirty[i] && !next_R_dirty[i] && !next_HR_dirty[i]) continue;
                    if (subtract_cached_obs(DB[j][b], obsR[i][b])) bc = true;
                    if (DB[j][b].empty()) break;
                    if (subtract_cached_obs(DB[j][b], diskR[i][b])) bc = true;
                    if (DB[j][b].empty()) break;
                }
                if (bc && !DB[j][b].empty()) nmc.apply_blue(DB[j][b], mb, b);
                if (bc) b_changed = true;
                if (!DB[j][b].empty()) ++live;
            }
            if (live == 0) { stats.reps_killed_pair_prop += 1; return; }
            if (b_changed) {
                any_change = true;
                next_B_dirty[j] = true;
                DB_all[j] = union_hull_bins(DB[j]);
                for (int b = 0; b < B; ++b) diskB[j][b] = build_disk_obs(bins, DB_all[j], b);
                if (update_unconditional_core(bins, DB[j], HB[j])) {
                    next_HB_dirty[j] = true;
                    for (int b = 0; b < B; ++b) obsB[j][b] = build_core_obs(bins, HB[j], b);
                }
            }
        }

        // Combine dirty flags for edge pass
        std::array<bool, NUM_TILES> cur_R_dirty, cur_B_dirty, cur_HR_dirty, cur_HB_dirty;
        bool any_node_obs_dirty = false;
        for (int k = 0; k < NUM_TILES; ++k) {
            cur_R_dirty[k] = R_dirty[k] || next_R_dirty[k];
            cur_B_dirty[k] = B_dirty[k] || next_B_dirty[k];
            cur_HR_dirty[k] = HR_dirty[k] || next_HR_dirty[k];
            cur_HB_dirty[k] = HB_dirty[k] || next_HB_dirty[k];
            if (cur_R_dirty[k] || cur_B_dirty[k] || cur_HR_dirty[k] || cur_HB_dirty[k]) {
                any_node_obs_dirty = true;
            }
        }

        // 3. Edge refinement (dirty-gated!)
        bool edge_deleted = false;
        for (auto& e : edges) {
            if (!e.alive) continue;
            int i = e.ri, j = e.bj;
            if (round > 0 && !e.D_dirty && !e.H_dirty && !any_node_obs_dirty) continue;

            int mr = sel_r[i];
            int mb = sel_b[j];

            if (round == 0 || cur_HR_dirty[i] || cur_HB_dirty[j]) {
                Poly H_merged = merge_hull(e.H, merge_hull(HR[i], HB[j]));
                if (H_merged.size() > 14) H_merged = simplify_inner_poly(std::move(H_merged), 12);
                if (H_merged != e.H) {
                    e.H = std::move(H_merged);
                    e.H_dirty = true;
                    e.obs_valid = false;
                    any_change = true;
                }
            }

            // Check e.H against all other unconditional cores
            bool bad = false;
            for (int k = 0; k < NUM_TILES; ++k) {
                if (k != i && (e.H_dirty || cur_HR_dirty[k]) && polys_intersect(e.H, HR[k])) { bad = true; break; }
                if (k != j && (e.H_dirty || cur_HB_dirty[k]) && polys_intersect(e.H, HB[k])) { bad = true; break; }
            }
            if (bad) {
                e.alive = false;
                adj[i] &= ~(1u << j);
                edge_deleted = true;
                any_change = true;
                continue;
            }

            bool need_H_enforce = e.H_dirty;
            bool e_was_dirty = e.D_dirty || e.H_dirty;
            e.H_dirty = false;
            e.D_dirty = false;

            int live = 0;
            bool e_D_changed = false;
            for (int b = 0; b < B; ++b) {
                Poly& De = e.D[b];
                if (De.empty()) continue;
                if (DR[i][b].empty() || DB[j][b].empty() || (need_H_enforce && !bins.poly_fits_bin(e.H, b))) {
                    De = Poly{};
                    e_D_changed = true;
                    continue;
                }
                bool bc = false;
                if (round > 0 && (cur_R_dirty[i] || cur_B_dirty[j])) {
                    Poly D1 = cur_R_dirty[i] ? intersect_polys_outer(De, DR[i][b]) : De;
                    if (!D1.empty() && cur_B_dirty[j]) D1 = intersect_polys_outer(D1, DB[j][b]);
                    if (D1.empty()) {
                        De = Poly{};
                        e_D_changed = true;
                        continue;
                    }
                    if (sig_smaller(De, D1)) {
                        De = std::move(D1);
                        bc = true;
                    }
                }
                if (need_H_enforce) {
                    // Only enforce vertices of e.H if e.H has > 2 vertices and check at most 4 extreme vertices
                    // (since p_i and q_j are already enforced, and poly_fits_bin already checked all vertices!)
                    // Wait: enforcing all vertices of e.H ONLY when e.H grew is already rare, keep exact check!
                    for (const auto& pt : e.H.v) {
                        if (bins.enforce_point_in_tile(De, pt, b)) bc = true;
                        if (De.empty()) break;
                    }
                }
                if (!De.empty()) {
                    for (int k = 0; k < NUM_TILES; ++k) {
                        if (k != i && (round == 0 || e_was_dirty || cur_R_dirty[k] || cur_HR_dirty[k])) {
                            if (subtract_cached_obs(De, obsR[k][b])) bc = true;
                            if (De.empty()) break;
                            if (subtract_cached_obs(De, diskR[k][b])) bc = true;
                            if (De.empty()) break;
                        }
                        if (k != j && (round == 0 || e_was_dirty || cur_B_dirty[k] || cur_HB_dirty[k])) {
                            if (subtract_cached_obs(De, obsB[k][b])) bc = true;
                            if (De.empty()) break;
                            if (subtract_cached_obs(De, diskB[k][b])) bc = true;
                            if (De.empty()) break;
                        }
                    }
                }
                if (bc && !De.empty()) {
                    nmc.apply_red(De, mr, b);
                    if (!De.empty()) nmc.apply_blue(De, mb, b);
                }
                if (bc) e_D_changed = true;
                if (!De.empty()) ++live;
            }

            if (live == 0) {
                e.alive = false;
                adj[i] &= ~(1u << j);
                edge_deleted = true;
                any_change = true;
                continue;
            }

            if (round == 0 || e_D_changed) {
                if (e_D_changed) {
                    any_change = true;
                    e.D_dirty = true;
                    e.obs_valid = false;
                    e.D_all = union_hull_bins(e.D);
                }
                if (update_unconditional_core(bins, e.D, e.H)) {
                    e.H_dirty = true;
                    e.obs_valid = false;
                    any_change = true;
                    for (int k = 0; k < NUM_TILES; ++k) {
                        if (k != i && polys_intersect(e.H, HR[k])) { bad = true; break; }
                        if (k != j && polys_intersect(e.H, HB[k])) { bad = true; break; }
                    }
                    if (bad) {
                        e.alive = false;
                        adj[i] &= ~(1u << j);
                        edge_deleted = true;
                        continue;
                    }
                }
            }
        }

        if (edge_deleted) {
            did_sac_clean = false;
            dm_changed = false;
            if (!BipartiteMatcher::dulmage_mendelsohn_prune(NUM_TILES, adj.data(), dm_changed)) {
                stats.reps_killed_pair_prop += 1;
                return;
            }
            if (dm_changed) sync_edges_from_adj();
        }

        // 4. Back-propagate from live edges to red & blue nodes
        for (int i = 0; i < NUM_TILES; ++i) {
            uint32_t row = adj[i];
            if (row == 0) { stats.reps_killed_pair_prop += 1; return; }
            int deg = std::popcount(row);

            bool r_changed = false;
            int live = 0;
            for (int b = 0; b < B; ++b) {
                if (DR[i][b].empty()) continue;
                Pt pts_buf[256];
                std::vector<Pt> pts_heap;
                size_t cnt = 0;
                uint32_t m = row;
                while (m) {
                    int j = std::countr_zero(m);
                    m &= (m - 1);
                    const auto& De = edges[edge_id[i][j]].D[b];
                    for (const auto& pt : De.v) {
                        if (pts_heap.empty() && cnt < 256) pts_buf[cnt++] = pt;
                        else {
                            if (pts_heap.empty()) pts_heap.assign(pts_buf, pts_buf + cnt);
                            pts_heap.push_back(pt);
                        }
                    }
                }
                size_t tot = pts_heap.empty() ? cnt : pts_heap.size();
                if (tot == 0) {
                    DR[i][b] = Poly{};
                    r_changed = true;
                    continue;
                }
                Poly u = pts_heap.empty()
                    ? convex_hull_span(pts_buf, cnt)
                    : convex_hull_span(pts_heap.data(), pts_heap.size());
                Poly D_new = intersect_polys_outer(DR[i][b], u);
                if (sig_smaller(DR[i][b], D_new)) {
                    DR[i][b] = std::move(D_new);
                    r_changed = true;
                }
                if (!DR[i][b].empty()) ++live;
            }
            if (live == 0) { stats.reps_killed_pair_prop += 1; return; }
            if (r_changed) {
                any_change = true;
                next_R_dirty[i] = true;
                DR_all[i] = union_hull_bins(DR[i]);
                for (int b = 0; b < B; ++b) diskR[i][b] = build_disk_obs(bins, DR_all[i], b);
            }

            if (deg == 1) {
                int j = std::countr_zero(row);
                Poly H_new = merge_hull(HR[i], edges[edge_id[i][j]].H);
                if (H_new.size() > 14) H_new = simplify_inner_poly(std::move(H_new), 12);
                if (H_new != HR[i]) {
                    HR[i] = std::move(H_new);
                    next_HR_dirty[i] = true;
                    for (int b = 0; b < B; ++b) obsR[i][b] = build_core_obs(bins, HR[i], b);
                    any_change = true;
                }
            } else {
                bool all_ge3 = true;
                std::vector<HalfPlane> inter_hps;
                uint32_t m = row;
                while (m) {
                    int j = std::countr_zero(m);
                    m &= (m - 1);
                    const Poly& eh = edges[edge_id[i][j]].H;
                    if (eh.size() < 3) { all_ge3 = false; break; }
                    auto hps = poly_to_halfplanes(eh);
                    for (const auto& h : hps) inter_hps.push_back(h);
                }
                if (all_ge3 && !inter_hps.empty()) {
                    Poly c_int = halfplanes_to_inner_int_poly(inter_hps, 0, BOARD_S, 0, BOARD_S);
                    if (!c_int.empty()) {
                        Poly H_new = merge_hull(HR[i], simplify_inner_poly(std::move(c_int), 10));
                        if (H_new.size() > 14) H_new = simplify_inner_poly(std::move(H_new), 12);
                        if (H_new != HR[i]) {
                            HR[i] = std::move(H_new);
                            next_HR_dirty[i] = true;
                            for (int b = 0; b < B; ++b) obsR[i][b] = build_core_obs(bins, HR[i], b);
                            any_change = true;
                        }
                    }
                }
            }
        }

        for (int j = 0; j < NUM_TILES; ++j) {
            uint32_t col = 0;
            for (int i = 0; i < NUM_TILES; ++i) {
                if ((adj[i] >> j) & 1u) col |= (1u << i);
            }
            if (col == 0) { stats.reps_killed_pair_prop += 1; return; }
            int deg = std::popcount(col);

            bool b_changed = false;
            int live = 0;
            for (int b = 0; b < B; ++b) {
                if (DB[j][b].empty()) continue;
                Pt pts_buf[256];
                std::vector<Pt> pts_heap;
                size_t cnt = 0;
                uint32_t m = col;
                while (m) {
                    int i = std::countr_zero(m);
                    m &= (m - 1);
                    const auto& De = edges[edge_id[i][j]].D[b];
                    for (const auto& pt : De.v) {
                        if (pts_heap.empty() && cnt < 256) pts_buf[cnt++] = pt;
                        else {
                            if (pts_heap.empty()) pts_heap.assign(pts_buf, pts_buf + cnt);
                            pts_heap.push_back(pt);
                        }
                    }
                }
                size_t tot = pts_heap.empty() ? cnt : pts_heap.size();
                if (tot == 0) {
                    DB[j][b] = Poly{};
                    b_changed = true;
                    continue;
                }
                Poly u = pts_heap.empty()
                    ? convex_hull_span(pts_buf, cnt)
                    : convex_hull_span(pts_heap.data(), pts_heap.size());
                Poly D_new = intersect_polys_outer(DB[j][b], u);
                if (sig_smaller(DB[j][b], D_new)) {
                    DB[j][b] = std::move(D_new);
                    b_changed = true;
                }
                if (!DB[j][b].empty()) ++live;
            }
            if (live == 0) { stats.reps_killed_pair_prop += 1; return; }
            if (b_changed) {
                any_change = true;
                next_B_dirty[j] = true;
                DB_all[j] = union_hull_bins(DB[j]);
                for (int b = 0; b < B; ++b) diskB[j][b] = build_disk_obs(bins, DB_all[j], b);
            }

            if (deg == 1) {
                int i = std::countr_zero(col);
                Poly H_new = merge_hull(HB[j], edges[edge_id[i][j]].H);
                if (H_new.size() > 14) H_new = simplify_inner_poly(std::move(H_new), 12);
                if (H_new != HB[j]) {
                    HB[j] = std::move(H_new);
                    next_HB_dirty[j] = true;
                    for (int b = 0; b < B; ++b) obsB[j][b] = build_core_obs(bins, HB[j], b);
                    any_change = true;
                }
            } else {
                bool all_ge3 = true;
                std::vector<HalfPlane> inter_hps;
                uint32_t m = col;
                while (m) {
                    int i = std::countr_zero(m);
                    m &= (m - 1);
                    const Poly& eh = edges[edge_id[i][j]].H;
                    if (eh.size() < 3) { all_ge3 = false; break; }
                    auto hps = poly_to_halfplanes(eh);
                    for (const auto& h : hps) inter_hps.push_back(h);
                }
                if (all_ge3 && !inter_hps.empty()) {
                    Poly c_int = halfplanes_to_inner_int_poly(inter_hps, 0, BOARD_S, 0, BOARD_S);
                    if (!c_int.empty()) {
                        Poly H_new = merge_hull(HB[j], simplify_inner_poly(std::move(c_int), 10));
                        if (H_new.size() > 14) H_new = simplify_inner_poly(std::move(H_new), 12);
                        if (H_new != HB[j]) {
                            HB[j] = std::move(H_new);
                            next_HB_dirty[j] = true;
                            for (int b = 0; b < B; ++b) obsB[j][b] = build_core_obs(bins, HB[j], b);
                            any_change = true;
                        }
                    }
                }
            }
        }

        R_dirty = next_R_dirty;
        B_dirty = next_B_dirty;
        HR_dirty = next_HR_dirty;
        HB_dirty = next_HB_dirty;

        // 5. Pairwise edge-edge conflicts & SAC probing when Steps 1-4 settle
        if (!any_change) {
            if (did_sac_clean) break;
            did_sac_clean = true;

            std::vector<int> live_eids;
            live_eids.reserve(edges.size());
            for (int eid = 0; eid < static_cast<int>(edges.size()); ++eid) {
                auto& e = edges[eid];
                if (!e.alive) continue;
                live_eids.push_back(eid);
                if (!e.obs_valid) {
                    e.core_obs.resize(B);
                    e.disk_obs.resize(B);
                    for (int b = 0; b < B; ++b) {
                        e.core_obs[b] = build_core_obs(bins, e.H, b);
                        e.disk_obs[b] = build_disk_obs(bins, e.D_all, b);
                    }
                    e.obs_valid = true;
                }
            }

            compat_adj.assign(edges.size(), adj);
            for (int eid : live_eids) {
                int i = edges[eid].ri, j = edges[eid].bj;
                for (int r = 0; r < NUM_TILES; ++r) compat_adj[eid][r] &= ~(1u << j);
                compat_adj[eid][i] = (1u << j);
            }

            auto edge_kills_edge = [&](const EdgeState& killer, const EdgeState& victim) -> bool {
                AABB reach{std::min(killer.H.box.min_x - TILE_L, killer.D_all.box.min_x - 2 * TILE_L),
                           std::max(killer.H.box.max_x + TILE_L, killer.D_all.box.max_x + 2 * TILE_L),
                           std::min(killer.H.box.min_y - TILE_L, killer.D_all.box.min_y - 2 * TILE_L),
                           std::max(killer.H.box.max_y + TILE_L, killer.D_all.box.max_y + 2 * TILE_L)};
                if (!victim.D_all.box.overlaps(reach)) return false;

                for (int b = 0; b < B; ++b) {
                    if (victim.D[b].empty()) continue;
                    Poly tmp = victim.D[b];
                    subtract_cached_obs(tmp, killer.core_obs[b]);
                    if (!tmp.empty()) subtract_cached_obs(tmp, killer.disk_obs[b]);
                    if (!tmp.empty()) return false;
                }
                return true;
            };

            for (size_t a = 0; a < live_eids.size(); ++a) {
                int e1_id = live_eids[a];
                const auto& e1 = edges[e1_id];
                for (size_t c = a + 1; c < live_eids.size(); ++c) {
                    int e2_id = live_eids[c];
                    const auto& e2 = edges[e2_id];
                    if (e1.ri == e2.ri || e1.bj == e2.bj) continue;

                    bool conflict = polys_intersect(e1.H, e2.H) ||
                                    edge_kills_edge(e1, e2) ||
                                    edge_kills_edge(e2, e1);
                    if (conflict) {
                        compat_adj[e1_id][e2.ri] &= ~(1u << e2.bj);
                        compat_adj[e2_id][e1.ri] &= ~(1u << e1.bj);
                    }
                }
            }

            const uint32_t all20 = (1u << NUM_TILES) - 1u;
            bool sac_deleted = false;
            for (int eid : live_eids) {
                int i = edges[eid].ri, j = edges[eid].bj;
                if (!BipartiteMatcher::has_perfect_matching_sub(
                        NUM_TILES, compat_adj[eid].data(),
                        all20 ^ (1u << i), all20 ^ (1u << j))) {
                    edges[eid].alive = false;
                    adj[i] &= ~(1u << j);
                    sac_deleted = true;
                }
            }
            if (sac_deleted) {
                did_sac_clean = false;
                R_dirty.fill(true);
                B_dirty.fill(true);
                continue;
            }
            break;
        }
    }

    if (!did_sac_clean) {
        compat_adj.assign(edges.size(), adj);
        for (int eid = 0; eid < static_cast<int>(edges.size()); ++eid) {
            if (!edges[eid].alive) continue;
            int i = edges[eid].ri, j = edges[eid].bj;
            for (int r = 0; r < NUM_TILES; ++r) compat_adj[eid][r] &= ~(1u << j);
            compat_adj[eid][i] = (1u << j);
        }
    }

    // Step 3: Exhaustive Backtracking Search + Complete-Matching Verification
    stats.reps_entering_search += 1;
    size_t survivors_before = out.size();

    const uint32_t all20 = (1u << NUM_TILES) - 1u;
    std::array<int, NUM_TILES> perm{};
    perm.fill(-1);

    auto backtrack = [&](auto& self,
                         uint32_t rem_r,
                         uint32_t rem_b,
                         const std::array<uint32_t, NUM_TILES>& cur_adj) -> void {
        stats.bt_nodes += 1;

        if (rem_r == 0) {
            stats.leaves_reached += 1;

            std::array<std::vector<Poly>, NUM_TILES> D_leaf;
            std::array<Poly, NUM_TILES> H_leaf;
            for (int i = 0; i < NUM_TILES; ++i) {
                const auto& e = edges[edge_id[i][perm[i]]];
                D_leaf[i] = e.D;
                H_leaf[i] = e.H;
            }

            if (!verify_complete_assignment_at_bins(ms, bins, nmc, sel_r, sel_b, perm,
                                                    D_leaf, H_leaf, false, true)) {
                stats.leaves_killed_coarse += 1;
                return;
            }

            if (fine_bins != nullptr && fine_nmc != nullptr && fine_bins->B > bins.B) {
                check_abort(fine_bins->B % bins.B == 0, "fine_bins->B must be a multiple of bins.B");
                int ratio = fine_bins->B / bins.B;
                std::array<std::vector<Poly>, NUM_TILES> D_fine;
                for (int i = 0; i < NUM_TILES; ++i) {
                    D_fine[i].resize(fine_bins->B);
                    for (int b = 0; b < bins.B; ++b) {
                        if (D_leaf[i][b].empty()) continue;
                        for (int sub = 0; sub < ratio; ++sub) {
                            D_fine[i][b * ratio + sub] = D_leaf[i][b];
                        }
                    }
                }
                if (!verify_complete_assignment_at_bins(ms, *fine_bins, *fine_nmc, sel_r, sel_b, perm,
                                                        D_fine, H_leaf, false, false)) {
                    stats.leaves_killed_fine += 1;
                    return;
                }
            }

            Assignment asgn;
            asgn.a = rep.a;
            asgn.b = rep.b;
            for (int i = 0; i < NUM_TILES; ++i) {
                asgn.j[i] = static_cast<uint8_t>(sel_b[perm[i]]);
            }
            out.push_back(asgn);
            stats.survivors_total += 1;
            return;
        }

        // MRV + unit propagation on both red and blue sides
        int best_r = -1;
        int best_deg = 999;
        uint32_t mr = rem_r;
        uint32_t covered_b = 0;
        while (mr) {
            int i = std::countr_zero(mr);
            mr &= (mr - 1);
            uint32_t opts = cur_adj[i] & rem_b;
            if (opts == 0) return;
            covered_b |= opts;
            int d = std::popcount(opts);
            if (d < best_deg) {
                best_deg = d;
                best_r = i;
            }
        }
        if (covered_b != rem_b) return;

        int forced_r = -1, forced_b = -1;
        if (best_deg > 1) {
            uint32_t mb = rem_b;
            while (mb) {
                int j = std::countr_zero(mb);
                mb &= (mb - 1);
                int cnt = 0, last_i = -1;
                uint32_t mr2 = rem_r;
                while (mr2) {
                    int i = std::countr_zero(mr2);
                    mr2 &= (mr2 - 1);
                    if ((cur_adj[i] >> j) & 1u) {
                        ++cnt;
                        last_i = i;
                        if (cnt > 1) break;
                    }
                }
                if (cnt == 0) return;
                if (cnt == 1) {
                    forced_r = last_i;
                    forced_b = j;
                    break;
                }
            }
        }

        if (best_deg > 1 && forced_r == -1) {
            if (!BipartiteMatcher::has_perfect_matching_sub(NUM_TILES, cur_adj.data(), rem_r, rem_b)) {
                return;
            }
        }

        int pick_r = (forced_r != -1) ? forced_r : best_r;
        uint32_t opts = (forced_r != -1) ? (1u << forced_b) : (cur_adj[pick_r] & rem_b);

        while (opts) {
            int j = std::countr_zero(opts);
            opts &= (opts - 1);

            int eid = edge_id[pick_r][j];
            perm[pick_r] = j;

            uint32_t next_r = rem_r ^ (1u << pick_r);
            uint32_t next_b = rem_b ^ (1u << j);

            std::array<uint32_t, NUM_TILES> next_adj = cur_adj;
            const auto& c_adj = compat_adj[eid];
            uint32_t m = next_r;
            bool ok = true;
            while (m) {
                int r = std::countr_zero(m);
                m &= (m - 1);
                next_adj[r] &= (c_adj[r] & next_b);
                if (next_adj[r] == 0) { ok = false; break; }
            }
            if (ok) {
                self(self, next_r, next_b, next_adj);
            }
            perm[pick_r] = -1;
        }
    };

    backtrack(backtrack, all20, all20, adj);

    if (out.size() > survivors_before) {
        stats.reps_with_survivors += 1;
    }
}

} // namespace s20
