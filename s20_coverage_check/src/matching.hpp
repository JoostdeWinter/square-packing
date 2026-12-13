#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <vector>

namespace s20 {

// Fast bitset bipartite matching and Dulmage-Mendelsohn exact dead-edge pruning for N <= 32.
struct BipartiteMatcher {
    static constexpr int MAX_N = 32;

    // Maximum cardinality matching on n x n bipartite graph given by adj[0..n-1] bitmasks.
    // Outputs match_r[i] = matched blue (or -1), match_b[j] = matched red (or -1).
    static int max_matching(int n, const uint32_t* adj, int* match_r, int* match_b) {
        for (int i = 0; i < n; ++i) {
            match_r[i] = -1;
            match_b[i] = -1;
        }
        int matched = 0;
        uint32_t free_b = (n == 32) ? ~0u : ((1u << n) - 1u);

        // Greedy pass for instant speed on sparse graphs
        for (int i = 0; i < n; ++i) {
            uint32_t avail = adj[i] & free_b;
            if (avail) {
                int j = std::countr_zero(avail);
                match_r[i] = j;
                match_b[j] = i;
                free_b &= ~(1u << j);
                ++matched;
            }
        }
        if (matched == n) return n;

        // Augmenting paths via DFS with bitmask visited array
        uint32_t vis_b = 0;
        auto dfs = [&](auto& self, int u) -> bool {
            uint32_t m = adj[u] & ~vis_b;
            while (m) {
                int v = std::countr_zero(m);
                m &= (m - 1);
                vis_b |= (1u << v);
                if (match_b[v] == -1 || self(self, match_b[v])) {
                    match_r[u] = v;
                    match_b[v] = u;
                    return true;
                }
            }
            return false;
        };

        for (int i = 0; i < n; ++i) {
            if (match_r[i] == -1) {
                vis_b = 0;
                if (dfs(dfs, i)) {
                    ++matched;
                }
            }
        }
        return matched;
    }

    // Check if an active subset of rows (mask active_r) and cols (mask active_b) of equal popcount
    // has a perfect matching.
    static bool has_perfect_matching_sub(int n, const uint32_t* adj,
                                         uint32_t active_r, uint32_t active_b) {
        int need = std::popcount(active_r);
        if (need == 0) return true;
        if (std::popcount(active_b) != need) return false;

        int match_b[MAX_N];
        for (int j = 0; j < n; ++j) match_b[j] = -1;

        uint32_t free_b = active_b;
        uint32_t unmatched_r = 0;

        // Quick necessary check + greedy matching
        uint32_t mr = active_r;
        while (mr) {
            int i = std::countr_zero(mr);
            mr &= (mr - 1);
            uint32_t row = adj[i] & active_b;
            if (row == 0) return false;
            uint32_t avail = row & free_b;
            if (avail) {
                int j = std::countr_zero(avail);
                match_b[j] = i;
                free_b &= ~(1u << j);
            } else {
                unmatched_r |= (1u << i);
            }
        }
        if (unmatched_r == 0) return true;

        uint32_t vis_b = 0;
        auto dfs = [&](auto& self, int u) -> bool {
            uint32_t m = (adj[u] & active_b) & ~vis_b;
            while (m) {
                int v = std::countr_zero(m);
                m &= (m - 1);
                vis_b |= (1u << v);
                if (match_b[v] == -1 || self(self, match_b[v])) {
                    match_b[v] = u;
                    return true;
                }
            }
            return false;
        };

        while (unmatched_r) {
            int i = std::countr_zero(unmatched_r);
            unmatched_r &= (unmatched_r - 1);
            vis_b = 0;
            if (!dfs(dfs, i)) return false;
        }
        return true;
    }

    // Exact Dulmage-Mendelsohn dead-edge pruning:
    // Removes every edge (i, j) that does NOT participate in ANY perfect matching of the n x n graph.
    // Returns false iff NO perfect matching exists at all.
    // Sets `changed = true` if at least one edge was removed.
    static bool dulmage_mendelsohn_prune(int n, uint32_t* adj, bool& changed) {
        int match_r[MAX_N], match_b[MAX_N];
        if (max_matching(n, adj, match_r, match_b) < n) {
            return false;
        }

        // Contract matched pairs (i, match_r[i]) into vertex i in {0..n-1}.
        // Directed edge u -> v iff u != v and (u, match_r[v]) is in adj.
        uint32_t dir[MAX_N];
        for (int u = 0; u < n; ++u) {
            uint32_t out = 0;
            uint32_t row = adj[u];
            while (row) {
                int bj = std::countr_zero(row);
                row &= (row - 1);
                int v = match_b[bj];
                if (v != u) out |= (1u << v);
            }
            dir[u] = out;
        }

        // Tarjan's SCC algorithm
        int dfn[MAX_N], low[MAX_N], scc[MAX_N], stk[MAX_N];
        bool in_stk[MAX_N];
        for (int i = 0; i < n; ++i) {
            dfn[i] = -1;
            low[i] = 0;
            scc[i] = -1;
            in_stk[i] = false;
        }
        int timer = 0, top = 0, scc_cnt = 0;

        auto tarjan = [&](auto& self, int u) -> void {
            dfn[u] = low[u] = timer++;
            stk[top++] = u;
            in_stk[u] = true;
            uint32_t m = dir[u];
            while (m) {
                int v = std::countr_zero(m);
                m &= (m - 1);
                if (dfn[v] == -1) {
                    self(self, v);
                    if (low[v] < low[u]) low[u] = low[v];
                } else if (in_stk[v]) {
                    if (dfn[v] < low[u]) low[u] = dfn[v];
                }
            }
            if (low[u] == dfn[u]) {
                while (true) {
                    int w = stk[--top];
                    in_stk[w] = false;
                    scc[w] = scc_cnt;
                    if (w == u) break;
                }
                ++scc_cnt;
            }
        };

        for (int i = 0; i < n; ++i) {
            if (dfn[i] == -1) tarjan(tarjan, i);
        }

        // Keep edge (u, bj) iff u == match_b[bj] or scc[u] == scc[match_b[bj]]
        for (int u = 0; u < n; ++u) {
            uint32_t keep = (1u << match_r[u]);
            uint32_t row = adj[u];
            while (row) {
                int bj = std::countr_zero(row);
                row &= (row - 1);
                if (scc[u] == scc[match_b[bj]]) {
                    keep |= (1u << bj);
                }
            }
            if (keep != adj[u]) {
                changed = true;
                adj[u] = keep;
            }
        }
        return true;
    }
};

} // namespace s20
