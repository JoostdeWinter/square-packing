#pragma once

#include "geom.hpp"

#include <array>
#include <bit>
#include <cstdint>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace s20 {

constexpr int NUM_MARKS = 22;
constexpr int NUM_TILES = 20;
constexpr int NUM_MASKS = 231; // C(22, 2)
constexpr uint32_t FULL_MASK = (1u << NUM_MARKS) - 1u;

struct Isometry {
    std::string name;
    bool swaps_colors = false;
    // If !swaps_colors: red[i] -> red[img_red[i]], blue[j] -> blue[img_blue[j]]
    // If  swaps_colors: red[i] -> blue[img_red[i]], blue[j] -> red[img_blue[j]]
    std::array<int, NUM_MARKS> img_red{};
    std::array<int, NUM_MARKS> img_blue{};

    Pt (*apply_pt)(Pt) = nullptr;

    std::pair<uint32_t, uint32_t> apply_mask_pair(uint32_t a, uint32_t b) const {
        uint32_t ia = 0, ib = 0;
        for (int i = 0; i < NUM_MARKS; ++i) {
            if ((a >> i) & 1u) ia |= (1u << img_red[i]);
            if ((b >> i) & 1u) ib |= (1u << img_blue[i]);
        }
        if (swaps_colors) {
            return {ib, ia};
        } else {
            return {ia, ib};
        }
    }

    // Transport an assignment (a, b, j[0..19]), where j[k] is the blue mark paired
    // with the k-th set bit of a in increasing order.
    struct Assignment {
        uint32_t a = 0;
        uint32_t b = 0;
        std::array<uint8_t, NUM_TILES> j{};

        bool operator==(const Assignment& o) const {
            return a == o.a && b == o.b && j == o.j;
        }
        bool operator<(const Assignment& o) const {
            if (a != o.a) return a < o.a;
            if (b != o.b) return b < o.b;
            return j < o.j;
        }
    };

    Assignment apply_assignment(const Assignment& asgn) const {
        std::array<std::pair<int, int>, NUM_TILES> pairs{};
        int idx = 0;
        for (int i = 0; i < NUM_MARKS; ++i) {
            if ((asgn.a >> i) & 1u) {
                int bj = asgn.j[idx];
                if (swaps_colors) {
                    // red i -> blue img_red[i]; blue bj -> red img_blue[bj]
                    pairs[idx] = {img_blue[bj], img_red[i]};
                } else {
                    pairs[idx] = {img_red[i], img_blue[bj]};
                }
                ++idx;
            }
        }
        check_abort(idx == NUM_TILES, "apply_assignment popcount mismatch");
        std::sort(pairs.begin(), pairs.end());
        Assignment res;
        for (int k = 0; k < NUM_TILES; ++k) {
            res.a |= (1u << pairs[k].first);
            res.b |= (1u << pairs[k].second);
            res.j[k] = static_cast<uint8_t>(pairs[k].second);
        }
        return res;
    }
};

using Assignment = Isometry::Assignment;

struct OrbitRep {
    uint32_t a = 0;
    uint32_t b = 0;
    int orbit_size = 0;
    std::vector<int> stabilizer_g; // indices in 0..7 fixing (a, b)
};

struct MarksAndSymmetry {
    std::array<Pt, NUM_MARKS> red{};
    std::array<Pt, NUM_MARKS> blue{};
    std::array<Isometry, 8> group{};
    std::array<std::array<int, 8>, 8> mult_table{};
    std::array<int, 8> inv_table{};

    std::vector<uint32_t> all_masks;              // 231 masks in increasing integer order
    std::map<uint32_t, int> mask_to_idx;          // mask -> 0..230
    std::vector<OrbitRep> reps;                   // 6,787 orbit representatives
    std::map<int, int> orbit_size_census;         // size -> count

    static Pt iso_I(Pt p)    { return {p.x, p.y}; }
    static Pt iso_R(Pt p)    { return {BOARD_S - p.y, p.x}; }
    static Pt iso_R2(Pt p)   { return {BOARD_S - p.x, BOARD_S - p.y}; }
    static Pt iso_R3(Pt p)   { return {p.y, BOARD_S - p.x}; }
    static Pt iso_F(Pt p)    { return {BOARD_S - p.x, p.y}; }
    static Pt iso_RF(Pt p)   { return {BOARD_S - p.y, BOARD_S - p.x}; }
    static Pt iso_R2F(Pt p)  { return {p.x, BOARD_S - p.y}; }
    static Pt iso_R3F(Pt p)  { return {p.y, p.x}; }

    MarksAndSymmetry() {
        init_marks();
        init_group();
        init_masks_and_orbits();
    }

    void init_marks() {
        std::vector<Pt> pts;
        const i64 ys[5] = {90000, 170000, 250000, 330000, 410000};
        for (int row = 0; row < 5; ++row) {
            if (row % 2 == 0) {
                for (int k = 1; k <= 4; ++k) {
                    pts.push_back({k * SCALE, ys[row]});
                }
            } else {
                for (int k = 0; k < 5; ++k) {
                    pts.push_back({50000 + k * SCALE, ys[row]});
                }
            }
        }
        check_abort(pts.size() == NUM_MARKS, "expected 22 red marks");
        // Sort by x, then by y
        std::sort(pts.begin(), pts.end());
        for (int i = 0; i < NUM_MARKS; ++i) {
            red[i] = pts[i];
            blue[i] = iso_R(red[i]); // (5 - y, x)
        }
    }

    int find_in(const std::array<Pt, NUM_MARKS>& arr, Pt p) const {
        for (int i = 0; i < NUM_MARKS; ++i) {
            if (arr[i] == p) return i;
        }
        return -1;
    }

    void init_group() {
        struct Def { const char* name; Pt (*fn)(Pt); };
        const Def defs[8] = {
            {"I", iso_I}, {"R", iso_R}, {"R2", iso_R2}, {"R3", iso_R3},
            {"F", iso_F}, {"RF", iso_RF}, {"R2F", iso_R2F}, {"R3F", iso_R3F}
        };

        for (int g = 0; g < 8; ++g) {
            group[g].name = defs[g].name;
            group[g].apply_pt = defs[g].fn;

            // Determine colour preservation/swap directly from coordinates
            Pt r0 = defs[g].fn(red[0]);
            int ir = find_in(red, r0);
            int ib = find_in(blue, r0);
            check_abort((ir >= 0) ^ (ib >= 0), "isometry image must be uniquely in red or blue");
            group[g].swaps_colors = (ib >= 0);

            uint32_t seen_r = 0, seen_b = 0;
            for (int i = 0; i < NUM_MARKS; ++i) {
                Pt pr = defs[g].fn(red[i]);
                Pt pb = defs[g].fn(blue[i]);
                int tr = group[g].swaps_colors ? find_in(blue, pr) : find_in(red, pr);
                int tb = group[g].swaps_colors ? find_in(red, pb) : find_in(blue, pb);
                check_abort(tr >= 0 && tb >= 0, "isometry does not map 44 marks onto themselves");
                group[g].img_red[i] = tr;
                group[g].img_blue[i] = tb;
                seen_r |= (1u << tr);
                seen_b |= (1u << tb);
            }
            check_abort(seen_r == FULL_MASK && seen_b == FULL_MASK, "isometry not bijective on marks");
        }

        // Verify group axioms on all 44 points (closure, identity, inverses, associativity)
        // Build combined 44-point permutation: 0..21 = red, 22..43 = blue
        auto perm44 = [&](int g) {
            std::array<int, 44> p{};
            for (int i = 0; i < NUM_MARKS; ++i) {
                p[i] = group[g].img_red[i] + (group[g].swaps_colors ? NUM_MARKS : 0);
                p[NUM_MARKS + i] = group[g].img_blue[i] + (group[g].swaps_colors ? 0 : NUM_MARKS);
            }
            return p;
        };
        std::array<std::array<int, 44>, 8> perms{};
        for (int g = 0; g < 8; ++g) perms[g] = perm44(g);

        // Check all 8 distinct
        for (int g1 = 0; g1 < 8; ++g1) {
            for (int g2 = g1 + 1; g2 < 8; ++g2) {
                check_abort(perms[g1] != perms[g2], "duplicate group elements");
            }
        }
        // Check identity is 0
        for (int x = 0; x < 44; ++x) check_abort(perms[0][x] == x, "g=0 not identity");

        // Check closure: (g1 o g2)(x) = g1(g2(x))
        for (int g1 = 0; g1 < 8; ++g1) {
            inv_table[g1] = -1;
            for (int g2 = 0; g2 < 8; ++g2) {
                std::array<int, 44> comp{};
                for (int x = 0; x < 44; ++x) comp[x] = perms[g1][perms[g2][x]];
                int found = -1;
                for (int h = 0; h < 8; ++h) {
                    if (perms[h] == comp) { found = h; break; }
                }
                check_abort(found >= 0, "group not closed");
                mult_table[g1][g2] = found;
                if (found == 0) inv_table[g1] = g2;
            }
            check_abort(inv_table[g1] >= 0, "missing inverse");
        }
        // Check associativity
        for (int a = 0; a < 8; ++a)
            for (int b = 0; b < 8; ++b)
                for (int c = 0; c < 8; ++c)
                    check_abort(mult_table[mult_table[a][b]][c] == mult_table[a][mult_table[b][c]],
                                "group not associative");
    }

    void init_masks_and_orbits() {
        all_masks.reserve(NUM_MASKS);
        for (int u1 = 0; u1 < NUM_MARKS; ++u1) {
            for (int u2 = u1 + 1; u2 < NUM_MARKS; ++u2) {
                uint32_t m = FULL_MASK ^ (1u << u1) ^ (1u << u2);
                all_masks.push_back(m);
            }
        }
        std::sort(all_masks.begin(), all_masks.end());
        check_abort(all_masks.size() == NUM_MASKS, "expected 231 masks");
        for (int i = 0; i < NUM_MASKS; ++i) {
            mask_to_idx[all_masks[i]] = i;
        }

        // Partition all 53,361 pairs into orbits
        int total_pairs = 0;
        for (uint32_t a : all_masks) {
            for (uint32_t b : all_masks) {
                ++total_pairs;
                std::pair<uint32_t, uint32_t> cur{a, b};
                std::pair<uint32_t, uint32_t> best = cur;
                std::vector<std::pair<uint32_t, uint32_t>> orb;
                orb.reserve(8);
                std::vector<int> stab;
                for (int g = 0; g < 8; ++g) {
                    auto img = group[g].apply_mask_pair(a, b);
                    orb.push_back(img);
                    if (img < best) best = img;
                    if (img == cur) stab.push_back(g);
                }
                if (cur == best) {
                    std::sort(orb.begin(), orb.end());
                    orb.erase(std::unique(orb.begin(), orb.end()), orb.end());
                    int osz = static_cast<int>(orb.size());
                    check_abort(osz * static_cast<int>(stab.size()) == 8, "orbit-stabilizer theorem violated");
                    reps.push_back({a, b, osz, std::move(stab)});
                    orbit_size_census[osz]++;
                }
            }
        }
        check_abort(total_pairs == 53361, "expected 53,361 mask pairs");
        check_abort(reps.size() == 6787, "expected 6,787 orbit representatives");
        check_abort(orbit_size_census[1] == 3 &&
                    orbit_size_census[2] == 11 &&
                    orbit_size_census[4] == 212 &&
                    orbit_size_census[8] == 6561,
                    "orbit census mismatch");
    }

    static std::array<int, NUM_TILES> mask_bits(uint32_t m) {
        std::array<int, NUM_TILES> bits{};
        int k = 0;
        for (int i = 0; i < NUM_MARKS; ++i) {
            if ((m >> i) & 1u) bits[k++] = i;
        }
        check_abort(k == NUM_TILES, "mask_bits popcount != 20");
        return bits;
    }

    static std::array<int, 2> unassigned_bits(uint32_t m) {
        std::array<int, 2> bits{};
        int k = 0;
        for (int i = 0; i < NUM_MARKS; ++i) {
            if (!((m >> i) & 1u)) bits[k++] = i;
        }
        check_abort(k == 2, "unassigned_bits != 2");
        return bits;
    }

    // Format an assignment as "a_b j0 j1 ... j19"
    static std::string format_assignment(const Assignment& asgn) {
        std::string s = std::to_string(asgn.a) + "_" + std::to_string(asgn.b);
        for (int k = 0; k < NUM_TILES; ++k) {
            s.push_back(' ');
            s += std::to_string(static_cast<int>(asgn.j[k]));
        }
        return s;
    }
};

} // namespace s20
