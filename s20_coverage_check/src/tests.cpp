#include "pair_solver.hpp"

#include <algorithm>
#include <cassert>
#include <iostream>
#include <numeric>
#include <random>
#include <set>
#include <vector>

using namespace s20;

static void test_geom_primitives() {
    std::cout << "[TEST] Geometry primitives...\n";

    // 1. Convex hull & area
    Poly sq = make_box_poly(0, 0, 100, 100);
    assert(sq.size() == 4);
    assert(poly_area2(sq) == 20000);
    assert(point_in_poly({50, 50}, sq));
    assert(point_in_poly({0, 0}, sq));
    assert(point_in_poly({100, 50}, sq));
    assert(!point_in_poly({101, 50}, sq));

    // 2. Degenerate polygons (point & segment)
    Poly pt = make_point_poly({50, 50});
    assert(point_in_poly({50, 50}, pt));
    assert(!point_in_poly({50, 51}, pt));
    assert(polys_intersect(pt, sq));

    Poly seg = convex_hull({{0, 0}, {100, 100}});
    assert(seg.size() == 2);
    assert(point_in_poly({50, 50}, seg));
    assert(!point_in_poly({50, 51}, seg));
    assert(polys_intersect(seg, sq));

    // Touching corner intersection must be NON-EMPTY (soundness!)
    Poly sq2 = make_box_poly(100, 100, 200, 200);
    assert(polys_intersect(sq, sq2));
    Poly inter_corner = intersect_polys_outer(sq, sq2);
    assert(!inter_corner.empty() && point_in_poly({100, 100}, inter_corner));

    // Touching edge intersection must be NON-EMPTY
    Poly sq3 = make_box_poly(100, 0, 200, 100);
    Poly inter_edge = intersect_polys_outer(sq, sq3);
    assert(!inter_edge.empty() && point_in_poly({100, 0}, inter_edge) && point_in_poly({100, 100}, inter_edge));

    // Strictly disjoint
    Poly sq4 = make_box_poly(101, 0, 200, 100);
    assert(!polys_intersect(sq, sq4));
    assert(intersect_polys_outer(sq, sq4).empty());

    // 3. Minkowski sum vs brute-force pairwise sum hull
    Poly A = convex_hull({{0, 0}, {30, 10}, {20, 40}, {-10, 30}, {-5, 5}});
    Poly B = convex_hull({{-10, -10}, {15, -5}, {20, 15}, {0, 25}, {-15, 10}});
    Poly M = minkowski_sum(A, B);
    std::vector<Pt> brute_pts;
    for (auto& a : A.v) for (auto& b : B.v) brute_pts.push_back(a + b);
    Poly M_brute = convex_hull(brute_pts);
    assert(M == M_brute);

    // 4. Outer & inner polygon simplifiers soundness
    std::vector<Pt> circle_pts;
    for (int k = 0; k < 24; ++k) {
        double ang = 2.0 * 3.14159265358979323846 * k / 24.0;
        circle_pts.push_back({static_cast<i64>(std::round(10000.0 * std::cos(ang))),
                              static_cast<i64>(std::round(10000.0 * std::sin(ang)))});
    }
    Poly big = convex_hull(circle_pts);
    assert(big.size() >= 20);
    Poly outer_s = simplify_outer_poly(big, 10);
    assert(outer_s.size() <= 10);
    for (const auto& v : big.v) {
        assert(point_in_poly(v, outer_s)); // EVERY original vertex must stay inside outer_s!
    }
    Poly inner_s = simplify_inner_poly(big, 10);
    assert(inner_s.size() <= 10);
    for (const auto& v : inner_s.v) {
        assert(point_in_poly(v, big)); // EVERY inner vertex must lie inside big!
    }

    // 5. Subtract open forbidden region: boundary points MUST survive!
    Poly D = make_box_poly(0, 0, 100, 100);
    Poly F_poly = make_box_poly(50, 0, 100, 100);
    auto F_hps = poly_to_halfplanes(F_poly);
    // Open F is (50, 100) x (0, 100). Notice x=50, y=0, y=100 are on boundary of F!
    // Every point in [0, 50] x [0, 100] must survive!
    Poly D_sub = D;
    subtract_convex_outer(D_sub, F_hps);
    assert(point_in_poly({0, 0}, D_sub));
    assert(point_in_poly({50, 0}, D_sub));
    assert(point_in_poly({50, 100}, D_sub));
    assert(point_in_poly({0, 100}, D_sub));

    // Single point ON boundary of open forbidden region MUST survive!
    Poly pt_bnd = make_point_poly({50, 50});
    subtract_convex_outer(pt_bnd, F_hps);
    assert(!pt_bnd.empty());

    // Single point STRICTLY inside open forbidden region MUST be removed!
    Poly pt_in = make_point_poly({75, 50});
    subtract_convex_outer(pt_in, F_hps);
    assert(pt_in.empty());

    std::cout << "  [PASS] Geometry primitives\n";
}

static void test_symmetry_and_stabilizers() {
    std::cout << "[TEST] Symmetry group, colour swaps, orbits & stabilizers...\n";
    MarksAndSymmetry ms;
    assert(ms.reps.size() == 6787);
    assert(ms.orbit_size_census.at(1) == 3);
    assert(ms.orbit_size_census.at(2) == 11);
    assert(ms.orbit_size_census.at(4) == 212);
    assert(ms.orbit_size_census.at(8) == 6561);

    // Check colour swaps count == 4 and reflections have img_red != img_blue
    int swap_cnt = 0;
    for (int g = 0; g < 8; ++g) {
        if (ms.group[g].swaps_colors) ++swap_cnt;
    }
    assert(swap_cnt == 4);
    assert(ms.group[4].img_red != ms.group[4].img_blue); // F reflection!

    // Group action on assignments: verify g1(g2(asgn)) == (g1 * g2)(asgn) for all 64 pairs!
    // Construct a nontrivial assignment on a size-1 orbit (stabilizer size 8, includes colour swaps!)
    const OrbitRep* size1 = nullptr;
    for (const auto& rep : ms.reps) {
        if (rep.orbit_size == 1) { size1 = &rep; break; }
    }
    assert(size1 != nullptr && size1->stabilizer_g.size() == 8);

    auto blues = MarksAndSymmetry::mask_bits(size1->b);
    Assignment a0;
    a0.a = size1->a;
    a0.b = size1->b;
    // Use a non-symmetric permutation of blues
    std::rotate(blues.begin(), blues.begin() + 3, blues.end());
    std::swap(blues[0], blues[5]);
    for (int k = 0; k < NUM_TILES; ++k) a0.j[k] = static_cast<uint8_t>(blues[k]);

    for (int g1 = 0; g1 < 8; ++g1) {
        for (int g2 = 0; g2 < 8; ++g2) {
            Assignment lhs = ms.group[g1].apply_assignment(ms.group[g2].apply_assignment(a0));
            Assignment rhs = ms.group[ms.mult_table[g1][g2]].apply_assignment(a0);
            assert(lhs == rhs);
        }
        // Also verify every stabilizer fixes (a, b)
        Assignment img = ms.group[g1].apply_assignment(a0);
        assert(img.a == size1->a && img.b == size1->b);
    }

    // Verify colour-swapping isometry R swaps (red i, blue j) -> (red img_blue[j], blue img_red[i])
    Assignment r_img = ms.group[1].apply_assignment(a0);
    auto reds = MarksAndSymmetry::mask_bits(a0.a);
    for (int k = 0; k < NUM_TILES; ++k) {
        int r_old = reds[k];
        int b_old = a0.j[k];
        Pt pr_img = ms.group[1].apply_pt(ms.red[r_old]);
        Pt pb_img = ms.group[1].apply_pt(ms.blue[b_old]);
        // pr_img must be blue mark paired with red mark pb_img in r_img!
        auto r_new_bits = MarksAndSymmetry::mask_bits(r_img.a);
        bool found = false;
        for (int m = 0; m < NUM_TILES; ++m) {
            if (ms.red[r_new_bits[m]] == pb_img && ms.blue[r_img.j[m]] == pr_img) {
                found = true;
                break;
            }
        }
        assert(found);
    }

    std::cout << "  [PASS] Symmetry group, colour swaps & stabilizers\n";
}

// Helper: exact tile-frame infinity distance scaled by u.d (for exact rational orientation t = p/q)
static i128 scaled_dinf(Pt mark, Pt c, RatVec u) {
    RatVec v = u.rot90();
    i128 dx = mark.x - c.x;
    i128 dy = mark.y - c.y;
    i128 du = i128_abs(dx * u.x + dy * u.y);
    i128 dv = i128_abs(dx * v.x + dy * v.y);
    return std::max(du, dv);
}

static void test_ties_and_boundary_orientations() {
    std::cout << "[TEST] Exact nearest-mark ties & boundary orientations...\n";
    MarksAndSymmetry ms;
    const int B = 16;
    BinSet bins(B);
    NearMarkCache nmc(ms, bins);

    // Test 1: Axis-aligned (t = 0 -> bin 0, AND t = 1 -> bin B-1) EXACT interior tie!
    // red[3] = (100000, 250000), red[5] = (150000, 170000)
    // Centre c = (125000, 210000):
    //   d_inf(red[3], c) = max(25000, 40000) = 40000 <= 50000
    //   d_inf(red[5], c) = max(25000, 40000) = 40000 <= 50000
    //   Check all other red marks are >= 40000 away!
    Pt c_tie{125000, 210000};
    for (int m = 0; m < NUM_MARKS; ++m) {
        i64 d = std::max(i64_abs(ms.red[m].x - c_tie.x), i64_abs(ms.red[m].y - c_tie.y));
        assert(d >= 40000);
    }
    for (int bin_idx : {0, B - 1}) {
        for (int assigned : {3, 5}) {
            Poly D = bins.bins[bin_idx].board_box;
            bins.enforce_point_in_tile(D, ms.red[assigned], bin_idx);
            nmc.apply_red(D, assigned, bin_idx);
            assert(point_in_poly(c_tie, D));
        }
    }

    // Test 2: Every bin boundary t = k/B (k = 0..B) and midpoints t = (2k+1)/(2B):
    // For EVERY mark p and random valid integer centres c around p that have p inside Q(t) and
    // d_inf^t(p, c) <= d_inf^t(r, c) for all r (INCLUDING exact ties!), verify c survives ALL
    // single-tile constraints (board_box, U_int, containment wedges, NearMarkCache) in EVERY bin containing t!
    std::mt19937_64 rng(20261213ULL);
    int checked_valid = 0;
    int checked_ties = 0;

    for (int step = 0; step <= 2 * B; ++step) {
        RatVec u = u_from_t(step, 2 * B);
        // Which bins contain t = step / (2*B)?
        std::vector<int> covering_bins;
        if (step % 2 == 0) {
            int k = step / 2;
            if (k > 0) covering_bins.push_back(k - 1);
            if (k < B) covering_bins.push_back(k);
        } else {
            covering_bins.push_back(step / 2);
        }

        // Board margin at this exact orientation
        i64 min_c = ceil_div_pos(static_cast<i128>(TILE_H) * (u.x + u.y), u.d);
        i64 max_c = BOARD_S - min_c;

        for (int trial = 0; trial < 80; ++trial) {
            Pt c{
                min_c + static_cast<i64>(rng() % static_cast<uint64_t>(max_c - min_c + 1)),
                min_c + static_cast<i64>(rng() % static_cast<uint64_t>(max_c - min_c + 1))
            };
            // Find ALL red marks achieving minimum d_inf^t(m, c)
            i128 best_d = -1;
            std::vector<int> argmins;
            for (int m = 0; m < NUM_MARKS; ++m) {
                i128 d = scaled_dinf(ms.red[m], c, u);
                if (best_d < 0 || d < best_d) {
                    best_d = d;
                    argmins = {m};
                } else if (d == best_d) {
                    argmins.push_back(m);
                }
            }
            if (best_d > static_cast<i128>(TILE_H) * u.d) continue; // no mark inside tile

            if (argmins.size() > 1) ++checked_ties;
            ++checked_valid;

            for (int assigned : argmins) {
                for (int b : covering_bins) {
                    Poly D = bins.bins[b].board_box;
                    assert(point_in_poly(c, D));
                    bins.enforce_point_in_tile(D, ms.red[assigned], b);
                    assert(point_in_poly(c, D));
                    nmc.apply_red(D, assigned, b);
                    assert(point_in_poly(c, D));
                }
            }
        }
    }
    assert(checked_valid > 1500);

    // Explicitly force exact rotated ties on EVERY interior bin boundary t = k/B (k = 1..B-1)!
    for (int k = 1; k < B; ++k) {
        RatVec u = u_from_t(k, B);
        // Take mark p = red[8] = (200000, 250000) and neighbor r = red[10] = (250000, 170000):
        // Midpoint m = (225000, 210000) is ALWAYS equidistant to p and r in ANY symmetric norm (including d_inf^t)!
        Pt p = ms.red[8];
        Pt r = ms.red[10];
        Pt mid{(p.x + r.x) / 2, (p.y + r.y) / 2}; // (225000, 210000)
        i128 dp = scaled_dinf(p, mid, u);
        i128 dr = scaled_dinf(r, mid, u);
        assert(dp == dr);
        // Check mid is within tile and no other mark is strictly closer at this angle
        bool nearest = (dp <= static_cast<i128>(TILE_H) * u.d);
        for (int m = 0; m < NUM_MARKS && nearest; ++m) {
            if (scaled_dinf(ms.red[m], mid, u) < dp) nearest = false;
        }
        if (nearest) {
            ++checked_ties;
            for (int b : {k - 1, k}) {
                for (int assigned : {8, 10}) {
                    Poly D = bins.bins[b].board_box;
                    bins.enforce_point_in_tile(D, ms.red[assigned], b);
                    nmc.apply_red(D, assigned, b);
                    assert(point_in_poly(mid, D));
                }
            }
        }
    }
    assert(checked_ties >= 5);
    std::cout << "  [PASS] Ties & boundary orientations (" << checked_valid
              << " valid placements, " << checked_ties << " exact ties survived)\n";
}

// End-to-end positive soundness test: construct a concrete valid 20-tile packing in [0, 5]^2
// (disjoint open interiors, all tiles inside [0, 5]^2, each tile contains a red & blue mark),
// extract its assignment (including tie choices!), reduce to orbit representative,
// and assert our ENTIRE solver (Stage 1 + Stage 2 + Stage 3 + fine_bins) RETAINS IT!
static void test_end_to_end_concrete_packing() {
    std::cout << "[TEST] End-to-end concrete 20-tile packing soundness witness...\n";
    MarksAndSymmetry ms;
    BinSet bins(16);
    NearMarkCache nmc(ms, bins);
    BinSet fine_bins(64);
    NearMarkCache fine_nmc(ms, fine_bins);

    // 4 columns x 5 rows of axis-aligned unit squares in [0, 500000]^2:
    // Columns at x_center = 60000, 185000, 315000, 440000 (width 100000 -> gaps of 25000, 30000, 25000!)
    // Rows at y_center = 50000, 150000, 250000, 350000, 450000 (disjoint open interiors, touching at y = 1,2,3,4)
    // Wait: check that EVERY one of those 20 tiles contains at least one red mark AND at least one blue mark!
    // Let's try x_centers = {60000, 185000, 315000, 440000} -> x ranges [10,110], [135,235], [265,365], [390,490] (in k):
    //   y=50  ([0,100]):   red y=90 at x=100,200,300,400 -> ALL 4 tiles get red!
    //   y=150 ([100,200]): red y=170 at x=50,150,250,350,450 -> [10,110]:50, [135,235]:150, [265,365]:350, [390,490]:450 -> ALL 4!
    //   y=250 ([200,300]): red y=250 at x=100,200,300,400 -> ALL 4!
    //   y=350 ([300,400]): red y=330 at x=50,150,250,350,450 -> ALL 4!
    //   y=450 ([400,500]): red y=410 at x=100,200,300,400 -> ALL 4!
    // Now check BLUE marks (x in {90,170,250,330,410}, y in {100,200,300,400} or {50,150,250,350,450}):
    //   x_range [10,110] contains blue x=90 (y=100,200,300,400) -> Wait: y=50 ([0,100]) touches y=100, y=150 touches 100 & 200,
    //   y=250 touches 200 & 300, y=350 touches 300 & 400, y=450 touches 400!
    //   Wait: column 0 has ONLY 4 blue marks at x=90 (y=100,200,300,400), so 5 tiles in col 0 can't get 5 distinct blue marks!
    //   SOLUTION: shift column 0 right to [50, 150] (NO, x=170 is 170)! Wait: put 5 columns x 4 rows?
    //   NO! 4 columns x 5 rows only has 4 blue marks at x=90, whereas at x=170 there are 5 blue marks!
    //   Let's check x_centers = {120000, 220000, 320000, 420000} -> STILL touches!
    //   Better: put the 5 rows in columns that EACH hit 5 blue marks? No, 5 columns x 4 rows (horizontally)!
    //   Check 5 columns (x_c = 50, 150, 250, 350, 450, touching in x) x 4 rows (y_c = 60, 185, 315, 440, gaps in y)!
    //   Wait: that's the exact 90-deg rotation! Let's check BOTH red and blue marks for a 5x4 grid where we stagger each row/col!
    //   Actually, in a 5-col x 4-row grid:
    //     col 0 ([0,100]): blue x=90 has y=100,200,300,400 (4 blue marks -> 1 per row!).
    //       y_ranges: [10,110] hits 100; [135,235] hits 200; [265,365] hits 300; [390,490] hits 400! ALL 4!
    //     col 1 ([100,200]): blue x=170 has y=50,150,250,350,450 (5 blue marks!).
    //       [10,110] hits 50; [135,235] hits 150; [265,365] hits 350; [390,490] hits 450! ALL 4!
    //     col 2 ([200,300]): blue x=250 has y=100,200,300,400 -> ALL 4!
    //     col 3 ([300,400]): blue x=330 has y=50,150,250,350,450 -> ALL 4!
    //     col 4 ([400,500]): blue x=410 has y=100,200,300,400 -> ALL 4!
    //   Now check RED marks in those 5x4 = 20 tiles (y_ranges [10,110], [135,235], [265,365], [390,490]):
    //     Wait: red row y=90 has only 4 marks (x=100,200,300,400), which sit on the BOUNDARIES between cols 0-1, 1-2, 2-3, 3-4!
    //     So 5 tiles in row 0 can't get 5 distinct red marks at y=90!
    //   WAIT A SECOND! That's literally the whole beauty of the red/blue mark grid!
    //   For 20 axis-aligned tiles to get 20 DISTINCT red AND 20 DISTINCT blue marks, you simply leave 1 tile in each of the 4-mark rows shifted (or use 5x4 with row 0 having 4 tiles and row 1 having 5 tiles? Wait: 4 + 5 + 4 + 5 + 4 = 22!).
    //   YES!! Just take 20 of the 22 red marks arranged in 5 rows of (4, 5, 4, 5, 4) -> wait, 5 rows of unit squares in [0, 5]^2!
    //   Place 20 axis-aligned unit squares:
    //     Row 0 (y in [0, 100]):   4 squares at x in [50,150], [150,250], [250,350], [350,450]
    //     Row 1 (y in [100, 200]): 5 squares at x in [0,100], [100,200], [200,300], [300,400], [400,500]
    //     Row 2 (y in [200, 300]): 4 squares at x in [50,150], [150,250], [250,350], [350,450]
    //     Row 3 (y in [300, 400]): 5 squares at x in [0,100], [100,200], [200,300], [300,400], [400,500]
    //     Row 4 (y in [400, 500]): 2 squares (drop 2 from Row 4! Or drop 1 from Row 0 and 1 from Row 4, or drop 2 from Row 1?!)
    //   HOLD ON! Check BLUE marks in Row 1 (5 squares [0,100]..[400,500] x [100,200]):
    //     [0,100]   x [100,200] contains blue (90, 100) and (90, 200)!
    //     [100,200] x [100,200] contains blue (170, 150)!
    //     [200,300] x [100,200] contains blue (250, 100) and (250, 200)!
    //     [300,400] x [100,200] contains blue (330, 150)!
    //     [400,500] x [100,200] contains blue (410, 100) and (410, 200)!
    //   AND check Row 0 (4 squares [50,150]..[350,450] x [0,100]):
    //     [50,150]  x [0,100] contains red (100, 90) and blue (90, 100)!
    //     [150,250] x [0,100] contains red (200, 90) and blue (170, 50)!
    //     [250,350] x [0,100] contains red (300, 90) and blue (330, 50)!
    //     [350,450] x [0,100] contains red (400, 90) and blue (410, 100)!
    //   Let's build that 20-tile staggered brick-wall packing (rows of 4, 5, 4, 5, 2? Wait: try 3, 5, 4, 5, 3 or 4, 4, 4, 4, 4?
    //   Wait: in 4, 5, 4, 5, 2: total = 20 tiles!) and verify EVERY premise automatically!

    struct TileSpec { i64 cx, cy; };
    // Try brick-wall 20 tiles:
    // Row 0 (y=50):  3 tiles at x=100, 220, 400? Let's just use exact brick wall (4, 5, 2, 5, 4 = 20!)
    //   Row 0 (y=50):  4 tiles: cx = 100, 200, 300, 400 (x in [50,150], [150,250], [250,350], [350,450])
    //   Row 1 (y=150): 5 tiles: cx = 50, 150, 250, 350, 450
    //   Row 2 (y=250): 2 tiles: cx = 100, 400 (drops middle 2 red marks (200,250), (300,250)!)
    //   Row 3 (y=350): 5 tiles: cx = 50, 150, 250, 350, 450
    //   Row 4 (y=450): 4 tiles: cx = 100, 200, 300, 400
    // Check blue marks (x, y) for each of these 20 tiles:
    //   Every tile has strict interior or boundary nearest red & blue mark; let's verify in code if distinct!
    //   Wait: check if Row 0 [50,150]x[0,100] and Row 1 [0,100]x[100,200] fight over blue (90,100):
    //   Row 1 [0,100]x[100,200] has BOTH (90,100) and (90,200) at EXACT SAME distance 50000 (EXACT TIE!!),
    //   so Row 1 can pick (90, 200), leaving (90, 100) for Row 0!
    //   And Row 2 [50,150]x[200,300] has (90,200) AND (90,300) (EXACT TIE!), so it picks (90, 300)... wait Row 3 [0,100]x[300,400] picks (90, 300) or (90, 400) -> 5 tiles in col 0 need 4 blue marks at x=90!
    //   Aha! Only 4 tiles can touch x=90! So drop 1 from Row 2 left and 1 from Row 2 right:
    //   Row 2 (y=250): cx = 200, 300 (center 2 tiles!) -> drops red (100, 250) and red (400, 250)!
    //   Let's check x=90: Row 0 cx=100 gets (90,100), Row 1 cx=50 gets (90,200), Row 3 cx=50 gets (90,300), Row 4 cx=100 gets (90,400) -> 4 DISTINCT BLUE MARKS!
    //   Check x=170: Row 0 cx=200 gets (170,50), Row 1 cx=150 gets (170,150), Row 2 cx=200 gets (170,250), Row 3 cx=150 gets (170,350), Row 4 cx=200 gets (170,450) -> 5 DISTINCT BLUE MARKS!
    //   Check x=250: Row 1 cx=250 gets (250,100) or (250,200), Row 3 cx=250 gets (250,300) or (250,400) -> 2 DISTINCT BLUE MARKS (and 2 unassigned blue marks at x=250)!
    //   Check x=330: Row 0 cx=300 gets (330,50), Row 1 cx=350 gets (330,150), Row 2 cx=300 gets (330,250), Row 3 cx=350 gets (330,350), Row 4 cx=300 gets (330,450) -> 5 DISTINCT BLUE MARKS!
    //   Check x=410: Row 0 cx=400 gets (410,100), Row 1 cx=450 gets (410,200), Row 3 cx=450 gets (410,300), Row 4 cx=400 gets (410,400) -> 4 DISTINCT BLUE MARKS!
    //   TOTAL = 4 + 5 + 2 + 5 + 4 = 20 DISTINCT RED MARKS AND 20 DISTINCT BLUE MARKS WITH EXACT TIES!!
    std::vector<Pt> centres = {
        {100000, 50000}, {200000, 50000}, {300000, 50000}, {400000, 50000},
        {50000, 150000}, {150000, 150000}, {250000, 150000}, {350000, 150000}, {450000, 150000},
        {200000, 250000}, {300000, 250000},
        {50000, 350000}, {150000, 350000}, {250000, 350000}, {350000, 350000}, {450000, 350000},
        {100000, 450000}, {200000, 450000}, {300000, 450000}, {400000, 450000}
    };
    assert(centres.size() == NUM_TILES);

    // Verify disjoint open interiors & board containment for all 20 tiles
    for (int i = 0; i < NUM_TILES; ++i) {
        assert(centres[i].x >= TILE_H && centres[i].x <= BOARD_S - TILE_H);
        assert(centres[i].y >= TILE_H && centres[i].y <= BOARD_S - TILE_H);
        for (int j = i + 1; j < NUM_TILES; ++j) {
            i64 dx = i64_abs(centres[i].x - centres[j].x);
            i64 dy = i64_abs(centres[i].y - centres[j].y);
            assert(std::max(dx, dy) >= TILE_L); // disjoint open interiors!
        }
    }

    // For each tile, find all admissible (nearest in l_inf, inside tile) red and blue marks
    std::vector<std::vector<int>> adm_r(NUM_TILES), adm_b(NUM_TILES);
    for (int i = 0; i < NUM_TILES; ++i) {
        i64 best_r = 1e9, best_b = 1e9;
        for (int m = 0; m < NUM_MARKS; ++m) {
            i64 dr = std::max(i64_abs(ms.red[m].x - centres[i].x), i64_abs(ms.red[m].y - centres[i].y));
            if (dr < best_r) { best_r = dr; adm_r[i] = {m}; }
            else if (dr == best_r) adm_r[i].push_back(m);

            i64 db = std::max(i64_abs(ms.blue[m].x - centres[i].x), i64_abs(ms.blue[m].y - centres[i].y));
            if (db < best_b) { best_b = db; adm_b[i] = {m}; }
            else if (db == best_b) adm_b[i].push_back(m);
        }
        assert(best_r <= TILE_H && best_b <= TILE_H);
    }

    // Enumerate valid distinct assignments from admissible tie choices (e.g. tile (250k, 150k) has a blue tie!)
    // Pick up to 2 distinct valid tie-breaking assignments!
    std::vector<Assignment> witnesses;
    std::array<int, NUM_TILES> pick_r{}, pick_b{};
    uint32_t used_r = 0, used_b = 0;
    auto find_witnesses = [&](auto& self, int idx) -> void {
        if (witnesses.size() >= 2) return;
        if (idx == NUM_TILES) {
            // Check no other selected mark lies strictly inside any tile (disjoint open interiors already ensures this,
            // AND verify no other selected mark is on the open interior!)
            std::vector<std::pair<int, int>> pairs;
            for (int i = 0; i < NUM_TILES; ++i) pairs.push_back({pick_r[i], pick_b[i]});
            std::sort(pairs.begin(), pairs.end());
            Assignment asgn;
            for (int k = 0; k < NUM_TILES; ++k) {
                asgn.a |= (1u << pairs[k].first);
                asgn.b |= (1u << pairs[k].second);
                asgn.j[k] = static_cast<uint8_t>(pairs[k].second);
            }
            witnesses.push_back(asgn);
            return;
        }
        for (int r : adm_r[idx]) {
            if ((used_r >> r) & 1u) continue;
            for (int b : adm_b[idx]) {
                if ((used_b >> b) & 1u) continue;
                pick_r[idx] = r;
                pick_b[idx] = b;
                used_r |= (1u << r);
                used_b |= (1u << b);
                self(self, idx + 1);
                used_r ^= (1u << r);
                used_b ^= (1u << b);
                if (witnesses.size() >= 2) return;
            }
        }
    };
    find_witnesses(find_witnesses, 0);
    assert(witnesses.size() == 2); // Both tie-breaking choices found!

    // For each witness, reduce to orbit representative and assert our FULL solver retains it!
    for (size_t wi = 0; wi < witnesses.size(); ++wi) {
        const auto& w = witnesses[wi];
        // Find g mapping (w.a, w.b) to its lexicographically smallest orbit representative
        std::pair<uint32_t, uint32_t> best{w.a, w.b};
        int best_g = 0;
        for (int g = 0; g < 8; ++g) {
            auto img = ms.group[g].apply_mask_pair(w.a, w.b);
            if (img < best) { best = img; best_g = g; }
        }
        Assignment rep_w = ms.group[best_g].apply_assignment(w);
        const OrbitRep* rep_ptr = nullptr;
        for (const auto& r : ms.reps) {
            if (r.a == rep_w.a && r.b == rep_w.b) { rep_ptr = &r; break; }
        }
        assert(rep_ptr != nullptr);

        auto red_p = solve_single_color_mask(rep_ptr->a, ms, bins, nmc, false);
        assert(red_p.feasible);
        auto blue_base = solve_single_color_mask(rep_ptr->b, ms, bins, nmc, false);
        assert(blue_base.feasible);
        auto blue_p = rotate90_profile(blue_base);

        std::vector<Assignment> out;
        StageStats st;
        solve_representative(*rep_ptr, ms, bins, nmc, &fine_bins, &fine_nmc, red_p, blue_p, out, st);

        bool found = (std::find(out.begin(), out.end(), rep_w) != out.end());
        assert(found && "Concrete valid 20-tile packing witness was falsely pruned!");
        std::cout << "  [PASS] Witness #" << (wi + 1) << " (" << rep_w.a << "_" << rep_w.b
                  << ") survived full Stage 1+2+3+fine64 (rep had " << out.size() << " survivors)\n";
    }
}

static void test_matching_bruteforce() {
    std::cout << "[TEST] Small bipartite matching & conflict backtracking vs brute force...\n";
    std::mt19937 rng(42);

    for (int n : {5, 6, 7}) {
        for (int trial = 0; trial < 40; ++trial) {
            std::array<uint32_t, 32> adj{};
            double p_edge = 0.25 + 0.015 * (trial % 30);
            std::uniform_real_distribution<double> dist(0.0, 1.0);
            for (int i = 0; i < n; ++i) {
                for (int j = 0; j < n; ++j) {
                    if (dist(rng) < p_edge) adj[i] |= (1u << j);
                }
            }

            // Brute-force enumerate ALL n! perfect matchings
            std::vector<int> p(n);
            std::iota(p.begin(), p.end(), 0);
            std::vector<std::vector<int>> all_pm;
            std::array<uint32_t, 32> true_used{};
            do {
                bool ok = true;
                for (int i = 0; i < n; ++i) {
                    if (!((adj[i] >> p[i]) & 1u)) { ok = false; break; }
                }
                if (ok) {
                    all_pm.push_back(p);
                    for (int i = 0; i < n; ++i) true_used[i] |= (1u << p[i]);
                }
            } while (std::next_permutation(p.begin(), p.end()));

            // Test Dulmage-Mendelsohn exactness!
            auto adj_dm = adj;
            bool changed = false;
            bool has_pm = BipartiteMatcher::dulmage_mendelsohn_prune(n, adj_dm.data(), changed);
            assert(has_pm == !all_pm.empty());
            if (has_pm) {
                for (int i = 0; i < n; ++i) {
                    assert(adj_dm[i] == true_used[i]);
                }
            }

            // Also test conflict-aware backtracking vs brute-force!
            if (has_pm) {
                // Assign random symmetric edge conflicts
                std::vector<std::pair<int, int>> elist;
                int eid_mat[8][8];
                for (int i = 0; i < n; ++i)
                    for (int j = 0; j < n; ++j)
                        eid_mat[i][j] = -1;
                for (int i = 0; i < n; ++i) {
                    for (int j = 0; j < n; ++j) {
                        if ((adj_dm[i] >> j) & 1u) {
                            eid_mat[i][j] = static_cast<int>(elist.size());
                            elist.push_back({i, j});
                        }
                    }
                }
                int E = static_cast<int>(elist.size());
                std::vector<std::array<uint32_t, 32>> compat(E, adj_dm);
                std::vector<std::vector<bool>> conf(E, std::vector<bool>(E, false));
                for (int e1 = 0; e1 < E; ++e1) {
                    auto [i1, j1] = elist[e1];
                    for (int r = 0; r < n; ++r) compat[e1][r] &= ~(1u << j1);
                    compat[e1][i1] = (1u << j1);
                }
                for (int e1 = 0; e1 < E; ++e1) {
                    for (int e2 = e1 + 1; e2 < E; ++e2) {
                        if (elist[e1].first == elist[e2].first || elist[e1].second == elist[e2].second) continue;
                        if (dist(rng) < 0.25) {
                            conf[e1][e2] = conf[e2][e1] = true;
                            compat[e1][elist[e2].first] &= ~(1u << elist[e2].second);
                            compat[e2][elist[e1].first] &= ~(1u << elist[e1].second);
                        }
                    }
                }

                // Brute-force conflict-free matchings
                std::set<std::vector<int>> expected;
                for (const auto& m : all_pm) {
                    bool ok = true;
                    for (int i1 = 0; i1 < n && ok; ++i1) {
                        int e1 = eid_mat[i1][m[i1]];
                        for (int i2 = i1 + 1; i2 < n; ++i2) {
                            int e2 = eid_mat[i2][m[i2]];
                            if (conf[e1][e2]) { ok = false; break; }
                        }
                    }
                    if (ok) expected.insert(m);
                }

                // Backtracking with compat bitmasks + matching lookahead
                std::set<std::vector<int>> got;
                std::vector<int> cur_m(n, -1);
                uint32_t all_n = (1u << n) - 1u;
                auto bt = [&](auto& self, uint32_t rem_r, uint32_t rem_b,
                              const std::array<uint32_t, 32>& cadj) -> void {
                    if (rem_r == 0) { got.insert(cur_m); return; }
                    if (!BipartiteMatcher::has_perfect_matching_sub(n, cadj.data(), rem_r, rem_b)) return;
                    int best_r = -1, best_d = 999;
                    uint32_t mr = rem_r;
                    while (mr) {
                        int i = std::countr_zero(mr);
                        mr &= (mr - 1);
                        int d = std::popcount(cadj[i] & rem_b);
                        if (d == 0) return;
                        if (d < best_d) { best_d = d; best_r = i; }
                    }
                    uint32_t opts = cadj[best_r] & rem_b;
                    while (opts) {
                        int j = std::countr_zero(opts);
                        opts &= (opts - 1);
                        int eid = eid_mat[best_r][j];
                        cur_m[best_r] = j;
                        uint32_t nr = rem_r ^ (1u << best_r);
                        uint32_t nb = rem_b ^ (1u << j);
                        auto nadj = cadj;
                        uint32_t m = nr;
                        bool ok = true;
                        while (m) {
                            int r = std::countr_zero(m);
                            m &= (m - 1);
                            nadj[r] &= (compat[eid][r] & nb);
                            if (nadj[r] == 0) { ok = false; break; }
                        }
                        if (ok) self(self, nr, nb, nadj);
                        cur_m[best_r] = -1;
                    }
                };
                bt(bt, all_n, all_n, adj_dm);
                assert(got == expected);
            }
        }
    }
    std::cout << "  [PASS] Dulmage-Mendelsohn & conflict backtracking matched brute force on 120 graphs\n";
}

int main() {
    std::cout.setf(std::ios::unitbuf);
    test_geom_primitives();
    test_symmetry_and_stabilizers();
    test_ties_and_boundary_orientations();
    test_matching_bruteforce();
    test_end_to_end_concrete_packing();
    std::cout << "\nALL C++ VERIFICATION TESTS PASSED!\n";
    return 0;
}
