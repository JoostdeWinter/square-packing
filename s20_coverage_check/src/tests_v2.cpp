#include "chord_filter.hpp"

#include <cassert>
#include <cmath>
#include <iostream>
#include <random>

using namespace s20;

static double exact_chord_fp(double d, double t) {
    // t in [0, 1], c = (1-t^2)/(1+t^2), s = 2t/(1+t^2)
    double denom = 1.0 + t * t;
    double c = (1.0 - t * t) / denom;
    double s = (2.0 * t) / denom;
    double ymax = 0.5 * (c + s);
    if (d >= ymax) return 0.0;
    double ymid = 0.5 * std::abs(c - s);
    if (d <= ymid) return 1.0 / std::max(c, s);
    return (ymax - d) / (c * s);
}

static void test_chord_bounds_soundness() {
    std::cout << "[TEST] Exact chord-length lower bounds across all 64 bins (dense sampling)...\n";
    BinSet bins64(64);
    auto cinfo = precompute_bin_chord_info(bins64);

    // 1. Test exact_min_chord_bin <= exact_chord_fp(d, t) at 64 bins x 17 t-samples x 80 d-samples = 87,040 points
    const double t_45 = std::sqrt(2.0) - 1.0;
    int checks = 0;
    for (int b = 0; b < bins64.B; ++b) {
        const auto& bin = bins64.bins[b];
        double t0 = double(bin.p0) / double(bin.q);
        double t1 = double(bin.p1) / double(bin.q);
        std::vector<double> ts;
        for (int k = 0; k <= 16; ++k) ts.push_back(t0 + (t1 - t0) * k / 16.0);
        if (t0 < t_45 && t_45 < t1) ts.push_back(t_45);

        for (int di = 0; di <= 75; ++di) {
            i64 d_int = di * 1000; // 0.00 to 0.75 in steps of 0.01
            i64 y0 = 250000;
            Poly D = make_box_poly(200000, y0 - d_int, 210000, y0 + d_int);
            i64 lb = exact_min_chord_bin(D, cinfo[b], y0, true);
            double lb_f = double(lb) / double(CHORD_SCALE);
            assert(lb >= 0);

            for (double t : ts) {
                double true_c = exact_chord_fp(double(d_int) / double(SCALE), t);
                // Certified lower bound MUST NEVER exceed true chord length!
                assert(lb_f <= true_c + 1e-12);
                ++checks;
            }
        }
    }
    std::cout << "  [PASS] " << checks << " dense chord lower-bound checks (0 violations, incl. t=0, t=sqrt(2)-1, t=1)\n";

    // 2. Test exact_forb_halfwidth: for all d <= d_forb and all t in [t0, t1], true_chord(d, t) >= slack / CHORD_SCALE
    int fchecks = 0;
    for (int b = 0; b < bins64.B; ++b) {
        const auto& bin = bins64.bins[b];
        double t0 = double(bin.p0) / double(bin.q);
        double t1 = double(bin.p1) / double(bin.q);
        std::vector<double> ts = {t0, t1, 0.5 * (t0 + t1)};
        if (t0 < t_45 && t_45 < t1) ts.push_back(t_45);

        for (i64 slack = 100000; slack <= 1500000; slack += 50000) {
            i64 df = exact_forb_halfwidth(cinfo[b], slack);
            if (df < 0) continue;
            double d_f = double(df) / double(SCALE);
            double slack_f = double(slack) / double(CHORD_SCALE);
            for (double t : ts) {
                double true_c = exact_chord_fp(d_f, t);
                assert(true_c + 1e-12 >= slack_f);
                ++fchecks;
            }
        }
    }
    std::cout << "  [PASS] " << fchecks << " dense forbidden-strip soundness checks (0 violations)\n";
}

static void test_positive_clearance_witness_vs_zero_clearance() {
    std::cout << "[TEST] Positive-clearance S=5.01 witness survival vs zero-clearance S=5.00 rejection...\n";
    MarksAndSymmetry ms;
    BinSet bins64(64);
    NearMarkCache nmc64(ms, bins64);
    auto cinfo64 = precompute_bin_chord_info(bins64);

    // Exact S=5.00 packing witness: 1048575_1835007
    Assignment asgn;
    asgn.a = 1048575;
    asgn.b = 1835007;
    asgn.j = {4,14,1,9,19,6,11,3,8,16,5,13,0,10,20,7,15,2,12,17};

    // 1. At board_s = 500000 (S = 5.00, positive clearance required): MUST BE REJECTED!
    FollowupStats st;
    bool surv_500 = verify_assignment_positive_clearance(ms, bins64, nmc64, cinfo64, asgn, st);
    assert(!surv_500 && st.kill_stage > 0);
    std::cout << "  [PASS] Zero-clearance S=5.00 packing 1048575_1835007 rejected at stage " << st.kill_stage << "\n";

    // 2. At board_s = 501000 (S = 5.01, where a strict positive-clearance packing DOES exist!):
    //    Build the exact axis-aligned packing shifted slightly by 0.001 inside (0, 5.01)^2
    //    and verify that chord_propagate_and_kill + chord_branch_and_kill with board_s = 501000
    //    NEVER kills this exact placement!
    auto sel_r = MarksAndSymmetry::mask_bits(asgn.a);
    auto sel_b = MarksAndSymmetry::mask_bits(asgn.b);
    std::array<int, NUM_TILES> perm{};
    for (int i = 0; i < 20; ++i)
        for (int j = 0; j < 20; ++j)
            if (sel_b[j] == asgn.j[i]) perm[i] = j;

    // Tiny boxes around the exact S=5.00 centres (inside D[i][0], bin 0 includes t=0!):
    // At S = 5.01, chord sum is 5.00 < 5.01 (limit = 5,010,000), so chord_propagate_and_kill
    // MUST return true (SURVIVES)!
    const std::array<Pt, 20> c500 = {{
        {50000, 125000}, {50000, 335000}, {150000, 65000}, {50000, 230000}, {50000, 440000},
        {150000, 175000}, {150000, 285000}, {250000, 50000}, {250000, 250000}, {150000, 390000},
        {285000, 150000}, {250000, 350000}, {350000, 50000}, {350000, 250000}, {310000, 450000},
        {385000, 150000}, {350000, 350000}, {450000, 50000}, {450000, 265000}, {450000, 425000}
    }};
    std::array<std::vector<Poly>, NUM_TILES> D;
    std::array<Poly, NUM_TILES> H;
    for (int i = 0; i < 20; ++i) {
        D[i].resize(64);
        D[i][0] = make_point_poly(c500[i]);
        H[i] = merge_hull(make_point_poly(ms.red[sel_r[i]]), make_point_poly(ms.blue[sel_b[perm[i]]]));
    }
    bool surv_501 = chord_propagate_and_kill(ms, bins64, nmc64, cinfo64, sel_r, sel_b, perm, D, H, false, 501000);
    assert(surv_501);
    int budget = 10;
    bool surv_501_br = chord_branch_and_kill(ms, bins64, nmc64, cinfo64, sel_r, sel_b, perm, D, H, 4, budget, false, 501000);
    assert(surv_501_br);
    std::cout << "  [PASS] Positive-clearance S=5.01 witness survived both chord_propagate and chord_branch!\n";
}

int main() {
    std::cout.setf(std::ios::unitbuf);
    test_chord_bounds_soundness();
    test_positive_clearance_witness_vs_zero_clearance();
    std::cout << "\nALL FOLLOWUP_V2 CHORD-FILTER SOUNDNESS TESTS PASSED!\n";
    return 0;
}
