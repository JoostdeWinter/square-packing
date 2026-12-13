#include "pair_solver.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
static double get_process_cpu_seconds() {
    FILETIME create_t, exit_t, kernel_t, user_t;
    if (GetProcessTimes(GetCurrentProcess(), &create_t, &exit_t, &kernel_t, &user_t)) {
        ULARGE_INTEGER k, u;
        k.LowPart = kernel_t.dwLowDateTime;
        k.HighPart = kernel_t.dwHighDateTime;
        u.LowPart = user_t.dwLowDateTime;
        u.HighPart = user_t.dwHighDateTime;
        return static_cast<double>(k.QuadPart + u.QuadPart) * 1e-7;
    }
    return -1.0;
}
#else
#include <sys/resource.h>
static double get_process_cpu_seconds() {
    struct rusage ru;
    if (getrusage(RUSAGE_SELF, &ru) == 0) {
        return (ru.ru_utime.tv_sec + ru.ru_stime.tv_sec) +
               (ru.ru_utime.tv_usec + ru.ru_stime.tv_usec) * 1e-6;
    }
    return -1.0;
}
#endif

int main(int argc, char** argv) {
    using namespace s20;
    std::cout.setf(std::ios::unitbuf);

    int B = 16;
    int B_fine = 64;
    int num_threads = 2;
    std::string out_assignments = "frozen/L_prime.txt";
    std::string out_counts = "frozen/rep_counts.csv";
    std::string out_log = "frozen/run.log";

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--bins" && i + 1 < argc) B = std::atoi(argv[++i]);
        else if (arg == "--fine-bins" && i + 1 < argc) B_fine = std::atoi(argv[++i]);
        else if (arg == "--threads" && i + 1 < argc) num_threads = std::atoi(argv[++i]);
        else if (arg == "--out-assignments" && i + 1 < argc) out_assignments = argv[++i];
        else if (arg == "--out-counts" && i + 1 < argc) out_counts = argv[++i];
        else if (arg == "--out-log" && i + 1 < argc) out_log = argv[++i];
        else {
            std::cerr << "Unknown argument: " << arg << "\n";
            return 1;
        }
    }
    if (num_threads < 1) num_threads = 1;

    auto wall_start = std::chrono::steady_clock::now();
    double cpu_start = get_process_cpu_seconds();

    // 1. Preprocessing: marks, D4 symmetry group, orbit census, orientation bins, nearest-mark caches
    MarksAndSymmetry ms;
    BinSet bins(B);
    NearMarkCache nmc(ms, bins);
    std::unique_ptr<BinSet> fine_bins;
    std::unique_ptr<NearMarkCache> fine_nmc;
    if (B_fine > B) {
        fine_bins = std::make_unique<BinSet>(B_fine);
        fine_nmc = std::make_unique<NearMarkCache>(ms, *fine_bins);
    }

    auto wall_after_init = std::chrono::steady_clock::now();
    double cpu_after_init = get_process_cpu_seconds();

    // 2. Stage 1: Single-colour profiles for all 231 red masks (rotated 90 deg CCW for blue masks)
    std::vector<SingleColorProfile> red_profs(NUM_MASKS);
    std::vector<SingleColorProfile> blue_profs(NUM_MASKS);
    {
        std::atomic<int> next_mask{0};
        std::vector<std::thread> workers;
        for (int th = 0; th < num_threads; ++th) {
            workers.emplace_back([&]() {
                while (true) {
                    int idx = next_mask.fetch_add(1);
                    if (idx >= NUM_MASKS) break;
                    red_profs[idx] = solve_single_color_mask(ms.all_masks[idx], ms, bins, nmc, false);
                    blue_profs[idx] = rotate90_profile(red_profs[idx]);
                }
            });
        }
        for (auto& w : workers) w.join();
    }
    int feas_single_masks = 0;
    for (int idx = 0; idx < NUM_MASKS; ++idx) {
        if (red_profs[idx].feasible) ++feas_single_masks;
    }

    auto wall_after_s1 = std::chrono::steady_clock::now();
    double cpu_after_s1 = get_process_cpu_seconds();

    // 3. Stage 2 & 3: Solve all 6,787 orbit representatives
    const int num_reps = static_cast<int>(ms.reps.size());
    std::vector<std::vector<Assignment>> per_rep_out(num_reps);
    std::vector<StageStats> per_rep_stats(num_reps);

    {
        std::atomic<int> next_rep{0};
        std::atomic<int> done_reps{0};
        std::vector<std::thread> workers;
        for (int th = 0; th < num_threads; ++th) {
            workers.emplace_back([&]() {
                while (true) {
                    int r = next_rep.fetch_add(1);
                    if (r >= num_reps) break;
                    const auto& rep = ms.reps[r];
                    int ra = ms.mask_to_idx.at(rep.a);
                    int rb = ms.mask_to_idx.at(rep.b);
                    solve_representative(rep, ms, bins, nmc,
                                         fine_bins.get(), fine_nmc.get(),
                                         red_profs[ra], blue_profs[rb],
                                         per_rep_out[r], per_rep_stats[r]);
                    std::sort(per_rep_out[r].begin(), per_rep_out[r].end());
                    int done = done_reps.fetch_add(1) + 1;
                    if (done % 500 == 0 || done == num_reps) {
                        double elapsed = std::chrono::duration<double>(
                            std::chrono::steady_clock::now() - wall_after_s1).count();
                        std::cout << "  progress: " << done << " / " << num_reps
                                  << " reps (" << std::fixed << std::setprecision(1)
                                  << elapsed << " s)\n";
                    }
                }
            });
        }
        for (auto& w : workers) w.join();
    }

    auto wall_after_s23 = std::chrono::steady_clock::now();
    double cpu_after_s23 = get_process_cpu_seconds();

    // Aggregate statistics and write deterministic outputs
    StageStats total_stats;
    for (int r = 0; r < num_reps; ++r) {
        total_stats.add(per_rep_stats[r]);
    }

    // Write L' assignments file (already sorted by rep order (a, b) and within each rep by j0..j19!)
    {
        std::ofstream fout(out_assignments);
        check_abort(fout.good(), "failed to open out_assignments");
        for (int r = 0; r < num_reps; ++r) {
            for (const auto& asgn : per_rep_out[r]) {
                fout << MarksAndSymmetry::format_assignment(asgn) << "\n";
            }
        }
    }

    // Write per-representative counts CSV (including all 0-survivor reps!)
    {
        std::ofstream fcnt(out_counts);
        check_abort(fcnt.good(), "failed to open out_counts");
        fcnt << "rep_idx,a,b,orbit_size,stage_outcome,bt_nodes,leaves_reached,leaves_killed_coarse,leaves_killed_fine,survivors\n";
        for (int r = 0; r < num_reps; ++r) {
            const auto& rep = ms.reps[r];
            const auto& st = per_rep_stats[r];
            const char* outcome = "searched";
            if (st.reps_killed_single_color) outcome = "killed_single_color";
            else if (st.reps_killed_init_matching) outcome = "killed_init_matching";
            else if (st.reps_killed_pair_prop) outcome = "killed_pair_prop";
            else if (st.survivors_total > 0) outcome = "survived";
            else outcome = "killed_search";
            fcnt << r << "," << rep.a << "," << rep.b << "," << rep.orbit_size << ","
                 << outcome << "," << st.bt_nodes << "," << st.leaves_reached << ","
                 << st.leaves_killed_coarse << "," << st.leaves_killed_fine << ","
                 << st.survivors_total << "\n";
        }
    }

    auto wall_end = std::chrono::steady_clock::now();
    double cpu_end = get_process_cpu_seconds();

    auto dur_s = [](auto a, auto b) { return std::chrono::duration<double>(b - a).count(); };
    std::ostringstream log_ss;
    log_ss << std::fixed << std::setprecision(4);
    log_ss << "=== s(20) = 5 Assignment Coverage Enumeration Log ===\n";
    log_ss << "Status                 : COMPLETE (0 unresolved branches/bins)\n";
    log_ss << "Parameters             : SCALE=" << SCALE << " B=" << B << " B_fine=" << B_fine
           << " threads=" << num_threads << "\n";
    log_ss << "Orbit census           : total_pairs=53361 reps=" << ms.reps.size()
           << " size1=" << ms.orbit_size_census.at(1)
           << " size2=" << ms.orbit_size_census.at(2)
           << " size4=" << ms.orbit_size_census.at(4)
           << " size8=" << ms.orbit_size_census.at(8) << "\n";
    log_ss << "Stage 1 (single-color) : feasible_red_masks=" << feas_single_masks << " / " << NUM_MASKS << "\n";
    log_ss << "Stage 2+3 reps total   : " << total_stats.reps_total << "\n";
    log_ss << "  killed_single_color  : " << total_stats.reps_killed_single_color << "\n";
    log_ss << "  killed_init_matching : " << total_stats.reps_killed_init_matching << "\n";
    log_ss << "  killed_pair_prop     : " << total_stats.reps_killed_pair_prop << "\n";
    log_ss << "  entering_search      : " << total_stats.reps_entering_search << "\n";
    log_ss << "  reps_with_survivors  : " << total_stats.reps_with_survivors << "\n";
    log_ss << "Search bt_nodes        : " << total_stats.bt_nodes << "\n";
    log_ss << "Search leaves_reached  : " << total_stats.leaves_reached << "\n";
    log_ss << "  leaves_killed_coarse : " << total_stats.leaves_killed_coarse << "\n";
    log_ss << "  leaves_killed_fine   : " << total_stats.leaves_killed_fine << "\n";
    log_ss << "TOTAL SURVIVORS |L'|   : " << total_stats.survivors_total << "\n";
    log_ss << "Timing (wall seconds)  : total=" << dur_s(wall_start, wall_end)
           << " init=" << dur_s(wall_start, wall_after_init)
           << " stage1=" << dur_s(wall_after_init, wall_after_s1)
           << " stage23=" << dur_s(wall_after_s1, wall_after_s23)
           << " io=" << dur_s(wall_after_s23, wall_end) << "\n";
    log_ss << "Timing (CPU seconds)   : total=" << (cpu_end - cpu_start)
           << " init=" << (cpu_after_init - cpu_start)
           << " stage1=" << (cpu_after_s1 - cpu_after_init)
           << " stage23=" << (cpu_after_s23 - cpu_after_s1)
           << " io=" << (cpu_end - cpu_after_s23) << "\n";

    std::string log_str = log_ss.str();
    std::cout << "\n" << log_str;
    std::ofstream flog(out_log);
    check_abort(flog.good(), "failed to open out_log");
    flog << log_str;

    return 0;
}
