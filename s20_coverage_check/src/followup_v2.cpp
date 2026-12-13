#include "chord_filter.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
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
    if (!GetProcessTimes(GetCurrentProcess(), &create_t, &exit_t, &kernel_t, &user_t)) return 0.0;
    auto to_sec = [](const FILETIME& ft) -> double {
        uint64_t v = (static_cast<uint64_t>(ft.dwHighDateTime) << 32) | ft.dwLowDateTime;
        return static_cast<double>(v) * 1e-7;
    };
    return to_sec(kernel_t) + to_sec(user_t);
}
#else
#include <sys/resource.h>
static double get_process_cpu_seconds() {
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
    return ru.ru_utime.tv_sec + ru.ru_utime.tv_usec * 1e-6 +
           ru.ru_stime.tv_sec + ru.ru_stime.tv_usec * 1e-6;
}
#endif

using namespace s20;

int main(int argc, char** argv) {
    std::cout.setf(std::ios::unitbuf);

    std::string in_path = "frozen_v1/L_prime.txt";
    std::string out_assignments = "followup_v2/L_prime_v2.txt";
    std::string out_counts = "followup_v2/rep_counts_v2.csv";
    std::string out_log = "followup_v2/run_v2.log";
    int num_threads = 16;
    int branch_depth = 4;
    int branch_budget = 6;
    int prog_step = 1000;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--in" && i + 1 < argc) in_path = argv[++i];
        else if (arg == "--out-assignments" && i + 1 < argc) out_assignments = argv[++i];
        else if (arg == "--out-counts" && i + 1 < argc) out_counts = argv[++i];
        else if (arg == "--out-log" && i + 1 < argc) out_log = argv[++i];
        else if (arg == "--threads" && i + 1 < argc) num_threads = std::stoi(argv[++i]);
        else if (arg == "--depth" && i + 1 < argc) branch_depth = std::stoi(argv[++i]);
        else if (arg == "--budget" && i + 1 < argc) branch_budget = std::stoi(argv[++i]);
        else if (arg == "--progress" && i + 1 < argc) prog_step = std::stoi(argv[++i]);
        else {
            std::cerr << "Unknown argument: " << arg << "\n";
            return 1;
        }
    }

    auto wall_start = std::chrono::steady_clock::now();
    double cpu_start = get_process_cpu_seconds();

    MarksAndSymmetry ms;
    BinSet bins64(64);
    NearMarkCache nmc64(ms, bins64);
    auto cinfo64 = precompute_bin_chord_info(bins64);

    std::vector<Assignment> rows;
    {
        std::ifstream fin(in_path);
        check_abort(fin.good(), "failed to open input L' file");
        std::string line;
        while (std::getline(fin, line)) {
            if (line.empty()) continue;
            std::istringstream iss(line);
            std::string ab;
            iss >> ab;
            auto us = ab.find('_');
            check_abort(us != std::string::npos, "bad mask format");
            Assignment a;
            a.a = static_cast<uint32_t>(std::stoul(ab.substr(0, us)));
            a.b = static_cast<uint32_t>(std::stoul(ab.substr(us + 1)));
            for (int k = 0; k < NUM_TILES; ++k) {
                int x = -1;
                iss >> x;
                check_abort(x >= 0 && x < NUM_MARKS, "bad blue index");
                a.j[k] = static_cast<uint8_t>(x);
            }
            rows.push_back(a);
        }
    }

    auto wall_after_init = std::chrono::steady_clock::now();
    double cpu_after_init = get_process_cpu_seconds();

    std::cout << "Followup v2: filtering " << rows.size() << " rows from " << in_path
              << " uniformly (no access to L) on " << num_threads << " threads...\n";

    std::vector<uint8_t> survived(rows.size(), 0);
    std::vector<int> kill_stage(rows.size(), 0);
    std::atomic<size_t> next_idx{0}, done_cnt{0};
    std::array<std::atomic<uint64_t>, 6> stage_counts{};
    for (auto& c : stage_counts) c.store(0);

    {
        std::vector<std::thread> workers;
        for (int th = 0; th < num_threads; ++th) {
            workers.emplace_back([&]() {
                while (true) {
                    size_t idx = next_idx.fetch_add(1);
                    if (idx >= rows.size()) break;
                    FollowupStats st;
                    bool ok = verify_assignment_positive_clearance(
                        ms, bins64, nmc64, cinfo64, rows[idx], st, branch_depth, branch_budget);
                    survived[idx] = ok ? 1 : 0;
                    kill_stage[idx] = st.kill_stage;
                    stage_counts[st.kill_stage].fetch_add(1);
                    size_t d = done_cnt.fetch_add(1) + 1;
                    if (d % static_cast<size_t>(prog_step) == 0 || d == rows.size()) {
                        double dt = std::chrono::duration<double>(
                            std::chrono::steady_clock::now() - wall_after_init).count();
                        std::cout << "  progress: " << d << " / " << rows.size()
                                  << " (" << std::fixed << std::setprecision(1) << dt << " s)"
                                  << " | surv=" << stage_counts[0].load()
                                  << " k1=" << stage_counts[1].load()
                                  << " k2=" << stage_counts[2].load()
                                  << " k3=" << stage_counts[3].load()
                                  << " k4=" << stage_counts[4].load()
                                  << " k5=" << stage_counts[5].load() << "\n";
                    }
                }
            });
        }
        for (auto& w : workers) w.join();
    }

    auto wall_after_filter = std::chrono::steady_clock::now();
    double cpu_after_filter = get_process_cpu_seconds();

    // Deterministic sorted surviving output
    std::vector<Assignment> out_rows;
    std::map<std::pair<uint32_t, uint32_t>, int> in_per_rep, surv_per_rep;
    for (size_t idx = 0; idx < rows.size(); ++idx) {
        auto key = std::make_pair(rows[idx].a, rows[idx].b);
        in_per_rep[key] += 1;
        if (survived[idx]) {
            out_rows.push_back(rows[idx]);
            surv_per_rep[key] += 1;
        }
    }
    std::sort(out_rows.begin(), out_rows.end());

    {
        std::ofstream fout(out_assignments);
        check_abort(fout.good(), "failed to open out_assignments");
        for (const auto& a : out_rows) {
            fout << MarksAndSymmetry::format_assignment(a) << "\n";
        }
    }

    {
        std::ofstream fcnt(out_counts);
        check_abort(fcnt.good(), "failed to open out_counts");
        fcnt << "rep_idx,a,b,orbit_size,frozen_v1_survivors,followup_v2_survivors\n";
        for (size_t r = 0; r < ms.reps.size(); ++r) {
            const auto& rep = ms.reps[r];
            auto key = std::make_pair(rep.a, rep.b);
            int c1 = in_per_rep.count(key) ? in_per_rep[key] : 0;
            int c2 = surv_per_rep.count(key) ? surv_per_rep[key] : 0;
            fcnt << r << "," << rep.a << "," << rep.b << "," << rep.orbit_size << "," << c1 << "," << c2 << "\n";
        }
    }

    auto wall_end = std::chrono::steady_clock::now();
    double cpu_end = get_process_cpu_seconds();
    auto dur_s = [](auto a, auto b) { return std::chrono::duration<double>(b - a).count(); };

    std::ostringstream log_ss;
    log_ss << std::fixed << std::setprecision(4);
    log_ss << "=== s(20) = 5 Disclosed Post-L Follow-Up (followup_v2) Log ===\n";
    log_ss << "Status                    : COMPLETE (0 unresolved branches outside surviving L'_v2)\n";
    log_ss << "Input                     : " << in_path << " (" << rows.size() << " rows)\n";
    log_ss << "Parameters                : SCALE=" << SCALE << " B_fine=64 CHORD_SCALE=" << CHORD_SCALE
           << " depth=" << branch_depth << " budget=" << branch_budget
           << " threads=" << num_threads << "\n";
    log_ss << "Pass 1 killed (prop64)    : " << stage_counts[1].load() << "\n";
    log_ss << "Pass 2 killed (chord64)   : " << stage_counts[2].load() << "\n";
    log_ss << "Pass 3 killed (disj+chord): " << stage_counts[3].load() << "\n";
    log_ss << "Pass 4 killed (branch64)  : " << stage_counts[4].load() << "\n";
    log_ss << "Pass 5 killed (branch+disj): " << stage_counts[5].load() << "\n";
    log_ss << "TOTAL SURVIVORS |L'_v2|   : " << out_rows.size()
           << " over " << surv_per_rep.size() << " mask pairs\n";
    log_ss << "Timing (wall seconds)     : total=" << dur_s(wall_start, wall_end)
           << " init=" << dur_s(wall_start, wall_after_init)
           << " filter=" << dur_s(wall_after_init, wall_after_filter)
           << " io=" << dur_s(wall_after_filter, wall_end) << "\n";
    log_ss << "Timing (CPU seconds)      : total=" << (cpu_end - cpu_start)
           << " init=" << (cpu_after_init - cpu_start)
           << " filter=" << (cpu_after_filter - cpu_after_init)
           << " io=" << (cpu_end - cpu_after_filter) << "\n";

    {
        std::ofstream flog(out_log);
        check_abort(flog.good(), "failed to open out_log");
        flog << log_ss.str();
    }
    std::cout << "\n" << log_ss.str();
    return 0;
}
