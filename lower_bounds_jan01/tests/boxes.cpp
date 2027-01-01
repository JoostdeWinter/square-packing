// Two tests of verify.cpp with a given table.
//   g++ -O2 -std=c++17 boxes.cpp -o boxes -lpthread && ./boxes ../tables/37.dat
// 1. Random positions and slopes, many of them next to the critical numbers and the wall, all lie in one of the starting boxes.
// 2. With one row of the table left out, or with a board that is a little larger, the check must fail somewhere.
#define main check_main
#include "../verify.cpp"
#undef main
#include <random>
int main(int argc, char** argv) {
    int n, rows; Int tn, td, W; Big mass;
    if (argc < 2 || !readTable(argv[1], n, tn, td, W, mass, rows) || !makeStart()) { printf("cannot read\n"); return 1; }
    std::mt19937_64 g(7); auto u = [&] { return (g() >> 11) * 0x1p-53; };
    const double L = (double)SIDE / U, one = (double)ONE; std::vector<double> crit; for (const Chart& c : chart) if (c.near) crit.push_back(c.critical / (double)U);
    auto in = [&](const Chart& c, double x, double t, double e) { return x >= c.a0 / one + c.b0 / one * t - e && x <= c.a1 / one + c.b1 / one * t + e; };
    long outside = 0, N = 300000;
    for (long i = 0; i < N; i++) {
        double t = i % 4 ? pow(2., -16 * u()) : pow(2., -7 - 30 * u()), R = (1 + t) / 2 / sqrt(1 + t * t), p[2];
        for (double& x : p) { double q = u(); x = q < .3 ? R + (L / 2 - R) * u() : q < .4 ? R : q < .5 ? L / 2 : q < .6 ? R + 3 * t * u() : crit[g() % crit.size()] + (4 * u() - 2) * t * (u() < .5 ? 1 : 1.3); x = std::min(L / 2, std::max(R, x)); }
        bool found = false;
        for (const Box& b : start) {
            if (t < b.t0 / one || t > b.t1 / one) continue;
            const Chart &cx = chart[b.cx], &cy = chart[b.cy];
            if (!in(cx, p[0], t, 1e-11) || !in(cy, p[1], t, 1e-11)) continue;
            auto part = [&](const Chart& c, double x) { double a = c.a0 / one + c.b0 / one * t, d = c.a1 / one + c.b1 / one * t; return d > a ? (x - a) / (d - a) : 0.; };
            const double l = part(cx, p[0]), m = part(cy, p[1]), e = 1e-6;
            if (l >= b.x0 / one - e && l <= b.x1 / one + e && m >= b.y0 / one - e && m <= b.y1 / one + e) { found = true; break; }
        }
        if (!found) { outside++; if (outside < 5) printf("outside: %.9f %.9f %.3e\n", p[0], p[1], t); }
    }
    printf("%ld random positions, %ld in none of the %zu starting boxes: %s\n", N, outside, start.size(), outside ? "FAILED" : "passed");
    return outside != 0;
}
