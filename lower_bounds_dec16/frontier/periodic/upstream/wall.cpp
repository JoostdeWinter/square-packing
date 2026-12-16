#ifdef NDEBUG
#error "Keep assertions enabled for the wall checker"
#endif
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

using I = std::int64_t;
using W = __int128_t;
using std::max;
using std::min;
// Spatial, phase and half-angle coordinates in units 1/H.
#if MESH == 16
constexpr I K = 16, N = 116;
#elif MESH == 8
constexpr I K = 8, N = 42;
#else
#error "Build with -DMESH=8 or -DMESH=16"
#endif
constexpr I H = 1 << 24;
I U;
struct R {
  I v[K];
  W p[(3 * K + 1)] = {}, m[(3 * K + 1)] = {}; // primitive mass and twice first moment
  void init() {
    for (int j = 0; j < (3 * K); ++j) {
      I t = j * (H / K), z = t + H / K;
      p[j + 1] = p[j] + W(v[j % K]) * (z - t);
      m[j + 1] = m[j] + W(v[j % K]) * (z - t) * (z + t);
    }
  }
  W sum() const {
    W s = 0;
    for (auto a : v)
      s += a;
    return s;
  }
  I mx() const { return *std::max_element(v, v + K); }
  I mn(I x, I y) const {
    I z = v[K * x / H % K];
    for (int i = K * x / H + 1; i <= K * y / H; ++i)
      z = min(z, v[i % K]);
    return z;
  }
  W integral(I a, I b, I e) const {
    assert(0 <= a && a <= b && b <= 3 * H);
    int i = K * a / H, j = K * b / H;
    I A = i * (H / K), B = j * (H / K);
    return 2 * W(e) * (p[j] - p[i]) - m[j] + m[i] + W(v[j % K]) * (b - B) * (2 * e - b - B) -
           W(v[i % K]) * (a - A) * (2 * e - a - A);
  }
};
R rows[(N + K + 3)];
W J(int i, I x, I e) {
  I t = std::clamp(e, x, x + H);
  return rows[i - 1].integral(x, t, e) + rows[i].integral(t, x + H, e);
}
long long nodes = 0;
int i;
W gap;
I loss;
// Lower bound on the tile's mass surplus divided by sin(theta). All
// terms use units of 1/(2*U*H^2). Enclose x in [x,X], e in [z,Z] and
// the tangent of the half-angle in [q,Q].
W val(I x, I X, I z, I Z, I q, I Q) {
  auto s = [](I t, bool ceil) {
    I b = H * H + t * t;
    return I((2 * W(t) * H * H + (ceil ? b - 1 : 0)) / b);
  };
  I S = s(Q, true), r = s(q, false) - q; // sin_max, (sin-q)_min
  W base = gap * 2 * (H / K) * (H / K) * H / S;
  W dif = J(i, X, z) - J(i + K, x - S, Z - r);
  W surplus = 0;
  for (int n = i; n < i + K; n++) {
    I len = n == i || n == i + (K - 1) ? H / K - S - (S * Q + H - 1) / H : H / K;
    surplus += W(rows[n].mn(x - S, X)) * len;
  }
  return base + dif - W(S) * Q * loss + surplus * 2 * q;
}
bool certify(I x, I X, I z, I Z, I q, I Q) {
  ++nodes;
  if (z > X + H || Z < x - Q || (i == 1 && z > X))
    return true;
  if (val(x, X, z, Z, q, Q) >= 0)
    return true;
  I w = max({X - x, Z - z, 2 * (Q - q)});
  if (w <= 4) {
    std::cerr << "Failed i=" << i - 1 << " x=" << x / (double)H - 1
              << " lambda=" << (z - x) / (double)H << " q=" << q / (double)H
              << " margin=" << double(val(x, X, z, Z, q, Q)) / (2. * H * H * U) << "\n";
    return false;
  }
  I a = (x + X) / 2, b = (z + Z) / 2, c = (q + Q) / 2;
  if (X - x == w)
    return certify(x, a, z, Z, q, Q) && certify(a, X, z, Z, q, Q);
  if (Z - z == w)
    return certify(x, X, z, b, q, Q) && certify(x, X, b, Z, q, Q);
  return certify(x, X, z, Z, q, c) && certify(x, X, z, Z, c, Q);
}
int main(int argc, char **argv) {
  if (argc != 3)
    return 2;
  std::ifstream f(argv[1]);
  U = 10000000000LL;
  I skip;
  for (int k = 0; k < N * N; k++)
    f >> skip;
  assert(f && 0 < U && U <= 1000000000000LL);
  I limit = std::stoi(argv[2]);
  assert(1 <= limit && limit <= 24000);
  I Q = (H * limit + 999999) / 1000000;
  for (int r = 1; r <= (N + K + 1); r++) {
    for (int c = 0; c < K; c++) {
      I t = U;
      if (r <= N)
        f >> t;
      assert(f && t >= 0 && t <= 100 * U);
      if (r >= N)
        assert(t >= U);
      rows[r].v[c] = t;
    }
    for (int c = 0; c < (K / 2); c++)
      assert(rows[r].v[c] == rows[r].v[(K - 1) - c]);
    rows[r].init();
  }
  int nfail = 0;
  for (i = 1; i <= N; i++) {
    nodes = 0;
    gap = -(K * K) * W(U);
    for (int n = i; n < i + K; n++)
      gap += rows[n].sum();
    assert(gap >= 0);
    loss = max(rows[i - 1].mx(), rows[i].mx()) + 2 * max(rows[i + (K - 1)].mx(), rows[i + K].mx());
    bool ok = certify(H, 2 * H, H - Q, 3 * H, 0, Q);
    if (!ok)
      nfail++;
    std::cout << i - 1 << " " << ok << " " << nodes << std::endl;
  }
  std::cout << "Failed " << nfail << " rows\n";
  return nfail ? 1 : 0;
}
