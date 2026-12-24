/* Random test of the geometry in Strip-Contraction.pdf, written separately from the programs in ../strip.
   For each count it draws tiles that lie near a wall in y and away from the walls in x. For each tile it solves (3) and (4)
   for the shifted centre Z and the angle theta. Then it measures the smallest slack in
     fit      the unit square at (Z, Y) with angle theta lies inside the stretched tile (pages 3 to 5)
     (5)      the bounds on R and delta
     saving   the stretched tile keeps the weight A_phi(Y) after the saving D is taken off (page 6)
     turn     the cost of the turn (7)
     average  the averaging step for one tile (pages 8 and 9)
   Equality occurs in (5) and for tiles without a turn. There the slack is 0 up to rounding.
   Usage: tiles strip.txt cases.txt tiles_per_count seed */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static double m[145], l[12], dj[145], k, w, d, beta, e, b, lam, a0, c1, c2;
static int cost[208];
static unsigned long long rs = 88172645463325252ULL;
static double rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (rs >> 11) * (1. / 9007199254740992.); }
static double h(double x) { double u = fmin((x - a0) / w, (k - a0 - x) / w); return u < 0 ? 0 : u > 1 ? 1 : u; }
static double Hint(double x) { /* integral of h from 0 to x */
  double y = x - a0, P = k - 2 * a0 - 2 * w;
  if (y <= 0) return 0;
  if (y <= w) return y * y / (2 * w);
  if (y <= w + P) return w / 2 + y - w;
  y -= w + P;
  return y >= w ? w + P : w / 2 + P + y - y * y / (2 * w);
}
static double Fm(double x) { return (1 - b) * x - e * Hint(x); }
static double Fi(double y) { /* inverse of F */
  double x = y;
  for (int i = 0; i < 60; i++) { double n = x - (Fm(x) - y) / (1 - b - e * h(x)); if (fabs(n - x) < 1e-15 * (1 + fabs(x))) return n; x = n; }
  return x;
}
static double above(double v, double s, double c) { /* area of a centred unit square above height v */
  double u = fabs(v), a = (c - s) / 2, D = (c + s) / 2, z = u <= a ? .5 - u / c : u >= D ? 0 : (D - u) * (D - u) / (2 * s * c);
  return v < 0 ? 1 - z : z;
}
static double chord(double v, double s, double c) { double u = fabs(v), a = (c - s) / 2, D = (c + s) / 2; return u <= a ? 1 / c : u >= D ? 0 : (D - u) / (s * c); }
static double A(double Y, double g) {
  double s = sin(g), c = cos(g), t = 0;
  for (int i = 0; i <= 144; i++) if (dj[i] != 0) t += dj[i] * above(i / 12. - Y, s, c);
  for (int i = 1; i < 12; i++) t += l[i] * chord(i - Y, s, c);
  return t;
}
static double X, H, delta, maxR;
static double balance(double Z, double th) { /* max R + min R */
  double c = cos(th), s = sin(th), a = c - s, u = 1 - s / c, D0 = 2 * (Fm(X) - Fm(Z)) / e, hi = -1e99, lo = 1e99;
  H = a < 1e-12 ? h(Z) : (Hint(Z + a / 2) - Hint(Z - a / 2)) / a;
  double q[4] = {-a, a, 2 * (a0 + u * H * w - Z), 2 * (k - a0 - u * H * w - Z)};
  for (int i = 0; i < 4; i++) if (q[i] >= -a && q[i] <= a) { double r = u * H * q[i] - D0 - 2 * (Hint(Z + q[i] / 2) - Hint(Z)); hi = fmax(hi, r); lo = fmin(lo, r); }
  delta = D0 + Hint(Z + a / 2) + Hint(Z - a / 2) - 2 * Hint(Z);
  maxR = fmax(hi, -lo);
  return hi + lo;
}
static double turned(double th, double *Z) { /* theta + arctan z */
  double lo = X - .02, hi = X + .02, s = sin(th), c = cos(th), a = c - s;
  for (int i = 0; i < 48; i++) { double q = (lo + hi) / 2; if (balance(q, th) > 0) hi = q; else lo = q; }
  *Z = (lo + hi) / 2; balance(*Z, th);
  return th + atan(e * H * s * a / (1 - b - e * H * c * a));
}
static const double gx[5] = {-.906179845938664, -.538469310105683, 0, .538469310105683, .906179845938664};
static const double gw[5] = {.236926885056189, .478628670499366, .568888888888889, .478628670499366, .236926885056189};
static double C, S, Y, FX, FY;
static double slice(double y) { /* what one horizontal slice of the stretched tile keeps after the saving */
  double q = Fm(y) - FY, p0 = (-.5 - S * q) / C, p1 = (.5 - S * q) / C;
  if (S > 1e-14) { p0 = fmax(p0, (C * q - .5) / S); p1 = fmin(p1, (C * q + .5) / S); } else if (fabs(q) > .5 + 1e-13) return 0;
  if (p1 <= p0) return 0;
  double x0 = Fi(FX + p0), x1 = Fi(FX + p1), t = x1 - x0 - e * (Hint(x1) - Hint(x0)), v = fmin(x1, c2) - fmax(x0, c1);
  if (v > 0) t -= b * v;
  return (1 - e * h(y) - (y > c1 && y < c2 ? b : 0)) * t;
}
static int cmp(const void *p, const void *q) { double x = *(const double *)p, y = *(const double *)q; return x < y ? -1 : x > y; }
static double kept(void) {
  double E = (C + S) / 2, G = (C - S) / 2, y0 = Fi(FY - E), y1 = Fi(FY + E), t = 0, br[300], o[6] = {Fi(FY - G), Fi(FY + G), a0, a0 + w, c1, Y};
  int n = 0;
  br[n++] = y0; br[n++] = y1;
  for (int i = 0; i <= 144; i++) if (i / 12. > y0 && i / 12. < y1) br[n++] = i / 12.;
  for (int i = 0; i < 6; i++) if (o[i] > y0 && o[i] < y1) br[n++] = o[i];
  for (double y = y0; y < y1; y += 1 / 40.) br[n++] = y;
  qsort(br, n, sizeof *br, cmp);
  for (int i = 0; i + 1 < n; i++) {
    double p = br[i], q = br[i + 1], M = (p + q) / 2, z = 0;
    if (q - p < 1e-14) continue;
    int r = (int)floor(M * 12);
    for (int j = 0; j < 5; j++) z += gw[j] * slice(M + gx[j] * (q - p) / 2);
    t += (r < 144 ? m[r] : 1) * z * (q - p) / 2;
  }
  for (int i = 1; i < 12; i++) if (l[i] > 0 && i >= y0 && i <= y1) t += l[i] * slice(i);
  return t;
}
int main(int argc, char **argv) {
  if (argc < 5) return 2;
  int N = atoi(argv[3]), K, J, bad = 0;
  rs += 1000003ULL * atoi(argv[4]);
  FILE *f = fopen(argv[1], "r");
  if (!f) return 2;
  for (int i = 0; i < 144; i++) if (fscanf(f, "%lf", &m[i]) != 1) return 2;
  for (int i = 0; i < 12; i++) if (fscanf(f, "%lf", &l[i]) != 1) return 2;
  for (int i = 0; i < 208; i++) if (fscanf(f, "%d", &cost[i]) != 1) return 2;
  fclose(f);
  dj[0] = m[0]; for (int i = 1; i < 144; i++) dj[i] = m[i] - m[i - 1]; dj[144] = 1 - m[143];
  if (!(f = fopen(argv[2], "r"))) return 2;
  while (fscanf(f, "%d %d %lf %lf %lf %lf", &K, &J, &w, &d, &beta, &e) == 6) {
    k = K; b = e * beta; lam = 1 - b - e; a0 = 12.82; c1 = 12 + 2 * d; c2 = k - 12 - 2 * d;
    double q = 1 / (w * lam), eps = 3 * e / (16 * w * w * lam) + e * (1 + beta) / (4 * w * lam);
    double fit = 1e9, five = 1e9, saving = 1e9, turn = 1e9, average = 1e9, shift = 0;
    for (int it = 0; it < N; it++) {
      double phi = rnd() * M_PI / 4;
      if (it % 5 == 1) phi = M_PI / 4 * (1 - pow(10, -1 - 4 * rnd()));
      if (it % 5 == 2) phi = pow(10, -1 - 4 * rnd());
      C = cos(phi); S = sin(phi);
      double E = (C + S) / 2, x0 = Fi(Fm(12) + E), y0 = E / (1 - b);
      X = x0 + rnd() * (it % 4 == 0 ? k - 2 * x0 : a0 + w + 1 - x0);
      if (it % 2) X = k - X;
      Y = it % 3 == 0 ? x0 - rnd() * .05 : y0 + rnd() * (x0 - y0);
      FX = Fm(X); FY = Fm(Y);
      double lo = fmax(0, phi - .02), hi = phi, Z;
      for (int i = 0; i < 44; i++) { double t = (lo + hi) / 2; if (turned(t, &Z) > phi) hi = t; else lo = t; }
      double th = (lo + hi) / 2;
      turned(th, &Z);
      double c = cos(th), s = sin(th), a = c - s, t = s / c, u = 1 - t, B0 = 0;
      shift = fmax(shift, fabs(Z - X));
      for (int i = 0; i <= 200; i++) { double r = i / 200., n = 1 - u * (1 - r); if (n > 0) B0 = fmax(B0, u * r * r * (1 - r) / n); }
      B0 *= a * a / (2 * w) * 1.0001;
      five = fmin(five, fmin(fmin(a * H, a * t * H + B0) - maxR, fmin(a * H, B0) - fabs(delta)));
      for (int i = 0; i <= 160; i++) for (int side = 0; side < 4; side++) {
        double T = -.5 + i / 160., p = side == 0 ? .5 : side == 1 ? -.5 : T, r = side < 2 ? T : side == 2 ? .5 : -.5;
        double U = Fm(Z + c * p - s * r) - FX, V = Fm(Y + s * p + c * r) - FY;
        fit = fmin(fit, .5 - fmax(fabs(U * C + V * S), fabs(V * C - U * S)));
      }
      if (it % 4 < 2) {
        double Ap = A(Y, phi);
        saving = fmin(saving, kept() - Ap);
        if (th > 1e-9 && phi > th) turn = fmin(turn, e * H * cost[(int)fmin(203, floor(Y * 16))] / 1000. / (lam - e) - (A(Y, th) - Ap));
      }
      if (H > 0 && a > 1e-6) {
        double mean = 0;
        for (int i = 0; i < 400; i++) { double z = -E + (i + .5) * E / 200; mean += chord(z, S, C) * h(Fi(FX + z)) * E / 200; }
        average = fmin(average, mean + eps + q / 8 * (chord(Fm(a0 + w) - FX, S, C) + chord(Fm(k - a0 - w) - FX, S, C)) - H);
      }
    }
    printf("n = %4d: %d tiles, smallest slack: fit %.1e, (5) %.0e, saving %.1e, turn %.0e, average %.1e. Largest shift %.4f, allowed %.4f.\n",
           K * K - 8 - J, N, fit, five, saving, turn, average, shift, 3 * e / (16 * w * lam));
    fflush(stdout);
    if (fit <= 0 || five < -1e-11 || saving < -1e-11 || turn < -1e-11 || average < 0 || shift > 3 * e / (16 * w * lam)) bad = 1;
  }
  puts(bad ? "FAILED" : "All tiles satisfy the inequalities.");
  return bad;
}
