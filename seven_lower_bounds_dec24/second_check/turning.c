/* Interval proof of the cost table on page 7 of Strip-Contraction.pdf, written separately from strip/turn.py.
   Variables: the height Y of the tile centre above the wall, and the angle of the tile.
   For every height bin of width 1/16 and every admissible angle it bounds
     sum over i of d_i K(i/12 - Y) + sum over i of l_i L(i - Y)
   from above and compares the bound with the listed cost of the bin.
   Double precision, with an outward slack of 1e-11 for each term and 1e-9 for each sum. Rounding stays below 1e-13.
   Usage: turning strip.txt */
#include <stdio.h>
#include <math.h>
static double m[145], l[12], d[145];
static int cost[208];
static const double slack = 1e-11;
typedef struct { double lo, hi; } range;

/* K at offsets x <= v <= y, 0 <= x, for sines in [s0,s1], cosines in [c1,c0] and sums c+s in [B0,B1] */
static range K(double x, double y, double s0, double s1, double c0, double c1, double B0, double B1) {
  double a0 = fmax(0, c1 - s1), a1 = c0 - s0, t0 = s0 / c0, t1 = fmin(1, s1 / c1);
  range r = {1e9, -1e9};
  if (2 * x <= a1 + slack) { /* the horizontal cut meets two opposite sides */
    r.lo = fmin(r.lo, a0 * t0 * t0 * x);
    r.hi = fmax(r.hi, a1 * t1 * t1 * fmin(y, a1 / 2 + slack));
  }
  if (2 * y >= B0 - slack) { r.lo = fmin(r.lo, 0); r.hi = fmax(r.hi, 0); } /* the cut misses the tile */
  if (2 * x <= B1 + slack && 2 * y >= a0 - slack) { /* the cut takes off a corner */
    double q0 = fmin(1, fmax(0, (B0 / 2 - y) / s1)), q1 = s0 > 1e-300 ? fmin(1, (B1 / 2 - x) / s0) : 1;
    if (q1 < q0) q1 = q0;
    double u0 = 1 + t0, u1 = 1 + t1, vertex = 1 / (2 * u0);
    double top = fmax(q0 * (u1 * q0 - 1), q1 * (u1 * q1 - 1));
    double low = vertex <= q0 ? q0 * (u0 * q0 - 1) : vertex >= q1 ? q1 * (u0 * q1 - 1) : -1 / (4 * u0);
    double f0 = a0 * a0 * t0 / 2, f1 = a1 * a1 * t1 / 2;
    r.hi = fmax(r.hi, top > 0 ? f1 * top : f0 * top);
    r.lo = fmin(r.lo, low < 0 ? f1 * low : f0 * low);
  }
  r.lo -= slack; r.hi += slack;
  return r;
}

/* largest value of L at distances x <= |v| <= y */
static double L(double x, double y, double s0, double s1, double c0, double c1, double B0, double B1) {
  double a0 = fmax(0, c1 - s1), a1 = c0 - s0, t0 = s0 / c0, t1 = fmin(1, s1 / c1), r = -1e9;
  if (2 * x <= a1 + slack) r = fmax(r, -a0 * t0 * t0);
  if (2 * y >= B0 - slack) r = fmax(r, 0);
  if (2 * x <= B1 + slack && 2 * y >= a0 - slack) {
    double q = s0 > 1e-300 ? fmax(0, fmin(1, (B1 / 2 - x) / s0)) : 1, z = 2 * (1 + t1) * q - 1;
    r = fmax(r, fmin(.5, z > 0 ? a1 * (1 - t0) / 2 * z : a0 * (1 - t1) / 2 * z));
  }
  return r + slack;
}

int main(int argc, char **argv) {
  FILE *f = argc > 1 ? fopen(argv[1], "r") : NULL;
  if (!f) return 2;
  for (int i = 0; i < 144; i++) if (fscanf(f, "%lf", &m[i]) != 1) return 2;
  for (int i = 0; i < 12; i++) if (fscanf(f, "%lf", &l[i]) != 1) return 2;
  for (int i = 0; i < 208; i++) if (fscanf(f, "%d", &cost[i]) != 1) return 2;
  fclose(f);
  d[0] = m[0]; for (int i = 1; i < 144; i++) d[i] = m[i] - m[i - 1]; d[144] = 1 - m[143];
  static double st[200000][4];
  long boxes = 0, accepted = 0;
  for (int j = 8; j < 204; j++) {
    double limit = cost[j] / 1000.;
    if (cost[j] == 0) {
      /* Bins of cost 0: only the drop in density at height 12 is within reach. The cut there takes off a corner with (1+t)r < 1, so the sum is at most 0. */
      double Y = j / 16.;
      if (!(d[144] <= 0 && Y - .7072 > 143. / 12 && Y - 12 > .62)) return 3;
      continue;
    }
    int n = 1;
    st[0][0] = j / 16.; st[0][1] = (j + 1) / 16.; st[0][2] = 0; st[0][3] = M_PI / 4;
    while (n) {
      n--;
      double y0 = st[n][0], y1 = st[n][1], g0 = st[n][2], g1 = st[n][3];
      double s0 = sin(g0), s1 = sin(g1), c0 = cos(g0), c1 = cos(g1), B0 = s0 + c0, B1 = s1 + c1, t = 0;
      boxes++;
      if (2 * y1 < B0 - slack) continue; /* the tile would cross the wall */
      for (int i = 0; i <= 144; i++) if (d[i] != 0) {
        double p = i / 12. - y1, q = i / 12. - y0; range r;
        if (p > .7072 || q < -.7072) continue;
        if (p >= 0) r = K(p, q, s0, s1, c0, c1, B0, B1);
        else if (q <= 0) { range z = K(-q, -p, s0, s1, c0, c1, B0, B1); r.lo = -z.hi; r.hi = -z.lo; }
        else { range z = K(0, fmax(-p, q), s0, s1, c0, c1, B0, B1); r.hi = fmax(z.hi, -z.lo); r.lo = -r.hi; }
        t += d[i] > 0 ? d[i] * r.hi : d[i] * r.lo;
      }
      for (int i = 1; i < 12; i++) if (l[i] > 0) {
        double p = i - y1, q = i - y0;
        if (p > .7072 || q < -.7072) continue;
        t += l[i] * L(p >= 0 ? p : q <= 0 ? -q : 0, fmax(fabs(p), fabs(q)), s0, s1, c0, c1, B0, B1);
      }
      if (t + 1e-9 <= limit) { accepted++; continue; }
      if ((y1 - y0 < 1e-9 && g1 - g0 < 1e-9) || n > 199990) { printf("NOT PROVED: bin %d, height %.9f, angle %.9f\n", j, y0, g0); return 1; }
      int v = y1 - y0 > g1 - g0; double z = v ? (y0 + y1) / 2 : (g0 + g1) / 2;
      st[n][0] = y0; st[n][1] = v ? z : y1; st[n][2] = g0; st[n][3] = v ? g1 : z; n++;
      st[n][0] = v ? z : y0; st[n][1] = y1; st[n][2] = v ? g0 : z; st[n][3] = g1; n++;
    }
  }
  printf("Cost table: all 196 height bins proved, %ld boxes, %ld accepted.\n", boxes, accepted);
  return 0;
}
