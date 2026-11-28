/* Four-parameter kappa machinery for the induction-curve paper. Shared verbatim by the R and
   Python front ends; every routine is a pure function of its arguments (fixed quadrature, fixed
   grids, deterministic Nelder-Mead), so parity between the fronts is byte-identical. */
#if defined(__clang__)
#pragma clang fp contract(off)
#elif defined(__GNUC__)
#pragma GCC optimize ("fp-contract=off")
#else
#pragma STDC FP_CONTRACT OFF
#endif

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "arck4.h"

/* ---------- small utilities ---------------------------------------------------------------- */
static int cmp_d(const void *a, const void *b) {
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}
static double med_of(double *buf, int m) {          /* buf is scratch, sorted in place */
  qsort(buf, (size_t)m, sizeof(double), cmp_d);
  return (m % 2) ? buf[m / 2] : 0.5 * (buf[m / 2 - 1] + buf[m / 2]);
}
static void gl01(int n, double *x01, double *w01) { /* Gauss-Legendre on [0,1] */
  for (int i = 0; i < n; i++) {
    double z = cos(M_PI * (i + 0.75) / (n + 0.5)), dz;
    for (int it = 0; it < 100; it++) {
      double p0 = 1.0, p1 = z;
      for (int k = 2; k <= n; k++) { double p2 = ((2*k-1)*z*p1 - (k-1)*p0)/k; p0 = p1; p1 = p2; }
      double dp = n * (z * p1 - p0) / (z * z - 1.0);
      dz = p1 / dp; z -= dz; if (fabs(dz) < 1e-15) break;
    }
    double p0 = 1.0, p1 = z;
    for (int k = 2; k <= n; k++) { double p2 = ((2*k-1)*z*p1 - (k-1)*p0)/k; p0 = p1; p1 = p2; }
    double dp = n * (z * p1 - p0) / (z * z - 1.0);
    x01[i] = 0.5 * (z + 1.0);
    w01[i] = 1.0 / ((1.0 - z * z) * dp * dp);
  }
}

/* ---------- the family ---------------------------------------------------------------------- */
/* The four-parameter kappa is written
 *      F(x) = [ 1 - h y ]^(1/h),      y = [ 1 - k (x-mu)/sg ]^(1/k),
 * and BOTH exponents are singular at zero. The two limits are not degenerate cases to be avoided:
 * h -> 0 is the generalised extreme value distribution and k -> 0 within it is the Gumbel, and they
 * are the members this data actually wants. Evaluated literally the expressions fail silently
 * rather than loudly -- at h = 0 one gets 1 - h y = 1 and pow(1, inf) = 1, so the distribution
 * function comes back identically one for every argument, which is a valid double and a nonsense
 * distribution. The limits are therefore taken explicitly:
 *      k -> 0:   y = exp(-(x-mu)/sg)
 *      h -> 0:   F = exp(-y)
 * Both are approached continuously, so a hard switch inside the tolerance costs relative accuracy of
 * the order of the tolerance itself and nothing else. */
#define K4_EPS 1e-8

/* y = (1 - k (x-mu)/sg)^(1/k), and its base z, which the density needs separately */
static void k4_y(double x, double mu, double sg, double k, double *y, double *z) {
  double t = (x - mu) / sg;
  if (fabs(k) < K4_EPS) { *z = 1.0; *y = exp(-t); return; }
  double zz = 1.0 - k * t;
  *z = zz;
  *y = (zz <= 0.0) ? ((k > 0.0) ? 0.0 : HUGE_VAL) : exp(log(zz) / k);
}
static double k4_q(double u, double mu, double sg, double k, double h) {
  double w;                                   /* w = (1 - u^h)/h, the Gumbel reduced variate at h=0 */
  if (fabs(h) < K4_EPS) { if (u <= 0.0) return -HUGE_VAL; w = -log(u); }
  else                  w = (1.0 - pow(u, h)) / h;
  if (w <= 0.0) return (k > 0.0) ? mu + sg / k : HUGE_VAL;
  if (fabs(k) < K4_EPS) return mu - sg * log(w);
  return mu + (sg / k) * (1.0 - exp(k * log(w)));
}
double k4_F(double x, double mu, double sg, double k, double h) {
  double y, z; k4_y(x, mu, sg, k, &y, &z);
  if (!(y >= 0.0)) return 0.0;                /* catches the NaN as well as the negative */
  if (y == HUGE_VAL) return 0.0;
  if (fabs(h) < K4_EPS) return exp(-y);
  double u = 1.0 - h * y;
  if (u <= 0.0) return (h > 0.0) ? 0.0 : 1.0;
  return exp(log(u) / h);
}
static double k4_f(double x, double mu, double sg, double k, double h) {
  double y, z; k4_y(x, mu, sg, k, &y, &z);
  if (!(y > 0.0) || y == HUGE_VAL || z <= 0.0) return 0.0;
  double F = k4_F(x, mu, sg, k, h);
  if (F <= 0.0) return 0.0;
  /* z^(1/k - 1) = y/z, which stays finite as k -> 0 because z -> 1 there */
  return (1.0 / sg) * (y / z) * pow(F, 1.0 - h);
}

void arck4_q(const double *u, const int *nu, const double *mu, const double *sg,
             const double *k, const double *h, double *out) {
  for (int i = 0; i < *nu; i++) out[i] = k4_q(u[i], *mu, *sg, *k, *h);
}
void arck4_cdf(const double *x, const int *nx, const double *mu, const double *sg,
               const double *k, const double *h, double *out) {
  for (int i = 0; i < *nx; i++) out[i] = k4_F(x[i], *mu, *sg, *k, *h);
}
void arck4_pdf(const double *x, const int *nx, const double *mu, const double *sg,
               const double *k, const double *h, double *out) {
  for (int i = 0; i < *nx; i++) out[i] = k4_f(x[i], *mu, *sg, *k, *h);
}

/* ---------- theoretical L-moment ratios ------------------------------------------------------ */
/* log w(u), w = (1 - u^h)/h, from lu = log u and lv = log(1-u); accurate at both ends and at h = 0 */
static double k4_lw(double lu, double lv, double h) {
  if (lv < -36.0) return lv;                         /* u within 1e-16 of one: w = (1-u)(1 + O(1-u)) */
  double z = h * lu;
  if (fabs(z) < 1e-300) return log(-lu);
  if (z > 30.0) return z + log1p(-exp(-z)) - log(-h);          /* only for h < 0 */
  return log(-expm1(z) / h);
}
/* L-moments of the standardised member. After one integration by parts
 *      lambda_{r} = int_0^1 q(u) u(1-u) p_{r-2}(u) du,   r = 2, 3, 4,
 * and with u = 1/(1+exp(-s)), s = sinh(t), the integrand is analytic on a strip and decays like
 * exp(-rate |s|) with rate 1 + k on the right and 1 + min(0, h k) (1 + h or 1) on the left. The
 * trapezoid rule in t is then exponentially accurate, uniformly up to the edge of existence
 * (k > -1, h k > -1), where a Gauss rule on (0,1) is only algebraic because both ends of the
 * integrand are singular. `nodes` is the number of trapezoid nodes, at least 200. Ratios are NaN
 * where the moments do not exist. */
void arck4_tau34(const double *k, const double *h, const int *nodes, double *out) {
  double K = *k, H = *h;
  out[0] = out[1] = out[2] = out[3] = NAN;
  double rr = 1.0 + (K < 0.0 ? K : 0.0), rl = 1.0 + (H < 0.0 && H * K < 0.0 ? H * K : 0.0);
  if (!(rr > 0.0) || !(rl > 0.0) || !isfinite(H)) return;
  int n = *nodes < 200 ? 200 : *nodes;
  double tl = -asinh(45.0 / rl), tr = asinh(45.0 / rr), dt = (tr - tl) / (n - 1);
  double l1 = 0, l2 = 0, l3 = 0, l4 = 0;
  for (int i = 0; i < n; i++) {
    double t = tl + dt * i, s = sinh(t), wt = dt * cosh(t);
    double lu = s > 0.0 ? -log1p(exp(-s)) : s - log1p(exp(s)), lv = lu - s;
    double u = exp(lu), v = exp(lv), lw = k4_lw(lu, lv, H), luv = lu + lv;
    double e2 = wt * exp((K - 1.0) * lw + (H - 1.0) * lu + 2.0 * luv);
    l2 += e2; l3 += e2 * (u - v); l4 += e2 * (1.0 - 5.0 * u * v);
    if (fabs(K * lw) < 1.0) l1 += wt * exp(luv) * (K == 0.0 ? -lw : -expm1(K * lw) / K);
    else                    l1 += wt * (exp(luv) - exp(K * lw + luv)) / K;
  }
  out[0] = l3 / l2; out[1] = l4 / l2; out[2] = l1; out[3] = l2;
}

/* ---------- the running median of the package -----------------------------------------------
   ONE routine, used by every caller (presmoothing, the multiverse pipelines, the windowed L-moment
   match and the start heuristics). The window is w = 2h + 1; an even w is taken as w + 1 and a window
   longer than the series as the largest odd number not above n, both as stats::runmed does. Points
   h .. n-1-h get the median of y[i-h .. i+h]. The ends depend on `rule`:
     ARC_RM_TUKEY     (0) Tukey's end rule, exactly that of stats::runmed(endrule = "median")
                          (R's smoothEnds): for j = 1 .. h-1 the j-th point from either end is the median
                          of the 2j+1 values that reach that end (taken from the series with its ends
                          kept, which at those positions is the data itself), and the end point is
                          med3(y_1, s_2, s_2 - 2 (s_3 - s_2)), with the same arithmetic as R, so that the
                          two agree to the last bit. A monotone series comes back unchanged.
     ARC_RM_KEEP      (1) the first and last h points are returned unchanged (endrule = "keep").
     ARC_RM_TRUNCATED (2) the rule of arcstat 0.4.0 and earlier: the window is cut to the points available,
                          so it is not symmetric at the ends, and the median of what remains is taken (the
                          mean of the two middle values when that is even). Kept to reproduce old results
                          exactly; it pulls a monotone end towards the interior. Here, as in 0.4.0, the
                          window is not reduced when it exceeds n. (0.4.0 also took only the first 129
                          values of a window longer than 129; that defect is not reproduced.)
   y must be finite (the fronts refuse NA, NaN and Inf); the routine allocates its own scratch and
   leaves `out` equal to y if that fails. */
static double r_med3(double a, double b, double c) {    /* R's med3, branch for branch */
  double m = b;
  if (a < b) { if (c < b) m = (a >= c) ? a : c; }
  else       { if (c > b) m = (a <= c) ? a : c; }
  return m;
}
void arc_runmed(const double *y, int n, int w, int rule, double *out) {
  if (n <= 0) return;
  memcpy(out, y, (size_t)n * sizeof(double));
  if (w < 1) return;
  int h = w / 2;                                         /* an even w becomes w + 1 */
  if (rule != ARC_RM_TRUNCATED && 2 * h + 1 > n) h = (n - 1) / 2;
  if (h < 1) return;
  double *b = (double *)malloc((size_t)(2 * h + 1 + n) * sizeof(double));
  if (!b) return;
  if (rule == ARC_RM_TRUNCATED) {
    for (int i = 0; i < n; i++) {
      int lo = i - h, hi = i + h;
      if (lo < 0) lo = 0;
      if (hi > n - 1) hi = n - 1;
      int m = hi - lo + 1;
      memcpy(b, y + lo, (size_t)m * sizeof(double));
      out[i] = med_of(b, m);
    }
    free(b); return;
  }
  int ww = 2 * h + 1;
  for (int i = h; i < n - h; i++) {
    memcpy(b, y + i - h, (size_t)ww * sizeof(double));
    out[i] = med_of(b, ww);
  }
  if (rule == ARC_RM_TUKEY) {
    /* smoothEnds(sm, k = 2h + 1) applied to the series with its ends kept: t is that series */
    double *t = b + ww;
    memcpy(t, out, (size_t)n * sizeof(double));
    for (int j = 1; j < h; j++) {
      memcpy(b, t, (size_t)(2 * j + 1) * sizeof(double)); out[j] = med_of(b, 2 * j + 1);
      memcpy(b, t + n - 2 * j - 1, (size_t)(2 * j + 1) * sizeof(double)); out[n - 1 - j] = med_of(b, 2 * j + 1);
    }
    out[0]     = r_med3(t[0],     out[1],     out[1] - 2.0 * (out[2] - out[1]));
    out[n - 1] = r_med3(t[n - 1], out[n - 2], out[n - 2] - 2.0 * (out[n - 3] - out[n - 2]));
  }
  free(b);
}
/* .C entry: rule as above */
void arck4_runmed(const double *y, const int *n, const int *w, const int *rule, double *out) {
  arc_runmed(y, *n, *w, *rule, out);
}

/* ---------- band arc lengths ----------------------------------------------------------------
   theta = (g0, g1, mu, sg, k, h); model curve m(x) = g0 + g1 F(x). */
/* The arc-length element is the norm of the vector (dx, dy). Which norm is a choice:
   p = 1 gives the ordinary sum, p = 2 the Euclidean arc length, and p = infinity the max-plus
   (tropical) form max(|dx|, |dy|). R's .C interface refuses a non-finite argument, so the
   tropical case is signalled by ANY NON-POSITIVE p; the R and Python fronts accept p = Inf and
   translate it here. */
static double pnorm2(double a, double b, double p) {
  a = fabs(a); b = fabs(b);
  if (!isfinite(p) || p <= 0.0) return a > b ? a : b;
  if (p == 2.0)     return sqrt(a * a + b * b);      /* the exact old path, bit for bit */
  if (p == 1.0)     return a + b;
  return pow(pow(a, p) + pow(b, p), 1.0 / p);
}

static double band_model_one_d(const double *th, double m, double a, double b, int nodes,
                               const double *x01, const double *w01, double p) {
  double s = 0.0;
  for (int i = 0; i < nodes; i++) {
    double u = a + (b - a) * x01[i];
    double d = m + th[1] * k4_f(u, th[2], th[3], th[4], th[5]);
    s += w01[i] * (b - a) * pnorm2(1.0, d, p);
  }
  return s;
}
/* ---- the band arc length in the quantile domain (quad = 1, from 0.4.1) ----
 * The Gauss-Legendre rule above is accurate where the density is smooth across the band, but the kappa
 * density has a power singularity at an end of its support: at the lower end x_L when h > 0 it behaves
 * like (x - x_L)^((1-h)/h), which for h near one is a near-jump from 0 and for h > 1 is infinite, and
 * at the upper end x_U = mu + sg/k when k > 0 like (x_U - x)^(1/k - 1). With a fixed rule the band
 * containing such an end is integrated with an error that jumps whenever the end crosses a node, so the
 * objective of the banded fit is discontinuous there (by 0.3 on Baobab-1 of the induction archive, at
 * h = 0.92) and a local search stops at the jumps. Here the curve is integrated in u = F(x): with q the
 * quantile density and drift m the element is sqrt(dx^2 + dy^2) = du * |(q, g1 + m q)|, and
 *      q(u) = sg w^(k-1) u^(h-1),   w = (1 - u^h)/h,
 * has only algebraic end singularities in u, which the double-exponential rule integrates to near full
 * precision. Below the median the levels are carried as u, above it as 1 - u (from the survival
 * function), so that no level loses precision near either end; a band across the median is split there.
 * Outside the effective support (below) the curve is the straight line of slope m, whose length is exact.
 * With p = Inf the element max(|dx|, |dy|) has a kink where the slope crosses one, which neither rule
 * resolves; there the error is of the order of 1e-5 relative. */
static double k4_x_of_lw(double lw, double mu, double sg, double k);
static void k4_lF(double x, double mu, double sg, double k, double h, double *lu, double *lv) {
  double y, z; k4_y(x, mu, sg, k, &y, &z);           /* log F and log(1 - F), accurate at both ends */
  double lF;
  if (!(y >= 0.0) || y == HUGE_VAL) lF = -HUGE_VAL;
  else if (fabs(h) < K4_EPS) lF = -y;
  else { double u = 1.0 - h * y; lF = (u <= 0.0) ? ((h > 0.0) ? -HUGE_VAL : 0.0) : log1p(-h * y) / h; }
  *lu = lF;
  *lv = (lF == -HUGE_VAL) ? 0.0 : (lF > -0.6931471805599453 ? log(-expm1(lF)) : log1p(-exp(lF)));
}
#define BQ_K 48
#define BQ_DT (1.0 / 12.0)
/* DE rule between two ends given by the logs of their levels; side 0: the variable is s = log u (both
 * ends at u <= 1/2), side 1: s = log(1 - u) (both at u >= 1/2). In s the element is
 * du = exp(s) ds, and the integrand q exp(s) = sg w^(k-1) u^h (times u/(1-u) on side 1) is smooth: the
 * end singularity of the density is gone (it is the factor u^h), and the double-exponential tail of
 * h <= 0, where q grows like 1/u, becomes the slowly varying (-s)^(k-1). */
static double band_q_de1(const double *th, double m, double sa, double sb, int side, double p) {
  double W = sb - sa;
  if (!(W > 0.0)) return 0.0;
  double g1 = th[1], sg = th[3], k = th[4], h = th[5], acc = 0.0, lsg = log(sg), lW = log(W);
  for (int i = -BQ_K; i <= BQ_K; i++) {
    double t = BQ_DT * i, z = M_PI * sinh(t);
    double lp = z > 0.0 ? -log1p(exp(-z)) : z - log1p(exp(z)), lm = lp - z;   /* log sigma, log(1-sigma) */
    double sv = (i <= 0) ? sa + W * exp(lp) : sb - W * exp(lm);
    if (!(sv > sa) || !(sv < sb)) continue;
    double lu, lv;
    if (side) { lv = sv; lu = log1p(-exp(sv)); } else { lu = sv; lv = log1p(-exp(sv)); }
    double ldu = sv + lW + lp + lm + log(M_PI * cosh(t) * BQ_DT);   /* log |du| = s + log ds */
    double lq = lsg + (k - 1.0) * k4_lw(lu, lv, h) + (h - 1.0) * lu;
    double X = exp(lq + ldu), Y = g1 * exp(ldu) + m * X, e = pnorm2(X, Y, p);
    if (isfinite(e)) acc += e;
  }
  return acc;
}
/* the range of s is cut at 1, 3, 9, ... below its upper end (ends at most 1/2, so s <= log 1/2), so that
 * a long range into a tail does not leave the rise between sparse nodes */
static double band_q_de(const double *th, double m, double lua, double lub, double lva, double lvb,
                        int side, double p) {
  double sa = side ? lvb : lua, sb = side ? lva : lub, acc = 0.0, step = 1.0;
  if (!(sb > sa)) return 0.0;
  while (sb - sa > step) { acc += band_q_de1(th, m, sb - step, sb, side, p); sb -= step; step *= 3.0; }
  return acc + band_q_de1(th, m, sa, sb, side, p);
}
static double band_model_q(const double *th, double m, double a, double b, double p) {
  double mu = th[2], sg = th[3], k = th[4], h = th[5];
  /* The effective support [L, U]: the quantiles at levels 1e-280 and 1 - 1e-280. Beyond them the curve
   * departs from its asymptotes by less than g1 1e-280 and is the straight line of slope m to double
   * precision, while every level inside is representable, in u below the median and in 1 - u above it
   * (in the double-exponential left tail of h <= 0 the level underflows long before the curve rises). */
  const double le = -644.72382603833279;            /* log 1e-280 */
  double L = k4_x_of_lw(k4_lw(le, -1e-280, h), mu, sg, k), U = k4_x_of_lw(k4_lw(-1e-280, le, h), mu, sg, k);
  if (k > K4_EPS && U > mu + sg / k) U = mu + sg / k;
  double c = a > L ? a : L, e = b < U ? b : U, s = 0.0, flat = pnorm2(1.0, m, p);
  if (!(c < e) || !isfinite(c) || !isfinite(e)) return (b - a) * flat;
  if (c > a) s += (c - a) * flat;
  if (e < b) s += (b - e) * flat;
  double luc, lvc, lue, lve;
  if (c == L) { luc = le; lvc = -1e-280; } else k4_lF(c, mu, sg, k, h, &luc, &lvc);
  if (e == U) { lue = -1e-280; lve = le; } else k4_lF(e, mu, sg, k, h, &lue, &lve);
  if (luc < le) { luc = le; lvc = -1e-280; }
  if (lve < le) { lve = le; lue = -1e-280; }
  const double l2 = -0.6931471805599453;
  if (lue <= l2) s += band_q_de(th, m, luc, lue, lvc, lve, 0, p);
  else if (luc >= l2) s += band_q_de(th, m, luc, lue, lvc, lve, 1, p);
  else {
    s += band_q_de(th, m, luc, l2, lvc, l2, 0, p);
    s += band_q_de(th, m, l2, lue, l2, lve, 1, p);
  }
  return s;
}
static double band_model_any(const double *th, double m, double a, double b, int nodes,
                             const double *x01, const double *w01, double p, int quad) {
  return quad ? band_model_q(th, m, a, b, p) : band_model_one_d(th, m, a, b, nodes, x01, w01, p);
}
/* quad: 0 the Gauss-Legendre rule of 0.4.0, 1 the quantile-domain rule */
void arck4_band_model(const double *theta, const double *breaks, const int *J,
                      const int *nodes, const double *p, const int *quad, double *out) {
  int n = *nodes;
  double *x = (double *)malloc((size_t)n * sizeof(double));
  double *w = (double *)malloc((size_t)n * sizeof(double));
  gl01(n, x, w);
  for (int j = 0; j < *J; j++) out[j] = band_model_any(theta, 0.0, breaks[j], breaks[j+1], n, x, w, *p, *quad);
  free(x); free(w);
}
void arck4_band_sample(const double *x, const double *y, const int *n,
                       const double *breaks, const int *J, const double *p, double *out) {
  for (int j = 0; j < *J; j++) out[j] = 0.0;
  for (int i = 0; i + 1 < *n; i++) {
    double xm = 0.5 * (x[i] + x[i+1]);
    double d  = pnorm2(x[i+1]-x[i], y[i+1]-y[i], *p);
    for (int j = 0; j < *J; j++)
      if (xm >= breaks[j] && xm < breaks[j+1]) { out[j] += d; break; }
  }
}

/* ---------- the two standard readings (closed form) ------------------------------------------ */
/* Everything here is exact. With c = 1 - k, d = 1 - h, w = (1 - u^h)/h and r = u^h / w, the log
 * quantile density log q = (k-1) log w + (h-1) log u + const has
 *      u (log q)' = c r - d,          u dr/du = r^2 + h r,
 * so the steepest point of the curve (the minimum of q) is r = d/c, and the third-derivative
 * reading, 2 (log q)'^2 = (log q)'' below it, is a root of the QUADRATIC
 *      c (1-2k) r^2 - 3 c d r + d (1-2h) = 0.
 * Back in the variable: 1/w = r + h, u = exp(-log1p(h/r)/h) (exp(-1/r) at h = 0), and
 * x = mu + sg (1 - w^k)/k. Neither a grid nor the fitted tail length enters, and all the limits
 * h -> 0, k -> 0, k -> -1 are ordinary points.
 *
 * Existence. r runs over (max(0,-h), infinity) and increases with u, so there is an INTERIOR
 * steepest point exactly when k < 1, h < 1 and h k < 1; otherwise the density is monotone (both
 * terms of (log q)' are negative at k >= 1, h < 1), the "mode" would be an endpoint artefact, and
 * every output is NaN. On that region the quadratic is negative at r = d/c and has exactly one
 * root below it if h < 1/2 and h k < 1/2, and none otherwise; b is then NaN. In particular the
 * member (k, h) = (1, 1/2), whose density is exactly linear, has no reading to report.
 *
 * Earlier versions located the mode on `grid` equally spaced points between the 0.1 and 99.9 per
 * cent quantiles. For a heavy right tail the spacing exceeds the width of the whole rise, and the
 * tangent was drawn away from the steepest point and met the baseline too early. The argument is
 * kept so that existing calls work; it has no effect. */
static double k4_x_of_lw(double lw, double mu, double sg, double k) {
  return (k == 0.0) ? mu - sg * lw : mu - sg * expm1(k * lw) / k;
}
void arck4_readings(const double *theta, const int *grid, double *out) {
  double g1 = theta[1], mu = theta[2], sg = theta[3], k = theta[4], h = theta[5];
  (void)grid;
  out[0] = out[1] = out[2] = NAN;
  double c = 1.0 - k, d = 1.0 - h;
  if (!(g1 > 0.0) || !(sg > 0.0) || !isfinite(mu) || !isfinite(sg)) return;
  if (!(c > 0.0) || !(d > 0.0) || !(h * k < 1.0) || !isfinite(k) || !isfinite(h)) return;
  double rc = d / c, lw = -log1p(k * d / c);            /* 1/w = (1 - h k)/c = 1 + k d/c */
  if (fabs(k * d / c) > 0.5) lw = log(c / (1.0 - h * k));
  double xc = k4_x_of_lw(lw, mu, sg, k);
  double uq = sg * rc * exp(k * lw);                    /* u q(u) = sg w^k r */
  out[2] = xc;
  out[0] = xc - uq;                                     /* tangent meets the baseline */
  if (!(h < 0.5) || !(h * k < 0.5)) return;
  /* the one root below d/c, measured from the end of its range so that nothing cancels there */
  double disc = c * d * (9.0 * c * d - 4.0 * (1.0 - 2.0 * k) * (1.0 - 2.0 * h));
  if (!(disc >= 0.0)) return;
  double sq = sqrt(disc), rph;                          /* rph = r + h = 1/w */
  if (h >= 0.0) {
    rph = 2.0 * d * (1.0 - 2.0 * h) / (3.0 * c * d + sq) + h;
  } else {
    double P = (1.0 - 2.0 * h * k) * (1.0 - h * k);      /* the quadratic at r = -h */
    double B = 3.0 * c * d + 2.0 * c * (1.0 - 2.0 * k) * h;   /* minus its slope there */
    rph = 2.0 * P / (B + sq);
  }
  if (!(rph > 0.0)) return;
  out[1] = k4_x_of_lw(-log(rph), mu, sg, k);
}

/* ---------- deterministic Nelder-Mead -------------------------------------------------------- */
static void nelder_mead(objfn f, const void *ctx, int d, const double *start, int maxit,
                        double *xout, double *fout) {
  double S[8][7], fv[8];                                    /* d <= 7 */
  int n1 = d + 1;
  for (int i = 0; i < n1; i++) {
    for (int j = 0; j < d; j++) S[i][j] = start[j];
    if (i > 0) S[i][i-1] += (start[i-1] != 0.0 ? 0.10 * fabs(start[i-1]) : 0.10);
    fv[i] = f(S[i], ctx);
  }
  for (int it = 0; it < maxit; it++) {
    int lo = 0, hi = 0, nh = 0;
    for (int i = 1; i < n1; i++) { if (fv[i] < fv[lo]) lo = i; if (fv[i] > fv[hi]) hi = i; }
    nh = (hi == 0) ? 1 : 0;
    for (int i = 0; i < n1; i++) if (i != hi && fv[i] > fv[nh]) nh = i;
    if (fabs(fv[hi] - fv[lo]) < 1e-12 * (fabs(fv[lo]) + 1e-12)) break;
    double cen[7] = {0};
    for (int i = 0; i < n1; i++) if (i != hi) for (int j = 0; j < d; j++) cen[j] += S[i][j] / d;
    double xr[7], xe[7], xc[7];
    for (int j = 0; j < d; j++) xr[j] = cen[j] + 1.0 * (cen[j] - S[hi][j]);
    double fr = f(xr, ctx);
    if (fr < fv[lo]) {
      for (int j = 0; j < d; j++) xe[j] = cen[j] + 2.0 * (cen[j] - S[hi][j]);
      double fe = f(xe, ctx);
      if (fe < fr) { memcpy(S[hi], xe, (size_t)d * sizeof(double)); fv[hi] = fe; }
      else         { memcpy(S[hi], xr, (size_t)d * sizeof(double)); fv[hi] = fr; }
    } else if (fr < fv[nh]) {
      memcpy(S[hi], xr, (size_t)d * sizeof(double)); fv[hi] = fr;
    } else {
      for (int j = 0; j < d; j++) xc[j] = cen[j] + 0.5 * (S[hi][j] - cen[j]);
      double fc = f(xc, ctx);
      if (fc < fv[hi]) { memcpy(S[hi], xc, (size_t)d * sizeof(double)); fv[hi] = fc; }
      else {
        for (int i = 0; i < n1; i++) if (i != lo) {
          for (int j = 0; j < d; j++) S[i][j] = S[lo][j] + 0.5 * (S[i][j] - S[lo][j]);
          fv[i] = f(S[i], ctx);
        }
      }
    }
  }
  int lo = 0;
  for (int i = 1; i < n1; i++) if (fv[i] < fv[lo]) lo = i;
  memcpy(xout, S[lo], (size_t)d * sizeof(double));
  *fout = fv[lo];
}

/* ---------- fit 1: (t3,t4) -> (k,h) ---------------------------------------------------------- */
typedef struct { double t3, t4; int nodes; } lm_ctx;
static double lm_obj(const double *p, const void *vc) {
  const lm_ctx *c = (const lm_ctx *)vc;
  double o[4]; double k = p[0], h = p[1]; int nd = c->nodes;
  if (h <= 0.01 || h > 3.0 || k < -0.9 || k > 0.9) return 1e6;
  arck4_tau34(&k, &h, &nd, o);
  if (!isfinite(o[0]) || !isfinite(o[1])) return 1e6;
  return (o[0]-c->t3)*(o[0]-c->t3) + (o[1]-c->t4)*(o[1]-c->t4);
}
void arck4_fit_lmom(const double *t3, const double *t4, const int *nodes, double *out) {
  lm_ctx c = { *t3, *t4, *nodes };
  const double starts[3][2] = { {0.0, 0.3}, {0.2, 0.5}, {-0.2, 0.2} };
  /* NaN-initialised on purpose. bx is written only when fv < bf, so if every start returns a
     non-finite objective -- NaN compares false against everything -- bx would never be assigned
     and this would return UNINITIALISED MEMORY as if it were a fit. GCC on Windows caught this
     (clang on macOS does not warn); with NaN the failure is visible instead of silent, and
     out[2] carries bf = 1e300 as the corroborating signal. */
  double bx[2] = { NAN, NAN }, bf = 1e300;
  for (int s = 0; s < 3; s++) {
    double x[2], fv;
    nelder_mead(lm_obj, &c, 2, starts[s], 300, x, &fv);
    if (fv < bf) { bf = fv; bx[0] = x[0]; bx[1] = x[1]; }
  }
  out[0] = bx[0]; out[1] = bx[1]; out[2] = bf;
}

/* ---------- fit 2: quantile-domain arc-length shape fit ------------------------------------- */
typedef struct { const double *A; const double *bands; int J; int nodes;
                 const double *x01; const double *w01; } aq_ctx;
/* Arc length of the quantile curve over [a, b] when the band comes near an end of (0,1), where the
 * quantile density has a power singularity (u^(h-1) at 0, (1-u)^(k-1) at 1) and the Gauss rule is
 * only algebraically accurate. Double-exponential rule, carried in logs so that nothing underflows;
 * a Gauss rule is kept for interior bands. A band that ends at one has infinite length for k <= 0. */
static double aq_band_de(double a, double b, double al, double k, double h) {
  const double dt = 0.0625;
  if (b >= 1.0 && k <= 0.0) return HUGE_VAL;
  double W = b - a, lW = log(W), S = 0.0, lal = log(al);
  for (int i = -120; i <= 120; i++) {
    double t = dt * i, z = M_PI * sinh(t);
    double lp = z > 0.0 ? -log1p(exp(-z)) : z - log1p(exp(z)), lm = lp - z;   /* log p, log(1-p) */
    double lu = a > 0.0 ? log(a + W * exp(lp)) : lW + lp;
    double lv = b < 1.0 ? log((1.0 - b) + W * exp(lm)) : lW + lm;
    if (lv < -0.6931471805599453) lu = log1p(-exp(lv));      /* keep the pair consistent near one */
    double ldu = lW + lp + lm + log(M_PI * cosh(t) * dt);
    double lq = lal + (k - 1.0) * k4_lw(lu, lv, h) + (h - 1.0) * lu;
    S += hypot(exp(ldu), exp(lq + ldu));
  }
  return S;
}
static double aq_obj(const double *p, const void *vc) {
  const aq_ctx *c = (const aq_ctx *)vc;
  double al = exp(p[0]), k = p[1], h = exp(p[2]);
  if (k < -0.9 || k > 0.9 || h > 3.0) return 1e6;
  double s = 0.0;
  for (int j = 0; j < c->J; j++) {
    double a = c->bands[2*j], b = c->bands[2*j+1], S = 0.0;
    if (a < 0.05 || b > 0.95) S = aq_band_de(a, b, al, k, h);
    else for (int i = 0; i < c->nodes; i++) {
      double u = a + (b - a) * c->x01[i];
      double qd = al * pow((1.0 - pow(u, h)) / h, k - 1.0) * pow(u, h - 1.0);
      S += c->w01[i] * (b - a) * sqrt(1.0 + qd * qd);
    }
    s += (S - c->A[j]) * (S - c->A[j]);
  }
  return isfinite(s) ? s : 1e6;
}
void arck4_fit_aleq(const double *ysorted, const int *n, const double *bands,
                    const int *J, const double *start, double *out) {
  int N = *n, nJ = *J, nodes = 40;
  double *A = (double *)malloc((size_t)nJ * sizeof(double));
  for (int j = 0; j < nJ; j++) A[j] = 0.0;
  for (int i = 0; i + 1 < N; i++) {
    double u  = (double)(i + 1) / (N + 1), u2 = (double)(i + 2) / (N + 1);
    double um = 0.5 * (u + u2);
    double d  = sqrt((ysorted[i+1]-ysorted[i])*(ysorted[i+1]-ysorted[i]) + (u2-u)*(u2-u));
    for (int j = 0; j < nJ; j++)
      if (um >= bands[2*j] && um < bands[2*j+1]) { A[j] += d; break; }
  }
  double x01[40], w01[40];
  gl01(nodes, x01, w01);
  aq_ctx c = { A, bands, nJ, nodes, x01, w01 };
  /* NaN-initialised for the same reason as arck4_fit_lmom above: assigned only when
     fv < bf, so a run in which every start fails must report NaN rather than stack garbage. */
  double bx[3] = { NAN, NAN, NAN }, bf = 1e300;
  const double st2[3][3] = { {0.0, 0.0, -1.2039728043259360},
                             {0.0, 0.3, -0.6931471805599453},
                             {0.3, -0.2, -1.6094379124341003} };
  for (int s = 0; s < 3; s++) {
    double x[3], fv;
    nelder_mead(aq_obj, &c, 3, s == 0 ? start : st2[s], 400, x, &fv);
    if (fv < bf) { bf = fv; memcpy(bx, x, 3 * sizeof(double)); }
  }
  out[0] = bx[1]; out[1] = exp(bx[2]); out[2] = exp(bx[0]); out[3] = bf;
  free(A);
}

/* ---------- fits 3 and 4: curve-domain NLS and NALR ------------------------------------------
   parameter vector in the optimiser: (g0, log g1, mu, log sg, k, log h). */
static void untrans(const double *p, double *th) {
  th[0] = p[0]; th[1] = exp(p[1]); th[2] = p[2]; th[3] = exp(p[3]); th[4] = p[4]; th[5] = exp(p[5]);
}
typedef struct { const double *x, *y; int n; } nls_ctx;
static double nls_obj(const double *p, const void *vc) {
  const nls_ctx *c = (const nls_ctx *)vc;
  double th[6]; untrans(p, th);
  if (th[4] < -0.9 || th[4] > 0.9 || th[5] < 0.02 || th[5] > 3.0) return 1e12;
  double s = 0.0;
  for (int i = 0; i < c->n; i++) {
    double r = c->y[i] - (th[0] + th[1] * k4_F(c->x[i], th[2], th[3], th[4], th[5]));
    s += r * r;
  }
  return isfinite(s) ? s : 1e12;
}
/* The Rancimat conductivity signal carries a slow linear rise: the instrument tracks the
   conductivity of the water trap, and impurities stripped from the specimen by the air passing
   through it raise it steadily (Focke, personal communication, 2026). Modelling it as
       y = g0 + m x + g1 F(x)
   leaves BOTH induction-period readings unchanged -- the third derivative annihilates the linear
   term, and in the tangent construction to the sloping baseline the drift cancels -- so the
   equivalence theory is untouched and only the fit improves. Parameter vector with drift:
   (g0, m, log g1, mu, log sg, k, log h). */
typedef struct { const double *x, *y; int n; } nlsd_ctx;
static double nlsd_obj(const double *p, const void *vc) {
  const nlsd_ctx *c = (const nlsd_ctx *)vc;
  double th[6]; th[0]=p[0]; th[1]=exp(p[2]); th[2]=p[3]; th[3]=exp(p[4]); th[4]=p[5]; th[5]=exp(p[6]);
  double m = p[1];
  if (th[4] < -0.9 || th[4] > 0.9 || th[5] < 0.02 || th[5] > 3.0) return 1e12;
  double s = 0.0;
  for (int i = 0; i < c->n; i++) {
    double r = c->y[i] - (th[0] + m * c->x[i] + th[1] * k4_F(c->x[i], th[2], th[3], th[4], th[5]));
    s += r * r;
  }
  return isfinite(s) ? s : 1e12;
}
/* start and out are length 7: (g0, m, log g1, mu, log sg, k, log h) in, untransformed out,
   with out[7] the objective. */
void arck4_fit_nls_drift(const double *x, const double *y, const int *n,
                         const double *start, double *out) {
  nlsd_ctx c = { x, y, *n };
  double p1[7], f1, p2[7], f2;
  nelder_mead(nlsd_obj, &c, 7, start, 3000, p1, &f1);
  nelder_mead(nlsd_obj, &c, 7, p1, 3000, p2, &f2);
  const double *b = (f2 < f1 ? p2 : p1);
  out[0]=b[0]; out[1]=b[1]; out[2]=exp(b[2]); out[3]=b[3]; out[4]=exp(b[4]); out[5]=b[5];
  out[6]=exp(b[6]); out[7]=(f2 < f1 ? f2 : f1);
}
void arck4_fit_nls(const double *x, const double *y, const int *n,
                   const double *start, double *out) {
  nls_ctx c = { x, y, *n };
  double p1[6], f1, p2[6], f2;
  nelder_mead(nls_obj, &c, 6, start, 2000, p1, &f1);
  nelder_mead(nls_obj, &c, 6, p1, 2000, p2, &f2);
  untrans(f2 < f1 ? p2 : p1, out);
  out[6] = (f2 < f1 ? f2 : f1);
}
typedef struct { const double *A; const double *breaks; int J; int nodes;
                 const double *x01, *w01; double x0, y0, lambda, p;
                 const double *bnd; int drift, quad; } na_ctx;   /* bnd: h searched directly in that box; NULL: log h */
static double na_obj(const double *p, const void *vc) {
  const na_ctx *c = (const na_ctx *)vc;
  double th[6]; untrans(p, th);
  if (c->bnd) {
    th[5] = p[5];
    if (!(th[4] >= c->bnd[0] && th[4] <= c->bnd[1] && th[5] >= c->bnd[2] && th[5] <= c->bnd[3])) return 1e12;
  } else if (th[4] < -0.9 || th[4] > 0.9 || th[5] < 0.02 || th[5] > 3.0) return 1e12;
  double s = 0.0, m = c->drift ? p[6] : 0.0;
  for (int j = 0; j < c->J; j++) {
    double S = band_model_any(th, m, c->breaks[j], c->breaks[j+1], c->nodes, c->x01, c->w01, c->p, c->quad);
    s += (S - c->A[j]) * (S - c->A[j]);
  }
  double anc = c->y0 - (th[0] + m * c->x0 + th[1] * k4_F(c->x0, th[2], th[3], th[4], th[5]));
  s += c->lambda * anc * anc;
  return isfinite(s) ? s : 1e12;
}
/* The data side of the banded fit: the presmoothed polyline, its band arc lengths and the baseline
 * anchor. The anchor is the median of the smoothed readings in the first three per cent of the points
 * (at least three), placed at the last of them. (Up to 0.4.0 at most the first 129 points were used,
 * which departs from the three per cent on series longer than 4300 points.) */
typedef struct { double *ys, *br, *A, x01[60], w01[60]; na_ctx c; } na_data;
static int na_setup(const double *x, const double *y, int N, int nJ, double lambda, int w, double p,
                    const double *bnd, int drift, int rule, int quad, na_data *D) {
  int nodes = 60;
  D->ys = (double *)malloc((size_t)N * sizeof(double));
  D->br = (double *)malloc((size_t)(nJ + 1) * sizeof(double));
  D->A  = (double *)malloc((size_t)nJ * sizeof(double));
  int n0 = (int)(0.03 * N); if (n0 < 3) n0 = 3; if (n0 > N) n0 = N;
  double *buf = (double *)malloc((size_t)(n0 > 0 ? n0 : 1) * sizeof(double));
  if (!D->ys || !D->br || !D->A || !buf || N < 2 || nJ < 1) {
    free(D->ys); free(D->br); free(D->A); free(buf); D->ys = D->br = D->A = NULL; return 0;
  }
  arc_runmed(y, N, w, rule, D->ys);
  for (int j = 0; j <= nJ; j++) D->br[j] = x[0] + (x[N-1] - x[0]) * (double)j / nJ;
  D->br[nJ] += 1e-9 * (x[N-1] - x[0]);
  arck4_band_sample(x, D->ys, &N, D->br, &nJ, &p, D->A);
  memcpy(buf, D->ys, (size_t)n0 * sizeof(double));
  double y0 = med_of(buf, n0), x0 = x[n0 - 1];
  free(buf);
  gl01(nodes, D->x01, D->w01);
  na_ctx c = { D->A, D->br, nJ, nodes, D->x01, D->w01, x0, y0, lambda, p, bnd, drift, quad };
  D->c = c;
  return 1;
}
static void na_free(na_data *D) { free(D->ys); free(D->br); free(D->A); }

/* The search objective of the polished fit. In the box the shape is clamped to it and the squared
 * distance outside is added, scaled, so that the simplex can slide along a face of the box (with the
 * plain objective, 1e12 outside, it collapses there, and on real runs the minimum often lies on the face
 * k = k_lo). At a point of the box this is the objective itself. */
static double na_objc(const double *p, const void *vc) {
  const na_ctx *c = (const na_ctx *)vc;
  if (!c->bnd) return na_obj(p, vc);
  double q[7];
  memcpy(q, p, (size_t)(c->drift ? 7 : 6) * sizeof(double));
  double k = fmin(fmax(p[4], c->bnd[0]), c->bnd[1]), h = fmin(fmax(p[5], c->bnd[2]), c->bnd[3]);
  double pen = (p[4] - k) * (p[4] - k) + (p[5] - h) * (p[5] - h);
  q[4] = k; q[5] = h;
  double f = na_obj(q, vc);
  return pen > 0.0 ? f + 100.0 * (1.0 + fabs(f)) * pen : f;
}
static void na_clamp(const na_ctx *c, double *p) {
  if (!c->bnd) return;
  p[4] = fmin(fmax(p[4], c->bnd[0]), c->bnd[1]); p[5] = fmin(fmax(p[5], c->bnd[2]), c->bnd[3]);
}
/* The residuals of the banded objective, r_j = S_j - A_j (j < J) and r_J = sqrt(lambda) (anchor misfit),
 * at a point of the box (bnd set). Returns 0 where the objective is not finite or the point leaves the box. */
static int na_res(const double *p, const na_ctx *c, double *r) {
  double th[6]; untrans(p, th); th[5] = p[5];
  if (!(th[4] >= c->bnd[0] && th[4] <= c->bnd[1] && th[5] >= c->bnd[2] && th[5] <= c->bnd[3])) return 0;
  double m = c->drift ? p[6] : 0.0;
  for (int j = 0; j < c->J; j++)
    r[j] = band_model_any(th, m, c->breaks[j], c->breaks[j+1], c->nodes, c->x01, c->w01, c->p, c->quad) - c->A[j];
  r[c->J] = sqrt(c->lambda) * (c->y0 - (th[0] + m * c->x0 + th[1] * k4_F(c->x0, th[2], th[3], th[4], th[5])));
  for (int j = 0; j <= c->J; j++) if (!isfinite(r[j])) return 0;
  return 1;
}
/* solve the d x d system A z = b (A symmetric positive definite) by Cholesky; 0 if not positive definite */
static int na_chol(double A[7][7], const double *b, int d, double *z) {
  double L[7][7] = {{0}};
  for (int i = 0; i < d; i++) for (int j = 0; j <= i; j++) {
    double s = A[i][j];
    for (int k = 0; k < j; k++) s -= L[i][k] * L[j][k];
    if (i == j) { if (!(s > 0.0)) return 0; L[i][i] = sqrt(s); }
    else L[i][j] = s / L[j][j];
  }
  double t[7];
  for (int i = 0; i < d; i++) { double s = b[i]; for (int k = 0; k < i; k++) s -= L[i][k] * t[k]; t[i] = s / L[i][i]; }
  for (int i = d - 1; i >= 0; i--) { double s = t[i]; for (int k = i + 1; k < d; k++) s -= L[k][i] * z[k]; z[i] = s / L[i][i]; }
  return 1;
}
/* Levenberg-Marquardt on the residuals, the shape projected onto the box, forward-difference Jacobian
 * (stepping inwards at a face). Deterministic. p is improved in place; returns the objective at p
 * (na_obj). Used only by the polished search, and only in the box (bnd set). */
static double na_lm(const na_ctx *c, int d, double *p) {
  int J1 = c->J + 1;
  double r[64], rt[64], Jm[64][7], q[7], fb = na_obj(p, c);
  if (!c->bnd || J1 > 64 || !na_res(p, c, r)) return fb;
  double lam = 1e-3;
  for (int it = 0; it < 200; it++) {
    for (int i = 0; i < d; i++) {
      double hstep = 1e-7 * fmax(1.0, fabs(p[i]));
      memcpy(q, p, (size_t)d * sizeof(double));
      if (i == 4 && q[4] + hstep > c->bnd[1]) hstep = -hstep;
      if (i == 5 && q[5] + hstep > c->bnd[3]) hstep = -hstep;
      q[i] += hstep;
      if (!na_res(q, c, rt)) return fb;
      for (int j = 0; j < J1; j++) Jm[j][i] = (rt[j] - r[j]) / hstep;
    }
    double A[7][7], g[7];
    for (int a = 0; a < d; a++) {
      g[a] = 0.0; for (int j = 0; j < J1; j++) g[a] += Jm[j][a] * r[j];
      for (int b = 0; b <= a; b++) { double s = 0.0; for (int j = 0; j < J1; j++) s += Jm[j][a] * Jm[j][b]; A[a][b] = A[b][a] = s; }
    }
    int acc = 0;
    for (int tr = 0; tr < 12 && !acc; tr++) {
      double M[7][7], z[7], mg[7];
      for (int a = 0; a < d; a++) { for (int b = 0; b < d; b++) M[a][b] = A[a][b]; M[a][a] += lam * (A[a][a] > 0.0 ? A[a][a] : 1e-12); mg[a] = -g[a]; }
      if (na_chol(M, mg, d, z)) {
        for (int a = 0; a < d; a++) q[a] = p[a] + z[a];
        q[4] = fmin(fmax(q[4], c->bnd[0]), c->bnd[1]); q[5] = fmin(fmax(q[5], c->bnd[2]), c->bnd[3]);
        double fq = na_obj(q, c);
        if (fq < fb && na_res(q, c, rt)) {
          double gain = fb - fq;
          memcpy(p, q, (size_t)d * sizeof(double)); memcpy(r, rt, (size_t)J1 * sizeof(double)); fb = fq;
          lam = fmax(lam * 0.2, 1e-12); acc = 1;
          if (gain <= 1e-13 * fabs(fb)) return fb;
          continue;
        }
      }
      lam *= 10.0;
    }
    if (!acc) break;
  }
  return fb;
}
/* One start. polish = 0, the policy of 0.4.0: Nelder-Mead on the objective, then again from where it
 * stopped, the better kept. polish = 1: the same on the search objective na_objc, the result clamped to
 * the box, and then restarted from the best point until a restart lowers the objective by less than a
 * relative 1e-10, at most NA_RESTARTS (5) times: the simplex of a 7-parameter search often collapses before a minimum,
 * and a fresh simplex there costs little. In the box (bnd set) every Nelder-Mead result is refined by
 * Levenberg-Marquardt on the residuals (na_lm), which follows the curved valleys of this objective where
 * the simplex stalls. The value returned is the objective at the point returned. */
#ifndef NA_RESTARTS
#define NA_RESTARTS 5
#endif
static double na_one(const na_ctx *c, int d, const double *start, int polish, double *pb) {
  double p1[7], f1, p2[7], f2;
  objfn f = polish ? na_objc : na_obj;
  nelder_mead(f, c, d, start, 2000, p1, &f1);
  nelder_mead(f, c, d, p1, 2000, p2, &f2);
  double fb = f2 < f1 ? f2 : f1;
  memcpy(pb, f2 < f1 ? p2 : p1, (size_t)d * sizeof(double));
  if (!polish) return fb;
  na_clamp(c, pb); fb = na_obj(pb, c);
  if (c->bnd) fb = na_lm(c, d, pb);
  for (int r = 0; r < NA_RESTARTS && fb < 1e11; r++) {
    nelder_mead(f, c, d, pb, 2000, p1, &f1);
    na_clamp(c, p1); f1 = na_obj(p1, c);
    if (c->bnd) f1 = na_lm(c, d, p1);
    if (!(f1 < fb)) break;
    double gain = fb - f1;
    fb = f1; memcpy(pb, p1, (size_t)d * sizeof(double));
    if (gain <= 1e-10 * fabs(fb)) break;
  }
  return fb;
}
/* Several starts (rows of `start`, ns of them, each of length d): each is fitted by na_one and the lowest
 * objective is kept, the first in order on a tie, so that the result does not depend on scheduling. */
static double na_multi(const na_ctx *c, int d, const double *start, int ns, int polish, double *pb) {
  double fb = HUGE_VAL, p[7];
  for (int i = 0; i < d; i++) pb[i] = NAN;
  for (int s = 0; s < ns; s++) {
    double f = na_one(c, d, start + (size_t)s * d, polish, p);
    if (f < fb) { fb = f; memcpy(pb, p, (size_t)d * sizeof(double)); }
  }
  return fb;
}
static void na_out(const double *pb, double fb, const double *bnd, int drift, double *out) {
  untrans(pb, out);
  if (bnd) { out[5] = pb[5]; out[7] = drift ? pb[6] : 0.0; }
  out[6] = fb;
}

/* bnd NULL: the published fit, log h in the last coordinate. Otherwise bnd = (k_lo, k_hi, h_lo, h_hi)
 * and start carries h itself, so that negative h can be reached; with drift the curve carries a linear
 * term whose slope is start[6] and out[7]. start holds *ns starts, row after row; rule is the end rule of
 * the running median (arc_runmed); polish as na_one. With ns = 1, polish = 0 and the truncated rule this
 * is the fit of 0.4.0. */
void arck4_fit_nalr_ms(const double *x, const double *y, const int *n, const int *J,
                       const double *lambda, const int *w, const double *p, const double *bnd,
                       const int *drift, const int *rule, const int *quad, const double *start,
                       const int *ns, const int *polish, double *out) {
  na_data D;
  int d = (bnd && *drift) ? 7 : 6;
  for (int i = 0; i < (bnd ? 8 : 7); i++) out[i] = NAN;
  if (!na_setup(x, y, *n, *J, *lambda, *w, *p, bnd, bnd ? *drift : 0, *rule, *quad, &D)) return;
  double pb[7];
  double fb = na_multi(&D.c, d, start, *ns, *polish, pb);
  if (fb < HUGE_VAL) na_out(pb, fb, bnd, bnd ? *drift : 0, out);
  na_free(&D);
}
/* The banded fit from a set of base curves, for the batched callers (the arc pipeline of k4_mv_boot).
 * Its objective has several local minima on real runs, so one local search from one start is not enough.
 * bases: nb rows (g0, g1, mu, sg, k, h, m), untransformed, each a fitted curve of the same data (rows
 * with a non-finite entry, g1 <= 0, sg <= 0 or a shape outside the box are skipped).
 * Candidates: every base, and from every base the curves with shape (k, h) on the grid
 *     k in {k_lo, -0.95, -0.7, -0.4, -0.1, 0.2, 0.5, 0.8, k_hi},
 *     h in {-8, -3, -1.5, -0.6, 0, 0.3, 0.6, 0.9, 1.3, 2, 3}
 * (the points in the box; k_lo and k_hi are its ends, since on real runs the minimum often lies on the
 * face k = k_lo) and amplitude g1 s, s in {1, 3, 9}: location and scale put the levels 0.25/s and 0.75/s
 * at the base curve's quartiles, so that the curve rises where the base rises and, for s > 1, reaches its
 * plateau beyond the data; g0 and m make it pass through the base curve at the first and last x (with no
 * drift m = 0 and only the first is matched). The amplitude strata matter: the band lengths see only |dy|,
 * so with drift a curve that rises more steeply over a falling line can match a rising curve, and on real
 * runs such curves (s about 3.6, opposite drift) are sometimes the lowest minimum.
 * The objective is evaluated at every candidate; every base, and in each stratum s the nk candidates with
 * the lowest objective (ties to the earlier), are each fitted by polished Nelder-Mead (na_one), and the
 * lowest objective is kept, the earlier start on a tie. Deterministic and serial. out as
 * arck4_fit_nalr_ms (8 values). */
static const double NA_GK[9] = {NAN, -0.95, -0.7, -0.4, -0.1, 0.2, 0.5, 0.8, NAN};   /* NAN: a box end */
static const double NA_GH[11] = {-8, -3, -1.5, -0.6, 0, 0.3, 0.6, 0.9, 1.3, 2, 3};
static const double NA_AMP[3] = {1.0, 3.0, 9.0};
static int na_inbox(double k, double h, const double *b) { return k >= b[0] && k <= b[1] && h >= b[2] && h <= b[3]; }
void arck4_fit_nalr_auto(const double *x, const double *y, const int *n, const int *J,
                         const double *lambda, const int *w, const double *p, const double *bnd,
                         const int *drift, const int *rule, const int *quad, const double *bases,
                         const int *nb, const int *nk, double *out) {
  na_data D;
  int d = *drift ? 7 : 6, NB = *nb, NG = 9 * 11, NK = *nk, N = *n, per = 1 + 3 * NG;
  for (int i = 0; i < 8; i++) out[i] = NAN;
  if (NB < 1 || !na_setup(x, y, N, *J, *lambda, *w, *p, bnd, *drift, *rule, *quad, &D)) return;
  double *S = (double *)malloc((size_t)NB * per * 7 * sizeof(double));
  double *f = (double *)malloc((size_t)NB * per * sizeof(double));
  int *st = (int *)malloc((size_t)NB * per * sizeof(int)), *used = (int *)malloc((size_t)NB * per * sizeof(int));
  if (!S || !f || !st || !used) { free(S); free(f); free(st); free(used); na_free(&D); return; }
  double x0 = x[0], xN = x[N - 1];
  int m = 0;
  for (int b = 0; b < NB; b++) {
    const double *t = bases + (size_t)b * 7;
    int ok = 1;
    for (int i = 0; i < 7; i++) ok = ok && isfinite(t[i]);
    if (!ok || !(t[1] > 0.0) || !(t[3] > 0.0) || !na_inbox(t[4], t[5], bnd)) continue;
    double mb = *drift ? t[6] : 0.0;
    double x25 = k4_q(0.25, t[2], t[3], t[4], t[5]), x75 = k4_q(0.75, t[2], t[3], t[4], t[5]);
    double v0 = t[0] + mb * x0 + t[1] * k4_F(x0, t[2], t[3], t[4], t[5]);
    double vN = t[0] + mb * xN + t[1] * k4_F(xN, t[2], t[3], t[4], t[5]);
    {                                                   /* the base itself: stratum -1 */
      double *r = S + (size_t)m * 7;
      r[0] = t[0]; r[1] = log(t[1]); r[2] = t[2]; r[3] = log(t[3]); r[4] = t[4]; r[5] = t[5]; r[6] = mb;
      f[m] = na_obj(r, &D.c); st[m] = -1; used[m] = 0; m++;
    }
    if (!isfinite(x25) || !isfinite(x75) || !(x75 > x25)) continue;
    for (int a = 0; a < 3; a++) for (int g = 0; g < NG; g++) {
      int gk = g / 11;
      double k = gk == 0 ? bnd[0] : (gk == 8 ? bnd[1] : NA_GK[gk]), h = NA_GH[g % 11];
      if (gk > 0 && gk < 8 && (k == bnd[0] || k == bnd[1])) continue;   /* no duplicate */
      if (!na_inbox(k, h, bnd)) continue;
      double z25 = k4_q(0.25 / NA_AMP[a], 0.0, 1.0, k, h), z75 = k4_q(0.75 / NA_AMP[a], 0.0, 1.0, k, h);
      if (!isfinite(z25) || !isfinite(z75) || !(z75 > z25)) continue;
      double sg = (x75 - x25) / (z75 - z25), mu = x25 - sg * z25, g1 = NA_AMP[a] * t[1];
      if (!isfinite(mu) || !(sg > 0.0) || !isfinite(sg)) continue;
      double r0 = v0 - g1 * k4_F(x0, mu, sg, k, h), rN = vN - g1 * k4_F(xN, mu, sg, k, h);
      double mm = (*drift && xN > x0) ? (rN - r0) / (xN - x0) : 0.0, g0 = r0 - mm * x0;
      if (!isfinite(g0) || !isfinite(mm)) continue;
      double *r = S + (size_t)m * 7;
      r[0] = g0; r[1] = log(g1); r[2] = mu; r[3] = log(sg); r[4] = k; r[5] = h; r[6] = mm;
      f[m] = na_obj(r, &D.c); st[m] = a; used[m] = 0; m++;
    }
  }
  double fb = HUGE_VAL, pb[7], pc[7], q[7];
  for (int i = 0; i < m; i++) if (st[i] < 0) {          /* every base, in order */
    memcpy(q, S + (size_t)i * 7, sizeof q);
    double fv = na_one(&D.c, d, q, 1, pc);
    if (fv < fb) { fb = fv; memcpy(pb, pc, sizeof pc); }
  }
  for (int a = 0; a < 3; a++) for (int r = 0; r < NK; r++) {   /* the nk lowest of each stratum */
    int c = -1;
    for (int i = 0; i < m; i++) if (st[i] == a && !used[i] && (c < 0 || f[i] < f[c])) c = i;
    if (c < 0 || !(f[c] < 1e11)) break;
    used[c] = 1;
    memcpy(q, S + (size_t)c * 7, sizeof q);
    double fv = na_one(&D.c, d, q, 1, pc);
    if (fv < fb) { fb = fv; memcpy(pb, pc, sizeof pc); }
  }
  if (fb < HUGE_VAL) na_out(pb, fb, bnd, *drift, out);
  free(S); free(f); free(st); free(used); na_free(&D);
}
/* the objective at nq parameter vectors (rows of par, transformed as the optimiser sees them) */
void arck4_nalr_obj(const double *x, const double *y, const int *n, const int *J,
                    const double *lambda, const int *w, const double *p, const double *bnd,
                    const int *drift, const int *rule, const int *quad, const double *par,
                    const int *nq, double *out) {
  na_data D;
  int d = (bnd && *drift) ? 7 : 6;
  for (int i = 0; i < *nq; i++) out[i] = NAN;
  if (!na_setup(x, y, *n, *J, *lambda, *w, *p, bnd, bnd ? *drift : 0, *rule, *quad, &D)) return;
  for (int i = 0; i < *nq; i++) out[i] = na_obj(par + (size_t)i * d, &D.c);
  na_free(&D);
}
/* the published fit (log h, no drift), from *ns starts */
void arck4_fit_nalr(const double *x, const double *y, const int *n, const int *J,
                    const double *lambda, const int *w, const double *p, const int *rule,
                    const int *quad, const double *start, const int *ns, const int *polish, double *out) {
  int nodrift = 0;
  arck4_fit_nalr_ms(x, y, n, J, lambda, w, p, NULL, &nodrift, rule, quad, start, ns, polish, out);
}

/* ---------- exact mean of the tropical band arc length under Gaussian error ------------------- */
/* The tropical (max-plus) arc-length element is max(dx, |dy|) rather than sqrt(dx^2 + dy^2), and
 * that substitution is what makes its SAMPLING BEHAVIOUR exactly computable. Under y = m + e with
 * e iid N(0, sigma^2) the increment dy = dm + de has de ~ N(0, 2 sigma^2), and
 *      E max(d, |Z|),  Z ~ N(mu, s),
 * is elementary in Phi and phi. The Euclidean element's expectation E sqrt(d^2 + Z^2) is a
 * confluent hypergeometric function instead, so this is a property of the tropical form and not a
 * convenience of notation: the observed band arc length can be compared with its own mean rather
 * than with a clean-curve quantity it does not estimate.
 *
 * ONLY THE MEAN IS SUPPLIED, DELIBERATELY. The variance of a band SUM is not the sum of the
 * elements' variances: consecutive increments share an observation, so they are 1-dependent, and
 * although the noise increments correlate at -1/2 the absolute value discards the sign and leaves
 * the elements POSITIVELY correlated (about +0.15 in the checked configuration). Summing as if
 * independent understates the variance of the band by roughly a fifth. The correction needs
 * bivariate normal quantities and is not elementary; it is not attempted here, and no variance is
 * returned rather than a wrong one. */
static double k4_norm_cdf(double z) { return 0.5 * erfc(-z * M_SQRT1_2); }
static double k4_norm_pdf(double z) { return exp(-0.5 * z * z) / sqrt(2.0 * M_PI); }

/* E max(d, |Z|) for Z ~ N(mu, s^2), d >= 0, s > 0 */
static double k4_emax(double d, double mu, double s) {
  if (!(s > 0.0)) return fmax(d, fabs(mu));
  double a = (d - mu) / s, b = (-d - mu) / s;
  double Pa = k4_norm_cdf(a), Pb = k4_norm_cdf(b);
  double hi = mu * (1.0 - Pa) + s * k4_norm_pdf(a);   /* E[Z 1{Z >  d}] */
  double lo = mu * Pb - s * k4_norm_pdf(b);           /* E[Z 1{Z < -d}] */
  return d * (Pa - Pb) + hi - lo;
}

/* Expected tropical band arc lengths of the fitted mean curve observed with noise.
 * theta is the six-vector (g0, g1, mu, sg, k, h); breaks holds J+1 band edges; out gets J values. */
void arck4_band_trop_mean(const double *x, const int *n, const double *theta, const double *sigma,
                          const double *breaks, const int *J, double *out) {
  int N = *n, JJ = *J;
  double s = sqrt(2.0) * (*sigma);
  for (int j = 0; j < JJ; j++) out[j] = 0.0;
  for (int i = 0; i + 1 < N; i++) {
    double d  = x[i+1] - x[i];
    double m0 = theta[0] + theta[1] * k4_F(x[i],   theta[2], theta[3], theta[4], theta[5]);
    double m1 = theta[0] + theta[1] * k4_F(x[i+1], theta[2], theta[3], theta[4], theta[5]);
    double e  = k4_emax(d, m1 - m0, s);
    /* the segment is attributed to the band holding its midpoint, half-open, and a segment outside the
     * breaks to none: the rule of the empirical band arc length (arck4_band_sample). Up to 0.4.0 the
     * right endpoint was used and segments outside the breaks went to the first or last band. */
    double xm = 0.5 * (x[i] + x[i+1]);
    int j = -1;
    for (int q = 0; q < JJ; q++) if (xm >= breaks[q] && xm < breaks[q+1]) { j = q; break; }
    if (j < 0) continue;
    out[j] += e;
  }
}

/* exported handle on the deterministic Nelder-Mead, so sibling modules share one optimiser */
void arck4_nmd(objfn f, const void *ctx, int d, const double *start, int maxit,
               double *xout, double *fout) {
  nelder_mead(f, ctx, d, start, maxit, xout, fout);
}
