#include "utils.h"
#include <Rmath.h>

// ============================================================================
//  C_fisher_test_batch — two-sided Fisher exact + log2 odds ratio, batched
// ============================================================================
// Each element i is a 2x2 table [[a, b], [c, d]] where a/b are modified/
// canonical counts in sample 1 and c/d in sample 2. The two-sided p-value
// sums the hypergeometric pmf over all tables no more probable than the
// observed one, matching stats::fisher.test()'s dhyper + 1e-7 convention.

static double fisher_twosided(int a, int b, int c, int d) {
  int m  = a + c;                 // total modified across samples
  int n  = b + d;                 // total canonical
  int k  = a + b;                 // sample-1 calls
  int lo = MAX(0, k - n);
  int hi = MIN(k, m);
  if (lo > hi) return 1.0;        // degenerate margins
  double p_obs = dhyper((double)a, (double)m, (double)n, (double)k, 0);
  double sum   = 0.0;
  for (int x = lo; x <= hi; x++) {
    double px = dhyper((double)x, (double)m, (double)n, (double)k, 0);
    if (px <= p_obs * (1.0 + 1e-7)) sum += px;
  }
  return MIN(1.0, sum);
}

// Count cells arrive as integer or numeric columns; either may carry NA
static inline int cnt_int(SEXP col, int i, int *na) {
  if (TYPEOF(col) == INTSXP) {
    int v = INTEGER(col)[i];
    if (v == NA_INTEGER) { *na = 1; return 0; }
    return v;
  }
  double v = REAL(col)[i];
  if (ISNAN(v)) { *na = 1; return 0; }
  return (int)v;
}

SEXP C_fisher_test_batch(SEXP a_, SEXP b_, SEXP c_, SEXP d_) {
  int n = LENGTH(a_);
  if (LENGTH(b_) != n || LENGTH(c_) != n || LENGTH(d_) != n)
    Rf_error("C_fisher_test_batch: count vectors must have equal length");

  SEXP or_out = PROTECT(allocVector(REALSXP, n));
  SEXP p_out  = PROTECT(allocVector(REALSXP, n));
  double *or_ = REAL(or_out);
  double *p_  = REAL(p_out);

  for (int i = 0; i < n; i++) {
    int na = 0;
    int a = cnt_int(a_, i, &na);
    int b = cnt_int(b_, i, &na);
    int c = cnt_int(c_, i, &na);
    int d = cnt_int(d_, i, &na);
    if (na || (a + b + c + d) == 0) {
      or_[i] = NA_REAL;
      p_[i]  = NA_REAL;
      continue;
    }
    // Haldane-Anscombe 0.5 correction keeps zero cells finite
    or_[i] = log2(((double)a + 0.5) * ((double)d + 0.5) /
                  (((double)b + 0.5) * ((double)c + 0.5)));
    p_[i] = fisher_twosided(a, b, c, d);
  }

  const char *names[] = {"log2or", "pvalue", NULL};
  SEXP cols[] = {or_out, p_out};
  SEXP df = make_dataframe(cols, names, 2, n);
  UNPROTECT(2);
  return df;
}


// ============================================================================
//  C_ks_test — two-sample Kolmogorov-Smirnov test
// ============================================================================
// Statistic D = sup|F1(x) - F2(x)| computed by a merge-walk over the sorted
// samples (ties advanced together), identical to stats::ks.test. The p-value
// is the asymptotic two-sided Kolmogorov distribution
//   p = 2 * sum_{k>=1} (-1)^(k-1) exp(-2 k^2 h^2),  h = sqrt(ne) * D,
// with the effective sample size ne = n1*n2/(n1+n2); this matches
// stats::ks.test(..., exact = FALSE) to ~1e-15.

static int cmp_double(const void *a, const void *b) {
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}

SEXP C_ks_test(SEXP x_, SEXP y_) {
  if (TYPEOF(x_) != REALSXP || TYPEOF(y_) != REALSXP)
    Rf_error("C_ks_test: expects numeric vectors");

  int nx = LENGTH(x_), ny = LENGTH(y_);
  double *xs = (double *)ggmod_alloc((size_t)(nx > 0 ? nx : 1) * sizeof(double));
  double *ys = (double *)ggmod_alloc((size_t)(ny > 0 ? ny : 1) * sizeof(double));

  int n1 = 0, n2 = 0;
  for (int i = 0; i < nx; i++) {
    double v = REAL(x_)[i];
    if (!ISNAN(v)) xs[n1++] = v;
  }
  for (int j = 0; j < ny; j++) {
    double v = REAL(y_)[j];
    if (!ISNAN(v)) ys[n2++] = v;
  }
  qsort(xs, (size_t)n1, sizeof(double), cmp_double);
  qsort(ys, (size_t)n2, sizeof(double), cmp_double);

  double d = NA_REAL, p = NA_REAL;
  if (n1 > 0 && n2 > 0) {
    d = 0.0;
    int i = 0, j = 0;
    while (i < n1 || j < n2) {
      double v = (i < n1 && (j >= n2 || xs[i] <= ys[j])) ? xs[i] : ys[j];
      while (i < n1 && xs[i] <= v) i++;
      while (j < n2 && ys[j] <= v) j++;
      double diff = fabs((double)i / n1 - (double)j / n2);
      if (diff > d) d = diff;
    }

    double ne = (double)n1 * (double)n2 / ((double)n1 + (double)n2);
    double h  = sqrt(ne) * d;
    if (d <= 0.0) {
      p = 1.0;  // identical ECDFs; the alternating series diverges at h = 0
    } else {
      p = 0.0;
      for (int k = 1; k <= 1000; k++) {
        double term = exp(-2.0 * (double)k * (double)k * h * h);
        if (term < 1e-16) break;
        p += (k % 2 == 1 ? 2.0 : -2.0) * term;
      }
      if (p < 0.0) p = 0.0;
      if (p > 1.0) p = 1.0;
    }
  }

  SEXP d_out  = PROTECT(allocVector(REALSXP, 1));
  SEXP p_out  = PROTECT(allocVector(REALSXP, 1));
  SEXP n1_out = PROTECT(allocVector(INTSXP, 1));
  SEXP n2_out = PROTECT(allocVector(INTSXP, 1));
  REAL(d_out)[0] = d;
  REAL(p_out)[0] = p;
  INTEGER(n1_out)[0] = n1;
  INTEGER(n2_out)[0] = n2;

  free(xs);
  free(ys);

  const char *names[] = {"statistic", "pvalue", "n1", "n2", NULL};
  SEXP cols[] = {d_out, p_out, n1_out, n2_out};
  SEXP df = make_dataframe(cols, names, 4, 1);
  UNPROTECT(4);
  return df;
}
