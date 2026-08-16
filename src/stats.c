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
