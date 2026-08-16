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


// ============================================================================
//  C_read_mod_summary — per-(read, mod) modification call counters
// ============================================================================
// Single pass over per-call rows after qsort by (read_id, mod_name): each
// run becomes one output row with n_modified / n_canonical / n_ambiguous.

typedef struct {
  const char *rid;
  const char *mod;
  int callv;   // 0 = modified, 1 = canonical, 2 = ambiguous
} summary_row;

static int summary_row_cmp(const void *a, const void *b) {
  const summary_row *x = (const summary_row *)a, *y = (const summary_row *)b;
  int c = strcmp(x->rid, y->rid);
  if (c != 0) return c;
  return strcmp(x->mod, y->mod);
}

SEXP C_read_mod_summary(SEXP read_id_, SEXP call_, SEXP mod_name_) {
  int n = LENGTH(read_id_);
  if (LENGTH(call_) != n || LENGTH(mod_name_) != n)
    Rf_error("C_read_mod_summary: vectors must have equal length");

  summary_row *rows = (summary_row *)ggmod_alloc(
    (size_t)(n > 0 ? n : 1) * sizeof(summary_row));
  for (int i = 0; i < n; i++) {
    rows[i].rid  = CHAR(STRING_ELT(read_id_, i));
    rows[i].mod  = CHAR(STRING_ELT(mod_name_, i));
    const char *c = CHAR(STRING_ELT(call_, i));
    rows[i].callv = (strcmp(c, "modified") == 0) ? 0 :
                    (strcmp(c, "canonical") == 0) ? 1 : 2;
  }
  qsort(rows, (size_t)n, sizeof(summary_row), summary_row_cmp);

  // One row per (read, mod) run
  int n_runs = 0;
  for (int i = 0; i < n; i++)
    if (i == 0 || strcmp(rows[i].rid, rows[i - 1].rid) != 0 ||
        strcmp(rows[i].mod, rows[i - 1].mod) != 0) n_runs++;

  SEXP rid_out = PROTECT(allocVector(STRSXP,  n_runs));
  SEXP mod_out = PROTECT(allocVector(STRSXP,  n_runs));
  SEXP nm_out  = PROTECT(allocVector(INTSXP,  n_runs));
  SEXP nc_out  = PROTECT(allocVector(INTSXP,  n_runs));
  SEXP na_out  = PROTECT(allocVector(INTSXP,  n_runs));

  int out = -1;
  for (int i = 0; i < n; i++) {
    if (i == 0 || strcmp(rows[i].rid, rows[i - 1].rid) != 0 ||
        strcmp(rows[i].mod, rows[i - 1].mod) != 0) {
      out++;
      SET_STRING_ELT(rid_out, out, mkChar(rows[i].rid));
      SET_STRING_ELT(mod_out, out, mkChar(rows[i].mod));
      INTEGER(nm_out)[out] = 0;
      INTEGER(nc_out)[out] = 0;
      INTEGER(na_out)[out] = 0;
    }
    switch (rows[i].callv) {
      case 0: INTEGER(nm_out)[out]++; break;
      case 1: INTEGER(nc_out)[out]++; break;
      default: INTEGER(na_out)[out]++; break;
    }
  }
  free(rows);

  const char *names[] = {"read_id", "mod", "n_modified", "n_canonical",
                         "n_ambiguous", NULL};
  SEXP cols[] = {rid_out, mod_out, nm_out, nc_out, na_out};
  SEXP df = make_dataframe(cols, names, 5, n_runs);
  UNPROTECT(5);
  return df;
}


// ============================================================================
//  C_meth_entropy — methylation entropy over sliding k-site windows
// ============================================================================
// For each window of k consecutive called sites, reads covering ALL k sites
// vote a k-bit methylation pattern; Shannon entropy of the pattern
// distribution (bits) measures epiallele diversity. Reads with an ambiguous
// call in the window are skipped. Rows are sorted by (pos, read_id) so each
// site's reads form a sorted range — per-(read, site) lookup is a scan over
// that range only. Arrays + qsort, no hash maps.

typedef struct { int pos; const char *rid; int callv; } ent_row;

static int ent_row_cmp(const void *a, const void *b) {
  const ent_row *x = (const ent_row *)a, *y = (const ent_row *)b;
  if (x->pos != y->pos) return x->pos < y->pos ? -1 : 1;
  return strcmp(x->rid, y->rid);
}

SEXP C_meth_entropy(SEXP pos_, SEXP read_id_, SEXP call_, SEXP k_) {
  int n = LENGTH(pos_);
  int k = INTEGER(k_)[0];
  if (k < 1 || k > 16)
    Rf_error("C_meth_entropy: k must be in [1, 16], got %d", k);
  if (LENGTH(read_id_) != n || LENGTH(call_) != n)
    Rf_error("C_meth_entropy: vectors must have equal length");

  ent_row *rows = (ent_row *)ggmod_alloc((size_t)(n > 0 ? n : 1) * sizeof(ent_row));
  for (int i = 0; i < n; i++) {
    rows[i].pos = INTEGER(pos_)[i];
    if (rows[i].pos == NA_INTEGER)
      Rf_error("C_meth_entropy: NA positions are not allowed");
    rows[i].rid = CHAR(STRING_ELT(read_id_, i));
    const char *c = CHAR(STRING_ELT(call_, i));
    rows[i].callv = (strcmp(c, "modified") == 0) ? 0 :
                    (strcmp(c, "canonical") == 0) ? 1 : 2;
  }
  qsort(rows, (size_t)n, sizeof(ent_row), ent_row_cmp);

  // Distinct sites with their row ranges (rows sorted by pos)
  int *site_pos  = (int *)ggmod_alloc((size_t)(n > 0 ? n : 1) * sizeof(int));
  int *site_lo   = (int *)ggmod_alloc((size_t)(n > 0 ? n : 1) * sizeof(int));
  int *site_hi   = (int *)ggmod_alloc((size_t)(n > 0 ? n : 1) * sizeof(int));
  int n_sites = 0;
  for (int i = 0; i < n; i++) {
    if (n_sites == 0 || rows[i].pos != site_pos[n_sites - 1]) {
      site_pos[n_sites] = rows[i].pos;
      site_lo[n_sites]  = i;
      n_sites++;
    }
    site_hi[n_sites - 1] = i + 1;  // exclusive
  }

  int n_win = n_sites >= k ? n_sites - k + 1 : 0;
  int n_pat = 1 << k;
  int *counts = (int *)ggmod_calloc((size_t)n_pat, sizeof(int));

  SEXP pos_out = PROTECT(allocVector(INTSXP,  n_win));
  SEXP nr_out  = PROTECT(allocVector(INTSXP,  n_win));
  SEXP h_out   = PROTECT(allocVector(REALSXP, n_win));
  SEXP hn_out  = PROTECT(allocVector(REALSXP, n_win));

  for (int w = 0; w < n_win; w++) {
    memset(counts, 0, (size_t)n_pat * sizeof(int));
    int n_reads = 0;
    // Reads of the window's first site drive the pattern votes
    for (int r = site_lo[w]; r < site_hi[w]; r++) {
      const char *rid = rows[r].rid;
      if (rows[r].callv == 2) continue;  // ambiguous at first site
      int pattern = 0;
      int covered = 1;
      for (int j = 1; j < k; j++) {
        const char *target = NULL;
        for (int t = site_lo[w + j]; t < site_hi[w + j]; t++) {
          int cmp = strcmp(rows[t].rid, rid);
          if (cmp == 0) { target = rows[t].rid; if (rows[t].callv == 2) covered = 0; else pattern |= rows[t].callv == 0 ? (1 << j) : 0; break; }
          if (cmp > 0) break;  // sorted range: past the read
        }
        if (!covered || target == NULL) { covered = 0; break; }
      }
      if (!covered) continue;
      pattern |= rows[r].callv == 0 ? 1 : 0;
      counts[pattern]++;
      n_reads++;
    }

    INTEGER(pos_out)[w] = site_pos[w];
    INTEGER(nr_out)[w]  = n_reads;
    if (n_reads == 0) {
      REAL(h_out)[w]  = NA_REAL;
      REAL(hn_out)[w] = NA_REAL;
    } else {
      double h = 0.0;
      for (int p = 0; p < n_pat; p++) {
        if (counts[p] == 0) continue;
        double prob = (double)counts[p] / (double)n_reads;
        h -= prob * log2(prob);
      }
      REAL(h_out)[w]  = h;
      REAL(hn_out)[w] = k >= 2 ? h / (double)(k - 1) : NA_REAL;
    }
  }

  free(rows); free(site_pos); free(site_lo); free(site_hi); free(counts);
  const char *names[] = {"pos", "n_reads", "entropy", "entropy_norm", NULL};
  SEXP cols[] = {pos_out, nr_out, h_out, hn_out};
  SEXP df = make_dataframe(cols, names, 4, n_win);
  UNPROTECT(4);
  return df;
}
