#include "utils.h"

// ===================================================================
// GMM: 1D Gaussian Mixture Model via EM
// ===================================================================

static double gauss_dnorm(double x, double mean, double var) {
  double sd = sqrt(var);
  if (sd < 1e-300) sd = 1e-300;
  double z = (x - mean) / sd;
  return exp(-0.5 * z * z) / (sd * 2.5066282746310002);
}

static void k2_percentile_init(const double *sorted, int n,
                                double *means, double *vars, double *weights) {
  int split = n / 2;
  double max_gap = 0.0;
  int best_split = split;
  for (int i = n / 4; i < 3 * n / 4; i++) {
    double gap = sorted[i] - sorted[i - 1];
    if (gap > max_gap) { max_gap = gap; best_split = i; }
  }

  double sum1 = 0.0, sum2 = 0.0;
  for (int i = 0; i < best_split; i++) sum1 += sorted[i];
  for (int i = best_split; i < n; i++) sum2 += sorted[i];

  means[0] = sum1 / best_split;
  means[1] = sum2 / (n - best_split);
  vars[0] = 0.0; vars[1] = 0.0;
  for (int i = 0; i < best_split; i++)
    vars[0] += (sorted[i] - means[0]) * (sorted[i] - means[0]);
  for (int i = best_split; i < n; i++)
    vars[1] += (sorted[i] - means[1]) * (sorted[i] - means[1]);
  vars[0] = vars[0] / best_split;
  vars[1] = vars[1] / (n - best_split);
  weights[0] = (double)best_split / n;
  weights[1] = (double)(n - best_split) / n;
}

static void my_swap_double(double *a, double *b) { double t = *a; *a = *b; *b = t; }

// Core EM + BIC model selection. Fills means/vars/weights (sorted ascending
// when *best_k == 2) and *best_k in {1,2}. Degenerate inputs (n < 4 or
// n_unique < 3) yield *best_k = 1 with means = global mean. Shared by
// C_mixmodel_gmm (single interval) and C_batch_predict_dmr (vectorised).
static void fit_gmm(const double *fracs, int n, double reg_covar, int max_iter,
                    double tol, double means[2], double vars[2],
                    double weights[2], int *best_k) {
  *best_k = 1;
  double gm = 0.0;
  for (int i = 0; i < n; i++) gm += fracs[i];
  gm /= n;
  means[0] = gm; means[1] = gm;
  vars[0] = 0.0; vars[1] = 0.0;
  weights[0] = 1.0; weights[1] = 0.0;

  if (n < 4) return;

  double *sorted = (double *)malloc((size_t)n * sizeof(double));
  if (!sorted) Rf_error("OOM in fit_gmm (sorted)");
  memcpy(sorted, fracs, (size_t)n * sizeof(double));
  qsort(sorted, (size_t)n, sizeof(double), _cmp_double);

  int n_unique = 1;
  for (int i = 1; i < n; i++)
    if (sorted[i] != sorted[i - 1]) n_unique++;
  if (n_unique < 3) { free(sorted); return; }

  double best_bic = DBL_MAX;
  double best_means[2] = {0.0, 0.0};
  double best_vars[2] = {0.0, 0.0};
  double best_weights[2] = {0.0, 0.0};
  int bk = 1;

  for (int k = 1; k <= 2; k++) {
    double ml[2], vl[2], wl[2];

    if (k == 1) {
      ml[0] = 0.0;
      for (int i = 0; i < n; i++) ml[0] += fracs[i];
      ml[0] /= n;
      vl[0] = 0.0;
      for (int i = 0; i < n; i++)
        vl[0] += (fracs[i] - ml[0]) * (fracs[i] - ml[0]);
      vl[0] = vl[0] / n + reg_covar;
      wl[0] = 1.0;
    } else {
      k2_percentile_init(sorted, n, ml, vl, wl);
      vl[0] += reg_covar; vl[1] += reg_covar;
      if (vl[0] < reg_covar) vl[0] = reg_covar;
      if (vl[1] < reg_covar) vl[1] = reg_covar;
    }

    double prev_loglik = -DBL_MAX;
    double *resp = (double *)calloc((size_t)(n * k), sizeof(double));
    double *dens = (double *)calloc((size_t)(n * k), sizeof(double));
    if (!resp || !dens) {
      free(resp); free(dens); free(sorted);
      Rf_error("OOM in fit_gmm (resp/dens)");
    }

    for (int it = 0; it < max_iter; it++) {
      if (k == 1) {
        for (int i = 0; i < n; i++) resp[i] = 1.0;
        ml[0] = 0.0;
        for (int i = 0; i < n; i++) ml[0] += fracs[i];
        ml[0] /= n;
        vl[0] = 0.0;
        for (int i = 0; i < n; i++)
          vl[0] += (fracs[i] - ml[0]) * (fracs[i] - ml[0]);
        vl[0] = vl[0] / n + reg_covar;
        if (vl[0] < reg_covar) vl[0] = reg_covar;
        wl[0] = 1.0;
      } else {
        for (int j = 0; j < k; j++) {
          for (int i = 0; i < n; i++) {
            dens[i * k + j] = wl[j] * gauss_dnorm(fracs[i], ml[j], vl[j]);
          }
        }
        for (int i = 0; i < n; i++) {
          double total = dens[i * k] + dens[i * k + 1];
          if (total < 1e-300) total = 1e-300;
          resp[i * k] = dens[i * k] / total;
          resp[i * k + 1] = dens[i * k + 1] / total;
        }
        double nk[2] = {0.0, 0.0};
        for (int i = 0; i < n; i++) {
          nk[0] += resp[i * k]; nk[1] += resp[i * k + 1];
        }
        if (nk[0] < 1e-10) nk[0] = 1e-10;
        if (nk[1] < 1e-10) nk[1] = 1e-10;
        wl[0] = nk[0] / n; wl[1] = nk[1] / n;

        ml[0] = 0.0; ml[1] = 0.0;
        for (int i = 0; i < n; i++) {
          ml[0] += resp[i * k] * fracs[i];
          ml[1] += resp[i * k + 1] * fracs[i];
        }
        ml[0] /= nk[0]; ml[1] /= nk[1];

        vl[0] = 0.0; vl[1] = 0.0;
        for (int i = 0; i < n; i++) {
          double d0 = fracs[i] - ml[0], d1 = fracs[i] - ml[1];
          vl[0] += resp[i * k] * d0 * d0;
          vl[1] += resp[i * k + 1] * d1 * d1;
        }
        vl[0] = vl[0] / nk[0] + reg_covar;
        vl[1] = vl[1] / nk[1] + reg_covar;
        if (vl[0] < reg_covar) vl[0] = reg_covar;
        if (vl[1] < reg_covar) vl[1] = reg_covar;
      }

      double loglik = 0.0;
      if (k == 1) {
        for (int i = 0; i < n; i++)
          loglik += log(gauss_dnorm(fracs[i], ml[0], vl[0]));
      } else {
        for (int i = 0; i < n; i++) {
          double d = wl[0] * gauss_dnorm(fracs[i], ml[0], vl[0]) +
                     wl[1] * gauss_dnorm(fracs[i], ml[1], vl[1]);
          loglik += log(d < 1e-300 ? 1e-300 : d);
        }
      }

      if (fabs(loglik - prev_loglik) < tol) break;
      prev_loglik = loglik;
    }

    int n_params = (k == 1) ? 2 : 6;
    double bic = -2.0 * prev_loglik + n_params * log((double)n);

    if (bic < best_bic) {
      best_bic = bic;
      bk = k;
      best_means[0] = ml[0]; best_means[1] = (k == 1) ? ml[0] : ml[1];
      best_vars[0] = vl[0]; best_vars[1] = (k == 1) ? vl[0] : vl[1];
      best_weights[0] = wl[0]; best_weights[1] = (k == 1) ? 0.0 : wl[1];
    }

    free(resp); free(dens);
  }

  if (bk == 2 && best_means[0] > best_means[1]) {
    my_swap_double(&best_means[0], &best_means[1]);
    my_swap_double(&best_vars[0], &best_vars[1]);
    my_swap_double(&best_weights[0], &best_weights[1]);
  }

  means[0] = best_means[0]; means[1] = best_means[1];
  vars[0] = best_vars[0]; vars[1] = best_vars[1];
  weights[0] = best_weights[0]; weights[1] = best_weights[1];
  *best_k = bk;
  free(sorted);
}

// DMR sigmetrics from a 2-component fit, rounded exactly as the R-facing path.
// best_k must be 2 on entry.
static void fill_sigmetrics(const double means[2], const double vars[2],
                            const double weights[2], int n,
                            double *gs0, double *gs1, double *group_ratio,
                            double *raw_diff, double *cohens_d,
                            double *sep_ratio, double *overlap_frac) {
  double std1 = sqrt(vars[0]);
  double std2 = sqrt(vars[1]);
  double rd = fabs(means[1] - means[0]);
  double pooled_std = sqrt((weights[0] * vars[0] + weights[1] * vars[1]) /
                           (weights[0] + weights[1]));
  double cd = (pooled_std > 0.0) ? rd / pooled_std : INFINITY;
  double avg_std = (std1 + std2) / 2.0;
  double sr = (avg_std > 0.0) ? rd / avg_std : INFINITY;

  double lo = MAX(means[0] - 2 * std1, means[1] - 2 * std2);
  double hi = MIN(means[0] + 2 * std1, means[1] + 2 * std2);
  double overlap_region = MAX(0.0, hi - lo);
  double total_span = 4.0 * (std1 + std2);
  double of = (total_span > 0.0) ? overlap_region / total_span : 1.0;

  double a = round(weights[0] * n);
  double b = round(weights[1] * n);
  double max_gs = MAX(a, b);
  double gr = (max_gs > 0.0) ? MIN(a, b) / max_gs : 0.0;

  *gs0 = a; *gs1 = b;
  *group_ratio  = round(gr * 10000.0) / 10000.0;
  *raw_diff     = round(rd * 1000000.0) / 1000000.0;
  *cohens_d     = round(cd * 10000.0) / 10000.0;
  *sep_ratio    = round(sr * 10000.0) / 10000.0;
  *overlap_frac = round(of * 10000.0) / 10000.0;
}

SEXP C_mixmodel_gmm(SEXP fracs_, SEXP reg_covar_, SEXP max_iter_, SEXP tol_) {
  int n = LENGTH(fracs_);
  double* fracs = REAL(fracs_);
  double reg_covar = REAL(reg_covar_)[0];
  int max_iter = INTEGER(max_iter_)[0];
  double tol = REAL(tol_)[0];

  SEXP result = PROTECT(Rf_allocVector(VECSXP, 2));
  SEXP result_nm = PROTECT(Rf_allocVector(STRSXP, 2));
  SET_STRING_ELT(result_nm, 0, Rf_mkChar("means"));
  SET_STRING_ELT(result_nm, 1, Rf_mkChar("sigmetrics"));
  Rf_setAttrib(result, R_NamesSymbol, result_nm);

  SEXP means_out = PROTECT(Rf_allocVector(REALSXP, 2));

  double means[2], vars[2], weights[2];
  int best_k = 1;
  fit_gmm(fracs, n, reg_covar, max_iter, tol, means, vars, weights, &best_k);

  REAL(means_out)[0] = means[0];
  REAL(means_out)[1] = means[1];
  SET_VECTOR_ELT(result, 0, means_out);

  if (best_k == 2) {
    double gs0, gs1, group_ratio, raw_diff, cohens_d, sep_ratio, overlap_frac;
    fill_sigmetrics(means, vars, weights, n,
                    &gs0, &gs1, &group_ratio, &raw_diff,
                    &cohens_d, &sep_ratio, &overlap_frac);

    SEXP sm = PROTECT(Rf_allocVector(VECSXP, 6));
    SEXP sm_nm = PROTECT(Rf_allocVector(STRSXP, 6));

    SEXP gs = PROTECT(Rf_allocVector(REALSXP, 2));
    REAL(gs)[0] = gs0; REAL(gs)[1] = gs1;
    SEXP gr = PROTECT(Rf_allocVector(REALSXP, 1));
    REAL(gr)[0] = group_ratio;
    SEXP rd = PROTECT(Rf_allocVector(REALSXP, 1));
    REAL(rd)[0] = raw_diff;
    SEXP cd = PROTECT(Rf_allocVector(REALSXP, 1));
    REAL(cd)[0] = cohens_d;
    SEXP sr = PROTECT(Rf_allocVector(REALSXP, 1));
    REAL(sr)[0] = sep_ratio;
    SEXP of = PROTECT(Rf_allocVector(REALSXP, 1));
    REAL(of)[0] = overlap_frac;

    SET_VECTOR_ELT(sm, 0, gs);
    SET_VECTOR_ELT(sm, 1, gr);
    SET_VECTOR_ELT(sm, 2, rd);
    SET_VECTOR_ELT(sm, 3, cd);
    SET_VECTOR_ELT(sm, 4, sr);
    SET_VECTOR_ELT(sm, 5, of);

    SET_STRING_ELT(sm_nm, 0, Rf_mkChar("group_sizes"));
    SET_STRING_ELT(sm_nm, 1, Rf_mkChar("group_ratio"));
    SET_STRING_ELT(sm_nm, 2, Rf_mkChar("raw_difference"));
    SET_STRING_ELT(sm_nm, 3, Rf_mkChar("cohens_d"));
    SET_STRING_ELT(sm_nm, 4, Rf_mkChar("separation_ratio"));
    SET_STRING_ELT(sm_nm, 5, Rf_mkChar("overlap_fraction"));
    Rf_setAttrib(sm, R_NamesSymbol, sm_nm);

    SET_VECTOR_ELT(result, 1, sm);
    UNPROTECT(8);
  } else {
    SET_VECTOR_ELT(result, 1, R_NilValue);
  }

  UNPROTECT(3);
  return result;
}

// Batched DMR prediction: fits a GMM per interval (dropping NA/NaN values),
// and returns a numeric data.frame for the intervals that yield a 2-component
// fit (best_k == 2). Skipped intervals are omitted so the caller keeps defaults.
// Columns: interval_idx, mean0, mean1, gs0, gs1, group_ratio, raw_difference,
// cohens_d, overlap_fraction — sigmetrics already rounded as in C_mixmodel_gmm.
SEXP C_batch_predict_dmr(SEXP fracs_list_, SEXP interval_idx_, SEXP minreads_,
                         SEXP minratio_, SEXP maxoverlap_, SEXP mindiff_) {
  // thresholds reserved for a future C-side is_dmr; is_dmr is evaluated in R
  // from the returned sigmetrics, so the values are accepted but unused here.
  (void)minreads_; (void)minratio_; (void)maxoverlap_; (void)mindiff_;

  int n_intervals = LENGTH(fracs_list_);
  const int *idx = INTEGER(interval_idx_);

  int_vec iidx;  iv_init(&iidx, 64);
  double_vec m0, m1, gs0, gs1, gr, rd, cd, of;
  dv_init(&m0, 64); dv_init(&m1, 64);
  dv_init(&gs0, 64); dv_init(&gs1, 64);
  dv_init(&gr, 64); dv_init(&rd, 64);
  dv_init(&cd, 64); dv_init(&of, 64);

  for (int i = 0; i < n_intervals; i++) {
    SEXP fv = VECTOR_ELT(fracs_list_, i);
    int fn = LENGTH(fv);
    double *fraw = REAL(fv);

    // Drop NA/NaN (R: fracs[!is.na(fracs)]); NaN != NaN, so this also drops NA.
    double *clean = (double *)malloc((size_t)(fn > 0 ? fn : 1) * sizeof(double));
    if (!clean) {
      iv_free(&iidx); dv_free(&m0); dv_free(&m1); dv_free(&gs0); dv_free(&gs1);
      dv_free(&gr); dv_free(&rd); dv_free(&cd); dv_free(&of);
      Rf_error("OOM in C_batch_predict_dmr (clean)");
    }
    int cn = 0;
    for (int j = 0; j < fn; j++)
      if (fraw[j] == fraw[j]) clean[cn++] = fraw[j];
    if (cn == 0) { free(clean); continue; }

    double means[2], vars[2], weights[2];
    int best_k = 1;
    fit_gmm(clean, cn, 1e-4, 500, 1e-4, means, vars, weights, &best_k);
    free(clean);
    if (best_k != 2) continue;

    double g0, g1, group_ratio, raw_diff, cohens_d, sep_ratio, overlap_frac;
    fill_sigmetrics(means, vars, weights, cn,
                    &g0, &g1, &group_ratio, &raw_diff,
                    &cohens_d, &sep_ratio, &overlap_frac);

    iv_push(&iidx, idx[i]);
    dv_push(&m0, means[0]); dv_push(&m1, means[1]);
    dv_push(&gs0, g0); dv_push(&gs1, g1);
    dv_push(&gr, group_ratio); dv_push(&rd, raw_diff);
    dv_push(&cd, cohens_d); dv_push(&of, overlap_frac);
  }

  int nr = iidx.len;
  SEXP c_i  = PROTECT(Rf_allocVector(INTSXP, nr));
  SEXP c_m0 = PROTECT(Rf_allocVector(REALSXP, nr));
  SEXP c_m1 = PROTECT(Rf_allocVector(REALSXP, nr));
  SEXP c_s0 = PROTECT(Rf_allocVector(REALSXP, nr));
  SEXP c_s1 = PROTECT(Rf_allocVector(REALSXP, nr));
  SEXP c_gr = PROTECT(Rf_allocVector(REALSXP, nr));
  SEXP c_rd = PROTECT(Rf_allocVector(REALSXP, nr));
  SEXP c_cd = PROTECT(Rf_allocVector(REALSXP, nr));
  SEXP c_of = PROTECT(Rf_allocVector(REALSXP, nr));
  for (int i = 0; i < nr; i++) {
    INTEGER(c_i)[i] = iidx.data[i];
    REAL(c_m0)[i] = m0.data[i]; REAL(c_m1)[i] = m1.data[i];
    REAL(c_s0)[i] = gs0.data[i]; REAL(c_s1)[i] = gs1.data[i];
    REAL(c_gr)[i] = gr.data[i]; REAL(c_rd)[i] = rd.data[i];
    REAL(c_cd)[i] = cd.data[i]; REAL(c_of)[i] = of.data[i];
  }

  SEXP cols[9] = { c_i, c_m0, c_m1, c_s0, c_s1, c_gr, c_rd, c_cd, c_of };
  const char *names[9] = {
    "interval_idx", "mean0", "mean1", "gs0", "gs1",
    "group_ratio", "raw_difference", "cohens_d", "overlap_fraction"
  };
  SEXP df = PROTECT(make_dataframe(cols, names, 9, nr));

  iv_free(&iidx); dv_free(&m0); dv_free(&m1);
  dv_free(&gs0); dv_free(&gs1); dv_free(&gr);
  dv_free(&rd); dv_free(&cd); dv_free(&of);

  UNPROTECT(10);
  return df;
}
