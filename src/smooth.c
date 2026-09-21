#include "utils.h"

static void compute_window(int window_len, const char *window, double *w) {
  if (window_len == 1) {
    w[0] = 1.0;
    return;
  }

  double n_1 = (double)(window_len - 1);

  if (strcmp(window, "flat") == 0) {
    for (int i = 0; i < window_len; i++) w[i] = 1.0;
  } else if (strcmp(window, "hanning") == 0) {
    for (int i = 0; i < window_len; i++) {
      w[i] = 0.5 - 0.5 * cos(2.0 * M_PI * i / n_1);
    }
  } else if (strcmp(window, "hamming") == 0) {
    for (int i = 0; i < window_len; i++) {
      w[i] = 0.54 - 0.46 * cos(2.0 * M_PI * i / n_1);
    }
  } else if (strcmp(window, "bartlett") == 0) {
    double step = 2.0 / n_1;
    for (int i = 0; i < window_len; i++) {
      double val = -1.0 + i * step;
      w[i] = 1.0 - fabs(val);
    }
  } else if (strcmp(window, "blackman") == 0) {
    for (int i = 0; i < window_len; i++) {
      w[i] = 0.42 - 0.5 * cos(2.0 * M_PI * i / n_1) +
             0.08 * cos(4.0 * M_PI * i / n_1);
    }
  } else {
    // No silent fallback: the R/CLI layer validates window names, so an
    // unknown name reaching C is a programming error
    Rf_error("unknown smoothing window '%s' (expected flat/hanning/hamming/"
             "bartlett/blackman)", window);
  }

  double w_sum = 0.0;
  for (int i = 0; i < window_len; i++) w_sum += w[i];
  for (int i = 0; i < window_len; i++) w[i] /= w_sum;
}


SEXP C_generate_window_cpp(SEXP window_len_, SEXP window_) {
  int window_len = INTEGER(window_len_)[0];
  const char* win = CHAR(STRING_ELT(window_, 0));

  SEXP result = PROTECT(Rf_allocVector(REALSXP, window_len));
  compute_window(window_len, win, REAL(result));
  UNPROTECT(1);
  return result;
}


SEXP C_smooth_np_cpp(SEXP x_, SEXP window_len_, SEXP window_) {
  int n = LENGTH(x_);
  double* x = REAL(x_);
  int window_len = INTEGER(window_len_)[0];
  if (window_len < 1) Rf_error("smooth_np: window_len must be >= 1, got %d", window_len);
  const char* win = CHAR(STRING_ELT(window_, 0));

  SEXP result = PROTECT(Rf_allocVector(REALSXP, n));
  double* out = REAL(result);

  if (n == 0 || n < 3) {
    for (int i = 0; i < n; i++) out[i] = x[i];
    UNPROTECT(1);
    return result;
  }

  if (window_len % 2 != 0) window_len++;
  if (window_len >= n) {
    for (int i = 0; i < n; i++) out[i] = x[i];
    UNPROTECT(1);
    return result;
  }

  double_vec w;
  dv_init(&w, window_len);
  w.len = window_len;
  compute_window(window_len, win, w.data);

  int half = window_len / 2;

  for (int i = 0; i < n; i++) {
    int data_start = i - half;
    int data_end   = data_start + window_len - 1;

    int valid_start = data_start < 0 ? 0 : data_start;
    int valid_end   = data_end >= n ? n - 1 : data_end;

    if (valid_start > valid_end) {
      out[i] = NA_REAL;
      continue;
    }

    int w_start = valid_start - data_start;
    double w_sum = 0.0, weighted_sum = 0.0;
    for (int j = valid_start, wj = w_start; j <= valid_end; j++, wj++) {
      // Window centres with no calls (slide_window() returns NA there) carry no
      // information: dropping them and renormalising the weights keeps the
      // curve where the neighbouring sites do have data. Letting NA feed the
      // sum blanked every centre within half a window of one gap - with the
      // auto window (tens of sites) that erased whole kilobases and left a
      // handful of points that geom_line then joined with straight lines.
      if (ISNAN(x[j])) continue;
      w_sum += w.data[wj];
      weighted_sum += x[j] * w.data[wj];
    }
    out[i] = w_sum > 0.0 ? weighted_sum / w_sum : NA_REAL;
  }

  dv_free(&w);
  UNPROTECT(1);
  return result;
}

// Sliding window methylation fraction using pre-computed cumulative sums
SEXP C_slide_window(SEXP locs_, SEXP is_mod_cum_, SEXP is_can_cum_,
                    SEXP centers_, SEXP width_, SEXP step_) {
  int n = LENGTH(locs_);
  int* locs = INTEGER(locs_);
  int* is_mod_cum = INTEGER(is_mod_cum_);
  int* is_can_cum = INTEGER(is_can_cum_);
  int n_centers = LENGTH(centers_);
  int* centers = INTEGER(centers_);
  int width = INTEGER(width_)[0];
  int half_width = width / 2;
  (void)step_;  // step is used by caller to generate centers

  SEXP result = PROTECT(Rf_allocVector(REALSXP, n_centers));
  double* out = REAL(result);

  for (int ci = 0; ci < n_centers; ci++) {
    if (centers[ci] == NA_INTEGER || centers[ci] < 0) {
      out[ci] = NA_REAL; continue;
    }
    int win_start = centers[ci] - half_width;
    int win_end   = centers[ci] + half_width;

    // findInterval equivalent: count elements <= query
    int left = -1, right = -1;
    int lo = 0, hi = n - 1;
    while (lo <= hi) {
      int mid = (lo + hi) / 2;
      if (locs[mid] <= win_start - 1) { left = mid; lo = mid + 1; }
      else { hi = mid - 1; }
    }
    lo = 0; hi = n - 1;
    while (lo <= hi) {
      int mid = (lo + hi) / 2;
      if (locs[mid] <= win_end) { right = mid; lo = mid + 1; }
      else { hi = mid - 1; }
    }

    if (right > left) {
      int mod = is_mod_cum[right] - (left >= 0 ? is_mod_cum[left] : 0);
      int can = is_can_cum[right] - (left >= 0 ? is_can_cum[left] : 0);
      int total = mod + can;
      out[ci] = (total > 0) ? (double)mod / (double)total : NA_REAL;
    } else {
      out[ci] = NA_REAL;
    }
  }

  UNPROTECT(1);
  return result;
}
