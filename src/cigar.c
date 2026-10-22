#include "cigar_shared.h"

SEXP C_parse_cigar_cpp(SEXP cigar_) {
  const char* cigar = CHAR(STRING_ELT(cigar_, 0));

  if (strcmp(cigar, "*") == 0) {
    SEXP op_col  = PROTECT(Rf_allocVector(STRSXP, 0));
    SEXP len_col = PROTECT(Rf_allocVector(INTSXP, 0));
    SEXP cols[2] = {op_col, len_col};
    const char *colnames[2] = {"op", "len"};
    SEXP df = make_dataframe(cols, colnames, 2, 0);
    UNPROTECT(2);
    return df;
  }

  int n = (int)strlen(cigar);
  int i = 0;

  char_vec ops;
  int_vec  lens;
  cv_init(&ops, 64);
  iv_init(&lens, 64);

  while (i < n) {
    int len = 0;
    while (i < n && cigar[i] >= '0' && cigar[i] <= '9') {
      if (len > 214748364) break;  // overflow guard: > INT_MAX/10
      len = len * 10 + (cigar[i] - '0');
      i++;
    }
    if (i < n) {
      cv_push(&ops, cigar[i]);
      iv_push(&lens, len);
      i++;
    }
  }

  int nrow = ops.len;

  SEXP op_col  = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP len_col = PROTECT(Rf_allocVector(INTSXP, nrow));
  for (int j = 0; j < nrow; j++) {
    char op_str[2] = {ops.data[j], '\0'};
    SET_STRING_ELT(op_col, j, Rf_mkChar(op_str));
    INTEGER(len_col)[j] = lens.data[j];
  }

  SEXP cols[2] = {op_col, len_col};
  const char *colnames[2] = {"op", "len"};
  SEXP df = make_dataframe(cols, colnames, 2, nrow);

  cv_free(&ops);
  iv_free(&lens);
  UNPROTECT(2);
  return df;
}


SEXP C_read_to_ref_map_cpp(SEXP cigar_, SEXP ref_start_, SEXP seq_length_) {
  const char* cigar = CHAR(STRING_ELT(cigar_, 0));
  int ref_start = INTEGER(ref_start_)[0];
  int seq_length = INTEGER(seq_length_)[0];

  SEXP mapping = PROTECT(Rf_allocVector(INTSXP, seq_length));
  int* m = INTEGER(mapping);

  if (strcmp(cigar, "*") == 0) {
    for (int i = 0; i < seq_length; i++) m[i] = NA_INTEGER;
    UNPROTECT(1);
    return mapping;
  }

  // Use shared helper (utils.h), then copy to R integer vector
  int *raw = cigar_build_ref_map(cigar, ref_start, seq_length, -1);
  if (!raw) {
    for (int i = 0; i < seq_length; i++) m[i] = NA_INTEGER;
  } else {
    for (int i = 0; i < seq_length; i++)
      m[i] = (raw[i] >= 0) ? raw[i] : NA_INTEGER;
    free(raw);
  }

  UNPROTECT(1);
  return mapping;
}

// Batch reference-span computation for a character vector of CIGAR strings.
SEXP C_cigar_ref_span_batch(SEXP cigars_) {
  int N = LENGTH(cigars_);
  SEXP result = PROTECT(Rf_allocVector(INTSXP, N));
  int* out = INTEGER(result);

  for (int idx = 0; idx < N; idx++) {
    SEXP el = STRING_ELT(cigars_, idx);
    if (el == NA_STRING) {
      out[idx] = 0;
      continue;
    }
    const char* cigar = CHAR(el);
    if (strcmp(cigar, "*") == 0) {
      out[idx] = 0;
      continue;
    }

    int span = 0;
    int n = (int)strlen(cigar);
    int i = 0;
    while (i < n) {
      int op_len = 0;
      while (i < n && cigar[i] >= '0' && cigar[i] <= '9') {
        if (op_len > 214748364) break;  // overflow guard: > INT_MAX/10
        op_len = op_len * 10 + (cigar[i] - '0');
        i++;
      }
      if (i >= n) break;
      char op = cigar[i];
      i++;
      switch (op) {
        case 'M': case '=': case 'X': case 'D': case 'N':
          span += op_len;
          break;
        default:
          break;
      }
    }
    out[idx] = span;
  }

  UNPROTECT(1);
  return result;
}

// CIGAR-aware read depth sampled at given positions (browser-style coverage).
//
// The old coverage path used POS + query length as the read span, which is
// wrong for any alignment whose reference span differs from its query length:
// soft-clips stop early and, in RNA mode, a spliced read (CIGAR N) reported
// only its first exon - the coverage track collapsed onto the read starts and
// never reached the exon bodies drawn right above it. Here every aligned
// reference block (M/=/X/D) adds one to the depth, while N (intron) and
// I/S/H/P (query-only) advance the cursor without painting: an intron is not
// sequenced, so it carries no coverage.
//
// Depth is a difference array over the window so the whole pileup costs
// O(reads * CIGAR ops + window) regardless of the number of positions asked.
//
// @param cigars Character vector of CIGAR strings.
// @param starts Numeric/integer vector of 1-based alignment starts (POS).
// @param positions Numeric vector of genomic positions to report depth at.
// @param win_start,win_end Integer window enclosing every position.
// @return Integer vector of depths (0 outside the window / for "*").
SEXP C_cigar_depth_at(SEXP cigars_, SEXP starts_, SEXP positions_,
                      SEXP win_start_, SEXP win_end_) {
  R_xlen_t N = XLENGTH(cigars_);
  R_xlen_t P = XLENGTH(positions_);
  int win_start = Rf_asInteger(win_start_);
  int win_end   = Rf_asInteger(win_end_);
  if (win_start == NA_INTEGER || win_end == NA_INTEGER)
    Rf_error("C_cigar_depth_at: window bounds must not be NA");
  if (win_end < win_start) {
    int tmp = win_start; win_start = win_end; win_end = tmp;
  }

  size_t n = (size_t)(win_end - win_start + 1);
  int *diff = (int *)R_alloc(n + 1, sizeof(int));
  memset(diff, 0, (n + 1) * sizeof(int));

  int starts_real = (TYPEOF(starts_) == REALSXP);
  double *starts_d = starts_real ? REAL(starts_) : NULL;
  int *starts_i = starts_real ? NULL : INTEGER(starts_);

  for (R_xlen_t i = 0; i < N; i++) {
    SEXP el = STRING_ELT(cigars_, i);
    if (el == NA_STRING) continue;
    const char *c = CHAR(el);
    if (c[0] == '\0' || (c[0] == '*' && c[1] == '\0')) continue;

    int start_i = starts_real ? (int)starts_d[i] : starts_i[i];
    if (start_i == NA_INTEGER) continue;

    int pos = start_i;
    const char *p = c;
    while (*p) {
      int len = 0;
      while (*p >= '0' && *p <= '9') {
        if (len > 214748364) break;  // overflow guard, as in cigar_build_ref_map
        len = len * 10 + (*p - '0');
        p++;
      }
      char op = *p;
      if (op == '\0') break;
      p++;
      if (len <= 0) continue;

      if (op == 'M' || op == '=' || op == 'X' || op == 'D') {
        long lo = (long)pos;
        long hi = (long)pos + (long)len - 1L;
        if (hi >= (long)win_start && lo <= (long)win_end) {
          if (lo < (long)win_start) lo = win_start;
          if (hi > (long)win_end)   hi = win_end;
          diff[lo - win_start] += 1;
          diff[hi - win_start + 1] -= 1;
        }
        pos += len;
      } else if (op == 'N') {
        pos += len;            // spliced gap: reference-only, no depth
      }
      // I / S / H / P consume query only - no reference advance
    }
  }

  int *cum = (int *)R_alloc(n, sizeof(int));
  long cur = 0;
  for (size_t k = 0; k < n; k++) {
    cur += diff[k];
    cum[k] = (int)cur;
  }

  SEXP out = PROTECT(Rf_allocVector(INTSXP, P));
  int *o = INTEGER(out);
  int pos_real = (TYPEOF(positions_) == REALSXP);
  double *pos_d = pos_real ? REAL(positions_) : NULL;
  int *pos_i = pos_real ? NULL : INTEGER(positions_);

  for (R_xlen_t j = 0; j < P; j++) {
    double pv = pos_real ? pos_d[j] : (double)pos_i[j];
    if (!R_FINITE(pv)) { o[j] = 0; continue; }
    long idx = (long)floor(pv) - win_start;
    if (idx < 0 || idx >= (long)n) { o[j] = 0; continue; }
    o[j] = cum[idx];
  }

  UNPROTECT(1);
  return out;
}
