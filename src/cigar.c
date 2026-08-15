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
