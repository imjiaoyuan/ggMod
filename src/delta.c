#include "utils.h"

SEXP C_deltas_to_positions_cpp(
    SEXP seq_, SEXP base_, SEXP deltas_, SEXP from_three_prime_
) {
  const char* seq = CHAR(STRING_ELT(seq_, 0));
  char base = CHAR(STRING_ELT(base_, 0))[0];
  int nd = LENGTH(deltas_);
  int* deltas = INTEGER(deltas_);
  int from_3prime = LOGICAL(from_three_prime_)[0];

  if (nd == 0) return Rf_allocVector(INTSXP, 0);

  int seq_len = (int)strlen(seq);

  // Build 1-based indices of matching bases
  int_vec base_positions;
  iv_init(&base_positions, seq_len / 4);
  if (from_3prime) {
    for (int i = seq_len - 1; i >= 0; i--) {
      if (seq[i] == base) iv_push(&base_positions, i + 1);
    }
  } else {
    for (int i = 0; i < seq_len; i++) {
      if (seq[i] == base) iv_push(&base_positions, i + 1);
    }
  }

  int n_bp = base_positions.len;
  SEXP result = PROTECT(Rf_allocVector(INTSXP, nd));
  int* r = INTEGER(result);

  if (n_bp == 0) {
    for (int i = 0; i < nd; i++) r[i] = NA_INTEGER;
    iv_free(&base_positions);
    UNPROTECT(1);
    return result;
  }

  int cum_pos = 0;
  for (int i = 0; i < nd; i++) {
    // Guard against negative deltas and signed overflow of cum_pos (which
    // would wrap and could pass the bounds check below -> OOB read).
    if (deltas[i] < 0 || cum_pos > INT_MAX - deltas[i] - 1) {
      r[i] = NA_INTEGER;
      continue;
    }
    cum_pos += deltas[i] + 1;
    if (cum_pos <= n_bp && cum_pos >= 1) {
      int bp = base_positions.data[cum_pos - 1];
      r[i] = from_3prime ? seq_len - bp + 1 : bp;
    } else {
      r[i] = NA_INTEGER;
    }
  }

  iv_free(&base_positions);
  UNPROTECT(1);
  return result;
}
