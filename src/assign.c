#include <R.h>
#include <Rinternals.h>
#include "utils.h"

/* Binary search: largest index j (0-based) such that iv_starts[j] <= pos.
 * Returns -1 if pos < iv_starts[0]. */
static int find_interval_le(const int *iv_starts, int n_iv, int pos) {
  int lo = 0, hi = n_iv - 1;
  while (lo <= hi) {
    int mid = lo + (hi - lo) / 2;
    if (iv_starts[mid] <= pos)
      lo = mid + 1;
    else
      hi = mid - 1;
  }
  return hi;  /* hi = lo - 1 = last index where iv_starts[idx] <= pos */
}

/* Assign reads to intervals based on CIGAR-aware overlap.
 *
 * Input:
 *   pos_        : integer vector, read start positions (1-based)
 *   cigar_span_ : integer vector, reference span per read (from cigar_ref_span_batch)
 *   iv_starts_  : integer vector, interval start positions (1-based, sorted)
 *   iv_ends_    : integer vector, interval end positions (1-based)
 *
 * Returns: list of length n_iv, each element an integer vector of 1-based
 *          read indices assigned to that interval. */
SEXP C_assign_reads_to_intervals(SEXP pos_, SEXP cigar_span_,
                                  SEXP iv_starts_, SEXP iv_ends_) {
  int n_reads   = Rf_length(pos_);
  int n_iv      = Rf_length(iv_starts_);
  const int *pos         = INTEGER(pos_);
  const int *cigar_span  = INTEGER(cigar_span_);
  const int *iv_starts   = INTEGER(iv_starts_);
  const int *iv_ends     = INTEGER(iv_ends_);

  /* Pre-allocate per-interval dynamic arrays */
  int_vec *per_iv = (int_vec *)calloc((size_t)n_iv, sizeof(int_vec));
  if (!per_iv) Rf_error("OOM in C_assign_reads_to_intervals");
  for (int j = 0; j < n_iv; j++)
    iv_init(&per_iv[j], 16);

  /* Assign each read to overlapping intervals */
  for (int i = 0; i < n_reads; i++) {
    int pos_i   = pos[i];
    int read_end = pos_i + cigar_span[i];

    /* findInterval equivalent: largest j with iv_starts[j] <= pos_i */
    int j = find_interval_le(iv_starts, n_iv, pos_i);
    if (j < 0) j = 0;  /* read starts before first interval */

    /* Walk forward through overlapping intervals */
    while (j < n_iv && pos_i <= iv_ends[j] && read_end >= iv_starts[j]) {
      iv_push(&per_iv[j], i + 1);  /* store 1-based read index */
      j++;
    }
  }

  /* Build R list of integer vectors */
  SEXP result = PROTECT(Rf_allocVector(VECSXP, n_iv));
  for (int j = 0; j < n_iv; j++) {
    int nj = per_iv[j].len;
    SEXP rv = PROTECT(Rf_allocVector(INTSXP, nj));
    if (nj > 0) memcpy(INTEGER(rv), per_iv[j].data, (size_t)nj * sizeof(int));
    SET_VECTOR_ELT(result, j, rv);
    UNPROTECT(1);
    free(per_iv[j].data);
  }
  free(per_iv);

  UNPROTECT(1);
  return result;
}
