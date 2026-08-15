#include "utils.h"

// Fast motif-site scanning in a DNA sequence.
SEXP C_find_motif_sites(SEXP seq_, SEXP motifs_) {
  const char* seq = CHAR(STRING_ELT(seq_, 0));
  int seq_len = (int)strlen(seq);
  int n_motifs = LENGTH(motifs_);

  // Plain append + one qsort: sorted-set insertion is O(n) per insert
  // (O(n^2) total) and genome-wide scans hit millions of sites
  int_vec sites;
  iv_init(&sites, 1024);

  for (int mi = 0; mi < n_motifs; mi++) {
    const char* motif = CHAR(STRING_ELT(motifs_, mi));
    int motif_len = (int)strlen(motif);
    if (motif_len == 0 || motif_len > seq_len) continue;

    // Build reverse complement (motif_len usually small, malloc safe)
    char *rc = (char *)malloc((size_t)(motif_len + 1));
    if (!rc) Rf_error("OOM building reverse complement in C_find_motif_sites");
    for (int k = 0; k < motif_len; k++) {
      switch (motif[motif_len - 1 - k]) {
        case 'A': case 'a': rc[k] = 'T'; break;
        case 'T': case 't': rc[k] = 'A'; break;
        case 'C': case 'c': rc[k] = 'G'; break;
        case 'G': case 'g': rc[k] = 'C'; break;
        default:  rc[k] = motif[motif_len - 1 - k]; break;
      }
    }
    rc[motif_len] = '\0';

    const char* patterns[2] = {motif, rc};
    for (int p = 0; p < 2; p++) {
      if (p == 1 && strcasecmp(motif, rc) == 0) continue;
      const char* pat = patterns[p];
      for (int i = 0; i <= seq_len - motif_len; i++) {
        if (strncasecmp(seq + i, pat, (size_t)motif_len) == 0)
          iv_push(&sites, i + 1);
      }
    }
    free(rc);
  }

  // Sort + dedupe in one linear pass (preserves the sorted-unique contract)
  qsort(sites.data, (size_t)sites.len, sizeof(int), _cmp_int);
  int n_out = 0;
  for (int k = 0; k < sites.len; k++) {
    if (n_out == 0 || sites.data[k] != sites.data[n_out - 1])
      sites.data[n_out++] = sites.data[k];
  }

  SEXP result = PROTECT(Rf_allocVector(INTSXP, n_out));
  int* out = INTEGER(result);
  for (int k = 0; k < n_out; k++) out[k] = sites.data[k];

  iv_free(&sites);
  UNPROTECT(1);
  return result;
}


// ---------------------------------------------------------------------------
//  C_find_motif_windows — build motif-normalized windows from sorted sites
// ---------------------------------------------------------------------------

SEXP C_find_motif_windows(
    SEXP sites_,                  // INTSXP — sorted motif start positions (0-based)
    SEXP region_start_,           // INTSXP — genomic start of region
    SEXP region_seq_len_,         // INTSXP — length of region sequence
    SEXP max_windows_,            // INTSXP — target window count
    SEXP min_motifs_per_window_   // INTSXP — minimum motifs per window
) {
  int n_sites  = LENGTH(sites_);
  int r_start  = INTEGER(region_start_)[0];
  int seq_len  = INTEGER(region_seq_len_)[0];
  int max_win  = INTEGER(max_windows_)[0];
  int min_mpw  = INTEGER(min_motifs_per_window_)[0];
  if (min_mpw < 1) min_mpw = 1;
  if (max_win < 1) max_win = 1;

  int n_windows;
  int_vec w_starts, w_ends;

  if (n_sites == 0) {
    // Fallback: uniform windows
    n_windows = max_win;
    int win_size = (seq_len + n_windows - 1) / n_windows;
    if (win_size < 1) win_size = 1;
    iv_init(&w_starts, n_windows);
    iv_init(&w_ends, n_windows);
    for (int i = 0; i < n_windows; i++) {
      int ws = r_start + i * win_size;
      int we = ws + win_size - 1;
      if (we > r_start + seq_len - 1) we = r_start + seq_len - 1;
      if (ws > we) ws = we;
      iv_push(&w_starts, ws);
      iv_push(&w_ends, we);
    }
  } else {
    const int *sites = INTEGER(sites_);
    int mpw = MAX(min_mpw, (n_sites + max_win - 1) / max_win);
    int max_win_est = (n_sites + mpw - 1) / mpw;

    iv_init(&w_starts, max_win_est);
    iv_init(&w_ends, max_win_est);

    int i = 0;  // site index
    while (i < n_sites) {
      int win_start = r_start + sites[i] - 1;
      int j = i + mpw - 1;
      if (j >= n_sites) j = n_sites - 1;

      int win_end;
      if (j < n_sites - 1) {
        win_end = r_start + (int)((sites[j] + sites[j + 1]) / 2) - 1;
      } else {
        win_end = r_start + seq_len - 1;
      }

      if (win_start < r_start) win_start = r_start;
      if (win_end > r_start + seq_len - 1) win_end = r_start + seq_len - 1;
      if (win_start > win_end) win_start = win_end;

      iv_push(&w_starts, win_start);
      iv_push(&w_ends, win_end);
      i = j + 1;
    }
  }

  int nw = w_starts.len;
  SEXP ws_col = PROTECT(Rf_allocVector(INTSXP, nw));
  SEXP we_col = PROTECT(Rf_allocVector(INTSXP, nw));
  for (int k = 0; k < nw; k++) {
    INTEGER(ws_col)[k] = w_starts.data[k];
    INTEGER(we_col)[k] = w_ends.data[k];
  }

  SEXP result = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(result, 0, ws_col);
  SET_VECTOR_ELT(result, 1, we_col);
  SEXP nm = PROTECT(Rf_allocVector(STRSXP, 2));
  SET_STRING_ELT(nm, 0, Rf_mkChar("w_starts"));
  SET_STRING_ELT(nm, 1, Rf_mkChar("w_ends"));
  Rf_setAttrib(result, R_NamesSymbol, nm);

  iv_free(&w_starts); iv_free(&w_ends);
  UNPROTECT(4);
  return result;
}
