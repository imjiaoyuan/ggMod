#include "utils.h"

// ============================================================================
//  C_bin_frequency — bin positions, count unique reads per bin, compute freq
// ============================================================================
SEXP C_bin_frequency(SEXP pos_, SEXP read_id_, SEXP start_, SEXP end_,
                     SEXP bin_width_, SEXP min_reads_) {
  int *pos   = INTEGER(pos_);
  int n      = LENGTH(pos_);
  int start  = INTEGER(start_)[0];
  int end    = INTEGER(end_)[0];
  int bw     = INTEGER(bin_width_)[0];
  int min_r  = INTEGER(min_reads_)[0];

  if (bw < 1) bw = 1;
  int n_bins = (end - start + bw - 1) / bw;
  if (n_bins < 1) n_bins = 1;

  // Plain counters + lazily created read sets: pre-initialising a 16-slot
  // str_set for every bin cost ~300 B/bin before any data arrived
  int     *bin_counts = (int *)calloc((size_t)n_bins, sizeof(int));
  str_set *bin_reads  = (str_set *)calloc((size_t)n_bins, sizeof(str_set));
  int      n_live = 0;  // number of sets actually initialised
  if (!bin_counts || !bin_reads) {
    free(bin_counts); free(bin_reads);
    Rf_error("OOM in C_bin_frequency (n_bins=%d)", n_bins);
  }

  for (int i = 0; i < n; i++) {
    // NA or out-of-range positions are excluded, not clamped into edge bins
    // (NA_INTEGER - start would also be signed-overflow UB)
    if (pos[i] == NA_INTEGER || pos[i] < start || pos[i] > end) continue;
    int bin = (pos[i] - start) / bw;
    if (bin >= n_bins) bin = n_bins - 1;
    bin_counts[bin]++;
    if (bin_reads[bin].cap == 0) { ss_init(&bin_reads[bin], 16); n_live++; }
    ss_insert(&bin_reads[bin], CHAR(STRING_ELT(read_id_, i)));
  }

  int_vec out_bins; iv_init(&out_bins, n_bins);
  for (int i = 0; i < n_bins; i++) {
    if (bin_reads[i].len >= min_r) iv_push(&out_bins, i);
  }

  int n_out = out_bins.len;
  SEXP pos_out   = PROTECT(allocVector(REALSXP, n_out));
  SEXP freq_out  = PROTECT(allocVector(REALSXP, n_out));
  SEXP reads_out = PROTECT(allocVector(INTSXP,  n_out));
  double *p_out  = REAL(pos_out);
  double *f_out  = REAL(freq_out);
  int    *r_out  = INTEGER(reads_out);

  for (int j = 0; j < n_out; j++) {
    int bi = out_bins.data[j];
    p_out[j] = start + bi * bw + bw / 2.0;
    r_out[j] = bin_reads[bi].len;
    f_out[j] = (double)bin_counts[bi] / (double)bin_reads[bi].len;
  }

  for (int i = 0; i < n_bins; i++) {
    if (bin_reads[i].cap > 0) ss_free(&bin_reads[i]);
  }
  free(bin_counts); free(bin_reads);
  iv_free(&out_bins);

  const char *names[] = {"pos", "freq", "n_reads", NULL};
  SEXP cols[] = {pos_out, freq_out, reads_out};
  SEXP df = make_dataframe(cols, names, 3, n_out);
  UNPROTECT(3);
  return df;
}


// ============================================================================
//  C_metagene_profile — relative position profile with mean + SE per bin
// ============================================================================
// C_metagene_profile removed — segfault in hash map init under .Call.
// Reverted to R implementation in plot_metagene().
// Successor: C_metagene_bins below (gene-body ± flank binning, arrays only).


// ============================================================================
//  C_metagene_bins — gene-body +/- flank bin assignment and counting
// ============================================================================
// Bin layout: [0, flank_bins) = upstream, [flank_bins, flank_bins + n_bins) =
// gene body scaled to [0,1), then the downstream flank. Minus-strand genes
// flip the mapping (5' flank at the high coordinate). Plain arrays and
// arithmetic only — the previous hash-map-based entry segfaulted in .Call.

// Per-call bin arithmetic shared by C_metagene_bins (aggregate over genes)
// and C_metagene_bins_matrix (per gene x bin). Returns -1 when the call lies
// outside the flank-inclusive window.
static inline int metagene_bin_of(int pos, int start, int end, int minus,
                                  int n_bins, int flank_bins,
                                  int up_bp, int down_bp, int total_bins) {
  int bin = -1;
  if (pos >= start && pos <= end) {
    double t = minus ? (double)(end - pos) / (double)(end - start)
                     : (double)(pos - start) / (double)(end - start);
    bin = flank_bins + (int)(t * n_bins);
    if (bin >= flank_bins + n_bins) bin = flank_bins + n_bins - 1;
  } else if (pos < start) {
    int d  = start - pos;
    int bp = minus ? down_bp : up_bp;
    if (d <= bp)
      bin = minus ? (flank_bins + n_bins) + (int)((double)d / bp * flank_bins)
                  : (int)((double)(bp - d) / bp * flank_bins);
  } else {  // pos > end
    int d  = pos - end;
    int bp = minus ? up_bp : down_bp;
    if (d <= bp)
      bin = minus ? (int)((double)(bp - d) / bp * flank_bins)
                  : (flank_bins + n_bins) + (int)((double)d / bp * flank_bins);
  }
  if (bin < 0) return -1;
  if (bin >= total_bins) bin = total_bins - 1;  // exact-flank edge
  return bin;
}

SEXP C_metagene_bins(SEXP pos_, SEXP call_, SEXP gene_idx_,
                     SEXP starts_, SEXP ends_, SEXP strands_,
                     SEXP n_bins_, SEXP flank_bins_, SEXP up_bp_, SEXP down_bp_) {
  int n          = LENGTH(pos_);
  int n_genes    = LENGTH(starts_);
  int n_bins     = INTEGER(n_bins_)[0];
  int flank_bins = INTEGER(flank_bins_)[0];
  int up_bp      = INTEGER(up_bp_)[0];
  int down_bp    = INTEGER(down_bp_)[0];
  int total_bins = 2 * flank_bins + n_bins;

  int *n_mod   = (int *)ggmod_calloc((size_t)total_bins, sizeof(int));
  int *n_total = (int *)ggmod_calloc((size_t)total_bins, sizeof(int));

  for (int i = 0; i < n; i++) {
    int gi = INTEGER(gene_idx_)[i];
    if (gi == NA_INTEGER || gi < 1 || gi > n_genes) continue;
    int pos = INTEGER(pos_)[i];
    if (pos == NA_INTEGER) continue;
    const char *c = CHAR(STRING_ELT(call_, i));
    int is_mod = strcmp(c, "modified") == 0;
    int is_can = strcmp(c, "canonical") == 0;
    if (!is_mod && !is_can) continue;  // ambiguous excluded from the fraction

    int start = INTEGER(starts_)[gi - 1];
    int end   = INTEGER(ends_)[gi - 1];
    int minus = CHAR(STRING_ELT(strands_, gi - 1))[0] == '-';

    int bin = metagene_bin_of(pos, start, end, minus, n_bins, flank_bins,
                              up_bp, down_bp, total_bins);
    if (bin < 0) continue;
    n_total[bin]++;
    if (is_mod) n_mod[bin]++;
  }

  SEXP bin_out = PROTECT(allocVector(INTSXP, total_bins));
  SEXP nm_out  = PROTECT(allocVector(INTSXP, total_bins));
  SEXP nt_out  = PROTECT(allocVector(INTSXP, total_bins));
  for (int b = 0; b < total_bins; b++) {
    INTEGER(bin_out)[b] = b;
    INTEGER(nm_out)[b]  = n_mod[b];
    INTEGER(nt_out)[b]  = n_total[b];
  }
  free(n_mod); free(n_total);

  const char *names[] = {"bin", "n_mod", "n_total", NULL};
  SEXP cols[] = {bin_out, nm_out, nt_out};
  SEXP df = make_dataframe(cols, names, 3, total_bins);
  UNPROTECT(3);
  return df;
}


// ============================================================================
//  C_metagene_bins_matrix — per-gene gene-body +/- flank bin counting
// ============================================================================
// Same inputs and bin layout as C_metagene_bins, but returns two integer
// matrices [n_genes, total_bins] (n_mod, n_total) instead of aggregate bin
// counts — the per-gene rows a metagene heatmap needs. Column-major layout:
// element (g, b) lives at g + b * n_genes.

SEXP C_metagene_bins_matrix(SEXP pos_, SEXP call_, SEXP gene_idx_,
                            SEXP starts_, SEXP ends_, SEXP strands_,
                            SEXP n_bins_, SEXP flank_bins_,
                            SEXP up_bp_, SEXP down_bp_) {
  int n          = LENGTH(pos_);
  int n_genes    = LENGTH(starts_);
  int n_bins     = INTEGER(n_bins_)[0];
  int flank_bins = INTEGER(flank_bins_)[0];
  int up_bp      = INTEGER(up_bp_)[0];
  int down_bp    = INTEGER(down_bp_)[0];
  int total_bins = 2 * flank_bins + n_bins;

  SEXP nm = PROTECT(allocMatrix(INTSXP, n_genes, total_bins));
  SEXP nt = PROTECT(allocMatrix(INTSXP, n_genes, total_bins));
  int *n_mod   = INTEGER(nm);
  int *n_total = INTEGER(nt);
  // allocMatrix does NOT zero the payload — stale heap bytes leak into the
  // counts otherwise (seen as address-fragment values after a fresh install)
  memset(n_mod,   0, (size_t)n_genes * total_bins * sizeof(int));
  memset(n_total, 0, (size_t)n_genes * total_bins * sizeof(int));

  for (int i = 0; i < n; i++) {
    int gi = INTEGER(gene_idx_)[i];
    if (gi == NA_INTEGER || gi < 1 || gi > n_genes) continue;
    int pos = INTEGER(pos_)[i];
    if (pos == NA_INTEGER) continue;
    const char *c = CHAR(STRING_ELT(call_, i));
    int is_mod = strcmp(c, "modified") == 0;
    int is_can = strcmp(c, "canonical") == 0;
    if (!is_mod && !is_can) continue;  // ambiguous excluded from the fraction

    int g = gi - 1;
    int start = INTEGER(starts_)[g];
    int end   = INTEGER(ends_)[g];
    int minus = CHAR(STRING_ELT(strands_, g))[0] == '-';

    int bin = metagene_bin_of(pos, start, end, minus, n_bins, flank_bins,
                              up_bp, down_bp, total_bins);
    if (bin < 0) continue;
    n_total[g + bin * n_genes]++;
    if (is_mod) n_mod[g + bin * n_genes]++;
  }

  SEXP ans = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(ans, 0, nm);
  SET_VECTOR_ELT(ans, 1, nt);
  SEXP ans_names = PROTECT(allocVector(STRSXP, 2));
  SET_STRING_ELT(ans_names, 0, mkChar("n_mod"));
  SET_STRING_ELT(ans_names, 1, mkChar("n_total"));
  setAttrib(ans, R_NamesSymbol, ans_names);
  UNPROTECT(4);
  return ans;
}


// ============================================================================
//  C_cooccurrence_counts — count mod-type co-occurrence per read
// ============================================================================
SEXP C_cooccurrence_counts(SEXP read_id_, SEXP mod_name_) {
  int n = LENGTH(read_id_);

  str_int_map read_nmod; sim_init(&read_nmod, 1024);
  str_set *read_sets = NULL;
  int read_sets_cap = 0;

  for (int i = 0; i < n; i++) {
    const char *rid   = CHAR(STRING_ELT(read_id_, i));
    const char *mname = CHAR(STRING_ELT(mod_name_, i));
    int *cnt = sim_get(&read_nmod, rid);
    if (cnt) {
      int idx = *cnt - 1;
      if (!ss_contains(&read_sets[idx], mname)) {
        ss_insert(&read_sets[idx], mname);
      }
    } else {
      int idx = read_nmod.len;
      sim_put(&read_nmod, rid, idx + 1);
      if (idx >= read_sets_cap) {
        int new_cap = read_sets_cap == 0 ? 1024 : read_sets_cap * 2;
        str_set *tmp = (str_set *)realloc(read_sets, (size_t)new_cap * sizeof(str_set));
        if (!tmp) {
          for (int j = 0; j < read_sets_cap; j++) ss_free(&read_sets[j]);
          free(read_sets);
          sim_free(&read_nmod);
          Rf_error("OOM in C_cooccurrence_counts (realloc)");
        }
        read_sets = tmp;
        for (int j = read_sets_cap; j < new_cap; j++) ss_init(&read_sets[j], 8);
        read_sets_cap = new_cap;
      }
      ss_insert(&read_sets[idx], mname);
    }
  }

  int max_types = 0;
  for (int i = 0; i < read_nmod.len; i++) {
    int nt = read_sets[i].len;
    if (nt > max_types) max_types = nt;
  }

  int_vec type_counts; iv_init(&type_counts, max_types + 1);
  for (int i = 0; i <= max_types; i++) iv_push(&type_counts, 0);
  for (int i = 0; i < read_nmod.len; i++) {
    int nt = read_sets[i].len;
    if (nt > 0 && nt <= max_types) type_counts.data[nt]++;
  }

  int n_out = 0;
  for (int i = 1; i <= max_types; i++) {
    if (type_counts.data[i] > 0) n_out++;
  }

  SEXP types_out  = PROTECT(allocVector(INTSXP,  n_out));
  SEXP reads_out  = PROTECT(allocVector(INTSXP,  n_out));
  SEXP frac_out   = PROTECT(allocVector(REALSXP, n_out));
  double total    = (double)read_nmod.len;
  int    out_idx  = 0;
  for (int i = 1; i <= max_types; i++) {
    if (type_counts.data[i] > 0) {
      INTEGER(types_out)[out_idx] = i;
      INTEGER(reads_out)[out_idx] = type_counts.data[i];
      REAL(frac_out)[out_idx]     = (double)type_counts.data[i] / total;
      out_idx++;
    }
  }

  for (int i = 0; i < read_nmod.len; i++) ss_free(&read_sets[i]);
  free(read_sets);
  sim_free(&read_nmod);
  iv_free(&type_counts);

  const char *names[] = {"n_types", "n_reads", "fraction", NULL};
  SEXP cols[] = {types_out, reads_out, frac_out};
  SEXP df = make_dataframe(cols, names, 3, n_out);
  UNPROTECT(3);
  return df;
}


// ============================================================================
//  C_extract_methfrac — extract methfrac matrix from segmeth data.frame
// ============================================================================

// Helper: get double value from data.frame column (handles integer or numeric)
static inline double col_dbl(SEXP col, int i) {
  if (TYPEOF(col) == INTSXP) return (double)INTEGER(col)[i];
  return REAL(col)[i];
}

SEXP C_extract_methfrac(SEXP df_, SEXP samples_, SEXP mod_, SEXP min_calls_) {
  int n_rows     = LENGTH(VECTOR_ELT(df_, 0));
  int n_samples  = LENGTH(samples_);
  int min_calls  = INTEGER(min_calls_)[0];
  const char *mod = CHAR(STRING_ELT(mod_, 0));

  SEXP names_s = getAttrib(df_, R_NamesSymbol);
  int n_cols = LENGTH(names_s);

  int *meth_cols   = (int *)malloc((size_t)n_samples * sizeof(int));
  int *unmeth_cols = (int *)malloc((size_t)n_samples * sizeof(int));
  int *frac_cols   = (int *)malloc((size_t)n_samples * sizeof(int));
  int *valid       = (int *)malloc((size_t)n_samples * sizeof(int));
  if (!meth_cols || !unmeth_cols || !frac_cols || !valid) {
    free(meth_cols); free(unmeth_cols); free(frac_cols); free(valid);
    Rf_error("OOM in C_extract_methfrac");
  }

  char buf[512];
  for (int s = 0; s < n_samples; s++) {
    const char *sname = CHAR(STRING_ELT(samples_, s));
    meth_cols[s]  = -1;
    unmeth_cols[s] = -1;
    frac_cols[s]  = -1;
    valid[s]      = 0;

    snprintf(buf, sizeof(buf), "%s_%s_meth_calls", sname, mod);
    for (int c = 0; c < n_cols; c++) {
      if (strcmp(CHAR(STRING_ELT(names_s, c)), buf) == 0) { meth_cols[s] = c; break; }
    }

    snprintf(buf, sizeof(buf), "%s_%s_unmeth_calls", sname, mod);
    for (int c = 0; c < n_cols; c++) {
      if (strcmp(CHAR(STRING_ELT(names_s, c)), buf) == 0) { unmeth_cols[s] = c; break; }
    }

    snprintf(buf, sizeof(buf), "%s_%s_methfrac", sname, mod);
    for (int c = 0; c < n_cols; c++) {
      if (strcmp(CHAR(STRING_ELT(names_s, c)), buf) == 0) { frac_cols[s] = c; break; }
    }

    if (meth_cols[s] >= 0 && unmeth_cols[s] >= 0 && frac_cols[s] >= 0) valid[s] = 1;
  }

  SEXP mat = PROTECT(allocMatrix(REALSXP, n_rows, n_samples));
  double *mat_data = REAL(mat);
  SEXP colnames_s = PROTECT(allocVector(STRSXP, n_samples));

  for (int s = 0; s < n_samples; s++) {
    SET_STRING_ELT(colnames_s, s, STRING_ELT(samples_, s));
    double *col = mat_data + s * n_rows;
    if (valid[s]) {
      SEXP meth_col  = VECTOR_ELT(df_, meth_cols[s]);
      SEXP unmeth_col = VECTOR_ELT(df_, unmeth_cols[s]);
      SEXP frac_col  = VECTOR_ELT(df_, frac_cols[s]);
      for (int i = 0; i < n_rows; i++) {
        double total = col_dbl(meth_col, i) + col_dbl(unmeth_col, i);
        col[i] = (total >= (double)min_calls) ? col_dbl(frac_col, i) : NA_REAL;
      }
    } else {
      for (int i = 0; i < n_rows; i++) col[i] = NA_REAL;
    }
  }

  setAttrib(mat, R_DimNamesSymbol, R_NilValue);
  SEXP dimnames = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(dimnames, 0, R_NilValue);
  SET_VECTOR_ELT(dimnames, 1, colnames_s);
  setAttrib(mat, R_DimNamesSymbol, dimnames);

  free(meth_cols); free(unmeth_cols); free(frac_cols); free(valid);
  UNPROTECT(3);
  return mat;
}


// ============================================================================
//  C_read_mod_sets — per-read modification COMBINATION sets
//
//  Where C_cooccurrence_counts only bins reads by HOW MANY mod types they
//  carry, this resolves each read's combination to its actual mod names
//  ("5mC+6mA") so the plot axis can name the combinations. Returns a
//  data.frame (mods, n_reads) sorted by n_reads descending.
// ============================================================================
typedef struct { const char *mods; int n; } mod_set_row;

static int mod_set_cmp(const void *a, const void *b) {
  return ((const mod_set_row *)b)->n - ((const mod_set_row *)a)->n;
}

SEXP C_read_mod_sets(SEXP read_id_, SEXP mod_name_) {
  int n = LENGTH(read_id_);

  str_int_map read_nmod; sim_init(&read_nmod, 1024);
  str_set *read_sets = NULL;
  int read_sets_cap = 0;

  // set_index maps the joined combination string ("5mC+6mA") to its row
  str_int_map set_index; sim_init(&set_index, 64);
  string_vec set_keys;  memset(&set_keys, 0, sizeof(set_keys));
  int_vec set_counts;   iv_init(&set_counts, 64);

  char_vec combo; cv_init(&combo, 64);

  for (int i = 0; i < n; i++) {
    const char *rid   = CHAR(STRING_ELT(read_id_, i));
    const char *mname = CHAR(STRING_ELT(mod_name_, i));
    int *cnt = sim_get(&read_nmod, rid);
    if (cnt) {
      int idx = *cnt - 1;
      if (!ss_contains(&read_sets[idx], mname)) ss_insert(&read_sets[idx], mname);
    } else {
      int idx = read_nmod.len;
      sim_put(&read_nmod, rid, idx + 1);
      if (idx >= read_sets_cap) {
        int new_cap = read_sets_cap == 0 ? 1024 : read_sets_cap * 2;
        str_set *tmp = (str_set *)realloc(read_sets,
                                          (size_t)new_cap * sizeof(str_set));
        if (!tmp) {
          for (int j = 0; j < read_sets_cap; j++) ss_free(&read_sets[j]);
          free(read_sets);
          sim_free(&read_nmod); sim_free(&set_index);
          sv_free(&set_keys); iv_free(&set_counts); cv_free(&combo);
          Rf_error("OOM in C_read_mod_sets (realloc)");
        }
        read_sets = tmp;
        for (int j = read_sets_cap; j < new_cap; j++) ss_init(&read_sets[j], 8);
        read_sets_cap = new_cap;
      }
      ss_insert(&read_sets[idx], mname);
    }
  }

  // fold each read's set into the combination table
  for (int i = 0; i < read_nmod.len; i++) {
    if (read_sets[i].len == 0) continue;
    combo.len = 0;
    for (int j = 0; j < read_sets[i].cap; j++) {
      if (read_sets[i].hashes[j] >= HM_TOMB) continue;
      if (combo.len) cv_push(&combo, '+');
      const char *k = read_sets[i].keys[j];
      while (*k) cv_push(&combo, *k++);
    }
    cv_push(&combo, '\0');
    int *row = sim_get(&set_index, combo.data);
    if (row) {
      set_counts.data[*row]++;
    } else {
      sim_put(&set_index, combo.data, set_keys.len);
      sv_push(&set_keys, combo.data);
      iv_push(&set_counts, 1);
    }
  }

  int n_sets = set_keys.len;
  mod_set_row *rows = (mod_set_row *)malloc((size_t)(n_sets ? n_sets : 1) *
                                            sizeof(mod_set_row));
  if (!rows) {
    for (int i = 0; i < read_nmod.len; i++) ss_free(&read_sets[i]);
    free(read_sets);
    sim_free(&read_nmod); sim_free(&set_index);
    sv_free(&set_keys); iv_free(&set_counts); cv_free(&combo);
    Rf_error("OOM in C_read_mod_sets");
  }
  for (int i = 0; i < n_sets; i++) {
    rows[i].mods = set_keys.data[i];
    rows[i].n    = set_counts.data[i];
  }
  qsort(rows, (size_t)n_sets, sizeof(mod_set_row), mod_set_cmp);

  SEXP mods_out  = PROTECT(allocVector(STRSXP, n_sets));
  SEXP reads_out = PROTECT(allocVector(INTSXP,  n_sets));
  for (int i = 0; i < n_sets; i++) {
    SET_STRING_ELT(mods_out, i, mkChar(rows[i].mods));
    INTEGER(reads_out)[i] = rows[i].n;
  }

  free(rows);
  for (int i = 0; i < read_nmod.len; i++) ss_free(&read_sets[i]);
  free(read_sets);
  sim_free(&read_nmod); sim_free(&set_index);
  sv_free(&set_keys); iv_free(&set_counts); cv_free(&combo);

  const char *names[] = {"mods", "n_reads", NULL};
  SEXP cols[] = {mods_out, reads_out};
  SEXP df = PROTECT(make_dataframe(cols, names, 2, n_sets));
  UNPROTECT(3);
  return df;
}
