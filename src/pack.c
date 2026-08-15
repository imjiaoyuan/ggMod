#include "utils.h"

// Helper struct for interval
typedef struct {
  int index;
  double start;
  double end;
} Interval;

// Comparator for sorting by start position
static int compare_start(const void *a, const void *b) {
  double sa = ((const Interval *)a)->start;
  double sb = ((const Interval *)b)->start;
  return (sa > sb) - (sa < sb);
}

// Pack intervals to avoid overlaps
// Returns a pointer to the ypos array (caller must free)
static int *pack_intervals(double *starts, double *ends, int n, int *n_rows) {
  if (n == 0) {
    *n_rows = 0;
    return NULL;
  }

  // Create and sort intervals by start position
  Interval *intervals = (Interval *)malloc((size_t)n * sizeof(Interval));
  if (!intervals) return NULL;
  for (int i = 0; i < n; i++) {
    intervals[i].index = (int)i;
    intervals[i].start = starts[i];
    intervals[i].end   = ends[i];
  }
  qsort(intervals, (size_t)n, sizeof(Interval), compare_start);

  // Track end position of each row
  double_vec row_ends;
  dv_init(&row_ends, 16);
  int *ypos = (int *)malloc((size_t)n * sizeof(int));
  if (!ypos) { free(intervals); return NULL; }

  for (int i = 0; i < n; i++) {
    double ival_start = intervals[i].start;
    double ival_end   = intervals[i].end;
    int original_idx  = intervals[i].index;

    // Find first row where this interval fits
    int placed_row = -1;
    for (int r = 0; r < row_ends.len; r++) {
      if (row_ends.data[r] < ival_start) {
        placed_row = r;
        row_ends.data[r] = ival_end;
        break;
      }
    }

    // If no row found, create new one
    if (placed_row == -1) {
      placed_row = row_ends.len;
      dv_push(&row_ends, ival_end);
    }

    ypos[original_idx] = placed_row;
  }

  *n_rows = row_ends.len;
  dv_free(&row_ends);
  free(intervals);
  return ypos;
}


// Pack reads to avoid overlaps
SEXP C_pack_reads_cpp(SEXP starts_, SEXP ends_) {
  int n = LENGTH(starts_);
  double* starts = REAL(starts_);
  double* ends = REAL(ends_);

  int n_rows;
  int *ypos = pack_intervals(starts, ends, n, &n_rows);
  (void)n_rows;

  SEXP result = PROTECT(Rf_allocVector(INTSXP, n));
  int* r = INTEGER(result);
  for (int i = 0; i < n; i++) r[i] = ypos ? ypos[i] : 0;
  free(ypos);
  UNPROTECT(1);
  return result;
}


// Pack BED annotations to avoid overlaps
SEXP C_pack_bed_annotations_cpp(SEXP starts_, SEXP ends_, SEXP region_start_) {
  int n = LENGTH(starts_);
  double* starts = REAL(starts_);
  double* ends = REAL(ends_);
  double region_start = REAL(region_start_)[0];

  // Compute relative positions
  double_vec rel_starts, rel_ends;
  dv_init(&rel_starts, n);
  dv_init(&rel_ends, n);
  rel_starts.len = n;
  rel_ends.len = n;
  for (int i = 0; i < n; i++) {
    rel_starts.data[i] = starts[i] - region_start;
    rel_ends.data[i]   = ends[i] - region_start;
  }

  int n_rows;
  int *ypos = pack_intervals(rel_starts.data, rel_ends.data, n, &n_rows);
  (void)n_rows;

  SEXP result = PROTECT(Rf_allocVector(VECSXP, 3));
  SEXP ypos_out = PROTECT(Rf_allocVector(INTSXP, n));
  SEXP rel_start_out = PROTECT(Rf_allocVector(REALSXP, n));
  SEXP rel_end_out = PROTECT(Rf_allocVector(REALSXP, n));

  int* yp = INTEGER(ypos_out);
  double* rs = REAL(rel_start_out);
  double* re = REAL(rel_end_out);

  for (int i = 0; i < n; i++) {
    yp[i] = ypos ? ypos[i] : 0;
    rs[i] = rel_starts.data[i];
    re[i] = rel_ends.data[i];
  }

  SET_VECTOR_ELT(result, 0, ypos_out);
  SET_VECTOR_ELT(result, 1, rel_start_out);
  SET_VECTOR_ELT(result, 2, rel_end_out);

  free(ypos);
  dv_free(&rel_starts);
  dv_free(&rel_ends);
  UNPROTECT(4);
  return result;
}


// Optimized sliding window coverage calculation using two-pointer technique.
// O(n + n_out).
SEXP C_slide_window_cover_cpp(SEXP locs_, SEXP covers_, SEXP min_loc_,
                               SEXP max_loc_, SEXP width_, SEXP step_) {
  int n = LENGTH(locs_);
  double* locs = REAL(locs_);
  double* covers = REAL(covers_);
  double min_loc = REAL(min_loc_)[0];
  double max_loc = REAL(max_loc_)[0];
  int width = INTEGER(width_)[0];
  int step = INTEGER(step_)[0];

  int half_width = width / 2;

  if (step < 1) step = 1;

  int n_out = (int)((max_loc - min_loc) / step) + 1;
  if (n_out < 1) n_out = 1;

  SEXP result = PROTECT(Rf_allocVector(REALSXP, n_out));
  double* out = REAL(result);

  int left = 0, right = 0;
  double window_sum = 0.0;
  int window_count = 0;

  for (int i = 0; i < n_out; i++) {
    double center = min_loc + i * step;
    double win_start = center - half_width;
    double win_end   = center + half_width;

    while (left < n && locs[left] < win_start) {
      window_sum -= covers[left];
      window_count--;
      left++;
    }
    while (right < n && locs[right] <= win_end) {
      window_sum += covers[right];
      window_count++;
      right++;
    }

    out[i] = (window_count > 0) ? window_sum / window_count : NA_REAL;
  }

  UNPROTECT(1);
  return result;
}

// ============================================================================
//  C_prepare_per_read_data — build segments + pack + filter mods in one pass
// ============================================================================
SEXP C_prepare_per_read_data(SEXP read_id_, SEXP pos_, SEXP strand_,
                              SEXP call_, SEXP mod_name_, SEXP probability_,
                              SEXP max_reads_) {
  int n = LENGTH(read_id_);
  int max_reads = INTEGER(max_reads_)[0];
  if (max_reads <= 0) max_reads = INT_MAX;

  // Step 1: build read segments — min/max pos per read_id.
  // (strand_ is accepted for API compatibility but not currently used.)
  str_int_map id_to_min;    sim_init(&id_to_min, 1024);
  str_int_map id_to_max;    sim_init(&id_to_max, 1024);
  string_vec  id_order;     sv_init(&id_order, 1024);

  int *ipos = INTEGER(pos_);
  for (int i = 0; i < n; i++) {
    const char *id = CHAR(STRING_ELT(read_id_, i));
    int p = ipos[i];
    int *pmin = sim_get(&id_to_min, id);
    if (!pmin) {
      sim_put(&id_to_min, id, p);
      sim_put(&id_to_max, id, p);
      sv_push(&id_order, id);
    } else {
      if (p < *pmin) *pmin = p;
      if (p > *sim_get(&id_to_max, id)) sim_put(&id_to_max, id, p);
    }
  }

  // Step 2: limit to max_reads unique reads
  int n_reads = id_order.len;
  int n_keep = n_reads < max_reads ? n_reads : max_reads;

  // Build segments sorted by start
  typedef struct { int start; int end; const char *id; } seg_t;
  seg_t *segs = (seg_t *)malloc((size_t)n_keep * sizeof(seg_t));
  if (!segs) {
    sim_free(&id_to_min); sim_free(&id_to_max);
    sv_free(&id_order);
    Rf_error("OOM in C_prepare_per_read_data (segs)");
  }
  for (int i = 0; i < n_keep; i++) {
    const char *id = id_order.data[i];
    segs[i].start = *sim_get(&id_to_min, id);
    segs[i].end   = *sim_get(&id_to_max, id);
    segs[i].id    = id;
  }
  for (int i = 1; i < n_keep; i++) {
    seg_t tmp = segs[i];
    int j = i - 1;
    while (j >= 0 && segs[j].start > tmp.start) { segs[j+1] = segs[j]; j--; }
    segs[j+1] = tmp;
  }

  // Step 3: pack reads (greedy y-position) — reuse pack_intervals'
  // row_ends first-fit (O(reads × rows)); the previous compaction/probe
  // loops degraded to O(reads × active × rows) on deep coverage
  double *pstarts = (double *)malloc((size_t)n_keep * sizeof(double));
  double *pends   = (double *)malloc((size_t)n_keep * sizeof(double));
  if (!pstarts || !pends) {
    free(pstarts); free(pends);
    sim_free(&id_to_min); sim_free(&id_to_max); sv_free(&id_order);
    free(segs);
    Rf_error("OOM in C_prepare_per_read_data (pack buffers)");
  }
  for (int i = 0; i < n_keep; i++) {
    pstarts[i] = (double)segs[i].start;
    pends[i]   = (double)segs[i].end;
  }
  int n_rows_packed;
  int *ypos_packed = pack_intervals(pstarts, pends, n_keep, &n_rows_packed);
  free(pstarts); free(pends);
  if (!ypos_packed) {
    sim_free(&id_to_min); sim_free(&id_to_max); sv_free(&id_order);
    free(segs);
    Rf_error("OOM in C_prepare_per_read_data (pack_intervals)");
  }
  int_vec ypos; iv_init(&ypos, n_keep);
  ypos.len = n_keep;
  for (int i = 0; i < n_keep; i++) ypos.data[i] = ypos_packed[i];
  free(ypos_packed);
  int max_row = 0;
  for (int i = 0; i < n_keep; i++) {
    if (ypos.data[i] > max_row) max_row = ypos.data[i];
  }

  // Reads output data.frame
  SEXP rid_out  = PROTECT(allocVector(STRSXP, n_keep));
  SEXP rstart   = PROTECT(allocVector(INTSXP, n_keep));
  SEXP rend     = PROTECT(allocVector(INTSXP, n_keep));
  SEXP rypos    = PROTECT(allocVector(INTSXP, n_keep));
  SEXP ryplot   = PROTECT(allocVector(REALSXP, n_keep));
  for (int i = 0; i < n_keep; i++) {
    SET_STRING_ELT(rid_out, i, mkChar(segs[i].id));
    INTEGER(rstart)[i]  = segs[i].start;
    INTEGER(rend)[i]    = segs[i].end;
    INTEGER(rypos)[i]   = ypos.data[i];
    REAL(ryplot)[i]     = (double)ypos.data[i];
  }
  const char *rnames[] = {"id", "start", "end", "ypos", "yplot", NULL};
  SEXP rcols[] = {rid_out, rstart, rend, rypos, ryplot};
  SEXP reads_df = PROTECT(make_dataframe(rcols, rnames, 5, n_keep));

  // Step 4: filter mod data to kept reads, join y-positions
  str_int_map id_to_yplot; sim_init(&id_to_yplot, n_keep);
  for (int i = 0; i < n_keep; i++) {
    sim_put(&id_to_yplot, segs[i].id, ypos.data[i]);
  }

  int n_mods = 0;
  for (int i = 0; i < n; i++) {
    if (sim_get(&id_to_yplot, CHAR(STRING_ELT(read_id_, i)))) n_mods++;
  }

  SEXP mid_out   = PROTECT(allocVector(STRSXP, n_mods));
  SEXP mpos_out  = PROTECT(allocVector(INTSXP, n_mods));
  SEXP mcall_out = PROTECT(allocVector(STRSXP, n_mods));
  SEXP mname_out = PROTECT(allocVector(STRSXP, n_mods));
  SEXP mprob_out = PROTECT(allocVector(REALSXP, n_mods));
  SEXP myplot_out = PROTECT(allocVector(REALSXP, n_mods));

  double *prob = REAL(probability_);
  int mod_idx = 0;
  for (int i = 0; i < n; i++) {
    int *yp = sim_get(&id_to_yplot, CHAR(STRING_ELT(read_id_, i)));
    if (!yp) continue;
    SET_STRING_ELT(mid_out, mod_idx, STRING_ELT(read_id_, i));
    INTEGER(mpos_out)[mod_idx] = ipos[i];
    SET_STRING_ELT(mcall_out, mod_idx, STRING_ELT(call_, i));
    SET_STRING_ELT(mname_out, mod_idx, STRING_ELT(mod_name_, i));
    REAL(mprob_out)[mod_idx] = prob[i];
    REAL(myplot_out)[mod_idx] = (double)(*yp);
    mod_idx++;
  }

  const char *mnames[] = {"read_id", "pos", "call", "mod_name", "probability", "yplot", NULL};
  SEXP mcols[] = {mid_out, mpos_out, mcall_out, mname_out, mprob_out, myplot_out};
  SEXP mods_df = PROTECT(make_dataframe(mcols, mnames, 6, n_mods));

  // Return list
  SEXP nreads_s = PROTECT(allocVector(INTSXP, 1));
  INTEGER(nreads_s)[0] = n_keep;
  SEXP nrows_s  = PROTECT(allocVector(INTSXP, 1));
  INTEGER(nrows_s)[0] = max_row + 1;

  SEXP result  = PROTECT(allocVector(VECSXP, 4));
  SEXP rnms    = PROTECT(allocVector(STRSXP, 4));
  SET_VECTOR_ELT(result, 0, reads_df);
  SET_STRING_ELT(rnms, 0, mkChar("reads"));
  SET_VECTOR_ELT(result, 1, mods_df);
  SET_STRING_ELT(rnms, 1, mkChar("mods"));
  SET_VECTOR_ELT(result, 2, nreads_s);
  SET_STRING_ELT(rnms, 2, mkChar("n_reads"));
  SET_VECTOR_ELT(result, 3, nrows_s);
  SET_STRING_ELT(rnms, 3, mkChar("n_rows"));
  setAttrib(result, R_NamesSymbol, rnms);

  sim_free(&id_to_min); sim_free(&id_to_max);
  sv_free(&id_order);
  iv_free(&ypos); free(segs);
  sim_free(&id_to_yplot);
  UNPROTECT(17);  // 15 columns/scalars + reads_df + mods_df
  return result;
}
