#include "utils.h"

// Convert genomic positions to mod-space indices (1-based dense rank)
SEXP C_to_mod_space(SEXP positions_) {
  int n = LENGTH(positions_);
  double* positions = REAL(positions_);

  if (n == 0) {
    SEXP result = PROTECT(Rf_allocVector(INTSXP, 0));
    UNPROTECT(1);
    return result;
  }

  // Get unique sorted positions
  sorted_double_set unique_set;
  sds_init(&unique_set, n);
  for (int i = 0; i < n; i++) sds_insert(&unique_set, positions[i]);

  int n_unique = unique_set.len;

  // Build position → mod-space index map using hash table (O(1) lookup)
  // Genomic positions are integers stored as doubles — cast is safe after
  // verifying the value is a whole number.
  int_double_map pos_to_index;
  idm_init(&pos_to_index, n_unique);
  for (int i = 0; i < n_unique; i++) {
    double d = unique_set.data[i];
    if (d != floor(d)) continue;  // skip non-integer positions
    idm_put(&pos_to_index, (int)d, (double)(i + 1));
  }

  SEXP result = PROTECT(Rf_allocVector(INTSXP, n));
  int* result_ptr = INTEGER(result);
  for (int i = 0; i < n; i++) {
    double d = positions[i];
    // ISNAN: x == NA_REAL is always false in C, so guard explicitly before
    // the (int) cast (casting NaN is UB)
    if (ISNAN(d) || d < 1.0 || d > 2147483647.0) { result_ptr[i] = NA_INTEGER; continue; }
    if (d != floor(d)) { result_ptr[i] = NA_INTEGER; continue; }
    double val;
    if (idm_find(&pos_to_index, (int)d, &val))
      result_ptr[i] = (int)val;
    else
      result_ptr[i] = NA_INTEGER;
  }

  sds_free(&unique_set);
  idm_free(&pos_to_index);
  UNPROTECT(1);
  return result;
}


// Classify modification calls by dual-threshold
SEXP C_classify_calls(SEXP probability_, SEXP meth_thresh_, SEXP can_thresh_) {
  int n = LENGTH(probability_);
  double* probability = REAL(probability_);
  double meth_thresh = REAL(meth_thresh_)[0];
  double can_thresh = REAL(can_thresh_)[0];
  double can_limit = 1.0 - can_thresh;

  SEXP result = PROTECT(Rf_allocVector(STRSXP, n));

  for (int i = 0; i < n; i++) {
    const char* call;
    if (probability[i] >= meth_thresh) {
      call = "modified";
    } else if (probability[i] <= can_limit) {
      call = "canonical";
    } else {
      call = "ambiguous";
    }
    SET_STRING_ELT(result, i, Rf_mkChar(call));
  }

  UNPROTECT(1);
  return result;
}


// Build mod-space mapping data frame
SEXP C_build_mod_space_map(SEXP positions_) {
  int n = LENGTH(positions_);
  double* positions = REAL(positions_);

  if (n == 0) {
    SEXP result = PROTECT(Rf_allocVector(VECSXP, 2));
    SEXP genomic_pos = PROTECT(Rf_allocVector(REALSXP, 0));
    SEXP mod_space_pos = PROTECT(Rf_allocVector(INTSXP, 0));
    SET_VECTOR_ELT(result, 0, genomic_pos);
    SET_VECTOR_ELT(result, 1, mod_space_pos);
    UNPROTECT(3);
    return result;
  }

  sorted_double_set unique_set;
  sds_init(&unique_set, n);
  for (int i = 0; i < n; i++) sds_insert(&unique_set, positions[i]);
  int n_unique = unique_set.len;

  SEXP result = PROTECT(Rf_allocVector(VECSXP, 2));
  SEXP genomic_pos = PROTECT(Rf_allocVector(REALSXP, n_unique));
  SEXP mod_space_pos = PROTECT(Rf_allocVector(INTSXP, n_unique));

  double* genomic_ptr = REAL(genomic_pos);
  int* mod_space_ptr = INTEGER(mod_space_pos);

  for (int i = 0; i < n_unique; i++) {
    genomic_ptr[i] = unique_set.data[i];
    mod_space_ptr[i] = i + 1;
  }

  SET_VECTOR_ELT(result, 0, genomic_pos);
  SET_VECTOR_ELT(result, 1, mod_space_pos);

  sds_free(&unique_set);
  UNPROTECT(3);
  return result;
}


// Filter by read with min_calls, min_frac, max_frac
SEXP C_filter_by_read(SEXP ids_, SEXP calls_, SEXP calls_str_,
                     SEXP min_calls_, SEXP min_frac_, SEXP max_frac_) {
  int n = LENGTH(ids_);
  int* ids = INTEGER(ids_);
  int* calls = INTEGER(calls_);
  (void)calls_str_;

  double min_calls = REAL(min_calls_)[0];
  double min_frac = REAL(min_frac_)[0];
  double max_frac = REAL(max_frac_)[0];

  int use_min_calls = (min_calls > 0);
  int use_frac = (min_frac > 0 || (max_frac < 1 && max_frac >= 0));

  // Group by read_id: id -> (total, modified)
  int_pair_map read_stats;
  ipm_init(&read_stats, 256);

  for (int i = 0; i < n; i++) {
    int id = ids[i];
    int call = calls[i];
    if (call == 1) {
      ipm_add(&read_stats, id, 1, 1);  // dv1=total, dv2=modified
    } else if (call == -1) {
      ipm_add(&read_stats, id, 1, 0);  // dv1=total
    }
  }

  // Determine which reads to keep — build hash set of keep IDs
  int_set keep_set;
  is_init(&keep_set, 256);

  for (int i = 0; i < read_stats.cap; i++) {
    if (read_stats.hashes[i] >= HM_TOMB) continue;
    int id = read_stats.keys[i];
    int total = read_stats.v1[i];
    int n_mod = read_stats.v2[i];
    int keep = 1;

    if (use_min_calls && total < min_calls) keep = 0;
    if (keep && use_frac) {
      double frac = (double)n_mod / (double)MAX(1, total);
      if (min_frac > 0 && frac < min_frac) keep = 0;
      if (max_frac < 1 && max_frac >= 0 && frac > max_frac) keep = 0;
    }
    if (keep) is_insert(&keep_set, id);
  }

  SEXP result = PROTECT(Rf_allocVector(LGLSXP, n));
  int* result_ptr = LOGICAL(result);
  for (int i = 0; i < n; i++) {
    result_ptr[i] = is_contains(&keep_set, ids[i]) ? 1 : 0;
  }

  ipm_free(&read_stats);
  is_free(&keep_set);
  UNPROTECT(1);
  return result;
}


// Calculate BAM coverage with bins
SEXP C_calculate_bam_coverage(SEXP positions_, SEXP start_, SEXP end_,
                               SEXP binsize_) {
  int n = LENGTH(positions_);
  double* positions = REAL(positions_);
  double start = REAL(start_)[0];
  double end = REAL(end_)[0];
  int binsize = INTEGER(binsize_)[0];

  // Filter positions to region
  double_vec filtered;
  dv_init(&filtered, n);
  for (int i = 0; i < n; i++) {
    if (positions[i] >= start && positions[i] <= end)
      dv_push(&filtered, positions[i]);
  }

  if (filtered.len == 0) {
    SEXP result = PROTECT(Rf_allocVector(VECSXP, 2));
    SEXP pos = PROTECT(Rf_allocVector(REALSXP, 0));
    SEXP count = PROTECT(Rf_allocVector(INTSXP, 0));
    SET_VECTOR_ELT(result, 0, pos);
    SET_VECTOR_ELT(result, 1, count);
    dv_free(&filtered);
    UNPROTECT(3);
    return result;
  }

  int n_bins = MIN(binsize, filtered.len);
  if (n_bins < 1) n_bins = 1;
  double bin_width = (end - start) / n_bins;

  SEXP result = PROTECT(Rf_allocVector(VECSXP, 2));
  SEXP pos = PROTECT(Rf_allocVector(REALSXP, n_bins));
  SEXP count = PROTECT(Rf_allocVector(INTSXP, n_bins));

  double* pos_ptr = REAL(pos);
  int* count_ptr = INTEGER(count);

  for (int b = 0; b < n_bins; b++) {
    double bin_start = start + b * bin_width;
    double bin_end = bin_start + bin_width;
    pos_ptr[b] = (bin_start + bin_end) / 2.0;
    count_ptr[b] = 0;
  }

  for (int i = 0; i < filtered.len; i++) {
    double val = filtered.data[i];
    int b = (int)((val - start) / bin_width);
    if (b < 0) b = 0;
    if (b >= n_bins) b = n_bins - 1;
    count_ptr[b]++;
  }

  SET_VECTOR_ELT(result, 0, pos);
  SET_VECTOR_ELT(result, 1, count);

  dv_free(&filtered);
  UNPROTECT(3);
  return result;
}

// Mod-space position lookup
SEXP C_mod_space_lookup(SEXP mod_space_pos_, SEXP genomic_pos_, SEXP keys_) {
  int n_map = LENGTH(mod_space_pos_);
  int* msp = INTEGER(mod_space_pos_);
  double* gp = REAL(genomic_pos_);
  int n_keys = LENGTH(keys_);
  int* keys = INTEGER(keys_);

  int_double_map lookup;
  idm_init(&lookup, n_map);
  for (int i = 0; i < n_map; i++)
    idm_put(&lookup, msp[i], gp[i]);

  SEXP result = PROTECT(Rf_allocVector(REALSXP, n_keys));
  double* out = REAL(result);

  for (int j = 0; j < n_keys; j++) {
    double val;
    out[j] = idm_find(&lookup, keys[j], &val) ? val : NA_REAL;
  }

  idm_free(&lookup);
  UNPROTECT(1);
  return result;
}


// ---------------------------------------------------------------------------
//  C_mod_space_assign — count + filter + dense-rank per-position
//
//  Input:  positions (REALSXP), min_calls (INTSXP scalar)
//  Output: list(unique_positions, mod_space_positions, per_call_mod_space)
//
//  unique_positions: sorted unique positions with count >= min_calls
//  mod_space_positions: 1-based dense rank (1..n_unique)
//  per_call_mod_space: for each input position, its mod-space index
//    (NA_INTEGER if the position was filtered out)
// ---------------------------------------------------------------------------

SEXP C_mod_space_assign(SEXP positions_, SEXP min_calls_) {
  int n = LENGTH(positions_);
  double *positions = REAL(positions_);
  int min_calls = INTEGER(min_calls_)[0];
  if (min_calls < 1) min_calls = 1;

  // Count occurrences per position using int_pair_map
  // Key: position cast to int (genomic positions are integers)
  // v1: count, v2: unused
  int_pair_map counts;
  ipm_init(&counts, 256);

  for (int i = 0; i < n; i++) {
    double d = positions[i];
    if (ISNAN(d) || d < 1.0 || d > 2147483647.0) continue;
    if (d != floor(d)) continue;  // skip non-integer positions
    ipm_add(&counts, (int)d, 1, 0);
  }

  // Collect positions that pass min_calls, sorted
  sorted_int_set passing;
  sis_init(&passing, counts.len);
  for (int i = 0; i < counts.cap; i++) {
    if (counts.hashes[i] >= HM_TOMB) continue;
    if (counts.v1[i] >= min_calls)
      sis_insert(&passing, counts.keys[i]);
  }

  int n_unique = passing.len;

  // Build position → mod_space index lookup (int→int)
  int_pair_map rank_map;
  ipm_init(&rank_map, n_unique);
  for (int i = 0; i < n_unique; i++)
    ipm_add(&rank_map, passing.data[i], i + 1, 0);  // v1 = dense rank

  // Build per-call mod-space index vector
  SEXP per_call = PROTECT(Rf_allocVector(INTSXP, n));
  int *pc = INTEGER(per_call);
  for (int i = 0; i < n; i++) {
    double d = positions[i];
    if (ISNAN(d) || d < 1.0 || d > 2147483647.0 || d != floor(d)) {
      pc[i] = NA_INTEGER;
      continue;
    }
    int *rank = ipm_find(&rank_map, (int)d);
    pc[i] = rank ? *rank : NA_INTEGER;
  }

  // Build output columns
  SEXP unique_pos = PROTECT(Rf_allocVector(REALSXP, n_unique));
  SEXP mod_space  = PROTECT(Rf_allocVector(INTSXP, n_unique));
  double *up = REAL(unique_pos);
  int *ms = INTEGER(mod_space);
  for (int i = 0; i < n_unique; i++) {
    up[i] = (double)passing.data[i];
    ms[i] = i + 1;
  }

  SEXP result = PROTECT(Rf_allocVector(VECSXP, 3));
  SET_VECTOR_ELT(result, 0, unique_pos);
  SET_VECTOR_ELT(result, 1, mod_space);
  SET_VECTOR_ELT(result, 2, per_call);

  SEXP nm = PROTECT(Rf_allocVector(STRSXP, 3));
  SET_STRING_ELT(nm, 0, Rf_mkChar("unique_positions"));
  SET_STRING_ELT(nm, 1, Rf_mkChar("mod_space_positions"));
  SET_STRING_ELT(nm, 2, Rf_mkChar("per_call_mod_space"));
  Rf_setAttrib(result, R_NamesSymbol, nm);

  ipm_free(&counts);
  sis_free(&passing);
  ipm_free(&rank_map);
  UNPROTECT(5);
  return result;
}
