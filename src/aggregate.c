#include "utils.h"

// ---------------------------------------------------------------------------
//  Custom hash map for per-group aggregation
//  Groups by a composite string key (chr + pos + mod_name variants),
//  accumulating: row count, probability sum, modified call count,
//  and unique read IDs.
// ---------------------------------------------------------------------------

typedef struct {
  char    **keys;       // group key string (owned)
  int      *counts;     // total number of rows in this group
  double   *prob_sums;  // sum of probability values (if tracking)
  int      *n_mods;     // count of "modified" calls (if tracking)
  str_set  *read_sets;  // set of unique read IDs per group (if tracking)
  size_t   *hashes;
  int       cap, len, dead;
  int       track_prob;   // 1 = compute prob_sums
  int       track_reads;  // 1 = compute unique reads
  int       track_mod;    // 1 = compute n_mods
} agg_map;

static size_t agghash(const char *s) {
  size_t h = 14695981039346656037ULL;
  while (*s) { h ^= (unsigned char)*s++; h *= 1099511628211ULL; }
  return h;
}

static void agg_init(agg_map *m, int cap, int track_prob,
                      int track_reads, int track_mod) {
  if (cap < 16) cap = 16;
  m->keys      = (char **)calloc((size_t)cap, sizeof(char *));
  m->counts    = (int *)calloc((size_t)cap, sizeof(int));
  m->prob_sums = track_prob
    ? (double *)calloc((size_t)cap, sizeof(double)) : NULL;
  m->n_mods    = track_mod
    ? (int *)calloc((size_t)cap, sizeof(int)) : NULL;
  m->read_sets = track_reads
    ? (str_set *)calloc((size_t)cap, sizeof(str_set)) : NULL;
  m->hashes = (size_t *)malloc((size_t)cap * sizeof(size_t));
  if (!m->keys || !m->counts || !m->hashes ||
      (track_prob && !m->prob_sums) ||
      (track_mod && !m->n_mods) ||
      (track_reads && !m->read_sets)) {
    free(m->keys); free(m->counts); free(m->prob_sums);
    free(m->n_mods); free(m->read_sets); free(m->hashes);
    Rf_error("OOM in agg_init");
  }
  // init read sets lazily
  if (track_reads) {
    for (int i = 0; i < cap; i++) {
      m->read_sets[i].keys = NULL;
      m->read_sets[i].cap = 0;
    }
  }
  for (int i = 0; i < cap; i++) m->hashes[i] = HM_EMPTY;
  m->cap   = cap;
  m->len   = 0;
  m->dead  = 0;
  m->track_prob  = track_prob;
  m->track_reads = track_reads;
  m->track_mod   = track_mod;
}

static void agg_grow(agg_map *m) {
  int old_cap = m->cap;
  char **old_keys = m->keys;
  int *old_counts = m->counts;
  double *old_probs = m->prob_sums;
  int *old_nmods = m->n_mods;
  str_set *old_read_sets = m->read_sets;
  size_t *old_hashes = m->hashes;

  m->cap *= 2;
  m->keys   = (char **)calloc((size_t)m->cap, sizeof(char *));
  m->counts = (int *)calloc((size_t)m->cap, sizeof(int));
  m->prob_sums = m->track_prob
    ? (double *)calloc((size_t)m->cap, sizeof(double)) : NULL;
  m->n_mods = m->track_mod
    ? (int *)calloc((size_t)m->cap, sizeof(int)) : NULL;
  m->read_sets = m->track_reads
    ? (str_set *)calloc((size_t)m->cap, sizeof(str_set)) : NULL;
  m->hashes = (size_t *)malloc((size_t)m->cap * sizeof(size_t));
  if (!m->keys || !m->counts || !m->hashes ||
      (m->track_prob && !m->prob_sums) ||
      (m->track_mod && !m->n_mods) ||
      (m->track_reads && !m->read_sets)) {
    free(m->keys); free(m->counts); free(m->prob_sums);
    free(m->n_mods); free(m->read_sets); free(m->hashes);
    free(old_keys); free(old_counts); free(old_probs);
    free(old_nmods); if (old_read_sets) free(old_read_sets);
    free(old_hashes);
    Rf_error("OOM in agg_grow");
  }
  if (m->track_reads) {
    for (int i = 0; i < m->cap; i++) {
      m->read_sets[i].keys = NULL;
      m->read_sets[i].cap = 0;
    }
  }
  for (int i = 0; i < m->cap; i++) m->hashes[i] = HM_EMPTY;
  m->len  = 0;
  m->dead = 0;

  for (int i = 0; i < old_cap; i++) {
    if (old_hashes[i] < HM_TOMB) {
      size_t h = old_hashes[i];
      int idx = (int)(h % (size_t)m->cap);
      while (m->hashes[idx] < HM_TOMB) {
        idx++; if (idx >= m->cap) idx = 0;
      }
      m->keys[idx]   = old_keys[i];
      m->counts[idx] = old_counts[i];
      if (m->track_prob)  m->prob_sums[idx] = old_probs[i];
      if (m->track_mod)   m->n_mods[idx]    = old_nmods[i];
      if (m->track_reads) m->read_sets[idx] = old_read_sets[i];
      m->hashes[idx] = h;
      m->len++;
    }
  }
  free(old_keys);
  free(old_counts);
  free(old_probs);
  free(old_nmods);
  if (old_read_sets) free(old_read_sets);
  free(old_hashes);
}

// Find slot index for key; returns -1 if not found
static int agg_find(agg_map *m, const char *key) {
  size_t h = agghash(key);
  int idx = (int)(h % (size_t)m->cap);
  while (m->hashes[idx] != HM_EMPTY) {
    if (m->hashes[idx] < HM_TOMB && strcmp(m->keys[idx], key) == 0)
      return idx;
    idx++; if (idx >= m->cap) idx = 0;
  }
  return -1;
}

// Find or create slot for key, return slot index
// NB: no tombstone creation exists (no delete op), so strcmp on
// tombstone slots is unreachable. If a delete function is added,
// it must set m->keys[idx]=NULL and skip tombstones in the while-loop below.
static int agg_ensure(agg_map *m, const char *key) {
  size_t h = agghash(key);
  int idx = (int)(h % (size_t)m->cap);
  while (m->hashes[idx] < HM_TOMB) {
    if (strcmp(m->keys[idx], key) == 0) return idx;
    idx++; if (idx >= m->cap) idx = 0;
  }

  if (m->len + m->dead > m->cap / 2) {
    agg_grow(m);
    // re-probe after grow since capacity changed
    h = agghash(key);
    idx = (int)(h % (size_t)m->cap);
    while (m->hashes[idx] < HM_TOMB) {
      if (strcmp(m->keys[idx], key) == 0) return idx;
      idx++; if (idx >= m->cap) idx = 0;
    }
  }

  // Check if overwriting a tombstone
  if (m->hashes[idx] == HM_TOMB) m->dead--;

  m->keys[idx]   = strdup(key);
  if (!m->keys[idx]) Rf_error("OOM in agg_ensure (strdup)");
  m->counts[idx] = 0;
  if (m->track_prob)  m->prob_sums[idx] = 0.0;
  if (m->track_mod)   m->n_mods[idx]    = 0;
  if (m->track_reads) {
    ss_init(&m->read_sets[idx], 16);
    m->read_sets[idx].owns_keys = 0;  // ids interned in the caller's pool
  }
  m->hashes[idx] = h;
  m->len++;
  return idx;
}

static void agg_free(agg_map *m) {
  for (int i = 0; i < m->cap; i++) {
    if (m->hashes[i] < HM_TOMB) {
      free(m->keys[i]);
      if (m->track_reads) ss_free(&m->read_sets[i]);
    }
  }
  free(m->keys);
  free(m->counts);
  free(m->prob_sums);
  free(m->n_mods);
  free(m->read_sets);
  free(m->hashes);
  memset(m, 0, sizeof(*m));
}


// ---------------------------------------------------------------------------
//  C_aggregate_mod_counts
// ---------------------------------------------------------------------------

SEXP C_aggregate_mod_counts(
    SEXP chr_,          // STRSXP or NULL (R_NilValue)
    SEXP pos_,          // INTSXP (required)
    SEXP mod_name_,     // STRSXP or NULL
    SEXP probability_,  // REALSXP or NULL
    SEXP read_id_,      // STRSXP or NULL
    SEXP call_,         // STRSXP or NULL
    SEXP bin_width_     // INTSXP (scalar, 1 = no binning)
) {
  int n = LENGTH(pos_);
  int bin_width = INTEGER(bin_width_)[0];
  if (bin_width < 1) bin_width = 1;

  int has_chr      = (chr_ != R_NilValue);
  int has_mod_name = (mod_name_ != R_NilValue);
  int track_prob   = (probability_ != R_NilValue);
  int track_reads  = (read_id_ != R_NilValue);
  int track_mod    = (call_ != R_NilValue);

  // Quick pre-fetch: extract CHAR pointers once
  const int *pos = INTEGER(pos_);
  const char **chrs = NULL, **mod_names = NULL, **read_ids = NULL, **calls = NULL;
  const double *probs = NULL;

  if (has_chr) {
    chrs = (const char **)malloc((size_t)n * sizeof(const char *));
    if (!chrs) { free(mod_names); free(read_ids); free(calls);
      Rf_error("OOM in C_aggregate_mod_counts (chrs)"); }
    for (int i = 0; i < n; i++) chrs[i] = CHAR(STRING_ELT(chr_, i));
  }
  if (has_mod_name) {
    mod_names = (const char **)malloc((size_t)n * sizeof(const char *));
    if (!mod_names) { free(chrs); free(read_ids); free(calls);
      Rf_error("OOM in C_aggregate_mod_counts (mod_names)"); }
    for (int i = 0; i < n; i++) mod_names[i] = CHAR(STRING_ELT(mod_name_, i));
  }
  if (track_reads) {
    read_ids = (const char **)malloc((size_t)n * sizeof(const char *));
    if (!read_ids) { free(chrs); free(mod_names); free(calls);
      Rf_error("OOM in C_aggregate_mod_counts (read_ids)"); }
    for (int i = 0; i < n; i++) read_ids[i] = CHAR(STRING_ELT(read_id_, i));
  }
  if (track_mod) {
    calls = (const char **)malloc((size_t)n * sizeof(const char *));
    if (!calls) { free(chrs); free(mod_names); free(read_ids);
      Rf_error("OOM in C_aggregate_mod_counts (calls)"); }
    for (int i = 0; i < n; i++) calls[i] = CHAR(STRING_ELT(call_, i));
  }
  if (track_prob) probs = REAL(probability_);

  // Init hash map
  agg_map map;
  int est_cap = has_mod_name ? n / 4 : n / 8;
  if (est_cap < 64) est_cap = 64;
  agg_init(&map, est_cap, track_prob, track_reads, track_mod);

  // --- Pass 1: aggregate into hash map ---
  // Also track per-position totals (aggregating across mod_names) for
  // computing total_calls and mod_fraction later.
  str_int_map pos_totals;
  sim_init(&pos_totals, est_cap);

  char key_buf[1024];
  char pos_key[1024];
  const char *pos_key_chr = NULL;  // last chr seen; rebuild pos_key on change
  int pos_key_bp = -1;
  // Intern read ids once: a read crossing many (position, mod) groups would
  // otherwise be strdup'd into each group's read set
  str_intern rid_pool;
  if (track_reads) si_init(&rid_pool, 1024);
  for (int i = 0; i < n; i++) {
    // Skip NA positions (NA_INTEGER == INT_MIN)
    if (pos[i] == NA_INTEGER) continue;

    // 1-based binning: position p maps to the start of its bin.
    // ((p-1)/bw)*bw + 1 keeps exact multiples of bw in the same bin as
    // their predecessors (e.g. bw=100: positions 1..100 -> bin 1).
    int bp = bin_width > 1
      ? ((pos[i] - 1) / bin_width) * bin_width + 1 : pos[i];

    if (has_chr && has_mod_name) {
      snprintf(key_buf, sizeof(key_buf), "%s\r%d\r%s",
               chrs[i], bp, mod_names[i]);
    } else if (has_chr) {
      snprintf(key_buf, sizeof(key_buf), "%s\r%d", chrs[i], bp);
    } else if (has_mod_name) {
      snprintf(key_buf, sizeof(key_buf), "%d\r%s", bp, mod_names[i]);
    } else {
      snprintf(key_buf, sizeof(key_buf), "%d", bp);
    }

    int slot = agg_ensure(&map, key_buf);
    map.counts[slot]++;
    if (track_prob) map.prob_sums[slot] += probs[i];
    if (track_mod && strcmp(calls[i], "modified") == 0)
      map.n_mods[slot]++;
    if (track_reads) ss_insert(&map.read_sets[slot], si_intern(&rid_pool, read_ids[i]));

    // Position-level totals (across mod_names) for total_calls. The key
    // depends only on (chr, bp): rebuild it only when either changes instead
    // of snprintf-ing every row (rows usually arrive position-sorted).
    // chrs is NULL when the chr column is absent — compare pointers only
    // when it exists.
    int key_changed = (pos_key_bp != bp);
    if (has_chr && chrs[i] != pos_key_chr) { key_changed = 1; pos_key_chr = chrs[i]; }
    if (key_changed) {
      if (has_chr) snprintf(pos_key, sizeof(pos_key), "%s\r%d", chrs[i], bp);
      else         snprintf(pos_key, sizeof(pos_key), "%d", bp);
      pos_key_bp = bp;
    }
    int *pt = sim_get(&pos_totals, pos_key);
    if (pt) (*pt)++;
    else sim_put(&pos_totals, pos_key, 1);
  }
  if (track_reads) si_free(&rid_pool);

  free(chrs); free(mod_names); free(read_ids); free(calls);

  int nrow = map.len;
  if (nrow == 0) {
    sim_free(&pos_totals);
    agg_free(&map);
    return R_NilValue;
  }

  // --- Pass 2: emit from hash map into SEXP columns ---
  // Accumulators for everything except chr (which we build directly as STRSXP)
  int_vec out_pos;           iv_init(&out_pos, nrow);
  string_vec out_mod_name;   if (has_mod_name) sv_init(&out_mod_name, nrow);
  int_vec out_n_calls;       iv_init(&out_n_calls, nrow);
  double_vec out_mean_prob;  if (track_prob) dv_init(&out_mean_prob, nrow);
  int_vec out_n_reads;       if (track_reads) iv_init(&out_n_reads, nrow);
  int_vec out_n_mod;         if (track_mod) iv_init(&out_n_mod, nrow);
  int_vec out_total_calls;   iv_init(&out_total_calls, nrow);
  double_vec out_mod_frac;   dv_init(&out_mod_frac, nrow);

  // We build the chr column from the keys as we iterate
  SEXP chr_col = R_NilValue;
  if (has_chr) chr_col = PROTECT(Rf_allocVector(STRSXP, nrow));

  int ri = 0;
  for (int i = 0; i < map.cap && ri < nrow; i++) {
    if (map.hashes[i] >= HM_TOMB) continue;

    const char *key = map.keys[i];

    if (has_chr) {
      const char *sep = strchr(key, '\r');
      int chr_len = sep ? (int)(sep - key) : (int)strlen(key);
      SET_STRING_ELT(chr_col, ri, Rf_mkCharLen(key, chr_len));
    }

    // Extract pos: first field when !has_chr, second field when has_chr
    {
      const char *sep = strchr(key, '\r');
      iv_push(&out_pos, has_chr
        ? (sep ? atoi(sep + 1) : atoi(key))
        : atoi(key));
    }

    if (has_mod_name) {
      const char *sep1 = strchr(key, '\r');
      if (has_chr) {
        // key: "chr\rpos\rmod_name" — mod_name after second \r
        const char *sep2 = sep1 ? strchr(sep1 + 1, '\r') : NULL;
        sv_push(&out_mod_name, sep2 ? sep2 + 1 : "");
      } else {
        // key: "pos\rmod_name" — mod_name after first \r
        sv_push(&out_mod_name, sep1 ? sep1 + 1 : "");
      }
    }

    iv_push(&out_n_calls, map.counts[i]);
    if (track_prob)
      dv_push(&out_mean_prob, map.prob_sums[i] / (double)map.counts[i]);
    if (track_reads)
      iv_push(&out_n_reads, map.read_sets[i].len);
    if (track_mod)
      iv_push(&out_n_mod, map.n_mods[i]);

    // Compute total_calls (across all mod_names at this position)
    // and mod_fraction = n_calls / total_calls
    {
      int bp = out_pos.data[ri];
      if (has_chr) {
        // Extract chr from the key (before first \r)
        const char *sep = strchr(map.keys[i], '\r');
        if (sep) {
          snprintf(key_buf, sizeof(key_buf), "%.*s\r%d",
                   (int)(sep - map.keys[i]), map.keys[i], bp);
        } else {
          snprintf(key_buf, sizeof(key_buf), "%s\r%d", map.keys[i], bp);
        }
      } else {
        snprintf(key_buf, sizeof(key_buf), "%d", bp);
      }
      int *pt = sim_get(&pos_totals, key_buf);
      int total = pt ? *pt : map.counts[i];
      iv_push(&out_total_calls, total);
      dv_push(&out_mod_frac,
              total > 0 ? (double)map.counts[i] / (double)total : 0.0);
    }

    ri++;
  }

  sim_free(&pos_totals);

  // --- Build return data.frame ---
  // Count columns
  int ncol = 1;  // pos
  if (has_chr) ncol++;
  if (has_mod_name) ncol++;
  ncol++;  // n_calls
  if (track_prob) ncol++;
  if (track_reads) ncol++;
  if (track_mod) ncol++;
  ncol += 2;  // total_calls, mod_fraction

  SEXP cols[10];
  const char *colnames_arr[10];
  int ci = 0;
  int nprot = (has_chr ? 1 : 0);

  if (has_chr) {
    cols[ci] = chr_col;
    colnames_arr[ci] = "chr";
    ci++;
  }

  SEXP pos_col = PROTECT(Rf_allocVector(INTSXP, nrow));
  nprot++;
  for (int ri2 = 0; ri2 < nrow; ri2++)
    INTEGER(pos_col)[ri2] = out_pos.data[ri2];
  cols[ci] = pos_col;
  colnames_arr[ci] = "pos";
  ci++;

  if (has_mod_name) {
    SEXP mn_col = PROTECT(Rf_allocVector(STRSXP, nrow));
    nprot++;
    for (int ri2 = 0; ri2 < nrow; ri2++)
      SET_STRING_ELT(mn_col, ri2, Rf_mkChar(out_mod_name.data[ri2]));
    cols[ci] = mn_col;
    colnames_arr[ci] = "mod_name";
    ci++;
  }

  SEXP nc_col = PROTECT(Rf_allocVector(INTSXP, nrow));
  nprot++;
  for (int ri2 = 0; ri2 < nrow; ri2++)
    INTEGER(nc_col)[ri2] = out_n_calls.data[ri2];
  cols[ci] = nc_col;
  colnames_arr[ci] = "n_calls";
  ci++;

  if (track_prob) {
    SEXP mp_col = PROTECT(Rf_allocVector(REALSXP, nrow));
    nprot++;
    for (int ri2 = 0; ri2 < nrow; ri2++)
      REAL(mp_col)[ri2] = out_mean_prob.data[ri2];
    cols[ci] = mp_col;
    colnames_arr[ci] = "mean_prob";
    ci++;
  }

  if (track_reads) {
    SEXP nr_col = PROTECT(Rf_allocVector(INTSXP, nrow));
    nprot++;
    for (int ri2 = 0; ri2 < nrow; ri2++)
      INTEGER(nr_col)[ri2] = out_n_reads.data[ri2];
    cols[ci] = nr_col;
    colnames_arr[ci] = "n_reads";
    ci++;
  }

  if (track_mod) {
    SEXP nm_col = PROTECT(Rf_allocVector(INTSXP, nrow));
    nprot++;
    for (int ri2 = 0; ri2 < nrow; ri2++)
      INTEGER(nm_col)[ri2] = out_n_mod.data[ri2];
    cols[ci] = nm_col;
    colnames_arr[ci] = "n_mod";
    ci++;
  }

  // total_calls and mod_fraction (always emitted)
  {
    SEXP tc_col = PROTECT(Rf_allocVector(INTSXP, nrow));
    nprot++;
    for (int ri2 = 0; ri2 < nrow; ri2++)
      INTEGER(tc_col)[ri2] = out_total_calls.data[ri2];
    cols[ci] = tc_col;
    colnames_arr[ci] = "total_calls";
    ci++;
  }
  {
    SEXP mf_col = PROTECT(Rf_allocVector(REALSXP, nrow));
    nprot++;
    for (int ri2 = 0; ri2 < nrow; ri2++)
      REAL(mf_col)[ri2] = out_mod_frac.data[ri2];
    cols[ci] = mf_col;
    colnames_arr[ci] = "mod_fraction";
    ci++;
  }

  SEXP df = make_dataframe(cols, colnames_arr, ncol, nrow);

  // Cleanup
  iv_free(&out_pos);
  if (has_mod_name) sv_free(&out_mod_name);
  iv_free(&out_n_calls);
  if (track_prob) dv_free(&out_mean_prob);
  if (track_reads) iv_free(&out_n_reads);
  if (track_mod) iv_free(&out_n_mod);
  iv_free(&out_total_calls);
  dv_free(&out_mod_frac);
  agg_free(&map);

  UNPROTECT(nprot);
  return df;
}
