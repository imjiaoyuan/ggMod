#include "utils.h"

// Internal: parse delta values from a comma-separated string
static void parse_delta_str(const char *s, int slen, int_vec *deltas) {
  int i = 0;
  if (i < slen && s[i] == ',') i++;

  while (i < slen) {
    int val = 0;
    int has_digit = 0;
    while (i < slen && s[i] >= '0' && s[i] <= '9') {
      int digit = s[i] - '0';
      // Safe overflow guard: prevent val*10+digit > INT_MAX
      if (val > (INT_MAX - digit) / 10) { val = 0; break; }
      val = val * 10 + digit;
      has_digit = 1;
      i++;
    }
    if (has_digit) iv_push(deltas, val);
    if (i < slen && s[i] == ',') i++;
  }
}

// Internal: decode ML tag bytes (byte + 0.5) / 256 → probability
static double ml_to_prob(int val) {
  return (val + 0.5) / 256.0;
}

// Internal: structure for one MM tag entry
typedef struct {
  char    base;
  char    strand;
  char   *mod_code;
  int_vec deltas;
} MMEntry;

// Dynamic array of MMEntry
typedef struct {
  MMEntry *data;
  int      len;
  int      cap;
} mm_vec;

static void mmv_init(mm_vec *v, int cap) {
  v->data = cap > 0 ? (MMEntry *)malloc((size_t)cap * sizeof(MMEntry)) : NULL;
  v->len  = 0;
  v->cap  = cap;
}
static void mmv_push(mm_vec *v, MMEntry entry) {
  if (v->len >= v->cap) {
    int new_cap = v->cap ? v->cap * 2 : 16;
    MMEntry *tmp = (MMEntry *)realloc(v->data, (size_t)new_cap * sizeof(MMEntry));
    if (!tmp) {
      for (int i = 0; i < v->len; i++) {
        free(v->data[i].mod_code);
        iv_free(&v->data[i].deltas);
      }
      free(v->data);
      v->data = NULL; v->len = v->cap = 0;
      Rf_error("OOM in mmv_push");
    }
    v->data = tmp;
    v->cap = new_cap;
  }
  v->data[v->len++] = entry;
}
static void mmv_free(mm_vec *v) {
  for (int i = 0; i < v->len; i++) {
    free(v->data[i].mod_code);
    iv_free(&v->data[i].deltas);
  }
  free(v->data);
  v->data = NULL; v->len = v->cap = 0;
}

// Internal: parse MM tag string into entries
static void parse_mm_entries(const char *mm_string, mm_vec *entries) {
  if (!mm_string || !*mm_string) return;

  int n = (int)strlen(mm_string);
  int i = 0;

  while (i < n) {
    if (i + 2 >= n) break;

    char base   = mm_string[i];
    char strand = mm_string[i + 1];
    i += 2;

    int mod_start = i;
    while (i < n && mm_string[i] != '.' && mm_string[i] != '?' &&
           mm_string[i] != ',' && mm_string[i] != ';') {
      i++;
    }
    int mod_code_len = i - mod_start;

    if (mod_code_len == 0) {
      while (i < n && mm_string[i] != ';') i++;
      if (i < n) i++;
      continue;
    }

    if (i < n && (mm_string[i] == '.' || mm_string[i] == '?')) i++;

    int delta_start = i;
    while (i < n && mm_string[i] != ';') i++;
    int delta_len = i - delta_start;

    MMEntry entry;
    entry.base   = base;
    entry.strand = strand;
    entry.mod_code = (char *)malloc((size_t)(mod_code_len + 1));
    if (!entry.mod_code) {
      mmv_free(entries);
      Rf_error("OOM in parse_mm_entries (mod_code)");
    }
    memcpy(entry.mod_code, mm_string + mod_start, (size_t)mod_code_len);
    entry.mod_code[mod_code_len] = '\0';
    iv_init(&entry.deltas, 8);
    parse_delta_str(mm_string + delta_start, delta_len, &entry.deltas);

    mmv_push(entries, entry);

    if (i < n && mm_string[i] == ';') i++;
  }
}

// Configurable mod_code → mod_name lookup (populated by R at load time).
// Keyed by the FULL code token (single-letter "m"/"a" or numeric ChEBI "17596"),
// so RNA numeric mods resolve correctly. str_str_map owns its own key/value
// copies, so R CHARSXP lifetime is not a concern.
static str_str_map g_mod_map;
static int g_mod_inited = 0;

// Internal: default DNA mapping for bootstrap (before R calls C_set_mod_mapping)
static void init_default_mod_map(void) {
  ssm_init(&g_mod_map, 32);
  static const char *default_codes[] = {
    "m","h","f","c","g","e","b","a","o","n", NULL
  };
  static const char *default_names[] = {
    "5mC","5hmC","5fC","5caC","5hmU","5fU","5caU","6mA","8oxoG","Xao", NULL
  };
  for (int i = 0; default_codes[i]; i++) ssm_put(&g_mod_map, default_codes[i], default_names[i]);
  g_mod_inited = 1;
}

// Package init: called once from R after loading the shared library.
// Accepts codes of ANY length (single-letter or numeric ChEBI tokens).
SEXP C_set_mod_mapping(SEXP codes_, SEXP names_) {
  if (!g_mod_inited) { ssm_init(&g_mod_map, 64); g_mod_inited = 1; }
  int n = LENGTH(codes_);
  if (LENGTH(names_) != n)
    Rf_error("C_set_mod_mapping: codes (%d) and names (%d) must have equal length",
             n, LENGTH(names_));
  for (int i = 0; i < n; i++) {
    const char *code = CHAR(STRING_ELT(codes_, i));
    const char *name = CHAR(STRING_ELT(names_, i));
    if (code[0]) ssm_put(&g_mod_map, code, name);
  }
  return R_NilValue;
}

// Lookup mod name from the configurable map, by full code token.
// Returns NULL if the code is not recognised.
static const char* mod_code_lookup(const char *code) {
  if (!g_mod_inited) init_default_mod_map();
  return ssm_get(&g_mod_map, code);
}

// Shared helper: compute base_positions and read_positions for a single entry
// Returns the read_positions array (caller frees), sets *n_nd
static int *compute_read_positions(const char *seq, int seq_len,
                                    char base, int is_reverse_entry,
                                    const int *deltas, int nd,
                                    int *n_bp_out) {
  // BAM SEQ is stored in ALIGNMENT orientation: reads with the 0x10 flag are
  // already reverse complemented. MM deltas count the canonical base along
  // ORIGINAL basecalled read, so a reverse-strand entry (read mapped reverse
  // with a '+' MM entry, or forward with a '-') refers to the COMPLEMENT base
  // scanned from the 3' end of the stored sequence. The stored index found
  // this way maps through the CIGAR directly — no mirroring. (The previous
  // code scanned `base` itself from the 3' end and mirrored the index, which
  // placed every reverse-strand call at a wrong genomic position.)
  char scan_base = base;
  if (is_reverse_entry) {
    switch (base) {
    case 'A': scan_base = 'T'; break;
    case 'T': scan_base = 'A'; break;
    case 'C': scan_base = 'G'; break;
    case 'G': scan_base = 'C'; break;
    default: break;  // N / U: no complement, scan as-is
    }
  }
  // Build list of matching base positions (stored-orientation, 1-based)
  int_vec bp;
  iv_init(&bp, seq_len / 4);
  if (is_reverse_entry) {
    for (int i = seq_len - 1; i >= 0; i--) {
      if (seq[i] == scan_base) iv_push(&bp, i + 1);
    }
  } else {
    for (int i = 0; i < seq_len; i++) {
      if (seq[i] == scan_base) iv_push(&bp, i + 1);
    }
  }

  int n_bp = bp.len;
  if (n_bp_out) *n_bp_out = n_bp;

  int *read_positions = (int *)malloc((size_t)nd * sizeof(int));
  if (!read_positions) {
    iv_free(&bp);
    Rf_error("compute_read_positions: memory allocation failed");
  }
  int cum_pos = 0;
  for (int k = 0; k < nd; k++) {
    // Guard against malformed delta data: overflow or excessive cum_pos
    if (deltas[k] < 0 || cum_pos > INT_MAX - deltas[k] - 1) {
      for (; k < nd; k++) read_positions[k] = NA_INTEGER;
      break;
    }
    cum_pos += deltas[k] + 1;
    if (cum_pos <= n_bp) {
      read_positions[k] = bp.data[cum_pos - 1];   // stored index: CIGAR-ready
    } else {
      read_positions[k] = NA_INTEGER;
    }
  }

  iv_free(&bp);
  return read_positions;
}


// Shared helper: parse MM string, validate entries, allocate and fill ml_probs.
// Returns 1 on success. Returns 0 if no valid calls found (entries freed).
// On OOM, calls Rf_error (does not return).
static int parse_read_setup(const char *mm_str, int n_ml, int *ml_raw,
                             mm_vec *entries, double **ml_probs_out) {
  mmv_init(entries, 8);
  parse_mm_entries(mm_str, entries);
  if (entries->len == 0) { mmv_free(entries); return 0; }

  int total_calls = 0;
  for (int j = 0; j < entries->len; j++)
    total_calls += entries->data[j].deltas.len;
  if (n_ml < total_calls) {
    mmv_free(entries);
    // Never drop a read silently: R collapses identical warning texts, so a
    // whole malformed chunk surfaces as one warning line, not a read flood
    Rf_warning("read skipped: %d ML values for %d MM calls (malformed MM/ML pair)",
               n_ml, total_calls);
    return 0;
  }
  if (total_calls == 0) {
    mmv_free(entries); return 0;
  }

  double *ml_probs = (double *)malloc((size_t)n_ml * sizeof(double));
  if (!ml_probs) { mmv_free(entries); Rf_error("OOM in ml_probs"); }
  for (int j = 0; j < n_ml; j++) ml_probs[j] = ml_to_prob(ml_raw[j]);
  *ml_probs_out = ml_probs;
  return 1;
}


//  C_parse_read_mods_cpp — single-read MM/ML parse

SEXP C_parse_read_mods_cpp(
    SEXP seq_, SEXP flag_, SEXP mm_string_, SEXP ml_values_
) {
  const char* seq = CHAR(STRING_ELT(seq_, 0));
  int flag = INTEGER(flag_)[0];
  const char* mm_str = CHAR(STRING_ELT(mm_string_, 0));
  int n_ml = LENGTH(ml_values_);
  int* ml_raw = INTEGER(ml_values_);

  mm_vec entries;
  mmv_init(&entries, 8);
  parse_mm_entries(mm_str, &entries);
  if (entries.len == 0) {
    mmv_free(&entries);
    return R_NilValue;
  }

  int total_calls = 0;
  for (int i = 0; i < entries.len; i++)
    total_calls += entries.data[i].deltas.len;
  if (total_calls == 0) { mmv_free(&entries); return R_NilValue; }

  if (n_ml < total_calls) {
    Rf_warning("ML values (%d) fewer than total modification calls (%d)",
               n_ml, total_calls);
    mmv_free(&entries);
    return R_NilValue;
  }

  double *ml_probs = (double *)malloc((size_t)n_ml * sizeof(double));
  if (!ml_probs) { mmv_free(&entries); Rf_error("OOM in ml_probs"); }
  for (int i = 0; i < n_ml; i++) ml_probs[i] = ml_to_prob(ml_raw[i]);

  int is_reverse = (flag & 0x10) != 0;  // BAM_FREVERSE
  int seq_len = (int)strlen(seq);

  int_vec    out_read_pos;
  string_vec out_mod_code;
  double_vec out_prob;
  str_intern intern;  // mod code repeats per delta: strdup it once per entry

  iv_init(&out_read_pos, total_calls);
  sv_init(&out_mod_code, total_calls);
  dv_init(&out_prob, total_calls);
  si_init(&intern, 8);

  int ml_offset = 0;

  for (int ei = 0; ei < entries.len; ei++) {
    MMEntry *entry = &entries.data[ei];
    int nd = entry->deltas.len;
    if (nd == 0) continue;

    int is_reverse_entry = (is_reverse && entry->strand == '+') ||
                            (!is_reverse && entry->strand == '-');

    int *read_positions = compute_read_positions(seq, seq_len,
        entry->base, is_reverse_entry, entry->deltas.data, nd, NULL);

    // One MM entry carries ONE code token (single-letter or numeric ChEBI) plus
    // `nd` deltas. Emit the full token once per delta (this path returns raw
    // mod_code only; naming is resolved upstream by the registry).
    for (int k = 0; k < nd; k++) {
      int rp = read_positions[k];
      if (rp == NA_INTEGER) continue;

      int ml_idx = ml_offset + k;
      if (ml_idx >= n_ml) continue;

      iv_push(&out_read_pos, rp);
      sv_push_ptr(&out_mod_code, si_intern(&intern, entry->mod_code));
      dv_push(&out_prob, ml_probs[ml_idx]);
    }

    free(read_positions);
    ml_offset += nd;
  }

  mmv_free(&entries);
  free(ml_probs);

  if (out_read_pos.len == 0) {
    iv_free(&out_read_pos); sv_free_ptrs(&out_mod_code); dv_free(&out_prob);
    si_free(&intern);
    return R_NilValue;
  }

  int nrow = out_read_pos.len;

  SEXP rp_col  = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP mc_col  = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP pr_col  = PROTECT(Rf_allocVector(REALSXP, nrow));

  int*    rp = INTEGER(rp_col);
  double* pr = REAL(pr_col);

  for (int i = 0; i < nrow; i++) {
    rp[i] = out_read_pos.data[i];
    SET_STRING_ELT(mc_col, i, Rf_mkChar(out_mod_code.data[i]));
    pr[i] = out_prob.data[i];
  }

  SEXP cols[3];
  cols[0] = rp_col;
  cols[1] = mc_col;
  cols[2] = pr_col;

  const char* colnames[3] = {"read_pos", "mod_code", "probability"};

  SEXP df = make_dataframe(cols, colnames, 3, nrow);

  iv_free(&out_read_pos); sv_free_ptrs(&out_mod_code); dv_free(&out_prob);
  si_free(&intern);
  UNPROTECT(3);
  return df;
}


//  C_process_locus_chunk_full — batch classify + CIGAR→genomic mapping
//  Returns genomic positions (pos) instead of read_pos, ready for
//  plotting without per-read CIGAR overhead.

// Internal: parse a CIGAR string into len/op vectors (caller frees).
static int cigar_parse_raw(const char *cigar, int_vec *lens, char_vec *ops) {
  int n = (int)strlen(cigar);
  int i = 0;
  while (i < n) {
    int len = 0;
    while (i < n && cigar[i] >= '0' && cigar[i] <= '9') {
      if (len > 214748364) break;  // overflow guard: > INT_MAX/10
      len = len * 10 + (cigar[i] - '0');
      i++;
    }
    if (i >= n) break;
    iv_push(lens, len);
    cv_push(ops, cigar[i]);
    i++;
  }
  return lens->len;
}

SEXP C_process_locus_chunk_full(
    SEXP qnames_, SEXP seqs_, SEXP flags_, SEXP mm_tags_, SEXP ml_tags_,
    SEXP cigars_, SEXP ref_starts_,
    SEXP mods_, SEXP meth_thresh_, SEXP can_thresh_, SEXP keep_ambiguous_
) {
  int N = LENGTH(seqs_);
  // Defence in depth for the .Call entry point: the loop below indexes
  // mm_tags_/ml_tags_ per read, so a caller that passes a zero-length tag
  // vector (a BAM with no MM/ML tags) gets a readable error here instead of
  // "attempt access index 0/0 in STRING_ELT" from deep inside the loop.
  // R-level callers already stop() earlier via assert_mod_tags().
  if (N > 0 && (!Rf_isString(mm_tags_) || LENGTH(mm_tags_) != N))
    Rf_error("C_process_locus_chunk_full: MM tag vector has %d entries for %d reads "
             "(BAM without MM/ML modification tags?)", LENGTH(mm_tags_), N);
  if (N > 0 && (!Rf_isNewList(ml_tags_) || LENGTH(ml_tags_) != N))
    Rf_error("C_process_locus_chunk_full: ML tag list has %d entries for %d reads "
             "(BAM without MM/ML modification tags?)", LENGTH(ml_tags_), N);
  double meth_thresh = REAL(meth_thresh_)[0];
  double can_thresh = REAL(can_thresh_)[0];
  double can_limit = 1.0 - can_thresh;
  int keep_amb = LOGICAL(keep_ambiguous_)[0];

  // Build mods filter set
  str_set mods_filter;
  ss_init(&mods_filter, 8);
  if (mods_ != R_NilValue) {
    int n_mods = LENGTH(mods_);
    for (int i = 0; i < n_mods; i++)
      ss_insert(&mods_filter, CHAR(STRING_ELT(mods_, i)));
  }
  int use_mods_filter = (mods_filter.len > 0);

  string_vec out_id, out_call, out_mod_name, out_mod_code, out_strand;
  int_vec    out_pos, out_read_pos;
  double_vec out_prob;
  str_intern intern;  // dedupes read_id/call/mod strings across the chunk

  sv_init(&out_id, 4096);
  sv_init(&out_call, 4096);
  sv_init(&out_mod_name, 4096);
  sv_init(&out_mod_code, 4096);
  si_init(&intern, 256);
  sv_init(&out_strand, 4096);
  iv_init(&out_pos, 4096);
  iv_init(&out_read_pos, 4096);
  dv_init(&out_prob, 4096);

  for (int i = 0; i < N; i++) {
    const char* seq = CHAR(STRING_ELT(seqs_, i));
    const char* rid = CHAR(STRING_ELT(qnames_, i));
    int flag = INTEGER(flags_)[i];
    SEXP mm_str_el = STRING_ELT(mm_tags_, i);
    if (mm_str_el == NA_STRING) continue;
    const char* mm_str = CHAR(mm_str_el);

    SEXP ml_el = VECTOR_ELT(ml_tags_, i);
    if (ml_el == R_NilValue) continue;
    int n_ml = LENGTH(ml_el);
    int* ml_raw = INTEGER(ml_el);

    mm_vec entries;
    double *ml_probs;
    if (!parse_read_setup(mm_str, n_ml, ml_raw, &entries, &ml_probs)) {
      memset(&entries, 0, sizeof(entries));  // clear freed pointers
      continue;
    }

    int is_reverse = (flag & 0x10) != 0;  // BAM_FREVERSE
    int seq_len = (int)strlen(seq);
    const char* strand = is_reverse ? "-" : "+";

    // Pre-parse CIGAR for this read once (shared across all mod entries)
    const char* cigar_str = CHAR(STRING_ELT(cigars_, i));
    int ref_start = INTEGER(ref_starts_)[i];
    int_vec c_lens; char_vec c_ops;
    iv_init(&c_lens, 16); cv_init(&c_ops, 16);
    int n_cops = (cigar_str[0] != '*') ? cigar_parse_raw(cigar_str, &c_lens, &c_ops) : 0;

    // Pre-build read_pos → genomic_pos mapping array (O(seq_len) once).
    // This avoids the per-mod-position O(n_cops) traversal of cigar_map_one.
    int *cigar_map = NULL;
    if (n_cops > 0) {
      cigar_map = (int *)malloc((size_t)(seq_len + 1) * sizeof(int));
      if (cigar_map) {
        for (int kp = 0; kp <= seq_len; kp++) cigar_map[kp] = NA_INTEGER;
        int rp_i = 0, ref_i = ref_start;
        for (int ci = 0; ci < n_cops; ci++) {
          int clen = c_lens.data[ci];
          switch (c_ops.data[ci]) {
          case 'M': case '=': case 'X':
            for (int kk = 0; kk < clen && rp_i + kk <= seq_len; kk++)
              cigar_map[rp_i + kk + 1] = ref_i + kk;
            rp_i += clen; ref_i += clen; break;
          case 'I': case 'S': rp_i += clen; break;
          case 'D': case 'N': ref_i += clen; break;
          default: break;
          }
        }
      }
    }

    int ml_offset = 0;

    for (int ei = 0; ei < entries.len; ei++) {
      MMEntry *entry = &entries.data[ei];
      int nd = entry->deltas.len;
      if (nd == 0) continue;

      int is_rev_entry = (is_reverse && entry->strand == '+') ||
                          (!is_reverse && entry->strand == '-');

      int *read_positions = compute_read_positions(seq, seq_len,
          entry->base, is_rev_entry, entry->deltas.data, nd, NULL);

      // One MM entry carries ONE code token (single-letter or numeric ChEBI) plus
      // `nd` deltas — not n_codes separate codes. Look the whole token up once.
      const char *mod_name = mod_code_lookup(entry->mod_code);
      if (!mod_name) mod_name = entry->mod_code;  // unknown → pass raw (no silent drop)
      if (use_mods_filter && !ss_contains(&mods_filter, mod_name)) {
        free(read_positions); ml_offset += nd; continue;
      }

      for (int k = 0; k < nd; k++) {
        int rp = read_positions[k];
        if (rp == NA_INTEGER) continue;

        int ml_idx = ml_offset + k;
        if (ml_idx >= n_ml) continue;

        double prob = ml_probs[ml_idx];
        const char* call;
        if (prob >= meth_thresh) {
          call = "modified";
        } else if (prob <= can_limit) {
          call = "canonical";
        } else {
          if (!keep_amb) continue;
          call = "ambiguous";
        }

        // O(1) lookup from pre-built cigar_map (avoids O(n_cops) per call)
        int gpos = (cigar_map && rp > 0 && rp <= seq_len)
          ? cigar_map[rp]
          : NA_INTEGER;

        if (gpos == NA_INTEGER) continue;

        sv_push_ptr(&out_id, si_intern(&intern, rid));
        iv_push(&out_pos, gpos);
        sv_push_ptr(&out_call, si_intern(&intern, call));
        sv_push_ptr(&out_mod_name, si_intern(&intern, mod_name));
        dv_push(&out_prob, prob);
        sv_push_ptr(&out_mod_code, si_intern(&intern, entry->mod_code));
        iv_push(&out_read_pos, rp);
        sv_push_ptr(&out_strand, si_intern(&intern, strand));
      }

      free(read_positions);
      ml_offset += nd;
    }

    free(ml_probs);
    free(cigar_map);
    iv_free(&c_lens); cv_free(&c_ops);
    mmv_free(&entries);
  }

  ss_free(&mods_filter);

  int nrow = out_id.len;
  if (nrow == 0) {
    sv_free_ptrs(&out_id); sv_free_ptrs(&out_call); sv_free_ptrs(&out_mod_name);
    sv_free_ptrs(&out_mod_code); sv_free_ptrs(&out_strand); si_free(&intern);
    iv_free(&out_pos); iv_free(&out_read_pos); dv_free(&out_prob);
    return R_NilValue;
  }

  SEXP id_col    = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP pos_col   = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP call_col  = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP mn_col    = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP prob_col  = PROTECT(Rf_allocVector(REALSXP, nrow));
  SEXP mc_col    = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP rp_col    = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP str_col   = PROTECT(Rf_allocVector(STRSXP, nrow));

  for (int i = 0; i < nrow; i++) {
    SET_STRING_ELT(id_col, i, Rf_mkChar(out_id.data[i]));
    INTEGER(pos_col)[i] = out_pos.data[i];
    SET_STRING_ELT(call_col, i, Rf_mkChar(out_call.data[i]));
    SET_STRING_ELT(mn_col, i, Rf_mkChar(out_mod_name.data[i]));
    REAL(prob_col)[i] = out_prob.data[i];
    SET_STRING_ELT(mc_col, i, Rf_mkChar(out_mod_code.data[i]));
    INTEGER(rp_col)[i] = out_read_pos.data[i];
    SET_STRING_ELT(str_col, i, Rf_mkChar(out_strand.data[i]));
  }

  SEXP cols[8];
  cols[0] = id_col;   cols[1] = pos_col;
  cols[2] = call_col; cols[3] = mn_col;
  cols[4] = prob_col; cols[5] = mc_col;
  cols[6] = rp_col;   cols[7] = str_col;

  const char* colnames[8] = {
    "id", "pos", "call", "mod_name",
    "probability", "mod_code", "read_pos", "strand"
  };

  SEXP df = make_dataframe(cols, colnames, 8, nrow);

  sv_free_ptrs(&out_id); sv_free_ptrs(&out_call); sv_free_ptrs(&out_mod_name);
  sv_free_ptrs(&out_mod_code); sv_free_ptrs(&out_strand); si_free(&intern);
  iv_free(&out_pos); iv_free(&out_read_pos); dv_free(&out_prob);
  UNPROTECT(8);
  return df;
}


//  C_detect_mod_names — scan chunk for unique mod names

SEXP C_detect_mod_names(SEXP mm_tags_) {
  int N = LENGTH(mm_tags_);
  str_set seen;
  ss_init(&seen, 64);

  for (int i = 0; i < N; i++) {
    SEXP el = STRING_ELT(mm_tags_, i);
    if (el == NA_STRING) continue;
    const char* mm_str = CHAR(el);
    mm_vec entries;
    mmv_init(&entries, 8);
    parse_mm_entries(mm_str, &entries);
    for (int ei = 0; ei < entries.len; ei++) {
      MMEntry *entry = &entries.data[ei];
      const char* name = mod_code_lookup(entry->mod_code);
      if (name) ss_insert(&seen, name);
    }
    mmv_free(&entries);
  }

  int n_out = seen.len;
  SEXP result = PROTECT(Rf_allocVector(STRSXP, n_out));
  int k = 0;
  // Iterate hash set
  for (int i = 0; i < seen.cap && k < n_out; i++) {
    if (seen.hashes[i] < HM_TOMB)
      SET_STRING_ELT(result, k++, Rf_mkChar(seen.keys[i]));
  }
  UNPROTECT(1);
  ss_free(&seen);
  return result;
}


// Lookup v1 for key in a str_pair_map (0 if absent). Mirrors spm_inc's probe.
static int spm_get_v1(const str_pair_map *m, const char *key) {
  if (m->cap == 0) return 0;
  size_t h = _hm_hash_str(key);
  int idx = (int)(h % (size_t)m->cap);
  while (m->hashes[idx] < HM_TOMB) {
    if (strcmp(m->keys[idx], key) == 0) return m->v1[idx];
    idx++; if (idx >= m->cap) idx = 0;
  }
  return 0;
}

//  C_process_segmeth_batch — process ALL intervals for ALL mods in one C call
//
//  Takes lists of per-interval reads (from one batched scanBam) and returns
//  per-interval × per-mod counts as a data.frame.
//
//  Counts are POSITION-BASED: each call is mapped to its genomic position
//  (read start + CIGAR) and counted only in the interval that contains it.
//  A read spanning several intervals therefore contributes each call to
//  exactly one interval, rather than all of its calls to every interval it
//  overlaps (which would over-count by the read's interval span).

SEXP C_process_segmeth_batch(
    SEXP seqs_list_, SEXP flags_list_, SEXP mm_list_, SEXP ml_list_,
    SEXP cigars_list_, SEXP ref_starts_list_,
    SEXP iv_starts_, SEXP iv_ends_,
    SEXP mods_, SEXP meth_thresh_, SEXP can_thresh_,
    SEXP return_per_read_
) {
  int n_intervals = LENGTH(seqs_list_);
  const int *iv_starts = INTEGER(iv_starts_);
  const int *iv_ends   = INTEGER(iv_ends_);
  double meth_thresh = REAL(meth_thresh_)[0];
  double can_thresh = REAL(can_thresh_)[0];
  double can_limit = 1.0 - can_thresh;
  int return_pr = LOGICAL(return_per_read_)[0];

  // Build mods filter set
  str_set mods_filter;
  ss_init(&mods_filter, 8);
  if (mods_ != R_NilValue) {
    int n_mods = LENGTH(mods_);
    for (int i = 0; i < n_mods; i++)
      ss_insert(&mods_filter, CHAR(STRING_ELT(mods_, i)));
  }
  int use_filter = (mods_filter.len > 0);
  int n_filter_mods = use_filter ? mods_filter.len : 0;

  // Build ordered mod name array from filter (needed for per-read indexing)
  char **filter_mod_names = NULL;
  if (return_pr && n_filter_mods > 0) {
    filter_mod_names = (char **)malloc((size_t)n_filter_mods * sizeof(char *));
    if (!filter_mod_names) {
      ss_free(&mods_filter);
      Rf_error("OOM in C_process_segmeth_batch (filter_mod_names)");
    }
    int mi = 0;
    for (int i = 0; i < mods_filter.cap && mi < n_filter_mods; i++) {
      if (mods_filter.hashes[i] < HM_TOMB)
        filter_mod_names[mi++] = mods_filter.keys[i];
    }
  }

  // Accumulators for the result data.frame
  int_vec out_iv;
  string_vec out_mod;
  int_vec out_nmod, out_ncan, out_nreads;
  iv_init(&out_iv, n_intervals * 4);
  sv_init(&out_mod, n_intervals * 4);
  iv_init(&out_nmod, n_intervals * 4);
  iv_init(&out_ncan, n_intervals * 4);
  iv_init(&out_nreads, n_intervals * 4);

  // Per-read fraction data (flat arrays, no per-element SEXP creation)
  double_vec all_fracs;  // flat: all fraction values concatenated
  int_vec frac_offsets;  // start offset into all_fracs per emit row
  int_vec frac_nvals;    // number of values per emit row
  if (return_pr) {
    dv_init(&all_fracs, n_intervals * 256);
    iv_init(&frac_offsets, n_intervals * 4);
    iv_init(&frac_nvals, n_intervals * 4);
  }

  for (int iv = 0; iv < n_intervals; iv++) {
    SEXP seqs_ = VECTOR_ELT(seqs_list_, iv);
    SEXP flags_ = VECTOR_ELT(flags_list_, iv);
    SEXP mm_tags_ = VECTOR_ELT(mm_list_, iv);
    SEXP ml_tags_ = VECTOR_ELT(ml_list_, iv);
    SEXP cigars_ = VECTOR_ELT(cigars_list_, iv);
    SEXP refs_   = VECTOR_ELT(ref_starts_list_, iv);

    int N = LENGTH(seqs_);
    if (N == 0) continue;
    int iv_start = iv_starts[iv];
    int iv_end   = iv_ends[iv];

    str_pair_map counts;
    spm_init(&counts, 64);
    // Per-mod distinct reads with >=1 in-interval call (drives n_reads)
    str_pair_map read_counts;
    spm_init(&read_counts, 16);

    // Per-read tracking: one double_vec per filter mod + per-read counters
    double_vec *per_mod_fracs = NULL;
    int *per_read_mod = NULL, *per_read_can = NULL;
    if (return_pr && n_filter_mods > 0) {
      per_mod_fracs = (double_vec *)malloc((size_t)n_filter_mods * sizeof(double_vec));
      per_read_mod = (int *)calloc((size_t)n_filter_mods, sizeof(int));
      per_read_can = (int *)calloc((size_t)n_filter_mods, sizeof(int));
      if (!per_mod_fracs || !per_read_mod || !per_read_can) {
        free(per_mod_fracs); free(per_read_mod); free(per_read_can);
        spm_free(&counts);
        ss_free(&mods_filter); free(filter_mod_names);
        Rf_error("OOM in C_process_segmeth_batch (per_read arrays)");
      }
      for (int mi = 0; mi < n_filter_mods; mi++)
        dv_init(&per_mod_fracs[mi], N > 0 ? N : 64);
    }

    for (int i = 0; i < N; i++) {
      const char* seq = CHAR(STRING_ELT(seqs_, i));
      int flag = INTEGER(flags_)[i];
      SEXP mm_str_el = STRING_ELT(mm_tags_, i);
      if (mm_str_el == NA_STRING) continue;
      const char* mm_str = CHAR(mm_str_el);

      SEXP ml_el = VECTOR_ELT(ml_tags_, i);
      if (ml_el == R_NilValue) continue;
      int n_ml = LENGTH(ml_el);
      int* ml_raw = INTEGER(ml_el);

      mm_vec entries;
      double *ml_probs;
      if (!parse_read_setup(mm_str, n_ml, ml_raw, &entries, &ml_probs)) {
        memset(&entries, 0, sizeof(entries));
        continue;
      }

      int is_reverse = (flag & 0x10) != 0;  // BAM_FREVERSE
      int seq_len = (int)strlen(seq);
      int ml_offset = 0;

      // Pre-build read_pos -> genomic_pos mapping array (O(seq_len) once).
      // Same pattern as C_process_locus_chunk_full / C_process_composite_batch.
      const char *cigar_str = CHAR(STRING_ELT(cigars_, i));
      int ref_start = INTEGER(refs_)[i];
      int_vec c_lens; char_vec c_ops;
      iv_init(&c_lens, 16); cv_init(&c_ops, 16);
      int n_cops = (cigar_str[0] != '*') ? cigar_parse_raw(cigar_str, &c_lens, &c_ops) : 0;

      int *cigar_map = NULL;
      if (n_cops > 0) {
        cigar_map = (int *)malloc((size_t)(seq_len + 1) * sizeof(int));
        if (cigar_map) {
          for (int kp = 0; kp <= seq_len; kp++) cigar_map[kp] = NA_INTEGER;
          int rp_i = 0, ref_i = ref_start;
          for (int ci = 0; ci < n_cops; ci++) {
            int clen = c_lens.data[ci];
            switch (c_ops.data[ci]) {
            case 'M': case '=': case 'X':
              for (int kk = 0; kk < clen && rp_i + kk <= seq_len; kk++)
                cigar_map[rp_i + kk + 1] = ref_i + kk;
              rp_i += clen; ref_i += clen; break;
            case 'I': case 'S': rp_i += clen; break;
            case 'D': case 'N': ref_i += clen; break;
            default: break;
            }
          }
        }
      }

      // Mods already bumped for n_reads this read (tiny: usually 1-3)
      const char *rd_bumped[16]; int rd_nbumped = 0;

      for (int ei = 0; ei < entries.len; ei++) {
        MMEntry *entry = &entries.data[ei];
        int nd = entry->deltas.len;
        if (nd == 0) continue;

        int is_rev_entry = (is_reverse && entry->strand == '+') ||
                            (!is_reverse && entry->strand == '-');

        int *read_positions = compute_read_positions(seq, seq_len,
            entry->base, is_rev_entry, entry->deltas.data, nd, NULL);

        // One MM entry carries ONE code token (single-letter or numeric ChEBI)
        // plus `nd` deltas — not n_codes separate codes.
        const char* mod_name = mod_code_lookup(entry->mod_code);
        if (!mod_name) mod_name = entry->mod_code;
        if (use_filter && !ss_contains(&mods_filter, mod_name)) {
          free(read_positions); ml_offset += nd; continue;
        }

        int mod_idx = -1;
        if (per_read_mod) {
          for (int mi = 0; mi < n_filter_mods; mi++) {
            if (strcmp(filter_mod_names[mi], mod_name) == 0)
              { mod_idx = mi; break; }
          }
        }

        for (int k = 0; k < nd; k++) {
          int rp = read_positions[k];
          if (rp == NA_INTEGER) continue;

          // Map read-relative mod position -> genomic position, and keep only
          // calls inside THIS interval. This is what makes counting
          // position-based: a call belongs to the interval containing its
          // genomic coordinate, not to every interval the read overlaps.
          int gpos = (cigar_map && rp > 0 && rp <= seq_len)
            ? cigar_map[rp] : NA_INTEGER;
          if (gpos == NA_INTEGER) continue;
          if (gpos < iv_start || gpos > iv_end) continue;

          int ml_idx = ml_offset + k;
          if (ml_idx >= n_ml) continue;

          // Count this read once per (interval, mod) for n_reads
          int already = 0;
          for (int bi = 0; bi < rd_nbumped; bi++)
            if (strcmp(rd_bumped[bi], mod_name) == 0) { already = 1; break; }
          if (!already && rd_nbumped < 16) {
            rd_bumped[rd_nbumped++] = mod_name;
            spm_inc(&read_counts, mod_name, 1, 0);
          }

          double prob = ml_probs[ml_idx];
          if (prob >= meth_thresh) {
            spm_inc(&counts, mod_name, 1, 0);
            if (mod_idx >= 0) per_read_mod[mod_idx]++;
          } else if (prob <= can_limit) {
            spm_inc(&counts, mod_name, 0, 1);
            if (mod_idx >= 0) per_read_can[mod_idx]++;
          }
        }
        free(read_positions);
        ml_offset += nd;
      }

      free(ml_probs);
      free(cigar_map);
      iv_free(&c_lens); cv_free(&c_ops);
      mmv_free(&entries);

      // After each read: record per-read fractions
      if (per_read_mod) {
        for (int mi = 0; mi < n_filter_mods; mi++) {
          int total = per_read_mod[mi] + per_read_can[mi];
          dv_push(&per_mod_fracs[mi],
                  total > 0 ? (double)per_read_mod[mi] / (double)total : NA_REAL);
          per_read_mod[mi] = 0;
          per_read_can[mi] = 0;
        }
      }
    }

    // Emit one row per mod type for this interval
    for (int ci = 0; ci < counts.cap; ci++) {
      if (counts.hashes[ci] >= HM_TOMB) continue;
      iv_push(&out_iv, iv + 1);
      sv_push(&out_mod, counts.keys[ci]);
      iv_push(&out_nmod, counts.v1[ci]);
      iv_push(&out_ncan, counts.v2[ci]);
      iv_push(&out_nreads, spm_get_v1(&read_counts, counts.keys[ci]));

      // Collect per-read fraction data for this (interval, mod)
      if (return_pr) {
        iv_push(&frac_offsets, all_fracs.len);
        int mi = -1;
        for (int mj = 0; mj < n_filter_mods; mj++) {
          if (strcmp(filter_mod_names[mj], counts.keys[ci]) == 0)
            { mi = mj; break; }
        }
        int nf = (mi >= 0) ? per_mod_fracs[mi].len : 0;
        iv_push(&frac_nvals, nf);
        if (mi >= 0) {
          for (int fi = 0; fi < nf; fi++)
            dv_push(&all_fracs, per_mod_fracs[mi].data[fi]);
        }
      }
    }

    if (per_mod_fracs) {
      for (int mi = 0; mi < n_filter_mods; mi++)
        dv_free(&per_mod_fracs[mi]);
      free(per_mod_fracs);
    }
    free(per_read_mod);
    free(per_read_can);
    spm_free(&counts);
    spm_free(&read_counts);
  }

  ss_free(&mods_filter);
  free(filter_mod_names);

  // Build result data.frame
  int nrow = out_iv.len;
  int has_pr = (return_pr && nrow > 0);
  int ncol = 5 + (has_pr ? 1 : 0);

  SEXP iv_col  = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP mn_col  = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP nm_col  = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP nc_col  = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP nr_col  = PROTECT(Rf_allocVector(INTSXP, nrow));
  int nprot = 5;

  // Build per-read fractions VECSXP column from flat arrays
  SEXP pr_col = R_NilValue;
  if (has_pr) {
    pr_col = PROTECT(Rf_allocVector(VECSXP, nrow));
    nprot++;
    for (int i = 0; i < nrow; i++) {
      int nv = frac_nvals.data[i];
      SEXP fv = PROTECT(Rf_allocVector(REALSXP, nv));
      for (int fi = 0; fi < nv; fi++)
        REAL(fv)[fi] = all_fracs.data[frac_offsets.data[i] + fi];
      SET_VECTOR_ELT(pr_col, i, fv);
      UNPROTECT(1);  // fv is now owned by pr_col
    }
  }

  for (int i = 0; i < nrow; i++) {
    INTEGER(iv_col)[i] = out_iv.data[i];
    SET_STRING_ELT(mn_col, i, Rf_mkChar(out_mod.data[i]));
    INTEGER(nm_col)[i] = out_nmod.data[i];
    INTEGER(nc_col)[i] = out_ncan.data[i];
    INTEGER(nr_col)[i] = out_nreads.data[i];
  }

  SEXP cols[6];
  const char* colnames[6];
  cols[0] = iv_col;  colnames[0] = "interval_idx";
  cols[1] = mn_col;  colnames[1] = "mod_name";
  cols[2] = nm_col;  colnames[2] = "n_modified";
  cols[3] = nc_col;  colnames[3] = "n_canonical";
  cols[4] = nr_col;  colnames[4] = "n_reads";
  if (has_pr) {
    cols[5] = pr_col;  colnames[5] = "per_read_fracs";
  }

  SEXP df = make_dataframe(cols, colnames, ncol, nrow);

  iv_free(&out_iv); sv_free(&out_mod);
  iv_free(&out_nmod); iv_free(&out_ncan); iv_free(&out_nreads);
  if (return_pr) {
    dv_free(&all_fracs); iv_free(&frac_offsets); iv_free(&frac_nvals);
  }
  UNPROTECT(nprot);
  return df;
}

//  C_process_composite_batch — batch composite TE profile extraction.
//
//  Processes ALL intervals in one C call: parse MM/ML once per read,
//  classify, CIGAR→genomic map, filter to interval bounds,
//  compute relative positions and call codes.
//
//  Returns a list of per-interval data.frames, each with:
//    read_id, loc_rel, call_code
//    (call_code: 1=modified, -1=canonical, 0=ambiguous)

SEXP C_process_composite_batch(
    SEXP seqs_list_, SEXP flags_list_, SEXP mm_list_, SEXP ml_list_,
    SEXP cigars_list_, SEXP ref_starts_list_,
    SEXP starts_, SEXP ends_,
    SEXP mods_, SEXP meth_thresh_, SEXP can_thresh_
) {
  int n_intervals = LENGTH(seqs_list_);
  double meth_thresh = REAL(meth_thresh_)[0];
  double can_thresh = REAL(can_thresh_)[0];
  double can_limit = 1.0 - can_thresh;
  int *starts = INTEGER(starts_);
  int *ends = INTEGER(ends_);

  str_set mods_filter;
  ss_init(&mods_filter, 8);
  if (mods_ != R_NilValue) {
    int n_mods = LENGTH(mods_);
    for (int i = 0; i < n_mods; i++)
      ss_insert(&mods_filter, CHAR(STRING_ELT(mods_, i)));
  }
  int use_filt = (mods_filter.len > 0);
  str_intern intern;  // read labels "r<i>" repeat across rows: dedupe once
  si_init(&intern, 256);

  SEXP result = PROTECT(Rf_allocVector(VECSXP, n_intervals));

  for (int iv = 0; iv < n_intervals; iv++) {
    SEXP seqs_ = VECTOR_ELT(seqs_list_, iv);
    SEXP flags_ = VECTOR_ELT(flags_list_, iv);
    SEXP mm_tags_ = VECTOR_ELT(mm_list_, iv);
    SEXP ml_tags_ = VECTOR_ELT(ml_list_, iv);
    SEXP cigars_ = VECTOR_ELT(cigars_list_, iv);
    SEXP refs_ = VECTOR_ELT(ref_starts_list_, iv);
    int N = LENGTH(seqs_);
    int iv_start = starts[iv];
    int iv_end = ends[iv];

    string_vec out_id;
    int_vec out_loc;
    int_vec out_code;
    sv_init(&out_id, N * 4);
    iv_init(&out_loc, N * 4);
    iv_init(&out_code, N * 4);

    for (int i = 0; i < N; i++) {
      const char *seq = CHAR(STRING_ELT(seqs_, i));
      int flag = INTEGER(flags_)[i];
      SEXP mm_el = STRING_ELT(mm_tags_, i);
      if (mm_el == NA_STRING) continue;
      const char *mm_str = CHAR(mm_el);

      SEXP ml_el = VECTOR_ELT(ml_tags_, i);
      if (ml_el == R_NilValue) continue;
      int n_ml = LENGTH(ml_el);
      int *ml_raw = INTEGER(ml_el);

      mm_vec entries;
      double *ml_probs;
      if (!parse_read_setup(mm_str, n_ml, ml_raw, &entries, &ml_probs)) {
        memset(&entries, 0, sizeof(entries));
        continue;
      }

      int is_reverse = (flag & 0x10) != 0;  // BAM_FREVERSE
      int seq_len = (int)strlen(seq);

      // Read label depends only on the read index — build and intern it once
      // per read instead of snprintf + strdup per modification call
      char rid_buf[64];
      snprintf(rid_buf, sizeof(rid_buf), "r%d", i);
      const char *rid_int = si_intern(&intern, rid_buf);

      const char *cigar_str = CHAR(STRING_ELT(cigars_, i));
      int ref_start = INTEGER(refs_)[i];
      int_vec c_lens; char_vec c_ops;
      iv_init(&c_lens, 16); cv_init(&c_ops, 16);
      int n_cops = (cigar_str[0] != '*')
        ? cigar_parse_raw(cigar_str, &c_lens, &c_ops) : 0;

      // Pre-build read_pos → genomic_pos mapping array (O(seq_len) once)
      int *cigar_map = NULL;
      if (n_cops > 0) {
        cigar_map = (int *)malloc((size_t)(seq_len + 1) * sizeof(int));
        if (cigar_map) {
          for (int kp = 0; kp <= seq_len; kp++) cigar_map[kp] = NA_INTEGER;
          int rp_i = 0, ref_i = ref_start;
          for (int ci = 0; ci < n_cops; ci++) {
            int clen = c_lens.data[ci];
            switch (c_ops.data[ci]) {
            case 'M': case '=': case 'X':
              for (int kk = 0; kk < clen && rp_i + kk <= seq_len; kk++)
                cigar_map[rp_i + kk + 1] = ref_i + kk;
              rp_i += clen; ref_i += clen; break;
            case 'I': case 'S': rp_i += clen; break;
            case 'D': case 'N': ref_i += clen; break;
            default: break;
            }
          }
        }
      }

      int ml_offset = 0;

      for (int ei = 0; ei < entries.len; ei++) {
        MMEntry *entry = &entries.data[ei];
        int nd = entry->deltas.len;
        if (nd == 0) continue;

        int is_rev_entry = (is_reverse && entry->strand == '+') ||
                            (!is_reverse && entry->strand == '-');

        int *rpos = compute_read_positions(seq, seq_len,
            entry->base, is_rev_entry, entry->deltas.data, nd, NULL);

        // One MM entry carries ONE code token (single-letter or numeric ChEBI)
        // plus `nd` deltas — not n_codes separate codes.
        const char *mn = mod_code_lookup(entry->mod_code);
        if (!mn) mn = entry->mod_code;
        if (use_filt && !ss_contains(&mods_filter, mn)) {
          free(rpos); ml_offset += nd; continue;
        }

        for (int k = 0; k < nd; k++) {
          int rp = rpos[k];
          if (rp == NA_INTEGER) continue;

          int ml_idx = ml_offset + k;
          if (ml_idx >= n_ml) continue;

          double prob = ml_probs[ml_idx];
          if (prob < meth_thresh && prob > can_limit) continue;

          // O(1) lookup from pre-built cigar_map
          int gpos = (cigar_map && rp > 0 && rp <= seq_len)
            ? cigar_map[rp]
            : NA_INTEGER;
          if (gpos == NA_INTEGER) continue;

          if (gpos < iv_start || gpos > iv_end) continue;

          int loc_rel = gpos - iv_start;
          int call_code = (prob >= meth_thresh) ? 1 : -1;

          sv_push_ptr(&out_id, rid_int);
          iv_push(&out_loc, loc_rel);
          iv_push(&out_code, call_code);
        }
        free(rpos);
        ml_offset += nd;
      }

      free(ml_probs);
      free(cigar_map);
      iv_free(&c_lens); cv_free(&c_ops);
      mmv_free(&entries);
    }

    int nrow = out_id.len;
    if (nrow == 0) {
      sv_free_ptrs(&out_id); iv_free(&out_loc); iv_free(&out_code);
      SET_VECTOR_ELT(result, iv, R_NilValue);
      continue;
    }

    SEXP id_col  = PROTECT(Rf_allocVector(STRSXP, nrow));
    SEXP loc_col = PROTECT(Rf_allocVector(INTSXP, nrow));
    SEXP cc_col  = PROTECT(Rf_allocVector(INTSXP, nrow));

    for (int r = 0; r < nrow; r++) {
      SET_STRING_ELT(id_col, r, Rf_mkChar(out_id.data[r]));
      INTEGER(loc_col)[r] = out_loc.data[r];
      INTEGER(cc_col)[r] = out_code.data[r];
    }

    sv_free_ptrs(&out_id); iv_free(&out_loc); iv_free(&out_code);

    SEXP cols[3] = {id_col, loc_col, cc_col};
    const char *cn[3] = {"read_id", "loc_rel", "call_code"};
    SEXP df = make_dataframe(cols, cn, 3, nrow);

    SET_VECTOR_ELT(result, iv, df);
    UNPROTECT(3);
  }

  ss_free(&mods_filter);
  si_free(&intern);
  UNPROTECT(1);
  return result;
}
