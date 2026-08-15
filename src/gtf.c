#include "utils.h"

// ---------------------------------------------------------------------------
//  C_parse_gtf_lines — parse GTF tab-separated lines with attribute scanning
//
//  Returns data.frame with columns:
//    gene_id, gene_name, transcript_name, feature, start, end, strand,
//    line_type (0=exon, 1=CDS, 2=transcript, 3=gene)
// ---------------------------------------------------------------------------

// Parse one key-value pair from the attributes string.  Looks for:
//   key "value";
// or
//   key value;
// Returns 1 if a pair was extracted, 0 if done.
// Advances *p past the parsed pair.
static int parse_attr_kv(const char **p, char *key, int key_cap,
                          char *val, int val_cap) {
  const char *s = *p;

  // Skip leading whitespace and semicolons
  while (*s == ' ' || *s == '\t' || *s == ';') s++;
  if (*s == '\0') return 0;

  // Read key until space, tab, or end
  int klen = 0;
  while (*s && *s != ' ' && *s != '\t' && *s != ';' && klen < key_cap - 1) {
    key[klen++] = *s++;
  }
  key[klen] = '\0';
  if (klen == 0) { *p = s; return 0; }

  // Skip whitespace between key and value
  while (*s == ' ' || *s == '\t') s++;

  // Read value — with or without quotes
  int vlen = 0;
  if (*s == '"') {
    s++; // skip opening quote
    while (*s && *s != '"' && vlen < val_cap - 1) {
      val[vlen++] = *s++;
    }
    if (*s == '"') s++; // skip closing quote
  } else {
    while (*s && *s != ';' && *s != ' ' && *s != '\t' && vlen < val_cap - 1) {
      val[vlen++] = *s++;
    }
  }
  val[vlen] = '\0';

  // Skip trailing semicolon (if present)
  while (*s == ' ' || *s == '\t') s++;
  if (*s == ';') s++;

  *p = s;
  return (klen > 0) ? 1 : 0;
}


SEXP C_parse_gtf_lines(
    SEXP lines_,          // STRSXP — GTF lines
    SEXP chrom_,          // STRSXP — required chromosome (single string)
    SEXP region_start_,   // INTSXP — region start
    SEXP region_end_,     // INTSXP — region end
    SEXP genes_,          // STRSXP or R_NilValue — gene name filter
    SEXP gtf_tag_         // STRSXP — GTF attribute tag to match against
) {
  int n_lines     = LENGTH(lines_);
  int r_start     = INTEGER(region_start_)[0];
  int r_end       = INTEGER(region_end_)[0];
  int has_filter  = (genes_ != R_NilValue);
  int has_chrom   = (chrom_ != R_NilValue);
  const char *req_chrom = has_chrom ? CHAR(STRING_ELT(chrom_, 0)) : NULL;
  const char *match_key = (gtf_tag_ != R_NilValue) ?
    CHAR(STRING_ELT(gtf_tag_, 0)) : "gene_name";

  // Build gene filter set if provided
  str_set gene_filter;
  if (has_filter) {
    ss_init(&gene_filter, 16);
    int nf = LENGTH(genes_);
    for (int i = 0; i < nf; i++)
      ss_insert(&gene_filter, CHAR(STRING_ELT(genes_, i)));
  }

  // Accumulators
  string_vec out_gene_id;        sv_init(&out_gene_id, 64);
  string_vec out_gene_name;      sv_init(&out_gene_name, 64);
  string_vec out_transcript_name; sv_init(&out_transcript_name, 64);
  string_vec out_transcript_id;  sv_init(&out_transcript_id, 64);
  string_vec out_gene_bt;        sv_init(&out_gene_bt, 64);
  string_vec out_feature;        sv_init(&out_feature, 64);
  int_vec out_start;             iv_init(&out_start, 64);
  int_vec out_end;               iv_init(&out_end, 64);
  string_vec out_strand;         sv_init(&out_strand, 64);
  int_vec out_line_type;         iv_init(&out_line_type, 64);

  char key[256], val[1024];

  for (int li = 0; li < n_lines; li++) {
    const char *line = CHAR(STRING_ELT(lines_, li));

    // Parse tab-separated fields: up to 9
    const char *f[9];
    int fl[9];
    int nf = split_fields(line, f, fl, 9, "\t", 0);
    if (nf < 9) continue;

    // Field 3: feature type
    const char *feat = f[2];
    int feat_len = fl[2];
    int line_type = -1;
    if (feat_len == 4 && strncmp(feat, "exon", 4) == 0)
      line_type = 0;
    else if (feat_len == 3 && strncmp(feat, "CDS", 3) == 0)
      line_type = 1;
    else if (feat_len == 10 && strncmp(feat, "transcript", 10) == 0)
      line_type = 2;
    else if (feat_len == 4 && strncmp(feat, "gene", 4) == 0)
      line_type = 3;
    if (line_type < 0) continue;

    // Field 1: chromosome filter (field 0 is chrom)
    if (has_chrom) {
      int clen = fl[0];
      if (clen != (int)strlen(req_chrom) ||
          strncmp(f[0], req_chrom, (size_t)clen) != 0)
        continue;
    }

    // Fields 4,5: start, end
    int fstart = atoi(f[3]);
    int fend   = atoi(f[4]);

    // Minimum visible overlap with region
    int vis_s = MAX(fstart, r_start);
    int vis_e = MIN(fend, r_end);
    if (vis_e - vis_s < 1) continue;

    // Field 7: strand
    char strand = f[6][0];
    if (strand != '+' && strand != '-') strand = '.';

    // Field 9: attributes — extract gene_id, gene_name, transcript_name
    const char *attrs = f[8];
    int attrs_len = fl[8];

    char gene_id[256] = "";
    char gene_name[256] = "";
    char transcript_name[256] = "";
    char transcript_id[256] = "";
    char gene_bt[256] = "";
    char match_val[256] = "";

    // Copy attrs to a null-terminated buffer for parsing
    char *attrs_buf = (char *)malloc((size_t)attrs_len + 1);
    if (!attrs_buf) continue;
    memcpy(attrs_buf, attrs, (size_t)attrs_len);
    attrs_buf[attrs_len] = '\0';

    const char *ap = attrs_buf;
    while (parse_attr_kv(&ap, key, sizeof(key), val, sizeof(val))) {
      if (strcmp(key, "gene_id") == 0) {
        strncpy(gene_id, val, sizeof(gene_id) - 1);
        gene_id[sizeof(gene_id) - 1] = '\0';
      } else if (strcmp(key, "gene_name") == 0) {
        strncpy(gene_name, val, sizeof(gene_name) - 1);
        gene_name[sizeof(gene_name) - 1] = '\0';
      } else if (strcmp(key, "transcript_name") == 0) {
        strncpy(transcript_name, val, sizeof(transcript_name) - 1);
        transcript_name[sizeof(transcript_name) - 1] = '\0';
      } else if (strcmp(key, "transcript_id") == 0) {
        strncpy(transcript_id, val, sizeof(transcript_id) - 1);
        transcript_id[sizeof(transcript_id) - 1] = '\0';
      } else if (strcmp(key, "gene_biotype") == 0) {
        strncpy(gene_bt, val, sizeof(gene_bt) - 1);
        gene_bt[sizeof(gene_bt) - 1] = '\0';
      }
      // Capture the value of the user-specified match field
      if (strcmp(key, match_key) == 0) {
        strncpy(match_val, val, sizeof(match_val) - 1);
        match_val[sizeof(match_val) - 1] = '\0';
      }
    }
    free(attrs_buf);

    if (gene_id[0] == '\0') continue;

    // Gene name defaults to gene_id
    if (gene_name[0] == '\0')
      strncpy(gene_name, gene_id, sizeof(gene_name) - 1);

    // If match field is "gene_name" and the GTF row lacks it, fall back to gene_id
    if (match_val[0] == '\0' && strcmp(match_key, "gene_name") == 0) {
      strncpy(match_val, gene_id, sizeof(match_val) - 1);
      match_val[sizeof(match_val) - 1] = '\0';
    }

    // Apply gene filter using only the user-specified match field
    if (has_filter) {
      if (!ss_contains(&gene_filter, match_val))
        continue;
    }

    sv_push(&out_gene_id, gene_id);
    sv_push(&out_gene_name, gene_name);
    sv_push(&out_transcript_name, transcript_name);
    sv_push(&out_transcript_id, transcript_id);
    sv_push(&out_gene_bt, gene_bt);
    sv_push_len(&out_feature, feat, feat_len);
    iv_push(&out_start, fstart);
    iv_push(&out_end, fend);
    {
      char s[2] = {strand, '\0'};
      sv_push(&out_strand, s);
    }
    iv_push(&out_line_type, line_type);
  }

  if (has_filter) ss_free(&gene_filter);

  int nrow = out_gene_id.len;
  if (nrow == 0) {
    sv_free(&out_gene_id); sv_free(&out_gene_name);
    sv_free(&out_transcript_name); sv_free(&out_transcript_id);
    sv_free(&out_gene_bt); sv_free(&out_feature);
    iv_free(&out_start); iv_free(&out_end);
    sv_free(&out_strand); iv_free(&out_line_type);
    return R_NilValue;
  }

  SEXP gid_col  = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP gname_col = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP tname_col = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP tid_col   = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP gbt_col   = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP feat_col  = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP start_col = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP end_col   = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP strand_col = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP type_col  = PROTECT(Rf_allocVector(INTSXP, nrow));

  for (int i = 0; i < nrow; i++) {
    SET_STRING_ELT(gid_col,   i, Rf_mkChar(out_gene_id.data[i]));
    SET_STRING_ELT(gname_col, i, Rf_mkChar(out_gene_name.data[i]));
    SET_STRING_ELT(tname_col, i, Rf_mkChar(out_transcript_name.data[i]));
    SET_STRING_ELT(tid_col,   i, Rf_mkChar(out_transcript_id.data[i]));
    SET_STRING_ELT(gbt_col,   i, Rf_mkChar(out_gene_bt.data[i]));
    SET_STRING_ELT(feat_col,  i, Rf_mkChar(out_feature.data[i]));
    INTEGER(start_col)[i]  = out_start.data[i];
    INTEGER(end_col)[i]    = out_end.data[i];
    SET_STRING_ELT(strand_col, i, Rf_mkChar(out_strand.data[i]));
    INTEGER(type_col)[i]   = out_line_type.data[i];
  }

  // NOTE: transcript_id (index 8) and gene_biotype (index 9) are appended as
  // the LAST columns so that C_merge_gtf_exons — which reads input columns by
  // positional index 0-7 — is unaffected by these additions. Indices 0-7 are
  // unchanged.
  SEXP cols[10] = {gid_col, gname_col, tname_col, feat_col,
                   start_col, end_col, strand_col, type_col, tid_col, gbt_col};
  const char *colnames[10] = {"gene_id", "gene_name", "transcript_name",
                              "feature", "start", "end", "strand", "line_type",
                              "transcript_id", "gene_biotype"};
  SEXP df = make_dataframe(cols, colnames, 10, nrow);

  sv_free(&out_gene_id); sv_free(&out_gene_name);
  sv_free(&out_transcript_name); sv_free(&out_transcript_id);
  sv_free(&out_gene_bt); sv_free(&out_feature);
  iv_free(&out_start); iv_free(&out_end);
  sv_free(&out_strand); iv_free(&out_line_type);
  UNPROTECT(10);
  return df;
}

// ---------------------------------------------------------------------------
//  C_merge_gtf_exons — merge overlapping exons per gene from parsed GTF data
//
//  Input: data.frame from C_parse_gtf_lines with columns:
//    gene_id, gene_name, start, end, strand, line_type, transcript_name
//  Output: data.frame with columns:
//    gene_id, gene_name, gene_start, gene_end, strand,
//    exon_starts, exon_ends, transcript_name
//    (exon_starts/ends are comma-separated strings)
// ---------------------------------------------------------------------------

typedef struct {
  char   *gene_id;
  char   *gene_name;
  char   *transcript_name;
  char    strand;
  int     gene_start;
  int     gene_end;
  int_vec exon_starts;
  int_vec exon_ends;
  int_vec cds_starts;
  int_vec cds_ends;
  str_set tnames;
} gene_builder;

static void gb_init(gene_builder *gb) {
  gb->gene_id = NULL;
  gb->gene_name = NULL;
  gb->transcript_name = NULL;
  gb->strand = '+';
  gb->gene_start = INT_MAX;
  gb->gene_end = 0;
  iv_init(&gb->exon_starts, 16);
  iv_init(&gb->exon_ends, 16);
  iv_init(&gb->cds_starts, 8);
  iv_init(&gb->cds_ends, 8);
  ss_init(&gb->tnames, 4);
}

static void gb_free(gene_builder *gb) {
  free(gb->gene_id);
  free(gb->gene_name);
  free(gb->transcript_name);
  iv_free(&gb->exon_starts);
  iv_free(&gb->exon_ends);
  iv_free(&gb->cds_starts);
  iv_free(&gb->cds_ends);
  ss_free(&gb->tnames);
}

// Merge overlapping intervals in-place (starts/ends must be same length,
// sorted by start). Returns number of merged intervals.
static int merge_intervals(int_vec *starts, int_vec *ends) {
  int n = starts->len;
  if (n <= 1) return n;
  int w = 0;  // write position
  for (int i = 1; i < n; i++) {
    if (starts->data[i] <= ends->data[w]) {
      if (ends->data[i] > ends->data[w])
        ends->data[w] = ends->data[i];
    } else {
      w++;
      starts->data[w] = starts->data[i];
      ends->data[w] = ends->data[i];
    }
  }
  starts->len = w + 1;
  ends->len = w + 1;
  return w + 1;
}

SEXP C_merge_gtf_exons(SEXP gtf_df_) {
  // Input columns
  SEXP gid_col   = VECTOR_ELT(gtf_df_, 0);
  SEXP gname_col = VECTOR_ELT(gtf_df_, 1);
  SEXP start_col = VECTOR_ELT(gtf_df_, 4);
  SEXP end_col   = VECTOR_ELT(gtf_df_, 5);
  SEXP strand_col = VECTOR_ELT(gtf_df_, 6);
  SEXP type_col  = VECTOR_ELT(gtf_df_, 7);
  SEXP tname_col = VECTOR_ELT(gtf_df_, 2);

  int nrow = LENGTH(gid_col);

  // First pass: count unique gene_ids using a hash map
  str_int_map gene_idx;
  sim_init(&gene_idx, 64);

  gene_builder *genes = NULL;
  int n_genes = 0;
  int genes_cap = 0;

  for (int i = 0; i < nrow; i++) {
    const char *gid = CHAR(STRING_ELT(gid_col, i));
    int line_type = INTEGER(type_col)[i];
    const char *feat_tname = CHAR(STRING_ELT(tname_col, i));

    int *idx_p = sim_get(&gene_idx, gid);
    int idx = idx_p ? *idx_p : -1;
    if (!idx_p) {
      // New gene
      idx = n_genes;
      sim_put(&gene_idx, gid, idx);
      if (n_genes >= genes_cap) {
        genes_cap = genes_cap ? genes_cap * 2 : 32;
        gene_builder *tmp = (gene_builder *)realloc(genes,
          (size_t)genes_cap * sizeof(gene_builder));
        if (!tmp) {
          for (int j = 0; j < n_genes; j++) gb_free(&genes[j]);
          free(genes);
          sim_free(&gene_idx);
          Rf_error("OOM in merge_gtf_exons");
        }
        genes = tmp;
        for (int j = n_genes; j < genes_cap; j++)
          memset(&genes[j], 0, sizeof(gene_builder));
      }
      gb_init(&genes[idx]);
      genes[idx].gene_id = strdup(gid);
      genes[idx].gene_name = strdup(CHAR(STRING_ELT(gname_col, i)));
      n_genes++;
    }

    gene_builder *gb = &genes[idx];
    int fstart = INTEGER(start_col)[i];
    int fend   = INTEGER(end_col)[i];

    // Update gene bounds for transcript/gene features
    if (line_type >= 2) {
      if (fstart < gb->gene_start) gb->gene_start = fstart;
      if (fend > gb->gene_end) gb->gene_end = fend;
    }

    // Track transcript name
    if (feat_tname[0] != '\0')
      ss_insert(&gb->tnames, feat_tname);

    // Collect exons
    if (line_type == 0) {
      iv_push(&gb->exon_starts, fstart);
      iv_push(&gb->exon_ends, fend);
    }

    // Collect CDS
    if (line_type == 1) {
      iv_push(&gb->cds_starts, fstart);
      iv_push(&gb->cds_ends, fend);
    }

    gb->strand = CHAR(STRING_ELT(strand_col, i))[0];
  }

  // Build output — pre-count total to avoid R-level growth
  string_vec out_gid, out_gname, out_strand_vec, out_tname;
  sv_init(&out_gid, n_genes);
  sv_init(&out_gname, n_genes);
  sv_init(&out_strand_vec, n_genes);
  sv_init(&out_tname, n_genes);
  int_vec out_gstart, out_gend, out_n_exons, out_n_cds;
  iv_init(&out_gstart, n_genes);
  iv_init(&out_gend, n_genes);
  iv_init(&out_n_exons, n_genes);
  iv_init(&out_n_cds, n_genes);

  // Accumulate all exon starts/ends in flat arrays
  int_vec all_ex_starts, all_ex_ends;
  iv_init(&all_ex_starts, nrow);
  iv_init(&all_ex_ends, nrow);

  // Accumulate all CDS starts/ends in flat arrays
  int_vec all_cds_starts, all_cds_ends;
  iv_init(&all_cds_starts, nrow);
  iv_init(&all_cds_ends, nrow);

  for (int gi = 0; gi < n_genes; gi++) {
    gene_builder *gb = &genes[gi];
    if (gb->exon_starts.len == 0) continue;

    // Sort exons by start
    if (gb->exon_starts.len > 1) {
      // Simple insertion sort (exons per gene typically small)
      for (int i = 1; i < gb->exon_starts.len; i++) {
        int ks = gb->exon_starts.data[i];
        int ke = gb->exon_ends.data[i];
        int j = i - 1;
        while (j >= 0 && gb->exon_starts.data[j] > ks) {
          gb->exon_starts.data[j + 1] = gb->exon_starts.data[j];
          gb->exon_ends.data[j + 1] = gb->exon_ends.data[j];
          j--;
        }
        gb->exon_starts.data[j + 1] = ks;
        gb->exon_ends.data[j + 1] = ke;
      }
    }

    // Merge overlapping exons
    int n_merged = merge_intervals(&gb->exon_starts, &gb->exon_ends);
    if (n_merged == 0) {
      gb_free(gb);
      continue;
    }

    // Sort and merge CDS intervals
    int n_cds_merged = 0;
    if (gb->cds_starts.len > 0) {
      if (gb->cds_starts.len > 1) {
        for (int i = 1; i < gb->cds_starts.len; i++) {
          int ks = gb->cds_starts.data[i];
          int ke = gb->cds_ends.data[i];
          int j = i - 1;
          while (j >= 0 && gb->cds_starts.data[j] > ks) {
            gb->cds_starts.data[j + 1] = gb->cds_starts.data[j];
            gb->cds_ends.data[j + 1] = gb->cds_ends.data[j];
            j--;
          }
          gb->cds_starts.data[j + 1] = ks;
          gb->cds_ends.data[j + 1] = ke;
        }
      }
      n_cds_merged = merge_intervals(&gb->cds_starts, &gb->cds_ends);
    }

    sv_push(&out_gid, gb->gene_id);
    sv_push(&out_gname, gb->gene_name);
    {
      char s[2] = {gb->strand, '\0'};
      sv_push(&out_strand_vec, s);
    }
    iv_push(&out_gstart, gb->gene_start);
    iv_push(&out_gend, gb->gene_end);
    iv_push(&out_n_exons, n_merged);
    iv_push(&out_n_cds, n_cds_merged);

    // Build first transcript name
    char tname_buf[256] = "";
    if (gb->tnames.len > 0) {
      for (int ti = 0; ti < gb->tnames.len; ti++) {
        if (gb->tnames.keys[ti]) {
          strncpy(tname_buf, gb->tnames.keys[ti], sizeof(tname_buf) - 1);
          break;
        }
      }
    }
    if (tname_buf[0] == '\0')
      strncpy(tname_buf, gb->gene_name, sizeof(tname_buf) - 1);
    sv_push(&out_tname, tname_buf);

    // Copy exons to flat arrays
    for (int ei = 0; ei < n_merged; ei++) {
      iv_push(&all_ex_starts, gb->exon_starts.data[ei]);
      iv_push(&all_ex_ends, gb->exon_ends.data[ei]);
    }

    // Copy CDS to flat arrays
    for (int ci = 0; ci < n_cds_merged; ci++) {
      iv_push(&all_cds_starts, gb->cds_starts.data[ci]);
      iv_push(&all_cds_ends, gb->cds_ends.data[ci]);
    }

    gb_free(gb);
  }
  sim_free(&gene_idx);
  free(genes);

  int n_out = out_gid.len;
  if (n_out == 0) {
    sv_free(&out_gid); sv_free(&out_gname);
    sv_free(&out_strand_vec); sv_free(&out_tname);
    iv_free(&out_gstart); iv_free(&out_gend);
    iv_free(&out_n_exons); iv_free(&out_n_cds);
    iv_free(&all_ex_starts); iv_free(&all_ex_ends);
    iv_free(&all_cds_starts); iv_free(&all_cds_ends);
    return R_NilValue;
  }

  // Build offset vectors for list columns
  SEXP exon_offset_col = PROTECT(Rf_allocVector(INTSXP, n_out));
  SEXP cds_offset_col  = PROTECT(Rf_allocVector(INTSXP, n_out));
  int eoff = 0, coff = 0;
  for (int i = 0; i < n_out; i++) {
    INTEGER(exon_offset_col)[i] = eoff;
    eoff += out_n_exons.data[i];
    INTEGER(cds_offset_col)[i] = coff;
    coff += out_n_cds.data[i];
  }

  // Build output columns
  SEXP ogid    = PROTECT(Rf_allocVector(STRSXP, n_out));
  SEXP ogname  = PROTECT(Rf_allocVector(STRSXP, n_out));
  SEXP ogstart = PROTECT(Rf_allocVector(INTSXP, n_out));
  SEXP ogend   = PROTECT(Rf_allocVector(INTSXP, n_out));
  SEXP ostrand = PROTECT(Rf_allocVector(STRSXP, n_out));
  SEXP otname  = PROTECT(Rf_allocVector(STRSXP, n_out));
  SEXP on_exons = PROTECT(Rf_allocVector(INTSXP, n_out));
  SEXP on_cds   = PROTECT(Rf_allocVector(INTSXP, n_out));
  SEXP estarts  = PROTECT(Rf_allocVector(INTSXP, all_ex_starts.len));
  SEXP eends    = PROTECT(Rf_allocVector(INTSXP, all_ex_ends.len));
  SEXP cstarts  = PROTECT(Rf_allocVector(INTSXP, all_cds_starts.len));
  SEXP cends    = PROTECT(Rf_allocVector(INTSXP, all_cds_ends.len));

  for (int i = 0; i < n_out; i++) {
    SET_STRING_ELT(ogid,    i, Rf_mkChar(out_gid.data[i]));
    SET_STRING_ELT(ogname,  i, Rf_mkChar(out_gname.data[i]));
    INTEGER(ogstart)[i] = out_gstart.data[i];
    INTEGER(ogend)[i]   = out_gend.data[i];
    SET_STRING_ELT(ostrand, i, Rf_mkChar(out_strand_vec.data[i]));
    SET_STRING_ELT(otname,  i, Rf_mkChar(out_tname.data[i]));
    INTEGER(on_exons)[i] = out_n_exons.data[i];
    INTEGER(on_cds)[i]   = out_n_cds.data[i];
  }
  for (int i = 0; i < all_ex_starts.len; i++) {
    INTEGER(estarts)[i] = all_ex_starts.data[i];
    INTEGER(eends)[i]   = all_ex_ends.data[i];
  }
  for (int i = 0; i < all_cds_starts.len; i++) {
    INTEGER(cstarts)[i] = all_cds_starts.data[i];
    INTEGER(cends)[i]   = all_cds_ends.data[i];
  }

  SEXP cols[14] = {ogid, ogname, ogstart, ogend, ostrand, otname,
                    on_exons, exon_offset_col, estarts, eends,
                    on_cds, cds_offset_col, cstarts, cends};
  const char *colnames[14] = {"gene_id", "gene_name", "gene_start", "gene_end",
                               "strand", "transcript_name",
                               "n_exons", "exon_offset", "exon_starts", "exon_ends",
                               "n_cds", "cds_offset", "cds_starts", "cds_ends"};
  SEXP df = make_dataframe(cols, colnames, 14, n_out);

  sv_free(&out_gid); sv_free(&out_gname);
  sv_free(&out_strand_vec); sv_free(&out_tname);
  iv_free(&out_gstart); iv_free(&out_gend);
  iv_free(&out_n_exons); iv_free(&out_n_cds);
  iv_free(&all_ex_starts); iv_free(&all_ex_ends);
  iv_free(&all_cds_starts); iv_free(&all_cds_ends);
  UNPROTECT(14);
  return df;
}

// ---------------------------------------------------------------------------
//  C_group_gtf_transcripts — group exon/CDS by transcript (preserve isoforms)
//
//  Unlike C_merge_gtf_exons (which unions every transcript's exons into one
//  merged model per gene), this keeps each transcript's exon/CDS structure
//  separate so the renderer can stack isoforms (the genome browser "RefSeq All" style).
//
//  Input: data.frame from C_parse_gtf_lines (9 cols). Grouping key per row:
//    transcript_id (idx 8) -> transcript_name (idx 2) -> gene_id (idx 0).
//  Only exon (line_type 0) and CDS (line_type 1) rows are grouped; transcript/
//  gene feature rows are ignored (tx bounds come from exon min/max).
//
//  Output: data.frame with one row per transcript:
//    gene_id, gene_name, transcript_id, transcript_name, strand,
//    tx_start, tx_end, n_exons, exon_offset, exon_starts, exon_ends,
//    n_cds, cds_offset, cds_starts, cds_ends
//    (exon/cds columns use the same flat-array + offset layout as
//     C_merge_gtf_exons, so the R consumer reuses identical offset arithmetic)
// ---------------------------------------------------------------------------

typedef struct {
  char   *gene_id;
  char   *gene_name;
  char   *transcript_id;   // the key actually used for grouping
  char   *transcript_name;
  char    strand;
  int     tx_start;
  int     tx_end;
  int_vec exon_starts;
  int_vec exon_ends;
  int_vec cds_starts;
  int_vec cds_ends;
} tx_builder;

static void tb_init(tx_builder *tb) {
  tb->gene_id = NULL;
  tb->gene_name = NULL;
  tb->transcript_id = NULL;
  tb->transcript_name = NULL;
  tb->strand = '+';
  tb->tx_start = INT_MAX;
  tb->tx_end = 0;
  iv_init(&tb->exon_starts, 16);
  iv_init(&tb->exon_ends, 16);
  iv_init(&tb->cds_starts, 8);
  iv_init(&tb->cds_ends, 8);
}

static void tb_free(tx_builder *tb) {
  free(tb->gene_id);
  free(tb->gene_name);
  free(tb->transcript_id);
  free(tb->transcript_name);
  iv_free(&tb->exon_starts);
  iv_free(&tb->exon_ends);
  iv_free(&tb->cds_starts);
  iv_free(&tb->cds_ends);
}

SEXP C_group_gtf_transcripts(SEXP gtf_df_) {
  // Input columns (positional). NOTE indices 0-7 match C_merge_gtf_exons;
  // transcript_id is the appended index-8 column.
  SEXP gid_col   = VECTOR_ELT(gtf_df_, 0);   // gene_id
  SEXP gname_col = VECTOR_ELT(gtf_df_, 1);   // gene_name
  SEXP tname_col = VECTOR_ELT(gtf_df_, 2);   // transcript_name
  SEXP tid_col   = VECTOR_ELT(gtf_df_, 8);   // transcript_id (appended)
  SEXP type_col  = VECTOR_ELT(gtf_df_, 7);   // line_type
  SEXP start_col = VECTOR_ELT(gtf_df_, 4);   // start
  SEXP end_col   = VECTOR_ELT(gtf_df_, 5);   // end
  SEXP strand_col = VECTOR_ELT(gtf_df_, 6);  // strand

  int nrow = LENGTH(gid_col);

  // key string -> builder index
  str_int_map tx_idx;
  sim_init(&tx_idx, 64);

  tx_builder *txs = NULL;
  int n_tx = 0, txs_cap = 0;

  char keybuf[512];

  for (int i = 0; i < nrow; i++) {
    int line_type = INTEGER(type_col)[i];
    if (line_type != 0 && line_type != 1) continue;  // exons + CDS only

    // Build grouping key: transcript_id -> transcript_name -> gene_id
    const char *tid = CHAR(STRING_ELT(tid_col, i));
    const char *tn  = CHAR(STRING_ELT(tname_col, i));
    const char *gid = CHAR(STRING_ELT(gid_col, i));
    if (tid[0] != '\0') {
      strncpy(keybuf, tid, sizeof(keybuf) - 1); keybuf[sizeof(keybuf) - 1] = '\0';
    } else if (tn[0] != '\0') {
      strncpy(keybuf, tn, sizeof(keybuf) - 1); keybuf[sizeof(keybuf) - 1] = '\0';
    } else {
      strncpy(keybuf, gid, sizeof(keybuf) - 1); keybuf[sizeof(keybuf) - 1] = '\0';
    }

    int *idx_p = sim_get(&tx_idx, keybuf);
    int idx = idx_p ? *idx_p : -1;
    if (!idx_p) {
      idx = n_tx;
      sim_put(&tx_idx, keybuf, idx);
      if (n_tx >= txs_cap) {
        txs_cap = txs_cap ? txs_cap * 2 : 32;
        tx_builder *tmp = (tx_builder *)realloc(txs,
          (size_t)txs_cap * sizeof(tx_builder));
        if (!tmp) {
          for (int j = 0; j < n_tx; j++) tb_free(&txs[j]);
          free(txs);
          sim_free(&tx_idx);
          Rf_error("OOM in group_gtf_transcripts");
        }
        txs = tmp;
        for (int j = n_tx; j < txs_cap; j++) memset(&txs[j], 0, sizeof(tx_builder));
      }
      tb_init(&txs[idx]);
      txs[idx].gene_id   = strdup(gid);
      txs[idx].gene_name = strdup(CHAR(STRING_ELT(gname_col, i)));
      txs[idx].transcript_id = strdup(keybuf);  // the key used
      txs[idx].transcript_name = strdup(tn[0] ? tn : gid);
      n_tx++;
    }

    tx_builder *tb = &txs[idx];
    int fstart = INTEGER(start_col)[i];
    int fend   = INTEGER(end_col)[i];

    if (line_type == 0) {           // exon
      iv_push(&tb->exon_starts, fstart);
      iv_push(&tb->exon_ends, fend);
    } else {                        // CDS
      iv_push(&tb->cds_starts, fstart);
      iv_push(&tb->cds_ends, fend);
    }
    tb->strand = CHAR(STRING_ELT(strand_col, i))[0];
  }

  // Output accumulators
  string_vec out_gid, out_gname, out_tid, out_tname, out_strand_vec;
  sv_init(&out_gid, n_tx);   sv_init(&out_gname, n_tx);
  sv_init(&out_tid, n_tx);   sv_init(&out_tname, n_tx);
  sv_init(&out_strand_vec, n_tx);
  int_vec out_txs, out_txe, out_n_exons, out_n_cds;
  iv_init(&out_txs, n_tx);   iv_init(&out_txe, n_tx);
  iv_init(&out_n_exons, n_tx); iv_init(&out_n_cds, n_tx);
  int_vec all_ex_s, all_ex_e, all_cds_s, all_cds_e;
  iv_init(&all_ex_s, nrow); iv_init(&all_ex_e, nrow);
  iv_init(&all_cds_s, nrow); iv_init(&all_cds_e, nrow);

  for (int ti = 0; ti < n_tx; ti++) {
    tx_builder *tb = &txs[ti];
    if (tb->exon_starts.len == 0) { tb_free(tb); continue; }

    // Sort exons by start (insertion sort; per-transcript counts are small)
    if (tb->exon_starts.len > 1) {
      for (int i = 1; i < tb->exon_starts.len; i++) {
        int ks = tb->exon_starts.data[i], ke = tb->exon_ends.data[i];
        int j = i - 1;
        while (j >= 0 && tb->exon_starts.data[j] > ks) {
          tb->exon_starts.data[j + 1] = tb->exon_starts.data[j];
          tb->exon_ends.data[j + 1]   = tb->exon_ends.data[j];
          j--;
        }
        tb->exon_starts.data[j + 1] = ks;
        tb->exon_ends.data[j + 1]   = ke;
      }
    }
    // Merge overlapping exons within this transcript (rare; usually a no-op)
    int n_ex = merge_intervals(&tb->exon_starts, &tb->exon_ends);
    if (n_ex == 0) { tb_free(tb); continue; }

    // Sort + merge CDS within this transcript
    int n_cds = 0;
    if (tb->cds_starts.len > 0) {
      if (tb->cds_starts.len > 1) {
        for (int i = 1; i < tb->cds_starts.len; i++) {
          int ks = tb->cds_starts.data[i], ke = tb->cds_ends.data[i];
          int j = i - 1;
          while (j >= 0 && tb->cds_starts.data[j] > ks) {
            tb->cds_starts.data[j + 1] = tb->cds_starts.data[j];
            tb->cds_ends.data[j + 1]   = tb->cds_ends.data[j];
            j--;
          }
          tb->cds_starts.data[j + 1] = ks;
          tb->cds_ends.data[j + 1]   = ke;
        }
      }
      n_cds = merge_intervals(&tb->cds_starts, &tb->cds_ends);
    }

    // tx bounds from exon extent
    int txs_v = tb->exon_starts.data[0];
    int txe_v = tb->exon_ends.data[n_ex - 1];

    sv_push(&out_gid,   tb->gene_id);
    sv_push(&out_gname, tb->gene_name);
    sv_push(&out_tid,   tb->transcript_id);
    sv_push(&out_tname, tb->transcript_name);
    { char s[2] = {tb->strand, '\0'}; sv_push(&out_strand_vec, s); }
    iv_push(&out_txs, txs_v);
    iv_push(&out_txe, txe_v);
    iv_push(&out_n_exons, n_ex);
    iv_push(&out_n_cds, n_cds);
    for (int e = 0; e < n_ex; e++) {
      iv_push(&all_ex_s, tb->exon_starts.data[e]);
      iv_push(&all_ex_e, tb->exon_ends.data[e]);
    }
    for (int c = 0; c < n_cds; c++) {
      iv_push(&all_cds_s, tb->cds_starts.data[c]);
      iv_push(&all_cds_e, tb->cds_ends.data[c]);
    }

    tb_free(tb);
  }
  sim_free(&tx_idx);
  free(txs);

  int n_out = out_gid.len;
  if (n_out == 0) {
    sv_free(&out_gid); sv_free(&out_gname); sv_free(&out_tid);
    sv_free(&out_tname); sv_free(&out_strand_vec);
    iv_free(&out_txs); iv_free(&out_txe);
    iv_free(&out_n_exons); iv_free(&out_n_cds);
    iv_free(&all_ex_s); iv_free(&all_ex_e);
    iv_free(&all_cds_s); iv_free(&all_cds_e);
    return R_NilValue;
  }

  // Offset vectors
  SEXP exon_offset_col = PROTECT(Rf_allocVector(INTSXP, n_out));
  SEXP cds_offset_col  = PROTECT(Rf_allocVector(INTSXP, n_out));
  int eoff = 0, coff = 0;
  for (int i = 0; i < n_out; i++) {
    INTEGER(exon_offset_col)[i] = eoff; eoff += out_n_exons.data[i];
    INTEGER(cds_offset_col)[i]  = coff; coff += out_n_cds.data[i];
  }

  SEXP ogid   = PROTECT(Rf_allocVector(STRSXP, n_out));
  SEXP ogname = PROTECT(Rf_allocVector(STRSXP, n_out));
  SEXP otid   = PROTECT(Rf_allocVector(STRSXP, n_out));
  SEXP otname = PROTECT(Rf_allocVector(STRSXP, n_out));
  SEXP ostrand = PROTECT(Rf_allocVector(STRSXP, n_out));
  SEXP otxs   = PROTECT(Rf_allocVector(INTSXP, n_out));
  SEXP otxe   = PROTECT(Rf_allocVector(INTSXP, n_out));
  SEXP on_ex  = PROTECT(Rf_allocVector(INTSXP, n_out));
  SEXP on_cds = PROTECT(Rf_allocVector(INTSXP, n_out));
  SEXP estarts = PROTECT(Rf_allocVector(INTSXP, all_ex_s.len));
  SEXP eends   = PROTECT(Rf_allocVector(INTSXP, all_ex_e.len));
  SEXP cstarts = PROTECT(Rf_allocVector(INTSXP, all_cds_s.len));
  SEXP cends   = PROTECT(Rf_allocVector(INTSXP, all_cds_e.len));

  for (int i = 0; i < n_out; i++) {
    SET_STRING_ELT(ogid,   i, Rf_mkChar(out_gid.data[i]));
    SET_STRING_ELT(ogname, i, Rf_mkChar(out_gname.data[i]));
    SET_STRING_ELT(otid,   i, Rf_mkChar(out_tid.data[i]));
    SET_STRING_ELT(otname, i, Rf_mkChar(out_tname.data[i]));
    SET_STRING_ELT(ostrand, i, Rf_mkChar(out_strand_vec.data[i]));
    INTEGER(otxs)[i]  = out_txs.data[i];
    INTEGER(otxe)[i]  = out_txe.data[i];
    INTEGER(on_ex)[i]  = out_n_exons.data[i];
    INTEGER(on_cds)[i] = out_n_cds.data[i];
  }
  for (int i = 0; i < all_ex_s.len; i++) {
    INTEGER(estarts)[i] = all_ex_s.data[i];
    INTEGER(eends)[i]   = all_ex_e.data[i];
  }
  for (int i = 0; i < all_cds_s.len; i++) {
    INTEGER(cstarts)[i] = all_cds_s.data[i];
    INTEGER(cends)[i]   = all_cds_e.data[i];
  }

  SEXP cols[15] = {ogid, ogname, otid, otname, ostrand, otxs, otxe,
                    on_ex, exon_offset_col, estarts, eends,
                    on_cds, cds_offset_col, cstarts, cends};
  const char *colnames[15] = {"gene_id", "gene_name", "transcript_id",
                               "transcript_name", "strand", "tx_start", "tx_end",
                               "n_exons", "exon_offset", "exon_starts", "exon_ends",
                               "n_cds", "cds_offset", "cds_starts", "cds_ends"};
  SEXP df = make_dataframe(cols, colnames, 15, n_out);

  sv_free(&out_gid); sv_free(&out_gname); sv_free(&out_tid);
  sv_free(&out_tname); sv_free(&out_strand_vec);
  iv_free(&out_txs); iv_free(&out_txe);
  iv_free(&out_n_exons); iv_free(&out_n_cds);
  iv_free(&all_ex_s); iv_free(&all_ex_e);
  iv_free(&all_cds_s); iv_free(&all_cds_e);
  UNPROTECT(15);
  return df;
}


// ---------------------------------------------------------------------------
//  C_sort_gtf_lines — sort GTF data lines by (chrom, start), headers first.
//  Replaces an R strsplit-per-line sort that allocated ~27M strings on a
//  whole-genome GTF.
// ---------------------------------------------------------------------------

typedef struct { int idx; const char *line; } gtf_sort_ref;

static int gtf_cmp_chrom_prefix(const char *a, const char *b) {
  while (*a && *a != '\t' && *b && *b != '\t') {
    if (*a != *b) return (unsigned char)*a - (unsigned char)*b;
    a++; b++;
  }
  int a_end = (*a == '\0' || *a == '\t');
  int b_end = (*b == '\0' || *b == '\t');
  if (a_end && b_end) return 0;
  return a_end ? -1 : 1;
}

static int gtf_line_start(const char *s) {
  int tabs = 0;
  while (*s && tabs < 3) { if (*s == '\t') tabs++; s++; }
  char *end;
  long v = strtol(s, &end, 10);
  if (end == s || v > INT_MAX) return INT_MAX;  // non-numeric start sorts last
  return (int)v;
}

static int gtf_cmp_sort(const void *pa, const void *pb) {
  const gtf_sort_ref *a = (const gtf_sort_ref *)pa;
  const gtf_sort_ref *b = (const gtf_sort_ref *)pb;
  int c = gtf_cmp_chrom_prefix(a->line, b->line);
  if (c != 0) return c;
  int sa = gtf_line_start(a->line), sb = gtf_line_start(b->line);
  return (sa > sb) - (sa < sb);
}

SEXP C_sort_gtf_lines(SEXP lines_) {
  int n = LENGTH(lines_);

  // Partition: header lines (leading '#') keep their leading positions
  int n_hdr = 0;
  while (n_hdr < n && CHAR(STRING_ELT(lines_, n_hdr))[0] == '#') n_hdr++;

  gtf_sort_ref *refs =
    (gtf_sort_ref *)malloc((size_t)(n - n_hdr) * sizeof(gtf_sort_ref));
  if (!refs && n > n_hdr) Rf_error("OOM in C_sort_gtf_lines");
  for (int i = n_hdr; i < n; i++) {
    refs[i - n_hdr].idx = i;
    refs[i - n_hdr].line = CHAR(STRING_ELT(lines_, i));
  }
  qsort(refs, (size_t)(n - n_hdr), sizeof(gtf_sort_ref), gtf_cmp_sort);

  SEXP out = PROTECT(Rf_allocVector(STRSXP, n));
  for (int i = 0; i < n_hdr; i++)
    SET_STRING_ELT(out, i, STRING_ELT(lines_, i));
  for (int i = 0; i < n - n_hdr; i++)
    SET_STRING_ELT(out, n_hdr + i, STRING_ELT(lines_, refs[i].idx));
  free(refs);
  UNPROTECT(1);
  return out;
}
