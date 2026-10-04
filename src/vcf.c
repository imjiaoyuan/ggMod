#include "cigar_shared.h"

// ---------------------------------------------------------------------------
//  C_parse_vcf_lines — parse VCF tab-separated lines into variant data.frame
//
//  Emits pos/vid/ref/alt plus SV-aware metadata: type (SNV/INDEL or the
//  uppercase SVTYPE / symbolic-ALT token), svlen, end (POS..END span), and
//  gt/ps from FORMAT/sample. SV records (SVTYPE present, symbolic or
//  non-ACGTN alleles) are kept when their [POS, END] span intersects the
//  query window; SNVs/indels stay point filters at POS (previous behaviour).
// ---------------------------------------------------------------------------

// Case-insensitive ACGTN check for a whole field
static int is_acgt_field(const char *s, int len) {
  if (len <= 0) return 0;
  for (int k = 0; k < len; k++) {
    char c = (char)toupper((unsigned char)s[k]);
    if (c != 'A' && c != 'C' && c != 'G' && c != 'T' && c != 'N') return 0;
  }
  return 1;
}

// Locate "KEY=value" inside a ';'-separated INFO field. Returns 1 and writes
// the value start/length when found (a bare flag gives length 0).
static int info_lookup(const char *info, int info_len, const char *key,
                       const char **val, int *val_len) {
  int klen = (int)strlen(key);
  int i = 0;
  while (i < info_len) {
    int ke = i;  // end of this key
    while (ke < info_len && info[ke] != '=' && info[ke] != ';') ke++;
    if (ke - i == klen && strncmp(info + i, key, (size_t)klen) == 0) {
      if (ke < info_len && info[ke] == '=') {
        int vs = ke + 1, ve = vs;
        while (ve < info_len && info[ve] != ';') ve++;
        *val = info + vs; *val_len = ve - vs;
      } else {
        *val = info + ke; *val_len = 0;  // flag without value
      }
      return 1;
    }
    i = ke;
    if (i < info_len && info[i] == '=') {
      i++;
      while (i < info_len && info[i] != ';') i++;
    }
    if (i < info_len && info[i] == ';') i++;
  }
  return 0;
}

// 1-based index of `key` in a ':'-separated FORMAT string, or 0 when absent
static int format_index(const char *fmt, int fmt_len, const char *key) {
  int klen = (int)strlen(key);
  int i = 0, idx = 1;
  while (i < fmt_len) {
    int fe = i;
    while (fe < fmt_len && fmt[fe] != ':') fe++;
    if (fe - i == klen && strncmp(fmt + i, key, (size_t)klen) == 0) return idx;
    idx++;
    i = fe + 1;
  }
  return 0;
}

// Length of the idx-th (1-based) ':'-separated subfield of the sample column;
// 0 when absent. Writes the subfield start to *val.
static int sample_subfield(const char *samp, int samp_len, int idx,
                           const char **val) {
  *val = NULL;
  if (!samp || samp_len <= 0 || idx < 1) return 0;
  int i = 0, cur = 1;
  while (i < samp_len) {
    int fe = i;
    while (fe < samp_len && samp[fe] != ':') fe++;
    if (cur == idx) { *val = samp + i; return fe - i; }
    cur++;
    i = fe + 1;
  }
  return 0;
}

SEXP C_parse_vcf_lines(
    SEXP lines_,     // STRSXP — VCF lines
    SEXP chrom_,     // STRSXP or R_NilValue
    SEXP start_,     // INTSXP (scalar)
    SEXP end_        // INTSXP (scalar)
) {
  int n_lines = LENGTH(lines_);
  int has_chrom_filter = (chrom_ != R_NilValue);
  const char *filter_chrom = has_chrom_filter ? CHAR(STRING_ELT(chrom_, 0)) : NULL;
  int region_start = INTEGER(start_)[0];
  int region_end   = INTEGER(end_)[0];

  int_vec  out_pos;   iv_init(&out_pos, 64);
  string_vec out_vid; sv_init(&out_vid, 64);
  string_vec out_ref; sv_init(&out_ref, 64);
  string_vec out_alt; sv_init(&out_alt, 64);
  string_vec out_type; sv_init(&out_type, 64);
  int_vec  out_svlen; iv_init(&out_svlen, 64);
  int_vec  out_end;   iv_init(&out_end, 64);
  string_vec out_gt;  sv_init(&out_gt, 64);
  string_vec out_ps;  sv_init(&out_ps, 64);

  for (int li = 0; li < n_lines; li++) {
    const char *line = CHAR(STRING_ELT(lines_, li));

    // Fields: chrom pos id ref alt qual filter info format sample.
    // split_fields keeps the 10th (tail) field whole; extra samples beyond
    // the first are ignored (sites are shared per file).
    const char *f[10];
    int fl[10];
    int nf = split_fields(line, f, fl, 10, "\t", 0);
    if (nf < 5) continue;

    // Field 1: chrom
    if (has_chrom_filter) {
      int clen = fl[0];
      if (clen != (int)strlen(filter_chrom) ||
          strncmp(f[0], filter_chrom, (size_t)clen) != 0)
        continue;
    }

    // Field 5: alt — skip multi-allelic (contains comma)
    {
      int has_comma = 0;
      for (int k = 0; k < fl[4]; k++) {
        if (f[4][k] == ',') { has_comma = 1; break; }
      }
      if (has_comma) continue;
    }

    int vpos = atoi(f[1]);
    const char *ref_f = f[3]; int ref_len = fl[3];
    const char *alt_f = f[4]; int alt_len = fl[4];

    // INFO (field 8) carries SV metadata
    const char *info = (nf >= 8) ? f[7] : "";
    int info_len = (nf >= 8) ? fl[7] : 0;
    if (info_len == 1 && info[0] == '.') { info = ""; info_len = 0; }

    const char *svtype = NULL; int svtype_len = 0;
    int has_svtype = info_lookup(info, info_len, "SVTYPE", &svtype, &svtype_len);

    // Uppercased SVTYPE (bounded copy for exact-token comparisons)
    char svtype_up[24]; int svtype_up_len = 0;
    if (has_svtype && svtype_len > 0) {
      svtype_up_len = svtype_len < 23 ? svtype_len : 23;
      for (int k = 0; k < svtype_up_len; k++)
        svtype_up[k] = (char)toupper((unsigned char)svtype[k]);
    }

    // Symbolic ALT: <DEL>/<CNV0>…, '*' (spanning deletion) or a breakend
    // mate (contains '[' or ']').
    int alt_symbolic = (alt_len >= 2 && alt_f[0] == '<' &&
                        alt_f[alt_len - 1] == '>') ||
                       (alt_len == 1 && alt_f[0] == '*') ||
                       (alt_len > 0 &&
                        (memchr(alt_f, '[', (size_t)alt_len) != NULL ||
                         memchr(alt_f, ']', (size_t)alt_len) != NULL));
    int is_sv = has_svtype || alt_symbolic || !is_acgt_field(ref_f, ref_len) ||
                !is_acgt_field(alt_f, alt_len);

    const char *v; int vl;
    int end_field = 0, svlen_field = 0;
    if (is_sv) {
      if (info_lookup(info, info_len, "END", &v, &vl) && vl > 0)
        end_field = atoi(v);
      if (info_lookup(info, info_len, "SVLEN", &v, &vl) && vl > 0)
        svlen_field = atoi(v);
      if (end_field <= 0 && svlen_field != 0) {
        int l = svlen_field < 0 ? -svlen_field : svlen_field;
        end_field = vpos + l - 1;  // DEL/DUP/INV span approximation
      }
    }

    // Window check: SVs keep overlap semantics ([POS, END] crossing the
    // query), everything else stays a point filter at POS as before.
    if (is_sv) {
      int vend = end_field > vpos ? end_field : vpos;
      if (vend < region_start || vpos > region_end) continue;
    } else {
      if (vpos < region_start || vpos > region_end) continue;
    }

    // Type: SNV/INDEL for plain alleles, the SV token otherwise
    char type_out[24];
    if (!is_sv) {
      if (ref_len == 1 && alt_len == 1)
        strcpy(type_out, "SNV");
      else
        strcpy(type_out, "INDEL");
    } else if (svtype_up_len > 0) {
      memcpy(type_out, svtype_up, (size_t)svtype_up_len);
      type_out[svtype_up_len] = '\0';
    } else if (alt_symbolic && alt_len >= 3) {
      // <DEL> → DEL
      int cp = alt_len - 2 < 23 ? alt_len - 2 : 23;
      memcpy(type_out, alt_f + 1, (size_t)cp);
      type_out[cp] = '\0';
      for (int k = 0; k < cp; k++)
        type_out[k] = (char)toupper((unsigned char)type_out[k]);
    } else {
      strcpy(type_out, "SV");
    }

    // GT/PS from FORMAT/sample (fields 9/10); INFO PS as fallback. Only the
    // first sample column is read.
    const char *gt = NULL; int gt_len = 0;
    const char *ps = NULL; int ps_len = 0;
    if (is_sv && info_lookup(info, info_len, "PS", &v, &vl) && vl > 0) {
      ps = v; ps_len = vl;
    }
    if (nf >= 10) {
      int gi = format_index(f[8], fl[8], "GT");
      if (gi > 0) {
        int l = sample_subfield(f[9], fl[9], gi, &v);
        if (l > 0) { gt = v; gt_len = l; }
      }
      int pi = format_index(f[8], fl[8], "PS");
      if (pi > 0) {
        int l = sample_subfield(f[9], fl[9], pi, &v);
        if (l > 0) { ps = v; ps_len = l; }
      }
    }

    // Field 7: FILTER — only PASS or "." pass through
    // NB: empty FILTER (fl[6]==0) matches VCF spec "PASS", intentionally allowed
    if (nf >= 7) {
      const char *filt = f[6];
      int flen = fl[6];
      if (flen > 0) {
        int is_pass = (flen == 4 && strncmp(filt, "PASS", 4) == 0);
        int is_dot  = (flen == 1 && filt[0] == '.');
        if (!is_pass && !is_dot) continue;
      }
    }

    iv_push(&out_pos, vpos);
    sv_push_len(&out_vid, f[2], fl[2]);
    sv_push_len(&out_ref, ref_f, ref_len);
    sv_push_len(&out_alt, alt_f, alt_len);
    sv_push(&out_type, type_out);
    iv_push(&out_svlen, svlen_field);
    iv_push(&out_end, end_field);
    sv_push_len(&out_gt, gt ? gt : ".", gt_len > 0 ? gt_len : 1);
    sv_push_len(&out_ps, ps ? ps : ".", ps_len > 0 ? ps_len : 1);
  }

  int nrow = out_pos.len;
  if (nrow == 0) {
    iv_free(&out_pos); sv_free(&out_vid); sv_free(&out_ref); sv_free(&out_alt);
    sv_free(&out_type); iv_free(&out_svlen); iv_free(&out_end);
    sv_free(&out_gt); sv_free(&out_ps);
    return R_NilValue;
  }

  SEXP pos_col   = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP vid_col   = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP ref_col   = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP alt_col   = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP type_col  = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP svlen_col = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP end_col   = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP gt_col    = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP ps_col    = PROTECT(Rf_allocVector(STRSXP, nrow));

  for (int i = 0; i < nrow; i++) {
    INTEGER(pos_col)[i] = out_pos.data[i];
    SET_STRING_ELT(vid_col, i, Rf_mkChar(out_vid.data[i]));
    SET_STRING_ELT(ref_col, i, Rf_mkChar(out_ref.data[i]));
    SET_STRING_ELT(alt_col, i, Rf_mkChar(out_alt.data[i]));
    SET_STRING_ELT(type_col, i, Rf_mkChar(out_type.data[i]));
    INTEGER(svlen_col)[i] = out_svlen.data[i];
    INTEGER(end_col)[i] = out_end.data[i];
    SET_STRING_ELT(gt_col, i, Rf_mkChar(out_gt.data[i]));
    SET_STRING_ELT(ps_col, i, Rf_mkChar(out_ps.data[i]));
  }

  SEXP cols[9] = {pos_col, vid_col, ref_col, alt_col, type_col,
                  svlen_col, end_col, gt_col, ps_col};
  const char *colnames[9] = {"pos", "vid", "ref", "alt", "type",
                             "svlen", "end", "gt", "ps"};
  SEXP df = make_dataframe(cols, colnames, 9, nrow);

  iv_free(&out_pos); sv_free(&out_vid); sv_free(&out_ref); sv_free(&out_alt);
  sv_free(&out_type); iv_free(&out_svlen); iv_free(&out_end);
  sv_free(&out_gt); sv_free(&out_ps);
  UNPROTECT(9);
  return df;
}


// ---------------------------------------------------------------------------
//  C_check_variant_reads — classify reads by variant allele support
// ---------------------------------------------------------------------------

SEXP C_check_variant_reads(
    SEXP read_ids_,    // STRSXP — read query names
    SEXP read_seqs_,   // STRSXP — read sequences
    SEXP cigars_,      // STRSXP — CIGAR strings
    SEXP ref_starts_,  // INTSXP — reference alignment starts
    SEXP var_pos_,     // INTSXP — variant positions
    SEXP var_ref_,     // STRSXP — reference alleles
    SEXP var_alt_      // STRSXP — alternate alleles
) {
  int n_reads  = LENGTH(read_ids_);
  int n_vars   = LENGTH(var_pos_);
  const int *vpos = INTEGER(var_pos_);

  // Pre-fetch variant alleles
  char *vref = (char *)malloc((size_t)n_vars);
  char *valt = (char *)malloc((size_t)n_vars);
  if (!vref || !valt) { free(vref); free(valt); return R_NilValue; }
  for (int j = 0; j < n_vars; j++) {
    const char *r = CHAR(STRING_ELT(var_ref_, j));
    const char *a = CHAR(STRING_ELT(var_alt_, j));
    vref[j] = r ? (char)toupper((unsigned char)r[0]) : 0;
    valt[j] = a ? (char)toupper((unsigned char)a[0]) : 0;
  }

  // Accumulators for output: read_ids and their classification
  string_vec out_ids; sv_init(&out_ids, 64);
  string_vec out_class; sv_init(&out_class, 64);

  for (int i = 0; i < n_reads; i++) {
    const char *seq    = CHAR(STRING_ELT(read_seqs_, i));
    const char *cigar  = CHAR(STRING_ELT(cigars_, i));
    int ref_start      = INTEGER(ref_starts_)[i];
    int seq_len        = (int)strlen(seq);

    // Skip unaligned reads
    if (strcmp(cigar, "*") == 0) continue;

    // Build CIGAR→ref mapping (uses shared helper from utils.h)
    int *ref_map = cigar_build_ref_map(cigar, ref_start, seq_len, -1);
    if (!ref_map) continue;

    // Build reverse hash map: genomic_pos → read_pos (O(1) lookup)
    int_double_map rev_map;
    idm_init(&rev_map, seq_len / 2 > 16 ? seq_len / 2 : 16);
    for (int k = 0; k < seq_len; k++) {
      if (ref_map[k] >= 0) idm_put(&rev_map, ref_map[k], (double)k);
    }

    // Check each variant
    int n_found = 0;
    char allele_class = 0;  // 'R' = ref, 'A' = alt
    int consistent = 1;

    for (int j = 0; j < n_vars; j++) {
      int target = vpos[j];
      double rp_double;
      if (idm_find(&rev_map, target, &rp_double)) {
        int k = (int)rp_double;
        char base = (char)toupper((unsigned char)seq[k]);
        char cur_class = 0;
        if (base == valt[j]) cur_class = 'A';
        else if (base == vref[j]) cur_class = 'R';

        if (cur_class) {
          n_found++;
          if (allele_class == 0) {
            allele_class = cur_class;
          } else if (allele_class != cur_class) {
            consistent = 0;
          }
        }
      }
      if (!consistent) break;
    }

    idm_free(&rev_map);
    free(ref_map);

    // Only classify reads with consistent allele support
    if (n_found > 0 && consistent && allele_class != 0) {
      const char *rid = CHAR(STRING_ELT(read_ids_, i));
      sv_push(&out_ids, rid);
      sv_push(&out_class, allele_class == 'A' ? "alt" : "ref");
    }
  }

  free(vref); free(valt);

  int n_out = out_ids.len;
  if (n_out == 0) {
    sv_free(&out_ids); sv_free(&out_class);
    return R_NilValue;
  }

  // Build named character vector
  SEXP result = PROTECT(Rf_allocVector(STRSXP, n_out));
  for (int i = 0; i < n_out; i++)
    SET_STRING_ELT(result, i, Rf_mkChar(out_class.data[i]));

  // Set names attribute
  SEXP nm = PROTECT(Rf_allocVector(STRSXP, n_out));
  for (int i = 0; i < n_out; i++)
    SET_STRING_ELT(nm, i, Rf_mkChar(out_ids.data[i]));
  Rf_setAttrib(result, R_NamesSymbol, nm);

  sv_free(&out_ids); sv_free(&out_class);
  UNPROTECT(2);
  return result;
}
