#include "cigar_shared.h"

// ---------------------------------------------------------------------------
//  C_parse_vcf_lines — parse VCF tab-separated lines into variant data.frame
// ---------------------------------------------------------------------------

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

  for (int li = 0; li < n_lines; li++) {
    const char *line = CHAR(STRING_ELT(lines_, li));

    // Parse tab-separated fields: chrom, pos, id, ref, alt, qual, filter, ...
    // We need fields 1 (chrom), 2 (pos), 3 (id), 4 (ref), 5 (alt), 7 (filter)
    const char *f[8];  // field starts
    int fl[8];         // field lengths
    int nf = split_fields(line, f, fl, 8, "\t", 0);
    if (nf < 5) continue;

    // Field 1: chrom
    if (has_chrom_filter) {
      int clen = fl[0];
      if (clen != (int)strlen(filter_chrom) ||
          strncmp(f[0], filter_chrom, (size_t)clen) != 0)
        continue;
    }

    // Field 2: pos
    int vpos = atoi(f[1]);
    if (vpos < region_start || vpos > region_end) continue;

    // Field 5: alt — skip multi-allelic (contains comma)
    {
      int has_comma = 0;
      for (int k = 0; k < fl[4]; k++) {
        if (f[4][k] == ',') { has_comma = 1; break; }
      }
      if (has_comma) continue;
    }

    // SNV check: ref and alt are single A/T/C/G bases
    if (fl[3] != 1 || fl[4] != 1) continue;
    char ref_base = f[3][0];
    char alt_base = f[4][0];
    if (ref_base != 'A' && ref_base != 'T' && ref_base != 'C' && ref_base != 'G')
      continue;
    if (alt_base != 'A' && alt_base != 'T' && alt_base != 'C' && alt_base != 'G')
      continue;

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
    sv_push_len(&out_ref, f[3], 1);
    sv_push_len(&out_alt, f[4], 1);
  }

  int nrow = out_pos.len;
  if (nrow == 0) {
    iv_free(&out_pos); sv_free(&out_vid); sv_free(&out_ref); sv_free(&out_alt);
    return R_NilValue;
  }

  SEXP pos_col = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP vid_col = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP ref_col = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP alt_col = PROTECT(Rf_allocVector(STRSXP, nrow));

  for (int i = 0; i < nrow; i++) {
    INTEGER(pos_col)[i] = out_pos.data[i];
    SET_STRING_ELT(vid_col, i, Rf_mkChar(out_vid.data[i]));
    SET_STRING_ELT(ref_col, i, Rf_mkChar(out_ref.data[i]));
    SET_STRING_ELT(alt_col, i, Rf_mkChar(out_alt.data[i]));
  }

  SEXP cols[4] = {pos_col, vid_col, ref_col, alt_col};
  const char *colnames[4] = {"pos", "vid", "ref", "alt"};
  SEXP df = make_dataframe(cols, colnames, 4, nrow);

  iv_free(&out_pos); sv_free(&out_vid); sv_free(&out_ref); sv_free(&out_alt);
  UNPROTECT(4);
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
