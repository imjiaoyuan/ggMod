#include "utils.h"

// ---------------------------------------------------------------------------
//  C_parse_bedmethyl_lines — parse modkit pileup bedMethyl lines
//
//  bedMethyl columns (1-based):
//    1  chrom            2  chromStart (0-based)      3  chromEnd
//    4  name (mod code: m/h/a; older modkit wrote "code,motif,offset")
//    10 valid_coverage   11 percent_modified (0-100)  12 count_modified
//    13 count_canonical
//
//  All filtering is done in C for speed on multi-GB files: chromosome,
//  1-based region overlap, mod-code membership, and minimum coverage.
//
//  Returns a data.frame:
//    chr, pos(1-based), mod_code, n_modified, n_canonical, n_total,
//    meth_frac(0-1), coverage
// ---------------------------------------------------------------------------

SEXP C_parse_bedmethyl_lines(
    SEXP lines_,
    SEXP chrom_filter_,  // STRSXP (scalar) or R_NilValue
    SEXP region_start_,  // INTSXP (scalar) or R_NilValue
    SEXP region_end_,    // INTSXP (scalar) or R_NilValue
    SEXP mod_codes_,     // STRSXP of single-letter codes or R_NilValue (all)
    SEXP min_cov_        // INTSXP (scalar), minimum valid_coverage
) {
  int n_lines = LENGTH(lines_);
  int has_chrom = (chrom_filter_ != R_NilValue);
  int has_region = (region_start_ != R_NilValue && region_end_ != R_NilValue);
  int r_start = has_region ? INTEGER(region_start_)[0] : 0;
  int r_end   = has_region ? INTEGER(region_end_)[0] : 0;
  int min_cov = (min_cov_ != R_NilValue) ? INTEGER(min_cov_)[0] : 1;

  // Chrom filter with "chr"-prefix flexibility in both directions:
  // query "1" matches data "chr1", and query "chr1" matches data "1".
  char chr_prefix[256] = "";
  char stripped[256] = "";
  const char *filter_chrom = NULL;
  int filter_chrom_len = 0;
  int stripped_len = 0;
  if (has_chrom) {
    filter_chrom = CHAR(STRING_ELT(chrom_filter_, 0));
    filter_chrom_len = (int)strlen(filter_chrom);
    snprintf(chr_prefix, sizeof(chr_prefix), "chr%s", filter_chrom);
    if (filter_chrom_len >= 3 && strncmp(filter_chrom, "chr", 3) == 0) {
      memcpy(stripped, filter_chrom + 3, (size_t)(filter_chrom_len - 3));
      stripped[filter_chrom_len - 3] = '\0';
      stripped_len = filter_chrom_len - 3;
    }
  }

  // Pre-extract the allowed mod codes (tiny set -> linear scan per line).
  // 64 slots: R expands each requested mod to both its letter code and its
  // ChEBI ID, so a multi-mod request can exceed the old 16-entry cap.
  int has_mods = (mod_codes_ != R_NilValue);
  const char *codes[64];
  int code_lens[64];
  int n_codes = 0;
  if (has_mods) {
    n_codes = LENGTH(mod_codes_);
    if (n_codes > 64) n_codes = 64;
    for (int k = 0; k < n_codes; k++) {
      codes[k] = CHAR(STRING_ELT(mod_codes_, k));
      code_lens[k] = (int)strlen(codes[k]);
    }
  }

  string_vec out_chr;       sv_init(&out_chr, 64);
  int_vec    out_pos;       iv_init(&out_pos, 64);
  string_vec out_mod_code;  sv_init(&out_mod_code, 64);
  int_vec    out_n_mod;     iv_init(&out_n_mod, 64);
  int_vec    out_n_canon;   iv_init(&out_n_canon, 64);
  int_vec    out_n_total;   iv_init(&out_n_total, 64);
  double_vec out_meth_frac; dv_init(&out_meth_frac, 64);
  int_vec    out_coverage;  iv_init(&out_coverage, 64);

  for (int li = 0; li < n_lines; li++) {
    const char *line = CHAR(STRING_ELT(lines_, li));

    // Skip blank lines and the "#chrom ..." header.
    const char *s = line;
    while (*s == ' ' || *s == '\t') s++;
    if (*s == '#' || *s == '\0') continue;

    // Parse up to 13 tab-separated fields.
    const char *f[13];
    int fl[13];
    int nf = split_fields(s, f, fl, 13, "\t", 0);
    if (nf < 13) continue;  // bedMethyl requires all 13 columns

    // Field 1 (idx 0): chrom.
    if (has_chrom) {
      int clen = fl[0];
      int match = (clen == filter_chrom_len &&
                   strncmp(f[0], filter_chrom, (size_t)clen) == 0);
      int match_chr = (clen == (int)strlen(chr_prefix) &&
                       strncmp(f[0], chr_prefix, (size_t)clen) == 0);
      int match_stripped = (stripped_len > 0 && clen == stripped_len &&
                            strncmp(f[0], stripped, (size_t)clen) == 0);
      if (!match && !match_chr && !match_stripped) continue;
    }

    // Field 2 (idx 1): chromStart (0-based) -> 1-based genomic position.
    int pos = atoi(f[1]) + 1;
    if (has_region) {
      if (pos < r_start || pos > r_end) continue;
    }

    // Field 4 (idx 3): mod code. Strip an optional ",motif,offset" suffix
    // so older modkit "m,CG,0" style is handled the same as v0.6.4 "m".
    const char *code = f[3];
    int code_len = fl[3];
    for (int c = 0; c < code_len; c++) {
      if (code[c] == ',') { code_len = c; break; }
    }
    if (has_mods) {
      int keep = 0;
      for (int k = 0; k < n_codes; k++) {
        if (code_len == code_lens[k] &&
            strncmp(code, codes[k], (size_t)code_len) == 0) { keep = 1; break; }
      }
      if (!keep) continue;
    }

    // Field 10 (idx 9): valid_coverage — minimum-coverage filter.
    int valid_cov = atoi(f[9]);
    if (valid_cov < min_cov) continue;

    // Field 11 (idx 10): percent_modified (0-100) -> meth_frac (0-1).
    double pct = atof(f[10]);
    // Field 12 (idx 11): count_modified; Field 13 (idx 12): count_canonical.
    int n_mod   = atoi(f[11]);
    int n_canon = atoi(f[12]);

    sv_push_len(&out_chr, f[0], fl[0]);
    iv_push(&out_pos, pos);
    sv_push_len(&out_mod_code, code, code_len);
    iv_push(&out_n_mod, n_mod);
    iv_push(&out_n_canon, n_canon);
    iv_push(&out_n_total, valid_cov);
    dv_push(&out_meth_frac, pct / 100.0);
    iv_push(&out_coverage, valid_cov);
  }

  int nrow = out_pos.len;
  if (nrow == 0) {
    sv_free(&out_chr); iv_free(&out_pos); sv_free(&out_mod_code);
    iv_free(&out_n_mod); iv_free(&out_n_canon); iv_free(&out_n_total);
    dv_free(&out_meth_frac); iv_free(&out_coverage);
    return R_NilValue;
  }

  SEXP chr_col = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP pos_col = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP mc_col  = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP nm_col  = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP nc_col  = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP nt_col  = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP mf_col  = PROTECT(Rf_allocVector(REALSXP, nrow));
  SEXP cov_col = PROTECT(Rf_allocVector(INTSXP, nrow));

  for (int i = 0; i < nrow; i++) {
    SET_STRING_ELT(chr_col, i, Rf_mkChar(out_chr.data[i]));
    INTEGER(pos_col)[i] = out_pos.data[i];
    SET_STRING_ELT(mc_col, i, Rf_mkChar(out_mod_code.data[i]));
    INTEGER(nm_col)[i]   = out_n_mod.data[i];
    INTEGER(nc_col)[i]   = out_n_canon.data[i];
    INTEGER(nt_col)[i]   = out_n_total.data[i];
    REAL(mf_col)[i]      = out_meth_frac.data[i];
    INTEGER(cov_col)[i]  = out_coverage.data[i];
  }

  SEXP cols[8] = {chr_col, pos_col, mc_col, nm_col, nc_col, nt_col, mf_col, cov_col};
  const char *colnames[8] = {"chr", "pos", "mod_code", "n_modified",
                             "n_canonical", "n_total", "meth_frac", "coverage"};
  SEXP df = PROTECT(make_dataframe(cols, colnames, 8, nrow));

  sv_free(&out_chr); iv_free(&out_pos); sv_free(&out_mod_code);
  iv_free(&out_n_mod); iv_free(&out_n_canon); iv_free(&out_n_total);
  dv_free(&out_meth_frac); iv_free(&out_coverage);
  UNPROTECT(9);
  return df;
}
