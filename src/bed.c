#include "utils.h"

// ---------------------------------------------------------------------------
//  C_parse_bed_lines — parse BED whitespace-separated lines
// ---------------------------------------------------------------------------

SEXP C_parse_bed_lines(
    SEXP lines_,         // STRSXP — BED lines
    SEXP chrom_filter_,  // STRSXP or R_NilValue
    SEXP region_start_,  // INTSXP (scalar) or R_NilValue
    SEXP region_end_     // INTSXP (scalar) or R_NilValue
) {
  int n_lines = LENGTH(lines_);
  int has_chrom = (chrom_filter_ != R_NilValue);
  int has_region = (region_start_ != R_NilValue && region_end_ != R_NilValue);
  int r_start = has_region ? INTEGER(region_start_)[0] : 0;
  int r_end   = has_region ? INTEGER(region_end_)[0] : 0;

  // Pre-compute chr-prefix variant: "chr" + filter_chrom
  char chr_prefix[256] = "";
  const char *filter_chrom = NULL;
  int filter_chrom_len = 0;
  if (has_chrom) {
    filter_chrom = CHAR(STRING_ELT(chrom_filter_, 0));
    filter_chrom_len = (int)strlen(filter_chrom);
    snprintf(chr_prefix, sizeof(chr_prefix), "chr%s", filter_chrom);
  }

  string_vec out_chrom;  sv_init(&out_chrom, 64);
  int_vec out_start;     iv_init(&out_start, 64);
  int_vec out_end;       iv_init(&out_end, 64);
  string_vec out_label;  sv_init(&out_label, 64);
  string_vec out_strand; sv_init(&out_strand, 64);
  string_vec out_color;  sv_init(&out_color, 64);

  for (int li = 0; li < n_lines; li++) {
    const char *line = CHAR(STRING_ELT(lines_, li));

    // Skip comment lines
    const char *s = line;
    while (*s == ' ' || *s == '\t') s++;
    if (*s == '#' || *s == '\0') continue;

    // Parse whitespace-separated fields (up to 9 fields for BED9)
    const char *f[9];
    int fl[9];
    int nf = split_fields(s, f, fl, 9, " \t", 1);
    if (nf > 1 && fl[nf - 1] == 0) nf--;  // trailing separator: drop empty tail
    if (nf < 3) continue;

    // Field 1: chrom — filter with chr-prefix flexibility
    if (has_chrom) {
      int clen = fl[0];
      int match = (clen == filter_chrom_len &&
                   strncmp(f[0], filter_chrom, (size_t)clen) == 0);
      int match_chr = (clen == (int)strlen(chr_prefix) &&
                       strncmp(f[0], chr_prefix, (size_t)clen) == 0);
      if (!match && !match_chr) continue;
    }

    // Field 2: start (BED 0-based → 1-based)
    int bstart = atoi(f[1]) + 1;
    // Field 3: end (BED end is exclusive, already correct as 1-based end)
    int bend = atoi(f[2]);

    // Region overlap filter
    if (has_region) {
      if (bend < r_start || bstart > r_end) continue;
    }

    // Optional fields
    const char *label  = (nf >= 4 && fl[3] > 0) ? f[3] : NULL;
    int labellen       = (nf >= 4) ? fl[3] : 0;
    const char *strand = (nf >= 6 && fl[5] > 0) ? f[5] : NULL;
    int strandlen      = (nf >= 6) ? fl[5] : 0;
    const char *color  = (nf >= 9 && fl[8] > 0) ? f[8] : NULL;
    int colorlen       = (nf >= 9) ? fl[8] : 0;

    sv_push_len(&out_chrom, f[0], fl[0]);
    iv_push(&out_start, bstart);
    iv_push(&out_end, bend);
    sv_push_len(&out_label, label ? label : "", labellen > 0 ? labellen : 0);
    sv_push_len(&out_strand, strand ? strand : "", strandlen > 0 ? strandlen : 0);
    sv_push_len(&out_color, color ? color : "", colorlen > 0 ? colorlen : 0);
  }

  int nrow = out_chrom.len;
  if (nrow == 0) {
    sv_free(&out_chrom); iv_free(&out_start); iv_free(&out_end);
    sv_free(&out_label); sv_free(&out_strand); sv_free(&out_color);
    return R_NilValue;
  }

  SEXP chrom_col  = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP start_col  = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP end_col    = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP label_col  = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP strand_col = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP color_col  = PROTECT(Rf_allocVector(STRSXP, nrow));

  for (int i = 0; i < nrow; i++) {
    SET_STRING_ELT(chrom_col,  i, Rf_mkChar(out_chrom.data[i]));
    INTEGER(start_col)[i]  = out_start.data[i];
    INTEGER(end_col)[i]    = out_end.data[i];
    SET_STRING_ELT(label_col,  i, Rf_mkChar(out_label.data[i]));
    SET_STRING_ELT(strand_col, i, Rf_mkChar(out_strand.data[i]));
    SET_STRING_ELT(color_col,  i, Rf_mkChar(out_color.data[i]));
  }

  SEXP cols[6] = {chrom_col, start_col, end_col, label_col, strand_col, color_col};
  const char *colnames[6] = {"chrom", "start", "end", "label", "strand", "color"};
  SEXP df = make_dataframe(cols, colnames, 6, nrow);

  sv_free(&out_chrom); iv_free(&out_start); iv_free(&out_end);
  sv_free(&out_label); sv_free(&out_strand); sv_free(&out_color);
  UNPROTECT(6);
  return df;
}
