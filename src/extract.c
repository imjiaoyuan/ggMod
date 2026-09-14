#include "utils.h"
#include <zlib.h>
#include <stdlib.h>
#include <string.h>

// ---------------------------------------------------------------------------
//  modkit "extract calls" TSV parsing
//
//  modkit >= 0.3 emits one row per (read, position) carrying the TOP call:
//  call_code is the winning mod code (m/h/a, numeric ChEBI, ...) or "-" for
//  canonical, and call_prob is the probability of that call (P(mod) for code
//  rows, P(canonical) for "-" rows). Column order varies between modkit
//  versions, so columns are resolved by NAME from the header line.
//
//  Coordinates are 0-based like bedMethyl chromStart: ref_position and
//  alignment_start get +1, alignment_end is half-open and doubles as the
//  1-based inclusive end (max ref_position == alignment_end - 1).
//
//  Two entry points sharing the row filters:
//   * C_parse_extract_calls_lines — R-supplied character vector (testable)
//   * C_scan_extract_file         — streams the .gz via zlib directly; the
//     whole multi-GB file is never materialized in R, which makes region
//     queries on ~300 MB files take seconds instead of minutes.
//
//  Both return a data.frame:
//    read_id, pos(1-based), call_code, call_prob, aln_start, aln_end
//    (both 1-based), ref_strand, canonical_base
// ---------------------------------------------------------------------------

// Field slot order (fixed, mirrored by EXTRACT_FIELDS in R/io-extract.R):
enum { XI_READ_ID, XI_REF_POS, XI_CHROM, XI_ALN_START, XI_ALN_END,
       XI_CALL_CODE, XI_CALL_PROB, XI_REF_STRAND, XI_CANON_BASE,
       XI_INFERRED, XI_FAIL, XI_N };

typedef struct {
  int has_chrom, has_region, r_start, r_end;
  char chr_prefix[256], stripped[256];
  const char *filter_chrom;
  int filter_chrom_len, stripped_len;
  const char *codes[16]; int code_lens[16]; int n_codes;
  const char *bases[8];  int base_lens[8];  int n_bases;
} ext_filter;

static void ext_filter_init(ext_filter *fl, SEXP chrom_filter_,
                            SEXP region_start_, SEXP region_end_,
                            SEXP mod_codes_, SEXP canon_bases_) {
  fl->has_chrom = (chrom_filter_ != R_NilValue);
  fl->has_region = (region_start_ != R_NilValue && region_end_ != R_NilValue);
  fl->r_start = fl->has_region ? INTEGER(region_start_)[0] : 0;
  fl->r_end   = fl->has_region ? INTEGER(region_end_)[0] : 0;

  // Chrom filter with "chr"-prefix flexibility in both directions: query
  // "1" matches data "chr1", and query "chr1" matches data "1".
  fl->chr_prefix[0] = '\0';
  fl->stripped[0] = '\0';
  fl->filter_chrom = NULL; fl->filter_chrom_len = fl->stripped_len = 0;
  if (fl->has_chrom) {
    fl->filter_chrom = CHAR(STRING_ELT(chrom_filter_, 0));
    fl->filter_chrom_len = (int)strlen(fl->filter_chrom);
    snprintf(fl->chr_prefix, sizeof(fl->chr_prefix), "chr%s", fl->filter_chrom);
    if (fl->filter_chrom_len >= 3 &&
        strncmp(fl->filter_chrom, "chr", 3) == 0) {
      memcpy(fl->stripped, fl->filter_chrom + 3,
             (size_t)(fl->filter_chrom_len - 3));
      fl->stripped[fl->filter_chrom_len - 3] = '\0';
      fl->stripped_len = fl->filter_chrom_len - 3;
    }
  }

  fl->n_codes = 0;
  if (mod_codes_ != R_NilValue) {
    fl->n_codes = LENGTH(mod_codes_);
    if (fl->n_codes > 16) fl->n_codes = 16;
    for (int k = 0; k < fl->n_codes; k++) {
      fl->codes[k] = CHAR(STRING_ELT(mod_codes_, k));
      fl->code_lens[k] = (int)strlen(fl->codes[k]);
    }
  }
  fl->n_bases = 0;
  if (canon_bases_ != R_NilValue) {
    fl->n_bases = LENGTH(canon_bases_);
    if (fl->n_bases > 8) fl->n_bases = 8;
    for (int k = 0; k < fl->n_bases; k++) {
      fl->bases[k] = CHAR(STRING_ELT(canon_bases_, k));
      fl->base_lens[k] = (int)strlen(fl->bases[k]);
    }
  }
}

static inline int ext_chrom_match(const ext_filter *fl, const char *c, int clen) {
  if (!fl->has_chrom) return 1;
  if (clen == fl->filter_chrom_len &&
      strncmp(c, fl->filter_chrom, (size_t)clen) == 0) return 1;
  if (clen == (int)strlen(fl->chr_prefix) &&
      strncmp(c, fl->chr_prefix, (size_t)clen) == 0) return 1;
  if (fl->stripped_len > 0 && clen == fl->stripped_len &&
      strncmp(c, fl->stripped, (size_t)clen) == 0) return 1;
  return 0;
}

// Row filters shared by both entry points: chrom, region (drops negative
// ref_position), mod-code membership for code rows, canonical-base
// membership for "-" rows. Returns 1 to keep.
static int ext_row_keep(ext_filter *fl, const char **f, int *flen,
                        const int *xi) {
  if (!ext_chrom_match(fl, f[xi[XI_CHROM]], flen[xi[XI_CHROM]])) return 0;

  // ref_position: 0-based; negative = soft-clipped / unaligned -> drop.
  int pos0 = atoi(f[xi[XI_REF_POS]]);
  if (pos0 < 0) return 0;
  int pos = pos0 + 1;
  if (fl->has_region && (pos < fl->r_start || pos > fl->r_end)) return 0;

  // call_code: strip an optional ",motif,offset" suffix (older formats).
  const char *code = f[xi[XI_CALL_CODE]];
  int code_len = flen[xi[XI_CALL_CODE]];
  for (int c = 0; c < code_len; c++) {
    if (code[c] == ',') { code_len = c; break; }
  }

  if (code_len == 1 && code[0] == '-') {
    // Canonical row: no mod identity, filter on canonical_base instead.
    if (fl->n_bases > 0) {
      const char *cb = f[xi[XI_CANON_BASE]];
      int cb_len = flen[xi[XI_CANON_BASE]];
      for (int k = 0; k < fl->n_bases; k++) {
        if (cb_len == fl->base_lens[k] &&
            strncmp(cb, fl->bases[k], (size_t)cb_len) == 0) return 1;
      }
      return 0;
    }
    return 1;
  }
  if (fl->n_codes > 0) {
    for (int k = 0; k < fl->n_codes; k++) {
      if (code_len == fl->code_lens[k] &&
          strncmp(code, fl->codes[k], (size_t)code_len) == 0) return 1;
    }
    return 0;
  }
  return 1;
}

// Output accumulator shared by both entry points.
typedef struct {
  string_vec read, code, strand, canbase, inferred, fail;
  int_vec pos, astart, aend;
  double_vec prob;
} ext_out;

static void ext_out_init(ext_out *o) {
  sv_init(&o->read, 64);   sv_init(&o->code, 64);
  sv_init(&o->strand, 64); sv_init(&o->canbase, 64);
  sv_init(&o->inferred, 64); sv_init(&o->fail, 64);
  iv_init(&o->pos, 64);    iv_init(&o->astart, 64); iv_init(&o->aend, 64);
  dv_init(&o->prob, 64);
}

static void ext_out_free(ext_out *o) {
  sv_free(&o->read); sv_free(&o->code); sv_free(&o->strand);
  sv_free(&o->canbase); sv_free(&o->inferred); sv_free(&o->fail);
  iv_free(&o->pos); iv_free(&o->astart); iv_free(&o->aend); dv_free(&o->prob);
}

static void ext_out_push(ext_out *o, const char **f, int *flen,
                         const int *xi) {
  // call_code with any ",motif,offset" suffix stripped
  const char *code = f[xi[XI_CALL_CODE]];
  int code_len = flen[xi[XI_CALL_CODE]];
  for (int c = 0; c < code_len; c++) {
    if (code[c] == ',') { code_len = c; break; }
  }
  sv_push_len(&o->read, f[xi[XI_READ_ID]], flen[xi[XI_READ_ID]]);
  iv_push(&o->pos, atoi(f[xi[XI_REF_POS]]) + 1);
  sv_push_len(&o->code, code, code_len);
  dv_push(&o->prob, atof(f[xi[XI_CALL_PROB]]));
  iv_push(&o->astart, atoi(f[xi[XI_ALN_START]]) + 1);
  iv_push(&o->aend, atoi(f[xi[XI_ALN_END]]));
  sv_push_len(&o->strand, f[xi[XI_REF_STRAND]], flen[xi[XI_REF_STRAND]]);
  sv_push_len(&o->canbase, f[xi[XI_CANON_BASE]], flen[xi[XI_CANON_BASE]]);
  // inferred/fail are optional columns; empty string when the file lacks them
  // (R treats them as not-inferred / not-failed in that case).
  if (xi[XI_INFERRED] >= 0)
    sv_push_len(&o->inferred, f[xi[XI_INFERRED]], flen[xi[XI_INFERRED]]);
  else sv_push(&o->inferred, "");
  if (xi[XI_FAIL] >= 0)
    sv_push_len(&o->fail, f[xi[XI_FAIL]], flen[xi[XI_FAIL]]);
  else sv_push(&o->fail, "");
}

static SEXP ext_out_dataframe(ext_out *o) {
  int nrow = o->pos.len;
  if (nrow == 0) return R_NilValue;

  SEXP rd_col  = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP pos_col = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP cd_col  = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP pr_col  = PROTECT(Rf_allocVector(REALSXP, nrow));
  SEXP as_col  = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP ae_col  = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP st_col  = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP cb_col  = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP in_col  = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP fl_col  = PROTECT(Rf_allocVector(STRSXP, nrow));

  for (int i = 0; i < nrow; i++) {
    SET_STRING_ELT(rd_col, i, Rf_mkChar(o->read.data[i]));
    INTEGER(pos_col)[i] = o->pos.data[i];
    SET_STRING_ELT(cd_col, i, Rf_mkChar(o->code.data[i]));
    REAL(pr_col)[i]     = o->prob.data[i];
    INTEGER(as_col)[i]  = o->astart.data[i];
    INTEGER(ae_col)[i]  = o->aend.data[i];
    SET_STRING_ELT(st_col, i, Rf_mkChar(o->strand.data[i]));
    SET_STRING_ELT(cb_col, i, Rf_mkChar(o->canbase.data[i]));
    SET_STRING_ELT(in_col, i, Rf_mkChar(o->inferred.data[i]));
    SET_STRING_ELT(fl_col, i, Rf_mkChar(o->fail.data[i]));
  }

  SEXP cols[10] = {rd_col, pos_col, cd_col, pr_col, as_col, ae_col,
                   st_col, cb_col, in_col, fl_col};
  const char *colnames[10] = {"read_id", "pos", "call_code", "call_prob",
                              "aln_start", "aln_end", "ref_strand",
                              "canonical_base", "inferred", "fail"};
  SEXP df = PROTECT(make_dataframe(cols, colnames, 10, nrow));
  UNPROTECT(11);
  return df;
}

SEXP C_parse_extract_calls_lines(
    SEXP lines_,
    SEXP col_idx_,       // INTSXP, length XI_N, 0-based field indices
    SEXP chrom_filter_,  // STRSXP (scalar) or R_NilValue
    SEXP region_start_,  // INTSXP (scalar, 1-based) or R_NilValue
    SEXP region_end_,    // INTSXP (scalar, 1-based) or R_NilValue
    SEXP mod_codes_,     // STRSXP of codes for code rows, or R_NilValue (all)
    SEXP canon_bases_    // STRSXP of bases (A/C/...) for "-" rows, or NULL
) {
  int n_lines = LENGTH(lines_);
  const int *xi = INTEGER(col_idx_);
  int max_xi = 0;
  for (int k = 0; k < XI_N; k++)
    if (xi[k] > max_xi) max_xi = xi[k];

  ext_filter fl;
  ext_filter_init(&fl, chrom_filter_, region_start_, region_end_,
                  mod_codes_, canon_bases_);

  ext_out out;
  ext_out_init(&out);

  const char *f[40];
  int flen[40];

  for (int li = 0; li < n_lines; li++) {
    const char *line = CHAR(STRING_ELT(lines_, li));

    const char *s = line;
    while (*s == ' ' || *s == '\t') s++;
    if (*s == '#' || *s == '\0') continue;

    int nf = split_fields(s, f, flen, 40, "\t", 0);
    if (nf <= max_xi) continue;  // needs every referenced column present

    if (!ext_row_keep(&fl, f, flen, xi)) continue;
    ext_out_push(&out, f, flen, xi);
  }

  SEXP df = ext_out_dataframe(&out);
  ext_out_free(&out);
  return df;
}

// Resolve a 0-based column index for `name` from the header line, or -1.
static int ext_find_col(const char *header, const char *name) {
  const char *f[64];
  int flen[64];
  int nf = split_fields(header, f, flen, 64, "\t", 0);
  int name_len = (int)strlen(name);
  for (int k = 0; k < nf; k++) {
    // Tolerate a leading '#' on the first header field ("#chrom"-style).
    const char *cand = f[k];
    int cand_len = flen[k];
    if (k == 0 && cand_len > 0 && cand[0] == '#') { cand++; cand_len--; }
    if (cand_len == name_len && strncmp(cand, name, (size_t)name_len) == 0)
      return k;
  }
  return -1;
}

// gzgets into `buf` (capacity *cap) until a full line (or EOF). Returns the
// line length, or -1 at EOF with nothing read. Grows the buffer as needed.
static int ext_gzline(gzFile gz, char **buf, size_t *cap) {
  size_t len = 0;
  for (;;) {
    if (!gzgets(gz, *buf + len, (unsigned)(*cap - len))) {
      if (len == 0) return -1;
      (*buf)[len] = '\0';
      return (int)len;
    }
    len += strlen(*buf + len);
    if (len > 0 && (*buf)[len - 1] == '\n') {
      (*buf)[len - 1] = '\0';  // strip newline
      if (len >= 2 && (*buf)[len - 2] == '\r') (*buf)[len - 2] = '\0';
      return (int)strlen(*buf);
    }
    if (len + 1 >= *cap) {  // buffer full without newline: grow and continue
      *cap *= 2;
      char *nb = (char *)realloc(*buf, *cap);
      if (!nb) Rf_error("OOM reading modkit extract line");
      *buf = nb;
    }
  }
}

SEXP C_scan_extract_file(
    SEXP path_,          // STRSXP (scalar) .gz path
    SEXP field_names_,   // STRSXP, XI_N names in slot order
    SEXP chrom_filter_,  // STRSXP (scalar) or R_NilValue
    SEXP region_start_,  // INTSXP (scalar, 1-based) or R_NilValue
    SEXP region_end_,    // INTSXP (scalar, 1-based) or R_NilValue
    SEXP mod_codes_,     // STRSXP of codes for code rows, or R_NilValue (all)
    SEXP canon_bases_    // STRSXP of bases (A/C/...) for "-" rows, or NULL
) {
  const char *path = CHAR(STRING_ELT(path_, 0));
  gzFile gz = gzopen(path, "rb");
  if (!gz) Rf_error("cannot open modkit extract file: %s", path);

  ext_filter fl;
  ext_filter_init(&fl, chrom_filter_, region_start_, region_end_,
                  mod_codes_, canon_bases_);

  ext_out out;
  ext_out_init(&out);

  size_t cap = 65536;
  char *buf = (char *)malloc(cap);
  if (!buf) { gzclose(gz); Rf_error("OOM"); }

  const char *f[40];
  int flen[40];
  int xi[XI_N];
  int have_header = 0;
  int scan_max_xi = 40;

  SEXP df = R_NilValue;
  for (;;) {
    int len = ext_gzline(gz, &buf, &cap);
    if (len < 0) break;

    const char *s = buf;
    while (*s == ' ' || *s == '\t') s++;
    if (*s == '\0') continue;

    if (!have_header) {
      // First non-blank line is the header; resolve columns by name.
      int missing = 0;
      for (int k = 0; k < XI_N; k++) {
        xi[k] = ext_find_col(s, CHAR(STRING_ELT(field_names_, k)));
        // inferred/fail are optional: missing resolves to -1 (no filter).
        if (k < XI_INFERRED && xi[k] < 0) missing = 1;
      }
      if (missing) {
        // `s` points into buf: copy the header line out before freeing it,
        // otherwise Rf_error() reads free'd memory.
        char found[256];
        snprintf(found, sizeof(found), "%.200s", s);
        free(buf); gzclose(gz); ext_out_free(&out);
        Rf_error("modkit extract header in %s is missing expected column(s); "
                 "found: %s", path, found);
      }
      have_header = 1;
      int max_xi = 0;
      for (int k = 0; k < XI_N; k++)
        if (xi[k] > max_xi) max_xi = xi[k];
      scan_max_xi = max_xi;
      continue;
    }

    int nf = split_fields(s, f, flen, 40, "\t", 0);
    if (nf <= scan_max_xi) continue;

    // Early termination: reads are coordinate-sorted within a chromosome
    // block, so once a same-chrom read starts past the region end nothing
    // later can match. A chrom mismatch must NOT stop (blocks appear in
    // whatever order the BAM was sorted, e.g. lexicographic).
    if (fl.has_region && ext_chrom_match(&fl, f[xi[XI_CHROM]], flen[xi[XI_CHROM]])) {
      int astart = atoi(f[xi[XI_ALN_START]]);
      if (astart + 1 > fl.r_end) break;
    }

    if (!ext_row_keep(&fl, f, flen, xi)) continue;
    ext_out_push(&out, f, flen, xi);
  }

  df = ext_out_dataframe(&out);
  ext_out_free(&out);
  free(buf);
  gzclose(gz);
  return df;
}
