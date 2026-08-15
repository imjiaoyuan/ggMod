#include "utils.h"

// ---------------------------------------------------------------------------
//  C_parse_modcalls_tsv — batch TSV parser for .modcalls files
//
//  Each line:  chr\tread_id\tpos\tmod_name\tcall\tprobability\tread_pos\tstrand
//  Returns data.frame with those 8 columns.
// ---------------------------------------------------------------------------

SEXP C_parse_modcalls_tsv(SEXP lines_) {
  int n_lines = LENGTH(lines_);

  string_vec out_chr;       sv_init(&out_chr, n_lines);
  string_vec out_read_id;   sv_init(&out_read_id, n_lines);
  int_vec    out_pos;       iv_init(&out_pos, n_lines);
  string_vec out_mod_name;  sv_init(&out_mod_name, n_lines);
  string_vec out_call;      sv_init(&out_call, n_lines);
  double_vec out_prob;      dv_init(&out_prob, n_lines);
  int_vec    out_read_pos;  iv_init(&out_read_pos, n_lines);
  string_vec out_strand;    sv_init(&out_strand, n_lines);

  for (int li = 0; li < n_lines; li++) {
    const char *s = CHAR(STRING_ELT(lines_, li));

    // Parse up to 8 tab-separated fields
    const char *f[8];
    int fl[8];
    int nf = split_fields(s, f, fl, 8, "\t", 0);
    if (nf < 8) continue;

    // Field 1: chr
    sv_push_len(&out_chr, f[0], fl[0]);
    // Field 2: read_id
    sv_push_len(&out_read_id, f[1], fl[1]);
    // Field 3: pos (int)
    iv_push(&out_pos, atoi(f[2]));
    // Field 4: mod_name
    sv_push_len(&out_mod_name, f[3], fl[3]);
    // Field 5: call
    sv_push_len(&out_call, f[4], fl[4]);
    // Field 6: probability (double)
    dv_push(&out_prob, atof(f[5]));
    // Field 7: read_pos (int)
    iv_push(&out_read_pos, atoi(f[6]));
    // Field 8: strand
    sv_push_len(&out_strand, f[7], fl[7]);
  }

  int nrow = out_read_id.len;
  if (nrow == 0) {
    sv_free(&out_chr); sv_free(&out_read_id); iv_free(&out_pos);
    sv_free(&out_mod_name); sv_free(&out_call); dv_free(&out_prob);
    iv_free(&out_read_pos); sv_free(&out_strand);
    return R_NilValue;
  }

  SEXP chr_col = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP id_col  = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP pos_col = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP mn_col  = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP cl_col  = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP pr_col  = PROTECT(Rf_allocVector(REALSXP, nrow));
  SEXP rp_col  = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP st_col  = PROTECT(Rf_allocVector(STRSXP, nrow));

  for (int i = 0; i < nrow; i++) {
    SET_STRING_ELT(chr_col, i, Rf_mkChar(out_chr.data[i]));
    SET_STRING_ELT(id_col, i, Rf_mkChar(out_read_id.data[i]));
    INTEGER(pos_col)[i]   = out_pos.data[i];
    SET_STRING_ELT(mn_col, i, Rf_mkChar(out_mod_name.data[i]));
    SET_STRING_ELT(cl_col, i, Rf_mkChar(out_call.data[i]));
    REAL(pr_col)[i]       = out_prob.data[i];
    INTEGER(rp_col)[i]    = out_read_pos.data[i];
    SET_STRING_ELT(st_col, i, Rf_mkChar(out_strand.data[i]));
  }

  SEXP cols[8] = {chr_col, id_col, pos_col, mn_col, cl_col, pr_col, rp_col, st_col};
  const char *colnames[8] = {"chr", "read_id", "pos", "mod_name", "call",
                              "probability", "read_pos", "strand"};
  SEXP df = make_dataframe(cols, colnames, 8, nrow);

  sv_free(&out_chr); sv_free(&out_read_id); iv_free(&out_pos);
  sv_free(&out_mod_name); sv_free(&out_call); dv_free(&out_prob);
  iv_free(&out_read_pos); sv_free(&out_strand);
  UNPROTECT(8);
  return df;
}


// ---------------------------------------------------------------------------
//  C_parse_modpos_tsv — batch TSV parser for .modpos files
//
//  Each line:  chr\tpos\tmod_name\tn_modified\tn_canonical\tn_total\tmeth_frac
//  Returns data.frame with those 7 columns.
// ---------------------------------------------------------------------------

SEXP C_parse_modpos_tsv(SEXP lines_) {
  int n_lines = LENGTH(lines_);

  string_vec out_chr;       sv_init(&out_chr, n_lines);
  int_vec    out_pos;       iv_init(&out_pos, n_lines);
  string_vec out_mod_name;  sv_init(&out_mod_name, n_lines);
  int_vec    out_n_modified;iv_init(&out_n_modified, n_lines);
  int_vec    out_n_canonical;iv_init(&out_n_canonical, n_lines);
  int_vec    out_n_total;   iv_init(&out_n_total, n_lines);
  double_vec out_meth_frac; dv_init(&out_meth_frac, n_lines);

  for (int li = 0; li < n_lines; li++) {
    const char *s = CHAR(STRING_ELT(lines_, li));

    // Parse up to 7 tab-separated fields
    const char *f[7];
    int fl[7];
    int nf = split_fields(s, f, fl, 7, "\t", 0);
    if (nf < 7) continue;

    // Field 1: chr
    sv_push_len(&out_chr, f[0], fl[0]);
    // Field 2: pos (int)
    iv_push(&out_pos, atoi(f[1]));
    // Field 3: mod_name
    sv_push_len(&out_mod_name, f[2], fl[2]);
    // Field 4: n_modified (int)
    iv_push(&out_n_modified, atoi(f[3]));
    // Field 5: n_canonical (int)
    iv_push(&out_n_canonical, atoi(f[4]));
    // Field 6: n_total (int)
    iv_push(&out_n_total, atoi(f[5]));
    // Field 7: meth_frac (double)
    dv_push(&out_meth_frac, atof(f[6]));
  }

  int nrow = out_pos.len;
  if (nrow == 0) {
    sv_free(&out_chr); iv_free(&out_pos); sv_free(&out_mod_name);
    iv_free(&out_n_modified); iv_free(&out_n_canonical);
    iv_free(&out_n_total); dv_free(&out_meth_frac);
    return R_NilValue;
  }

  SEXP chr_col = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP pos_col = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP mn_col  = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP nm_col  = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP nc_col  = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP nt_col  = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP mf_col  = PROTECT(Rf_allocVector(REALSXP, nrow));

  for (int i = 0; i < nrow; i++) {
    SET_STRING_ELT(chr_col, i, Rf_mkChar(out_chr.data[i]));
    INTEGER(pos_col)[i]  = out_pos.data[i];
    SET_STRING_ELT(mn_col, i, Rf_mkChar(out_mod_name.data[i]));
    INTEGER(nm_col)[i]   = out_n_modified.data[i];
    INTEGER(nc_col)[i]   = out_n_canonical.data[i];
    INTEGER(nt_col)[i]   = out_n_total.data[i];
    REAL(mf_col)[i]      = out_meth_frac.data[i];
  }

  SEXP cols[7] = {chr_col, pos_col, mn_col, nm_col, nc_col, nt_col, mf_col};
  const char *colnames[7] = {"chr", "pos", "mod_name", "n_modified",
                              "n_canonical", "n_total", "meth_frac"};
  SEXP df = make_dataframe(cols, colnames, 7, nrow);

  sv_free(&out_chr); iv_free(&out_pos); sv_free(&out_mod_name);
  iv_free(&out_n_modified); iv_free(&out_n_canonical);
  iv_free(&out_n_total); dv_free(&out_meth_frac);
  UNPROTECT(7);
  return df;
}
