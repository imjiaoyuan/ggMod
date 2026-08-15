#include "utils.h"

// Inline CIGAR to reference position mapping for a single read
static void cigar_to_ref_map(const char* cigar, int ref_start, int seq_len,
                              int* mapping) {
  for (int i = 0; i < seq_len; i++) mapping[i] = NA_INTEGER;

  if (strcmp(cigar, "*") == 0) return;

  int read_pos = 0;
  int ref_pos  = ref_start;
  int n = (int)strlen(cigar);
  int i = 0;

  while (i < n) {
    int op_len = 0;
    while (i < n && cigar[i] >= '0' && cigar[i] <= '9') {
      if (op_len > 214748364) break;  // overflow guard: > INT_MAX/10
      op_len = op_len * 10 + (cigar[i] - '0');
      i++;
    }
    if (i >= n) break;

    char op = cigar[i];
    i++;

    switch (op) {
    case 'M': case '=': case 'X':
      for (int j = 0; j < op_len; j++) {
        if (read_pos < seq_len) mapping[read_pos] = ref_pos;
        read_pos++;
        ref_pos++;
      }
      break;
    case 'I': case 'S':
      read_pos += op_len;
      break;
    case 'D': case 'N':
      ref_pos += op_len;
      break;
    default:
      break;
    }
  }
}


SEXP C_parse_ct_read_chunk(
    SEXP qnames_, SEXP seqs_, SEXP quals_, SEXP cigars_,
    SEXP ref_starts_, SEXP flags_,
    SEXP meth_thresh_, SEXP can_thresh_, SEXP min_qual_
) {
  int N = LENGTH(seqs_);
  double meth_thresh = REAL(meth_thresh_)[0];
  double can_thresh = REAL(can_thresh_)[0];
  double can_limit  = 1.0 - can_thresh;
  int min_qual = INTEGER(min_qual_)[0];

  // Accumulator vectors for all rows across all reads
  string_vec out_id, out_call, out_strand;
  int_vec    out_pos, out_read_pos;
  double_vec out_prob;
  str_intern intern;  // read_id/call/strand repeat per CpG: strdup them once

  sv_init(&out_id, 1024);
  iv_init(&out_pos, 1024);
  dv_init(&out_prob, 1024);
  sv_init(&out_call, 1024);
  sv_init(&out_strand, 1024);
  iv_init(&out_read_pos, 1024);
  si_init(&intern, 256);

  for (int i = 0; i < N; i++) {
    const char* read_seq  = CHAR(STRING_ELT(seqs_, i));
    const char* rid       = CHAR(STRING_ELT(qnames_, i));
    const char* cigar_str = CHAR(STRING_ELT(cigars_, i));
    int ref_start = INTEGER(ref_starts_)[i];
    int flag = INTEGER(flags_)[i];
    int seq_len = (int)strlen(read_seq);

    if (seq_len < 2) continue;

    // Quality score vector for this read
    SEXP qual_el = VECTOR_ELT(quals_, i);
    int* qual = INTEGER(qual_el);
    int n_qual = LENGTH(qual_el);

    // Build CIGAR → reference position map
    int* ref_map = (int*)malloc((size_t)seq_len * sizeof(int));
    if (!ref_map) continue;
    cigar_to_ref_map(cigar_str, ref_start, seq_len, ref_map);

    // Determine strand from BAM flag (bit 4)
    int is_reverse = (flag % 32) >= 16;
    const char* strand = is_reverse ? "-" : "+";

    // Scan for CpG dinucleotides
    for (int qp = 0; qp < seq_len - 1; qp++) {
      char base_qp  = (char)toupper((unsigned char)read_seq[qp]);
      char base_nxt = (char)toupper((unsigned char)read_seq[qp + 1]);

      if ((base_qp != 'C' && base_qp != 'T') || base_nxt != 'G') continue;

      int rp = ref_map[qp];
      if (rp == NA_INTEGER) continue;

      int qual_score = (qp < n_qual) ? qual[qp] : 0;
      if (qual_score < min_qual) continue;

      double error_prob = pow(10.0, qual_score / -10.0) * 0.5;

      double mod_prob;
      if (base_qp == 'C') {
        mod_prob = 1.0 - error_prob;
      } else {
        mod_prob = error_prob;
      }
      if (mod_prob < 0.0) mod_prob = 0.0;
      if (mod_prob > 1.0) mod_prob = 1.0;

      const char* call;
      if (mod_prob >= meth_thresh) {
        call = "modified";
      } else if (mod_prob <= can_limit) {
        call = "canonical";
      } else {
        call = "ambiguous";
      }

      // Accumulate result row
      sv_push_ptr(&out_id, si_intern(&intern, rid));
      iv_push(&out_pos, rp);
      dv_push(&out_prob, mod_prob);
      sv_push_ptr(&out_call, si_intern(&intern, call));
      sv_push_ptr(&out_strand, si_intern(&intern, strand));
      iv_push(&out_read_pos, qp + 1);
    }

    free(ref_map);
  }

  int nrow = out_id.len;
  if (nrow == 0) {
    sv_free_ptrs(&out_id); iv_free(&out_pos); dv_free(&out_prob);
    sv_free_ptrs(&out_call); sv_free_ptrs(&out_strand); iv_free(&out_read_pos);
    si_free(&intern);
    return R_NilValue;
  }

  // Build column vectors
  SEXP id_col     = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP pos_col    = PROTECT(Rf_allocVector(INTSXP, nrow));
  SEXP prob_col   = PROTECT(Rf_allocVector(REALSXP, nrow));
  SEXP call_col   = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP strand_col = PROTECT(Rf_allocVector(STRSXP, nrow));
  SEXP rp_col     = PROTECT(Rf_allocVector(INTSXP, nrow));

  for (int k = 0; k < nrow; k++) {
    SET_STRING_ELT(id_col, k, Rf_mkChar(out_id.data[k]));
    INTEGER(pos_col)[k] = out_pos.data[k];
    REAL(prob_col)[k] = out_prob.data[k];
    SET_STRING_ELT(call_col, k, Rf_mkChar(out_call.data[k]));
    SET_STRING_ELT(strand_col, k, Rf_mkChar(out_strand.data[k]));
    INTEGER(rp_col)[k] = out_read_pos.data[k];
  }

  SEXP cols[6];
  cols[0] = id_col;
  cols[1] = pos_col;
  cols[2] = prob_col;
  cols[3] = call_col;
  cols[4] = strand_col;
  cols[5] = rp_col;

  const char* colnames[6] = {
    "id", "pos", "probability", "call", "strand", "read_pos"
  };

  SEXP df = make_dataframe(cols, colnames, 6, nrow);

  sv_free_ptrs(&out_id); iv_free(&out_pos); dv_free(&out_prob);
  sv_free_ptrs(&out_call); sv_free_ptrs(&out_strand); iv_free(&out_read_pos);
  si_free(&intern);
  UNPROTECT(6);
  return df;
}
