#include "utils.h"

// Reference base for one read position, advancing the MD cursor. MD is
// `<n>matches [refbase] ...` with runs of matching bases as counts, each
// mismatch as the reference base itself, and deletions as "^" + their bases.
// Match runs are consumed lazily here (zero-length runs and the leading count
// are both handled by the loop).
static char md_ref_base(const char* md, int* md_i, long* matches_left,
                        char query_base) {
  int guard = 0;
  while (guard++ < 64) {
    if (*matches_left > 0) {
      (*matches_left)--;
      return query_base;                    // match: ref == query
    }
    char c = md[*md_i];
    if (c >= '0' && c <= '9') {
      long v = 0;
      while (md[*md_i] >= '0' && md[*md_i] <= '9')
        v = v * 10 + (md[(*md_i)++] - '0');
      *matches_left = v;
      continue;
    }
    if (c == '^') {                         // deletion: no ref base of its own
      (*md_i)++;
      while (md[*md_i] != '\0' &&
             !(md[*md_i] >= '0' && md[*md_i] <= '9')) (*md_i)++;
      continue;
    }
    if (c == '\0') return query_base;        // MD exhausted: assume match
    (*md_i)++;
    return (char)toupper((unsigned char)c);  // mismatched reference base
  }
  return query_base;
}

// Inline CIGAR (+MD) to reference mapping for a single read: for every read
// position, its reference position and the reference base sitting there (upper
// case), i.e. the equivalent of pysam's get_aligned_pairs(with_seq=True) that
// its bs_parse_mm() relies on. Positions not aligned to the
// reference (insertions, clips) get NA_INTEGER / 0.
//
// Bisulfite conversion appears as an MD mismatch (the read carries T where the
// reference has C), which is exactly the signal being read, so mismatched
// positions must take their base from MD rather than from the query.
static void cigar_md_to_ref(const char* cigar, const char* md, const char* seq,
                            int seq_len, int ref_start,
                            int* ref_pos, char* ref_base) {
  for (int i = 0; i < seq_len; i++) { ref_pos[i] = NA_INTEGER; ref_base[i] = 0; }

  if (cigar == NULL || strcmp(cigar, "*") == 0) return;

  // Without a usable MD tag no reference base can be established, so the read
  // yields no calls ( skips these reads too).
  int has_md = (md != NULL && md[0] != '\0' && strcmp(md, "*") != 0 &&
                strcmp(md, "NA") != 0);
  int md_i = 0;
  long matches_left = 0;

  int read_pos = 0;
  int ref_pos_cur = ref_start;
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
        if (read_pos < seq_len) {
          ref_pos[read_pos] = ref_pos_cur;
          char qb = (char)toupper((unsigned char)seq[read_pos]);
          ref_base[read_pos] = has_md
            ? md_ref_base(md, &md_i, &matches_left, qb) : 0;
        }
        read_pos++;
        ref_pos_cur++;
      }
      break;
    case 'I': case 'S':
      read_pos += op_len;
      break;
    case 'D': case 'N':
      // Consume this deletion's reference bases from the MD "^" block.
      if (has_md) {
        while (md[md_i] >= '0' && md[md_i] <= '9') {  // safety net
          long v = 0;
          while (md[md_i] >= '0' && md[md_i] <= '9')
            v = v * 10 + (md[md_i++] - '0');
          matches_left = v;
        }
        if (md[md_i] == '^') {
          md_i++;
          for (int j = 0; j < op_len && md[md_i] != '\0'; j++) md_i++;
        }
      }
      ref_pos_cur += op_len;
      break;
    default:
      break;
    }
  }
}


SEXP C_parse_ct_read_chunk(
    SEXP qnames_, SEXP seqs_, SEXP quals_, SEXP cigars_,
    SEXP ref_starts_, SEXP flags_, SEXP mds_,
    SEXP meth_thresh_, SEXP can_thresh_, SEXP min_qual_
) {
  int N = LENGTH(seqs_);
  (void)flags_;  // strand comes from the read's own conversions, not the flag
  int has_mds = (mds_ != R_NilValue);
  // The reference side is required: every call must sit on a reference CpG
  if (TYPEOF(mds_) != STRSXP) has_mds = 0;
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
    int seq_len = (int)strlen(read_seq);

    if (seq_len < 2) continue;

    // Quality score vector for this read
    SEXP qual_el = VECTOR_ELT(quals_, i);
    int* qual = INTEGER(qual_el);
    int n_qual = LENGTH(qual_el);

    const char* md_str = NULL;
    if (has_mds) {
      SEXP md_el = STRING_ELT(mds_, i);
      if (md_el != NA_STRING) md_str = CHAR(md_el);
    }

    // Build CIGAR + MD → reference position/base arrays
    int* ref_map = (int*)malloc((size_t)seq_len * sizeof(int));
    char* ref_base = (char*)malloc((size_t)seq_len * sizeof(char));
    if (!ref_map || !ref_base) { free(ref_map); free(ref_base); continue; }
    cigar_md_to_ref(cigar_str, md_str, read_seq, seq_len, ref_start,
                    ref_map, ref_base);

    // Bisulfite/EM-seq conversion hits the cytosines on the read's OWN strand,
    // so the conversions a read carries say which base of a reference CpG its
    // own cytosine is. SEQ is stored in the reference orientation, so a
    // top-strand molecule shows reference C -> query T while a bottom-strand
    // molecule shows reference G -> query A (its own C is the one paired with
    // the reference G of the CpG). Counting both directions over the whole
    // read and taking the majority tells the two molecule classes apart even
    // though the BAM flag says nothing about them in a non-directional
    // library. Reads carrying no converted cytosine at all are read as
    // top-strand: every CpG they cover is unconverted on both strands, so only
    // the coordinate — never the state — is affected.
    int n_ct = 0, n_ga = 0;
    for (int qp = 0; qp < seq_len; qp++) {
      if (ref_map[qp] == NA_INTEGER || ref_base[qp] == 0) continue;
      char qb = (char)toupper((unsigned char)read_seq[qp]);
      if (ref_base[qp] == 'C') {
        if (qb == 'T') n_ct++;
      } else if (ref_base[qp] == 'G') {
        if (qb == 'A') n_ga++;
      }
    }
    int bottom = (n_ga > n_ct);
    const char* strand = bottom ? "-" : "+";

    // Scan for reference CpG dinucleotides (reference 'C' with an adjacent
    // reference 'G', both aligned — an MD tag is required to know the
    // reference side). The state is read off the query base of the cytosine
    // this molecule actually carries: reference C position for a top-strand
    // molecule ('C' = methylated, 'T' = converted), reference G position for a
    // bottom-strand one ('G' = methylated, 'A' = converted); anything else
    // (SNP/error) is skipped. Each call therefore lands on the cytosine it
    // describes — the CpG's two cytosines are adjacent reference positions —
    // so both strands contribute calls instead of one strand's being read as
    // permanently methylated.
    for (int qp = 0; qp < seq_len - 1; qp++) {
      if (ref_base[qp] != 'C' || ref_base[qp + 1] != 'G') continue;

      int rp = ref_map[qp];
      if (rp == NA_INTEGER) continue;
      if (ref_map[qp + 1] != rp + 1) continue;  // indel between the two bases

      int cp = bottom ? qp + 1 : qp;
      char base_qp = (char)toupper((unsigned char)read_seq[cp]);
      char mod_base = bottom ? 'G' : 'C';
      if (!bottom) {
        if (base_qp != 'C' && base_qp != 'T') continue;
      } else {
        if (base_qp != 'G' && base_qp != 'A') continue;
      }

      int qual_score = (cp < n_qual) ? qual[cp] : 0;
      if (qual_score < min_qual) continue;

      double error_prob = pow(10.0, qual_score / -10.0) * 0.5;

      double mod_prob;
      if (base_qp == mod_base) {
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
      iv_push(&out_pos, bottom ? rp + 1 : rp);
      dv_push(&out_prob, mod_prob);
      sv_push_ptr(&out_call, si_intern(&intern, call));
      sv_push_ptr(&out_strand, si_intern(&intern, strand));
      iv_push(&out_read_pos, cp + 1);
    }

    free(ref_map);
    free(ref_base);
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
