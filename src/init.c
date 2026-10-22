#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

extern SEXP C_generate_window_cpp(SEXP, SEXP);
extern SEXP C_smooth_np_cpp(SEXP, SEXP, SEXP);
extern SEXP C_parse_cigar_cpp(SEXP);
extern SEXP C_read_to_ref_map_cpp(SEXP, SEXP, SEXP);
extern SEXP C_deltas_to_positions_cpp(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_parse_read_mods_cpp(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_pack_reads_cpp(SEXP, SEXP);
extern SEXP C_pack_bed_annotations_cpp(SEXP, SEXP, SEXP);
extern SEXP C_slide_window_cover_cpp(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_to_mod_space(SEXP);
extern SEXP C_classify_calls(SEXP, SEXP, SEXP);
extern SEXP C_build_mod_space_map(SEXP);
extern SEXP C_filter_by_read(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_calculate_bam_coverage(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_read_bigwig_cpp(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_bigwig_chroms(SEXP);
extern SEXP C_mixmodel_gmm(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_batch_predict_dmr(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_parse_ct_read_chunk(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_parse_ag_read_chunk(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_slide_window(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_cigar_ref_span_batch(SEXP);
extern SEXP C_cigar_depth_at(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_mod_space_lookup(SEXP, SEXP, SEXP);
extern SEXP C_detect_mod_names(SEXP);
extern SEXP C_set_mod_mapping(SEXP, SEXP);

extern SEXP C_find_motif_sites(SEXP, SEXP);
extern SEXP C_process_locus_chunk_full(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_process_segmeth_batch(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_assign_reads_to_intervals(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_process_composite_batch(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_aggregate_mod_counts(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_check_variant_reads(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_parse_vcf_lines(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_parse_bed_lines(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_parse_gtf_lines(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_merge_gtf_exons(SEXP);
extern SEXP C_group_gtf_transcripts(SEXP);
extern SEXP C_sort_gtf_lines(SEXP);
extern SEXP C_find_motif_windows(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_parse_modcalls_tsv(SEXP);
extern SEXP C_parse_modpos_tsv(SEXP);
extern SEXP C_parse_bedmethyl_lines(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_parse_extract_calls_lines(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_scan_extract_file(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_mod_space_assign(SEXP, SEXP);
extern SEXP C_bin_frequency(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_cooccurrence_counts(SEXP, SEXP);
extern SEXP C_read_mod_sets(SEXP, SEXP);
extern SEXP C_extract_methfrac(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_prepare_per_read_data(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_fisher_test_batch(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_ks_test(SEXP, SEXP);
extern SEXP C_read_mod_summary(SEXP, SEXP, SEXP);
extern SEXP C_metagene_bins(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_metagene_bins_matrix(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_meth_entropy(SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef CallEntries[] = {
  {"C_generate_window_cpp",   (DL_FUNC) &C_generate_window_cpp,   2},
  {"C_smooth_np_cpp",         (DL_FUNC) &C_smooth_np_cpp,         3},
  {"C_parse_cigar_cpp",       (DL_FUNC) &C_parse_cigar_cpp,       1},
  {"C_read_to_ref_map_cpp",   (DL_FUNC) &C_read_to_ref_map_cpp,   3},
  {"C_deltas_to_positions_cpp", (DL_FUNC) &C_deltas_to_positions_cpp, 4},
  {"C_parse_read_mods_cpp",   (DL_FUNC) &C_parse_read_mods_cpp,   4},
  {"C_pack_reads_cpp",        (DL_FUNC) &C_pack_reads_cpp,        2},
  {"C_pack_bed_annotations_cpp", (DL_FUNC) &C_pack_bed_annotations_cpp, 3},
  {"C_slide_window_cover_cpp", (DL_FUNC) &C_slide_window_cover_cpp, 6},
  {"C_to_mod_space",          (DL_FUNC) &C_to_mod_space,          1},
  {"C_classify_calls",        (DL_FUNC) &C_classify_calls,        3},
  {"C_build_mod_space_map",   (DL_FUNC) &C_build_mod_space_map,   1},
  {"C_filter_by_read",        (DL_FUNC) &C_filter_by_read,        6},
  {"C_calculate_bam_coverage", (DL_FUNC) &C_calculate_bam_coverage, 4},
  {"C_read_bigwig_cpp",       (DL_FUNC) &C_read_bigwig_cpp,       5},
  {"C_bigwig_chroms",         (DL_FUNC) &C_bigwig_chroms,         1},
  {"C_mixmodel_gmm",          (DL_FUNC) &C_mixmodel_gmm,          4},
  {"C_batch_predict_dmr",     (DL_FUNC) &C_batch_predict_dmr,     6},
  {"C_parse_ct_read_chunk",  (DL_FUNC) &C_parse_ct_read_chunk, 10},
  {"C_parse_ag_read_chunk",  (DL_FUNC) &C_parse_ag_read_chunk, 10},
  {"C_slide_window",          (DL_FUNC) &C_slide_window,          6},
  {"C_cigar_ref_span_batch",  (DL_FUNC) &C_cigar_ref_span_batch,  1},
  {"C_cigar_depth_at",        (DL_FUNC) &C_cigar_depth_at,        5},
  {"C_mod_space_lookup",      (DL_FUNC) &C_mod_space_lookup,      3},
  {"C_detect_mod_names",      (DL_FUNC) &C_detect_mod_names,      1},
  {"C_set_mod_mapping",       (DL_FUNC) &C_set_mod_mapping,       2},  {"C_find_motif_sites",      (DL_FUNC) &C_find_motif_sites,      2},
  {"C_process_locus_chunk_full", (DL_FUNC) &C_process_locus_chunk_full, 11},
  {"C_process_segmeth_batch",  (DL_FUNC) &C_process_segmeth_batch,  12},
  {"C_assign_reads_to_intervals", (DL_FUNC) &C_assign_reads_to_intervals, 4},
  {"C_process_composite_batch",(DL_FUNC) &C_process_composite_batch,11},
  {"C_aggregate_mod_counts",   (DL_FUNC) &C_aggregate_mod_counts,   7},
  {"C_check_variant_reads",    (DL_FUNC) &C_check_variant_reads,    7},
  {"C_parse_vcf_lines",        (DL_FUNC) &C_parse_vcf_lines,        4},
  {"C_parse_bed_lines",        (DL_FUNC) &C_parse_bed_lines,        4},
  {"C_parse_gtf_lines",        (DL_FUNC) &C_parse_gtf_lines,        6},
  {"C_merge_gtf_exons",        (DL_FUNC) &C_merge_gtf_exons,        1},
  {"C_group_gtf_transcripts",  (DL_FUNC) &C_group_gtf_transcripts,  1},
  {"C_sort_gtf_lines",         (DL_FUNC) &C_sort_gtf_lines,         1},
  {"C_find_motif_windows",     (DL_FUNC) &C_find_motif_windows,     5},
  {"C_parse_modcalls_tsv",     (DL_FUNC) &C_parse_modcalls_tsv,     1},
  {"C_parse_modpos_tsv",       (DL_FUNC) &C_parse_modpos_tsv,       1},
  {"C_parse_bedmethyl_lines",  (DL_FUNC) &C_parse_bedmethyl_lines,  6},
  {"C_parse_extract_calls_lines", (DL_FUNC) &C_parse_extract_calls_lines, 7},
  {"C_scan_extract_file",       (DL_FUNC) &C_scan_extract_file,       7},
  {"C_mod_space_assign",       (DL_FUNC) &C_mod_space_assign,       2},
  {"C_bin_frequency",          (DL_FUNC) &C_bin_frequency,          6},
  {"C_cooccurrence_counts",    (DL_FUNC) &C_cooccurrence_counts,    2},
  {"C_read_mod_sets",          (DL_FUNC) &C_read_mod_sets,          2},
  {"C_extract_methfrac",         (DL_FUNC) &C_extract_methfrac,         4},
  {"C_prepare_per_read_data",   (DL_FUNC) &C_prepare_per_read_data,   7},
  {"C_fisher_test_batch",       (DL_FUNC) &C_fisher_test_batch,       4},
  {"C_ks_test",                 (DL_FUNC) &C_ks_test,                 2},
  {"C_read_mod_summary",        (DL_FUNC) &C_read_mod_summary,        3},
  {"C_metagene_bins",           (DL_FUNC) &C_metagene_bins,          10},
  {"C_metagene_bins_matrix",    (DL_FUNC) &C_metagene_bins_matrix,   10},
  {"C_meth_entropy",            (DL_FUNC) &C_meth_entropy,            4},
  {NULL, NULL, 0}
};

void R_init_ggMod(DllInfo *dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
