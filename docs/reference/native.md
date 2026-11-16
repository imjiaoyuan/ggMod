# Native backend reference

← [Function index](README.md) · [R modules](modules.md)

The backend uses the native R C API and zlib. `RcppExports.R` is a historical
bridge filename; the package does not use Rcpp. C functions are registered
explicitly in `src/init.c` (57 registered calls in this checkout).
These entries are implementation interfaces; user code should use R wrappers.

| C module | Responsibility |
|---|---|
| [aggregate.c](../../src/aggregate.c) | Hash-based grouped call/read/count summaries and interval assignment |
| [assign.c](../../src/assign.c) | Region-to-gene/feature interval assignment and category operations |
| [bed.c](../../src/bed.c) | BED row parsing and interval metadata conversion |
| [bedmethyl.c](../../src/bedmethyl.c) | Streaming extended bedMethyl parsing and aggregate counts |
| [bigwig.c](../../src/bigwig.c) | Binary bigWig dictionary, zoom/block decode and zlib decompression |
| [cigar.c](../../src/cigar.c) | CIGAR reference mapping, aligned spans and exact CIGAR-aware depth |
| [ctparse.c](../../src/ctparse.c) | C/T and A/G conversion-state extraction from aligned sequence/MD |
| [delta.c](../../src/delta.c) | MM delta decoding and modification read positions |
| [extract.c](../../src/extract.c) | Streaming modkit extract parsing and winner/negative-call handling |
| [gmm.c](../../src/gmm.c) | One-dimensional Gaussian mixture fitting for interval bimodality |
| [gtf.c](../../src/gtf.c) | Batched GTF parsing, exon merging and transcript grouping |
| [init.c](../../src/init.c) | Explicit registered .Call symbol/arity table and DLL initialisation |
| [modparse.c](../../src/modparse.c) | MM/ML decoding, registry mapping and batched locus/segment processing |
| [motif.c](../../src/motif.c) | Motif matching and indexed-position context helpers |
| [pack.c](../../src/pack.c) | Read/annotation interval packing and per-read display preparation |
| [profile.c](../../src/profile.c) | Binned read/call frequencies and strand-aware gene-body profiles |
| [smooth.c](../../src/smooth.c) | Window kernels, convolution and sliding call summaries |
| [stats.c](../../src/stats.c) | Fisher/KS, read summaries and methylation-pattern entropy |
| [transform.c](../../src/transform.c) | Classification, coordinate ranks and call filtering/transforms |
| [tsvparse.c](../../src/tsvparse.c) | Batched cached-call/cached-position TSV decoding |
| [vcf.c](../../src/vcf.c) | Variant table parsing and allele/read comparison helpers |

Headers: `utils.h` supplies shared allocation/collection utilities,
`cigar_shared.h` supplies CIGAR logic, and `bigwig.h` declares the binary reader.

## Registered calls

| Registered symbol | Arguments | Implementation | R adapters |
|---|---|---|---|
| `C_generate_window_cpp` | 2 | [src/smooth.c](../../src/smooth.c) | `generate_window_cpp` |
| `C_smooth_np_cpp` | 3 | [src/smooth.c](../../src/smooth.c) | `smooth_np_cpp` |
| `C_parse_cigar_cpp` | 1 | [src/cigar.c](../../src/cigar.c) | `parse_cigar_cpp` |
| `C_read_to_ref_map_cpp` | 3 | [src/cigar.c](../../src/cigar.c) | `read_to_ref_map_cpp` |
| `C_deltas_to_positions_cpp` | 4 | [src/delta.c](../../src/delta.c) | `deltas_to_positions_cpp` |
| `C_parse_read_mods_cpp` | 4 | [src/modparse.c](../../src/modparse.c) | `parse_read_mods_cpp` |
| `C_pack_reads_cpp` | 2 | [src/pack.c](../../src/pack.c) | `pack_reads_cpp` |
| `C_pack_bed_annotations_cpp` | 3 | [src/pack.c](../../src/pack.c) | `pack_bed_annotations_cpp` |
| `C_slide_window_cover_cpp` | 6 | [src/pack.c](../../src/pack.c) | `slide_window_cover_cpp` |
| `C_to_mod_space` | 1 | [src/transform.c](../../src/transform.c) | `to_mod_space_cpp` |
| `C_classify_calls` | 3 | [src/transform.c](../../src/transform.c) | `classify_calls_cpp` |
| `C_build_mod_space_map` | 1 | [src/transform.c](../../src/transform.c) | `build_mod_space_map_cpp` |
| `C_filter_by_read` | 6 | [src/transform.c](../../src/transform.c) | `filter_by_read_cpp` |
| `C_calculate_bam_coverage` | 4 | [src/transform.c](../../src/transform.c) | `calculate_bam_coverage_cpp` |
| `C_read_bigwig_cpp` | 5 | [src/bigwig.c](../../src/bigwig.c) | `read_bigwig` |
| `C_bigwig_chroms` | 1 | [src/bigwig.c](../../src/bigwig.c) | `bigwig_chroms` |
| `C_mixmodel_gmm` | 4 | [src/gmm.c](../../src/gmm.c) | `mixmodel_gmm_cpp` |
| `C_batch_predict_dmr` | 6 | [src/gmm.c](../../src/gmm.c) | `batch_predict_dmr_cpp` |
| `C_parse_ct_read_chunk` | 10 | [src/ctparse.c](../../src/ctparse.c) | `parse_ct_read_chunk_cpp` |
| `C_parse_ag_read_chunk` | 10 | [src/ctparse.c](../../src/ctparse.c) | `parse_ag_read_chunk_cpp` |
| `C_slide_window` | 6 | [src/smooth.c](../../src/smooth.c) | `slide_window_cover_cpp`, `slide_window_cpp` |
| `C_cigar_ref_span_batch` | 1 | [src/cigar.c](../../src/cigar.c) | `cigar_ref_span_batch` |
| `C_cigar_depth_at` | 5 | [src/cigar.c](../../src/cigar.c) | `cigar_depth_at` |
| `C_mod_space_lookup` | 3 | [src/transform.c](../../src/transform.c) | `mod_space_lookup` |
| `C_detect_mod_names` | 1 | [src/modparse.c](../../src/modparse.c) | `detect_mod_names` |
| `C_set_mod_mapping` | 2 | [src/modparse.c](../../src/modparse.c) | `set_mod_mapping` |
| `C_find_motif_sites` | 2 | [src/motif.c](../../src/motif.c) | `find_motif_sites_cpp` |
| `C_process_locus_chunk_full` | 11 | [src/modparse.c](../../src/modparse.c) | `process_locus_chunk_full` |
| `C_process_segmeth_batch` | 12 | [src/modparse.c](../../src/modparse.c) | `process_segmeth_batch` |
| `C_assign_reads_to_intervals` | 4 | [src/assign.c](../../src/assign.c) | `assign_reads_to_intervals` |
| `C_process_composite_batch` | 11 | [src/modparse.c](../../src/modparse.c) | `process_composite_batch` |
| `C_aggregate_mod_counts` | 7 | [src/aggregate.c](../../src/aggregate.c) | `aggregate_mod_counts_cpp` |
| `C_check_variant_reads` | 7 | [src/vcf.c](../../src/vcf.c) | `check_variant_reads_cpp` |
| `C_parse_vcf_lines` | 4 | [src/vcf.c](../../src/vcf.c) | `parse_vcf_lines_cpp` |
| `C_parse_bed_lines` | 4 | [src/bed.c](../../src/bed.c) | `parse_bed_lines_cpp` |
| `C_parse_gtf_lines` | 6 | [src/gtf.c](../../src/gtf.c) | `parse_gtf_lines_cpp` |
| `C_merge_gtf_exons` | 1 | [src/gtf.c](../../src/gtf.c) | `merge_gtf_exons_cpp` |
| `C_group_gtf_transcripts` | 1 | [src/gtf.c](../../src/gtf.c) | `group_gtf_transcripts_cpp` |
| `C_sort_gtf_lines` | 1 | [src/gtf.c](../../src/gtf.c) | `sort_gtf_lines` |
| `C_find_motif_windows` | 5 | [src/motif.c](../../src/motif.c) | `find_motif_windows_cpp` |
| `C_parse_modcalls_tsv` | 1 | [src/tsvparse.c](../../src/tsvparse.c) | `parse_modcalls_tsv` |
| `C_parse_modpos_tsv` | 1 | [src/tsvparse.c](../../src/tsvparse.c) | `parse_modpos_tsv` |
| `C_parse_bedmethyl_lines` | 6 | [src/bedmethyl.c](../../src/bedmethyl.c) | `parse_bedmethyl_lines` |
| `C_parse_extract_calls_lines` | 7 | [src/extract.c](../../src/extract.c) | `parse_extract_calls_lines` |
| `C_scan_extract_file` | 7 | [src/extract.c](../../src/extract.c) | `scan_extract_file` |
| `C_mod_space_assign` | 2 | [src/transform.c](../../src/transform.c) | `mod_space_assign_cpp` |
| `C_bin_frequency` | 6 | [src/profile.c](../../src/profile.c) | `bin_frequency_cpp` |
| `C_cooccurrence_counts` | 2 | [src/profile.c](../../src/profile.c) | `cooccurrence_counts_cpp` |
| `C_read_mod_sets` | 2 | [src/profile.c](../../src/profile.c) | `read_mod_sets_cpp` |
| `C_extract_methfrac` | 4 | [src/profile.c](../../src/profile.c) | `extract_methfrac_cpp` |
| `C_prepare_per_read_data` | 7 | [src/pack.c](../../src/pack.c) | `prepare_per_read_data_cpp` |
| `C_fisher_test_batch` | 4 | [src/stats.c](../../src/stats.c) | `fisher_test_batch_cpp` |
| `C_ks_test` | 2 | [src/stats.c](../../src/stats.c) | `ks_test_cpp` |
| `C_read_mod_summary` | 3 | [src/stats.c](../../src/stats.c) | `read_mod_summary_cpp` |
| `C_metagene_bins` | 10 | [src/profile.c](../../src/profile.c) | `metagene_bins_cpp`, `metagene_bins_matrix_cpp` |
| `C_metagene_bins_matrix` | 10 | [src/profile.c](../../src/profile.c) | `metagene_bins_matrix_cpp` |
| `C_meth_entropy` | 4 | [src/stats.c](../../src/stats.c) | `meth_entropy_cpp` |

## Change contracts

Allocate/protect all R objects correctly; use Rf_error() for fatal validation.
Batch work across reads/intervals in one .Call rather than dispatching per site.
A new C entry requires implementation, registration/arity and an R wrapper.
After C changes, clean generated objects and reinstall; source loading alone
is not proof that the installed shared library contains the edit.
