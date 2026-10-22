# Manual .Call bindings (replaces auto-generated RcppExports.R)
# These are the R wrappers called by the rest of the package.

parse_cigar_cpp <- function(cigar) {
  .Call("C_parse_cigar_cpp", as.character(cigar), PACKAGE = "ggMod")
}

read_to_ref_map_cpp <- function(cigar, ref_start, seq_length) {
  .Call("C_read_to_ref_map_cpp", as.character(cigar),
        as.integer(ref_start), as.integer(seq_length), PACKAGE = "ggMod")
}

# CIGAR-aware depth at genomic positions (aligned blocks only; N gaps carry no
# depth). Used by calculate_bam_coverage().
cigar_depth_at <- function(cigars, starts, positions, win_start, win_end) {
  .Call("C_cigar_depth_at", as.character(cigars), as.numeric(starts),
        as.numeric(positions), as.integer(win_start), as.integer(win_end),
        PACKAGE = "ggMod")
}

deltas_to_positions_cpp <- function(seq, base, deltas, from_three_prime = FALSE) {
  .Call("C_deltas_to_positions_cpp", as.character(seq),
        as.character(base), as.integer(deltas),
        as.logical(from_three_prime), PACKAGE = "ggMod")
}

parse_read_mods_cpp <- function(seq, flag, mm_string, ml_values) {
  .Call("C_parse_read_mods_cpp", as.character(seq),
        as.integer(flag), as.character(mm_string),
        as.integer(ml_values), PACKAGE = "ggMod")
}

generate_window_cpp <- function(window_len, window = "hanning") {
  .Call("C_generate_window_cpp", as.integer(window_len),
        as.character(window), PACKAGE = "ggMod")
}

smooth_np_cpp <- function(x, window_len, window = "hanning") {
  .Call("C_smooth_np_cpp", as.numeric(x),
        as.integer(window_len), as.character(window), PACKAGE = "ggMod")
}

pack_reads_cpp <- function(starts, ends) {
  .Call("C_pack_reads_cpp", as.numeric(starts),
        as.numeric(ends), PACKAGE = "ggMod")
}

pack_bed_annotations_cpp <- function(starts, ends, region_start) {
  .Call("C_pack_bed_annotations_cpp", as.numeric(starts),
        as.numeric(ends), as.numeric(region_start), PACKAGE = "ggMod")
}

slide_window_cover_cpp <- function(locs, covers, min_loc, max_loc, width, step) {
  .Call("C_slide_window_cover_cpp", as.numeric(locs),
        as.numeric(covers), as.numeric(min_loc), as.numeric(max_loc),
        as.integer(width), as.integer(step), PACKAGE = "ggMod")
}

to_mod_space_cpp <- function(positions) {
  .Call("C_to_mod_space", as.numeric(positions), PACKAGE = "ggMod")
}

classify_calls_cpp <- function(probability, meth_thresh, can_thresh) {
  .Call("C_classify_calls", as.numeric(probability),
        as.numeric(meth_thresh), as.numeric(can_thresh), PACKAGE = "ggMod")
}

build_mod_space_map_cpp <- function(positions) {
  .Call("C_build_mod_space_map", as.numeric(positions), PACKAGE = "ggMod")
}

filter_by_read_cpp <- function(ids, calls, calls_str, min_calls, min_frac, max_frac) {
  .Call("C_filter_by_read", as.integer(ids), as.integer(calls),
        calls_str, as.numeric(min_calls), as.numeric(min_frac),
        as.numeric(max_frac), PACKAGE = "ggMod")
}

calculate_bam_coverage_cpp <- function(positions, start, end, binsize) {
  .Call("C_calculate_bam_coverage", as.numeric(positions),
        as.numeric(start), as.numeric(end), as.integer(binsize), PACKAGE = "ggMod")
}

mixmodel_gmm_cpp <- function(fracs, reg_covar = 1e-4, max_iter = 500L, tol = 1e-4) {
  .Call("C_mixmodel_gmm", as.numeric(fracs),
        as.numeric(reg_covar), as.integer(max_iter),
        as.numeric(tol), PACKAGE = "ggMod")
}

# Batched DMR prediction: fits a GMM per interval (NAs dropped) in one C call.
# Returns a numeric data.frame for intervals with a 2-component fit; is_dmr and
# string formatting are applied in R from the returned sigmetrics.
batch_predict_dmr_cpp <- function(fracs_list, interval_idx, minreads,
                                  minratio, maxoverlap, mindiff) {
  .Call("C_batch_predict_dmr", as.list(fracs_list), as.integer(interval_idx),
        as.numeric(minreads), as.numeric(minratio),
        as.numeric(maxoverlap), as.numeric(mindiff), PACKAGE = "ggMod")
}


# Batch locus chunk processing WITH CIGAR→genomic mapping.
# Returns genomic positions in the `pos` column (not read_pos).
process_locus_chunk_full <- function(qnames, seqs, flags, mm_tags, ml_tags,
                                      cigars, ref_starts,
                                      mods, meth_thresh, can_thresh,
                                      keep_ambiguous) {
  .Call("C_process_locus_chunk_full",
        as.character(qnames), as.character(seqs),
        as.integer(flags), as.character(mm_tags),
        ml_tags, as.character(cigars), as.integer(ref_starts),
        if (is.null(mods)) NULL else as.character(mods),
        as.numeric(meth_thresh), as.numeric(can_thresh),
        as.logical(keep_ambiguous),
        PACKAGE = "ggMod")
}

slide_window_cpp <- function(locs, is_mod_cum, is_can_cum, centers, width, step) {
  .Call("C_slide_window",
        as.integer(locs), as.integer(is_mod_cum),
        as.integer(is_can_cum), as.integer(centers),
        as.integer(width), as.integer(step),
        PACKAGE = "ggMod")
}

parse_ct_read_chunk_cpp <- function(qnames, seqs, quals, cigars, ref_starts,
                                     flags, mds, meth_thresh, can_thresh, min_qual) {
  .Call("C_parse_ct_read_chunk",
        as.character(qnames), as.character(seqs), quals,
        as.character(cigars), as.integer(ref_starts), as.integer(flags),
        as.character(mds),
        as.numeric(meth_thresh), as.numeric(can_thresh),
        as.integer(min_qual), PACKAGE = "ggMod")
}

parse_ag_read_chunk_cpp <- function(qnames, seqs, quals, cigars, ref_starts,
                                     flags, mds, meth_thresh, can_thresh, min_qual) {
  .Call("C_parse_ag_read_chunk",
        as.character(qnames), as.character(seqs), quals,
        as.character(cigars), as.integer(ref_starts), as.integer(flags),
        as.character(mds),
        as.numeric(meth_thresh), as.numeric(can_thresh),
        as.integer(min_qual), PACKAGE = "ggMod")
}


# Mod-space position lookup: map integer keys to numeric genomic positions.
# Returns numeric vector of positions, NA_REAL for keys not in the map.
mod_space_lookup <- function(mod_space_pos, genomic_pos, keys) {
  .Call("C_mod_space_lookup",
        as.integer(mod_space_pos), as.numeric(genomic_pos),
        as.integer(keys), PACKAGE = "ggMod")
}


# Batch detection of modification types from MM tags in a BAM chunk.
# Returns character vector of unique mod names (e.g. c("5mC", "6mA")).
detect_mod_names <- function(mm_tags) {
  .Call("C_detect_mod_names",
        as.character(mm_tags), PACKAGE = "ggMod")
}



# Fast motif-site scanning in a DNA sequence.
# Returns sorted integer vector of 1-based motif start positions.
find_motif_sites_cpp <- function(seq, motifs) {
  .Call("C_find_motif_sites",
        as.character(seq), as.character(motifs),
        PACKAGE = "ggMod")
}


# Batch segmeth: process all intervals per sample in one C call.
# Takes lists of per-interval reads (from a single batched scanBam).
# Counts are position-based: cigars_list/ref_starts_list map each call to its
# genomic position, and iv_starts/iv_ends restrict counts to in-interval calls.
# Returns data.frame with columns: interval_idx, mod_name, n_modified, n_canonical, n_reads.
process_segmeth_batch <- function(seqs_list, flags_list, mm_tags_list, ml_tags_list,
                                   cigars_list, ref_starts_list, iv_starts, iv_ends,
                                   mods, meth_thresh, can_thresh,
                                   return_per_read = FALSE) {
  # Convert DNAStringSet → character for each interval
  seqs_list <- lapply(seqs_list, as.character)
  .Call("C_process_segmeth_batch",
        seqs_list, flags_list, mm_tags_list, ml_tags_list,
        cigars_list, ref_starts_list, as.integer(iv_starts), as.integer(iv_ends),
        if (is.null(mods)) NULL else as.character(mods),
        as.numeric(meth_thresh), as.numeric(can_thresh),
        as.logical(return_per_read),
        PACKAGE = "ggMod")
}

# Batch composite TE profile extraction.
# Returns a list of per-interval data.frames, each with columns:
#   read_id, loc_rel, call_code (1=modified, -1=canonical)
process_composite_batch <- function(seqs_list, flags_list, mm_list, ml_list,
                                     cigars_list, ref_starts_list,
                                     starts, ends,
                                     mods, meth_thresh, can_thresh) {
  .Call("C_process_composite_batch",
        seqs_list, flags_list, mm_list, ml_list,
        cigars_list, ref_starts_list,
        as.integer(starts), as.integer(ends),
        if (is.null(mods)) NULL else as.character(mods),
        as.numeric(meth_thresh), as.numeric(can_thresh),
        PACKAGE = "ggMod")
}


# Aggregate per-group modification counts (chr + pos [+ mod_name])
# Returns data.frame with columns depending on which inputs are non-NULL.
aggregate_mod_counts_cpp <- function(chr = NULL, pos, mod_name = NULL,
                                      probability = NULL, read_id = NULL,
                                      call = NULL, bin_width = 1L) {
  .Call("C_aggregate_mod_counts",
        if (is.null(chr)) NULL else as.character(chr),
        as.integer(pos),
        if (is.null(mod_name)) NULL else as.character(mod_name),
        if (is.null(probability)) NULL else as.numeric(probability),
        if (is.null(read_id)) NULL else as.character(read_id),
        if (is.null(call)) NULL else as.character(call),
        as.integer(bin_width),
        PACKAGE = "ggMod")
}


# Parse VCF tab-separated lines into variant data.frame
parse_vcf_lines_cpp <- function(lines, chrom = NULL, start, end) {
  .Call("C_parse_vcf_lines",
        as.character(lines),
        if (is.null(chrom)) NULL else as.character(chrom),
        as.integer(start), as.integer(end),
        PACKAGE = "ggMod")
}


# Parse BED whitespace-separated lines into annotation data.frame
parse_bed_lines_cpp <- function(lines, chrom = NULL, region_start = NULL,
                                 region_end = NULL) {
  .Call("C_parse_bed_lines",
        as.character(lines),
        if (is.null(chrom)) NULL else as.character(chrom),
        if (is.null(region_start)) NULL else as.integer(region_start),
        if (is.null(region_end)) NULL else as.integer(region_end),
        PACKAGE = "ggMod")
}


# Parse GTF tab-separated lines with attribute extraction
parse_gtf_lines_cpp <- function(lines, chrom, region_start, region_end,
                                 genes = NULL, gtf_tag = "gene_name") {
  .Call("C_parse_gtf_lines",
        as.character(lines),
        as.character(chrom),
        as.integer(region_start), as.integer(region_end),
        if (is.null(genes)) NULL else as.character(genes),
        as.character(gtf_tag),
        PACKAGE = "ggMod")
}


# Merge overlapping exons per gene from parsed GTF data (collapse mode)
merge_gtf_exons_cpp <- function(gtf_df) {
  .Call("C_merge_gtf_exons", gtf_df, PACKAGE = "ggMod")
}

# Group exon/CDS by transcript, preserving per-transcript structure (expand mode)
group_gtf_transcripts_cpp <- function(gtf_df) {
  .Call("C_group_gtf_transcripts", gtf_df, PACKAGE = "ggMod")
}

# Classify reads by variant allele support
check_variant_reads_cpp <- function(read_ids, read_seqs, cigars, ref_starts,
                                     var_pos, var_ref, var_alt) {
  .Call("C_check_variant_reads",
        as.character(read_ids), as.character(read_seqs),
        as.character(cigars), as.integer(ref_starts),
        as.integer(var_pos), as.character(var_ref),
        as.character(var_alt),
        PACKAGE = "ggMod")
}


# Build motif-normalized windows from sorted motif sites
find_motif_windows_cpp <- function(sites, region_start, region_seq_len,
                                    max_windows = 500L,
                                    min_motifs_per_window = 1L) {
  .Call("C_find_motif_windows",
        as.integer(sites), as.integer(region_start),
        as.integer(region_seq_len), as.integer(max_windows),
        as.integer(min_motifs_per_window),
        PACKAGE = "ggMod")
}


# Parse modcalls TSV lines (tab-separated, 7 columns)
parse_modcalls_tsv <- function(lines) {
  .Call("C_parse_modcalls_tsv",
        as.character(lines),
        PACKAGE = "ggMod")
}


# Parse modpos TSV lines (tab-separated, 6 columns)
parse_modpos_tsv <- function(lines) {
  .Call("C_parse_modpos_tsv",
        as.character(lines),
        PACKAGE = "ggMod")
}


# Parse modkit pileup bedMethyl lines; filters chrom/region/mod/min-cov in C.
# Returns chr, pos(1-based), mod_code, n_modified, n_canonical, n_total,
# meth_frac, coverage (or NULL if no rows survive).
parse_bedmethyl_lines <- function(lines, chrom_filter = NULL,
                                  region_start = NULL, region_end = NULL,
                                  mod_codes = NULL, min_cov = 1L) {
  .Call("C_parse_bedmethyl_lines",
        as.character(lines),
        if (is.null(chrom_filter)) NULL else chrom_filter,
        if (is.null(region_start)) NULL else as.integer(region_start),
        if (is.null(region_end)) NULL else as.integer(region_end),
        if (is.null(mod_codes)) NULL else as.character(mod_codes),
        as.integer(min_cov),
        PACKAGE = "ggMod")
}


# Parse modkit extract calls TSV lines; filters chrom/region/code/base in C.
# col_idx: integer vector of 0-based field indices in fixed slot order
# (read_id, ref_position, chrom, alignment_start, alignment_end, call_code,
# call_prob, ref_strand, canonical_base). Returns read_id, pos(1-based),
# call_code, call_prob, aln_start, aln_end (1-based), ref_strand,
# canonical_base (or NULL if no rows survive).
parse_extract_calls_lines <- function(lines, col_idx, chrom_filter = NULL,
                                      region_start = NULL, region_end = NULL,
                                      mod_codes = NULL, canon_bases = NULL) {
  .Call("C_parse_extract_calls_lines",
        as.character(lines),
        as.integer(col_idx),
        if (is.null(chrom_filter)) NULL else chrom_filter,
        if (is.null(region_start)) NULL else as.integer(region_start),
        if (is.null(region_end)) NULL else as.integer(region_end),
        if (is.null(mod_codes)) NULL else as.character(mod_codes),
        if (is.null(canon_bases)) NULL else as.character(canon_bases),
        PACKAGE = "ggMod")
}


# Stream a modkit extract calls .gz entirely in C (zlib), filtering by
# chrom/region/codes/bases. Resolves columns by name from the header using
# field_names (EXTRACT_FIELDS slot order). Returns the same 8-column
# data.frame as parse_extract_calls_lines (or NULL if no rows survive).
scan_extract_file <- function(path, field_names, chrom_filter = NULL,
                              region_start = NULL, region_end = NULL,
                              mod_codes = NULL, canon_bases = NULL) {
  .Call("C_scan_extract_file",
        as.character(path),
        as.character(field_names),
        if (is.null(chrom_filter)) NULL else chrom_filter,
        if (is.null(region_start)) NULL else as.integer(region_start),
        if (is.null(region_end)) NULL else as.integer(region_end),
        if (is.null(mod_codes)) NULL else as.character(mod_codes),
        if (is.null(canon_bases)) NULL else as.character(canon_bases),
        PACKAGE = "ggMod")
}


# Count positions + filter by min_calls + assign dense rank (mod-space)
mod_space_assign_cpp <- function(positions, min_calls = 0L) {
  .Call("C_mod_space_assign",
        as.numeric(positions), as.integer(min_calls),
        PACKAGE = "ggMod")
}


# Bin modification positions into fixed-width windows and compute frequency
bin_frequency_cpp <- function(pos, read_id, start, end, bin_width, min_reads) {
  .Call("C_bin_frequency", as.integer(pos), as.character(read_id),
        as.integer(start), as.integer(end), as.integer(bin_width),
        as.integer(min_reads), PACKAGE = "ggMod")
}


# Count how many modification types co-occur per read
cooccurrence_counts_cpp <- function(read_id, mod_name) {
  .Call("C_cooccurrence_counts", as.character(read_id),
        as.character(mod_name), PACKAGE = "ggMod")
}


# Per-read modification combination sets: one row per distinct mod-name
# combination ("5mC+6mA") with the number of reads carrying exactly it,
# sorted by n_reads descending
read_mod_sets_cpp <- function(read_id, mod_name) {
  .Call("C_read_mod_sets", as.character(read_id),
        as.character(mod_name), PACKAGE = "ggMod")
}


# Extract per-sample methylation fraction matrix from segmeth data
extract_methfrac_cpp <- function(df, samples, mod, min_calls) {
  .Call("C_extract_methfrac", df, as.character(samples),
        as.character(mod), as.integer(min_calls), PACKAGE = "ggMod")
}

# Prepare per-read data for layer API (single .Call replacing build_segments + pack + filter)
prepare_per_read_data_cpp <- function(read_id, pos, strand, call, mod_name,
                                       probability, max_reads) {
  .Call("C_prepare_per_read_data", as.character(read_id), as.integer(pos),
        as.character(strand), as.character(call), as.character(mod_name),
        as.numeric(probability), as.integer(max_reads), PACKAGE = "ggMod")
}

# Set mod_code → mod_name mapping in C (called once at package load)
set_mod_mapping <- function(codes, names) {
  .Call("C_set_mod_mapping", as.character(codes), as.character(names), PACKAGE = "ggMod")
}

# Assign reads to genomic intervals by CIGAR-aware overlap (segmeth merged path)
assign_reads_to_intervals <- function(pos, cigar_span, iv_starts, iv_ends) {
  .Call("C_assign_reads_to_intervals",
        as.integer(pos), as.integer(cigar_span),
        as.integer(iv_starts), as.integer(iv_ends),
        PACKAGE = "ggMod")
}

# Batched two-sided Fisher exact + log2 odds ratio for 2x2 count tables
fisher_test_batch_cpp <- function(a, b, c, d) {
  .Call("C_fisher_test_batch", as.numeric(a), as.numeric(b),
        as.numeric(c), as.numeric(d), PACKAGE = "ggMod")
}

# Two-sample Kolmogorov-Smirnov test (statistic + asymptotic p-value)
ks_test_cpp <- function(x, y) {
  .Call("C_ks_test", as.numeric(x), as.numeric(y), PACKAGE = "ggMod")
}

# Per-(read, mod) modification call counters
read_mod_summary_cpp <- function(read_id, call, mod_name) {
  .Call("C_read_mod_summary", as.character(read_id), as.character(call),
        as.character(mod_name), PACKAGE = "ggMod")
}

# Gene-body +/- flank bin assignment and per-bin mod counting
metagene_bins_cpp <- function(pos, call, gene_idx, starts, ends, strands,
                              n_bins, flank_bins, up_bp, down_bp) {
  .Call("C_metagene_bins", as.integer(pos), as.character(call),
        as.integer(gene_idx), as.integer(starts), as.integer(ends),
        as.character(strands), as.integer(n_bins), as.integer(flank_bins),
        as.integer(up_bp), as.integer(down_bp), PACKAGE = "ggMod")
}

# Same binning, per gene: integer matrices n_mod/n_total [n_genes, total_bins]
metagene_bins_matrix_cpp <- function(pos, call, gene_idx, starts, ends,
                                     strands, n_bins, flank_bins, up_bp,
                                     down_bp) {
  .Call("C_metagene_bins_matrix", as.integer(pos), as.character(call),
        as.integer(gene_idx), as.integer(starts), as.integer(ends),
        as.character(strands), as.integer(n_bins), as.integer(flank_bins),
        as.integer(up_bp), as.integer(down_bp), PACKAGE = "ggMod")
}

# Methylation entropy over sliding k-site windows
meth_entropy_cpp <- function(pos, read_id, call, k) {
  .Call("C_meth_entropy", as.integer(pos), as.character(read_id),
        as.character(call), as.integer(k), PACKAGE = "ggMod")
}
