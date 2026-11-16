# Shared local/synthetic inputs for the function reference examples.
# Run from the repository root: source("docs/reference-data.R").
source("docs/example-data.R")
ref_output <- "output/docs/reference"
dir.create(ref_output, recursive = TRUE, showWarnings = FALSE)
md_all <- read_mod_bam(bam, region = region, max_reads = 200,
                       mods = c("5mC", "5hmC", "6mA"),
                       keep_ambiguous = TRUE, verbose = FALSE)
md <- md_all[md_all$call != "ambiguous", , drop = FALSE]
md <- md[md$pos >= 31278000L & md$pos <= 31338000L, , drop = FALSE]
md5 <- md[md$mod_name == "5mC", , drop = FALSE]
genes <- load_gtf_genes(gtf, "chr17", 31278000, 31338000)
starts <- seq(31278000L, 31337000L, by = 1000L)
interval_bed <- file.path(ref_output, "intervals.bed")
write.table(data.frame("chr17", starts - 1L, starts + 999L,
                        rep(c("A", "B"), length.out = length(starts))),
            interval_bed, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
segs <- run_segmeth(c(ont_b13, ont_b14), interval_bed,
                    labels = c("sample1", "sample2"), mods = "5mC", verbose = FALSE)
dmr <- dmr_test(segs, "sample1", "sample2")
region_df <- data.frame(chrom = "chr17", start = starts, end = starts + 999L)
annot <- annotate_regions(region_df, gtf_file = gtf, verbose = FALSE)
# Alternating intervals are a rendering/demo subset, not biological DMR targets.
target_annot <- annot[seq(1L, nrow(annot), by = 2L), , drop = FALSE]
feature_enrichment <- enrich_features(target_annot, annot)
mod_map <- build_mod_space_map(md5$pos)
modcalls_path <- file.path(ref_output, "sample.modcalls")
modpos_path <- file.path(ref_output, "sample.modpos")
write_modcalls(md5, modcalls_path)
mp <- summarize_mod_positions(md5)
mp$meth_frac <- with(mp, ifelse(n_calls > 0, n_mod / n_calls, NA_real_))
write_modpos(mp, modpos_path)
bed <- read_bed_annotations(mouse_peaks[1], "chr1", 4400000, 4700000)
packed_bed <- pack_bed_annotations(bed, 4400000)
prepared <- prepare_per_read_data(md5, "chr17", 31278000, 31338000, max_reads = 30)
frequency <- create_frequency_data(md5, 31278000, 31338000, bin_width = 1000)
# Synthetic coordinates test the track API without implying a loop experiment.
links <- data.frame(start = c(31280000, 31300000), end = c(31300000, 31320000))
coverage <- data.frame(pos = seq(31278000, 31338000, length.out = 10), count = 1:10)
call_codes <- data.frame(orig_loc = 1:20, call_code = rep(c(-1L, 1L), 10))
base_plot <- ggplot2::ggplot()
