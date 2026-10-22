#!/usr/bin/env Rscript
# ggMod manual driver — user-style usage examples over the FINAL test dataset.
# Every exported function is called the way a user would call it: direct calls,
# no tryCatch, no loops. Organised by species (human / mouse), then data type.
#
# The fixtures under test/ mirror the four Zenodo data groups (see
# AGENTS.md, section Test Data):
#   * mouse H3K4me3 bigWig + MACS2 peaks + cytoBand + fake CTCF motif (GSE242515)
#   * mouse chrM strand-specific coverage bigWigs + GATC BED (lab data)
#   * human ONT dorado 2.1.2 hereditary-cancer control, barcode13/14/15 (chr2/13/17)
#   * human PacBio HG002 Revio movies Use1/Use2 (chr19) + sawfish small variants
# plus the support files those figures need: GRCh38.97 / mm10 Ensembl GTFs and
# the hg38 / mm10 reference FASTA.
#
# Usage: Rscript tests/run_test.R   (writes PDFs/TSVs under output/)
suppressPackageStartupMessages(library(ggMod))

## ---- test data, grouped by species (mirrors test/human + test/mouse) ----------
H <- list(
  gtf      = "test/human/gtf/Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz",
  fa19     = "test/human/ref/hg38_chr19.fa",
  fa17     = "test/human/ref/hg38_chr17.fa",
  cytoband = "test/human/cytoband/hg38.cytoBand.txt.gz",
  # ONT dorado 2.1.2 hereditary-cancer positive control, chr2/13/17 subset:
  # each read joins three modifications in ONE MM tag (A+a 6mA; C+h 5hmC;
  # C+m 5mC), and the three barcodes of the run form a multi-sample panel.
  ont13 = "test/human/ont_dorado/barcode13_dorado_2.1.2_5mC_5hmC_6mA_hg38_chr2_13_17_sort.bam",
  ont14 = "test/human/ont_dorado/barcode14_dorado_2.1.2_5mC_5hmC_6mA_hg38_chr2_13_17_sort.bam",
  ont15 = "test/human/ont_dorado/barcode15_dorado_2.1.2_5mC_5hmC_6mA_hg38_chr2_13_17_sort.bam",
  # PacBio HG002 Revio movies (EA260778), chr19 subsets, MM/ML + HP/PS:
  # Use1 = m84009_250920_065744_s3, Use2 = m84009_250921_121606_s3.
  pb_use1 = "test/human/pacbio/m84009_250920_065744_s3.120Gb.GRCh38.haplotagged_sort_chr19.bam",
  pb_use2 = "test/human/pacbio/pb_hg002_use2_haplotagged_chr19.bam",
  # sawfish 2.1.1 phased small variants (SNV/INDEL) for the two movies:
  # the plot_locus variant-strip fixtures
  vcf_use1 = "test/human/vcf/m84009_250920_065744_s3.120Gb.small_variants.phased.vcf.gz",
  vcf_use2 = "test/human/vcf/m84009_250921_121606_s3.120Gb.small_variants.phased.vcf.gz"
)
M <- list(
  gtf      = "test/mouse/gtf/mm10_ensembl_chr8.gtf.gz",
  gtf1     = "test/mouse/gtf/mm10_ensembl_chr1.gtf.gz",
  gtf_full = "test/mouse/gtf/mm10_ensembl_full.gtf.gz",
  cytoband = "test/mouse/cytoband/mm10.cytoBand.txt.gz",
  fa       = "test/mouse/ref/mm10_chr8.fa",
  # GSE242515 H3K4me3: three round-spermatid samples (RS2/RS4/RS8)
  bw1  = "test/mouse/bigwig/GSE242515_H3K4me3.RS2.merged.ext150.bigWig",
  bw2  = "test/mouse/bigwig/GSE242515_H3K4me3.RS4.merged.ext150.bigWig",
  bw3  = "test/mouse/bigwig/GSE242515_H3K4me3.RS8.merged.ext150.bigWig",
  # MACS2 peak calls for the same samples (chr1, mm10); 1:1 with the bigWigs
  bed1 = "test/mouse/bed/GSE242515_H3K4me3_RS2_peaks.bed",
  bed2 = "test/mouse/bed/GSE242515_H3K4me3_RS4_peaks.bed",
  bed3 = "test/mouse/bed/GSE242515_H3K4me3_RS8_peaks.bed",
  # fake CTCF sites over the Dazl locus (chr17:50277393-50295620) — the
  # motif-track fixture; a coordinate table, not a sequence scan
  motif = "test/mouse/motif/DAZL_CTCF_motif.txt",
  # strand-specific chrM coverage bigwigs (NC/Treat1 x fwd/rev), UCSC chrM
  chrm_nc_f = "test/mouse/chrm/NC_forward.bigwig",
  chrm_nc_r = "test/mouse/chrm/NC_reverse.bigwig",
  chrm_t1_f = "test/mouse/chrm/Treat1_forward.bigwig",
  chrm_t1_r = "test/mouse/chrm/Treat1_reverse.bigwig",
  # Dam (GATC) chrM tracks + the BED of every GATC motif site on mm10 chrM:
  # the circos BED-ring case (motif ticks inside the signal stack)
  chrm_gatc_f = "test/mouse/chrm/Treat2_GATC_forward.bigwig",
  chrm_gatc_r = "test/mouse/chrm/Treat2_GATC_reverse.bigwig",
  chrm_gatc_bed = "test/mouse/bed/mm10_chrM_GATC_locate.bed"
)

## regions / genes
OD_REGION <- "chr17:31278000-31338000"   # ONT walkthrough: NF1/OMG/EVI2B, ~700 reads
OD_START  <- 31278000L
OD_END    <- 31338000L
PB_REGION <- "chr19:56779437-56871371"   # PacBio walkthrough (phased)
BW_REGION <- "chr8:85000000-86000000";   BW_GENE <- "Itfg1"
BW_PEAK_REGION <- "chr1:4400000-4700000" # GSE242515 H3K4me3 peaks (chr1)
DAZL_REGION <- "chr17:50277393-50295620" # GSE242515 peaks around the Dazl gene

## guard: stop (no silent skip) if core data is missing
need <- c(H$gtf, H$fa19, H$fa17, H$cytoband, H$ont13, H$ont14, H$ont15,
          H$pb_use1, H$pb_use2, H$vcf_use1, H$vcf_use2,
          M$gtf, M$gtf1, M$gtf_full, M$cytoband, M$fa,
          M$bw1, M$bw2, M$bw3, M$bed1, M$bed2, M$bed3, M$motif,
          M$chrm_nc_f, M$chrm_nc_r, M$chrm_t1_f, M$chrm_t1_r,
          M$chrm_gatc_f, M$chrm_gatc_r, M$chrm_gatc_bed)
if (!all(file.exists(need)))
  stop("missing test data: ", paste(basename(need[!file.exists(need)]), collapse = ", "))

dir.create("output/human", recursive = TRUE, showWarnings = FALSE)
dir.create("output/mouse", recursive = TRUE, showWarnings = FALSE)

## ---- timing instrumentation (GG_MOD_RUN_TEST_TIMING=0 switches it off) -------
# Every step appends one row to output/run_test_timing.tsv:
#   * tgroup("<section>") starts a new section (the ## ---- headers below),
#   * time_step("<label>", <expr>) times one non-plot step (readers, segmeth, ...),
#   * the save_plot() wrapper times each plot's ggsave (render + write),
#   * a task callback bills every other top-level expression's own time and
#     subtracts the save_plot() work already logged on its own row, so plot
#     construction is visible separately from rendering.
# seconds is wall time (what a plot sweep is limited by), cpu_seconds user+sys
# (the same getrusage counters `time` reports, jiffy resolution: ~6 ms steps
# are 0.006-0.007 s, so sub-10 ms steps read 0). Both start AFTER R startup and
# after this file is parsed (~3 s here), so the in-script total reads lower than
# `time Rscript tests/run_test.R`; the report closes that gap with the kernel's
# own process age from /proc, printed when available. .print_timing() at the
# end prints the per-section and slowest-step summary.
.timing <- new.env(parent = emptyenv())
.timing$on    <- !identical(Sys.getenv("GG_MOD_RUN_TEST_TIMING", "1"), "0")
.timing$file  <- "output/run_test_timing.tsv"
.timing$group <- "setup"
.timing$start <- proc.time()
.timing$t0    <- Sys.time()   # wall-clock twin of $start, for comparing against
                             # an external timestamp (bash time, date, /proc)

.time_log <- function(step, secs, cpu = NA_real_) {
  step <- gsub("[\t\r\n]+", " ", step)   # one row per line, even for multi-line steps
  write.table(data.frame(group = .timing$group, step = step,
                         seconds = round(secs, 3), cpu_seconds = round(cpu, 3)),
              .timing$file, sep = "\t", row.names = FALSE, quote = FALSE,
              append = file.exists(.timing$file),
              col.names = !file.exists(.timing$file))
}

## open a new timing section (the TSV groups rows by section)
tgroup <- function(label) .timing$group <- label

## Process age from the kernel: /proc/self/stat field 22 is the process start
## time in clock ticks since boot, /proc/uptime the boot-relative now. `age` is
## seconds since fork (R startup + parse included) — the span `time`'s real
## covers; captured at timer start it also quantifies the warm-up the internal
## clock misses.
proc_age <- function() {
  if (!file.exists("/proc/self/stat")) return(NA_real_)   # non-Linux: no clock
  v <- strsplit(sub("^.*\\) ", "", readLines("/proc/self/stat", warn = FALSE)), " ")[[1]]
  started <- as.numeric(v[20]) / 100   # field 22 -> index 20 after pid+comm
  up <- as.numeric(strsplit(readLines("/proc/uptime", warn = FALSE), " ")[[1]][1])
  up - started
}
.timing$age0 <- if (.timing$on) proc_age() else NA_real_

## time one step: time_step("segmeth", run_segmeth(...))
time_step <- function(label, expr) {
  if (!.timing$on) return(eval.parent(substitute(expr)))
  t0 <- proc.time()
  on.exit({
    pt <- proc.time() - t0
    # own row, and accumulate so the task callback below does not bill the same
    # time again on the enclosing top-level expression
    .timing$step_secs <- .timing$step_secs + pt[["elapsed"]]
    .timing$step_cpu <- .timing$step_cpu + pt[["user.self"]] + pt[["sys.self"]]
    .time_log(label, pt[["elapsed"]], pt[["user.self"]] + pt[["sys.self"]])
  }, add = TRUE)
  eval.parent(substitute(expr))
}

if (.timing$on) {
  unlink(.timing$file)                    # fresh log per run
  .save_plot_timed <- save_plot
  .timing$plot_secs <- 0
  .timing$plot_cpu <- 0
  .timing$step_secs <- 0
  .timing$step_cpu <- 0
  .timing$seen_plot <- 0
  .timing$seen_step <- 0
  .timing$seen_plot_cpu <- 0
  .timing$seen_step_cpu <- 0
  save_plot <- function(plot, output, ...) {
    t0 <- proc.time()
    on.exit({
      pt <- proc.time() - t0
      .timing$plot_secs <- .timing$plot_secs + pt[["elapsed"]]
      .timing$plot_cpu <- .timing$plot_cpu + pt[["user.self"]] + pt[["sys.self"]]
      .time_log(sprintf("save_plot(%s)", basename(output)), pt[["elapsed"]],
                pt[["user.self"]] + pt[["sys.self"]])
    }, add = TRUE)
    .save_plot_timed(plot, output, ...)
  }
  .timing$last <- proc.time()
  .timing$rest_wall <- 0
  .timing$rest_cpu <- 0
  addTaskCallback(function(expr, value, ok, visible) {
    now <- proc.time()
    cpu_now <- now[["user.self"]] + now[["sys.self"]]
    prev <- .timing$last
    own <- (now[["elapsed"]] - prev[["elapsed"]]) -
           ((.timing$plot_secs - .timing$seen_plot) + (.timing$step_secs - .timing$seen_step))
    own_cpu <- cpu_now - (prev[["user.self"]] + prev[["sys.self"]]) -
               (.timing$plot_cpu - .timing$seen_plot_cpu) -
               (.timing$step_cpu - .timing$seen_step_cpu)
    .timing$last <- now
    .timing$seen_plot <- .timing$plot_secs
    .timing$seen_step <- .timing$step_secs
    .timing$seen_plot_cpu <- .timing$plot_cpu
    .timing$seen_step_cpu <- .timing$step_cpu
    if (own > 0.05) {  # skip the millisecond no-ops cluttering the report,
      .time_log(substr(paste(deparse(expr), collapse = " "), 1, 100), own, own_cpu)
    } else {           # but keep their time for the end-of-run reconciliation
      .timing$rest_wall <- .timing$rest_wall + max(own, 0)
      .timing$rest_cpu  <- .timing$rest_cpu + max(own_cpu, 0)
    }
    TRUE
  })
}

.print_timing <- function() {
  if (!.timing$on || !file.exists(.timing$file)) return(invisible(NULL))
  tm <- read.delim(.timing$file, stringsAsFactors = FALSE)
  tm$seconds <- as.numeric(tm$seconds)
  tm$cpu_seconds <- as.numeric(tm$cpu_seconds)
  pt <- proc.time() - .timing$start
  total <- pt[["elapsed"]]
  cpu <- pt[["user.self"]] + pt[["sys.self"]]
  cat(sprintf("\nTiming: %.1f s wall, %.1f s cpu over %d steps -> %s\n",
              total, cpu, nrow(tm), .timing$file))
  # what the logged rows account for; the remainder is the sub-0.05 s steps
  # (not logged, kept as running totals) plus the timer/callback bookkeeping
  cat(sprintf(paste0("  logged %.1f s / %.1f s cpu;  sub-0.05 s steps %.1f s / %.1f s cpu",
                     ";  bookkeeping %.2f s / %.2f s cpu\n"),
              sum(tm$seconds), sum(tm$cpu_seconds, na.rm = TRUE),
              .timing$rest_wall, .timing$rest_cpu,
              total - sum(tm$seconds) - .timing$rest_wall,
              cpu - sum(tm$cpu_seconds, na.rm = TRUE) - .timing$rest_cpu))
  age <- proc_age()
  if (!is.na(age))
    cat(sprintf(paste0("  whole process: %.1f s since fork (R startup + parse ",
                       "before the timer: %.1f s) -- compare with \"time\"\n"),
                age, .timing$age0))
  g <- aggregate(seconds ~ group, tm, sum)
  g <- g[order(-g$seconds), , drop = FALSE]
  cat("  by section:\n")
  for (i in seq_len(nrow(g)))
    cat(sprintf("  %8.1f s  %s\n", g$seconds[i], g$group[i]))
  tm <- tm[order(-tm$seconds), , drop = FALSE]
  cat("  slowest steps:\n")
  for (i in seq_len(min(10L, nrow(tm))))
    cat(sprintf("  %8.2f s  [%s] %s\n", tm$seconds[i], tm$group[i], tm$step[i]))
  invisible(tm)
}

# ###########################################################################
##  HUMAN  (GRCh38)
# ###########################################################################

## ---- HUMAN / ONT dorado (chr17 walkthrough, 5mC/5hmC/6mA in one MM tag) ------
# test/human/ont_dorado/ holds the hereditary-cancer positive-control run,
# subsampled to chr2/chr13/chr17. Every read joins three modifications in ONE
# MM tag (A+a 6mA; C+h 5hmC; C+m 5mC), the three barcodes of the run double as
# a multi-sample panel, and the 60 kb window holds ~700 reads. This is the
# reference fixture for locus rendering of dense, real ONT input.
tgroup("human: ONT dorado locus")
# all three modifications at once, one lane per mod
save_plot(plot_locus(H$ont13, region = OD_REGION, mods = c("5mC", "5hmC", "6mA"),
  bam_labels = "barcode13"), "output/human/locus_ont_dorado_3mod.pdf")
# canonical marks off: the faster read path for dense windows (display-only)
save_plot(plot_locus(H$ont13, region = OD_REGION, mods = c("5mC", "5hmC", "6mA"),
  show_canonical = FALSE, bam_labels = "barcode13"),
  "output/human/locus_ont_dorado_no_canonical.pdf")
# rare modification on its own (5hmC is <1% of calls on this window)
save_plot(plot_locus(H$ont13, region = OD_REGION, mods = "5hmC",
  bam_labels = "barcode13"), "output/human/locus_ont_dorado_5hmc.pdf")
# three barcodes of the same run as a multi-sample panel
save_plot(plot_locus(c(H$ont13, H$ont14, H$ont15), region = OD_REGION,
  mods = c("5mC", "5hmC", "6mA"), bam_labels = c("b13", "b14", "b15")),
  "output/human/locus_ont_dorado_3samples.pdf")
# per-modification thresholds: 6mA sits far below the CpG-calibrated 0.8
# default, so a named per-mod threshold vector is the usable spelling here
save_plot(plot_locus(H$ont13, region = OD_REGION, mods = c("5mC", "6mA"),
  meth_thresh = c("5mC" = 0.8, "6mA" = 0.3), bam_labels = "barcode13"),
  "output/human/locus_ont_dorado_thresh.pdf")
# reference-context filter: keep only CpG calls (dorado all-context models call
# every C) - needs the hg38 chr17 FASTA shipped with the dataset
save_plot(plot_locus(H$ont13, region = OD_REGION, mods = "5mC",
  ref_fasta = H$fa17, motif = "CG", bam_labels = "barcode13"),
  "output/human/locus_ont_dorado_cpg_motif.pdf")
# IUPAC motif (CHG context) and a fixed depth window on the coverage band
save_plot(plot_locus(H$ont13, region = OD_REGION, mods = "5mC",
  ref_fasta = H$fa17, motif = "CHG", motif_size = 3, show_coverage = TRUE,
  coverage_ylim = c(0, 200), bam_labels = "barcode13"),
  "output/human/locus_ont_dorado_chg_coverage.pdf")

# Read-level data frame reused by the layer API / transform / theme demos
# below (the same extraction plot_locus() runs internally).
md <- time_step("read_mod_bam(ONT barcode13, chr17)",
  read_mod_bam(H$ont13, region = OD_REGION, mods = c("5mC", "5hmC", "6mA"),
               verbose = FALSE))
cat(sprintf("ONT read table: %d calls over %d reads\n",
            nrow(md), length(unique(md$read_id))))

## ---- HUMAN / PacBio Revio (phased walkthrough, two movies) --------------------
# test/human/pacbio/ holds the HG002 Revio chr19 subsets (EA260778, 120 Gb):
# Use1 = m84009_250920_065744_s3, Use2 = m84009_250921_121606_s3, both
# haplotagged (MM/ML + HP/PS).
tgroup("human: PacBio phased")
# phase_labels in the "hp:name" spelling exercises parse_phase_labels();
# the phasediff panel takes a full ratio unit and is coloured with the
# pair's sample colour (HP1).
save_plot(plot_locus(H$pb_use1, region = PB_REGION, mods = "5mC",
  show_phased = TRUE, phase_labels = "1:Father,2:Mother",
  phase_colors = c(HP1 = "#D7301F", HP2 = "#2166AC"),
  show_phasediff = TRUE, max_reads = 100,
  panel_ratios = c(1, 4, 1, 2, 3, 3), height = 10),
  "output/human/locus_pacbio_phasediff.pdf")
# Same region, defaults everywhere (no phasediff): HP groups keep per-sample
# colours, exercising the plain --phased path.
save_plot(plot_locus(H$pb_use1, region = PB_REGION, mods = "5mC",
  show_phased = TRUE, max_reads = 80),
  "output/human/locus_pacbio_phased.pdf")
# Two Revio movies over the same region: one phased call per BAM in one
# figure (multi-sample + phased together).
save_plot(plot_locus(c(H$pb_use1, H$pb_use2),
  region = PB_REGION, mods = "5mC", show_phased = TRUE,
  bam_labels = c("Use1", "Use2"), bam_colors = c("#4C72B0", "#DD8452"),
  max_reads = 50),
  "output/human/locus_pacbio_multisample_phased.pdf")

## ---- HUMAN / PacBio variant strip (sawfish phased SNV/INDEL) -----------------
# The strip lives directly above the reads band and annotates them without
# changing them. One shared VCF renders one row (unphased); with HP/PS present
# it splits into HP1/HP2 rows.
tgroup("human: variant strip")
# shared single VCF: type palette + legend
save_plot(plot_locus(H$pb_use1, region = PB_REGION, mods = "5mC", max_reads = 40,
  vcf_file = H$vcf_use1, gtf_file = H$gtf),
  "output/human/locus_variant_strip.pdf")
# phased calls: HP1/HP2 two rows in the strip (fill = phase, shape = type)
save_plot(plot_locus(H$pb_use1, region = PB_REGION, mods = "5mC", max_reads = 40,
  vcf_file = H$vcf_use1, gtf_file = H$gtf, show_phased = TRUE),
  "output/human/locus_variant_strip_phased.pdf")
# one VCF per sample (Use1 + Use2): each movie's own calls annotate its own
# read block in the shared strip
save_plot(plot_locus(c(H$pb_use1, H$pb_use2), region = PB_REGION, mods = "5mC",
  max_reads = 40, vcf_file = c(H$vcf_use1, H$vcf_use2),
  bam_labels = c("Use1", "Use2"), gtf_file = H$gtf),
  "output/human/locus_variant_per_sample.pdf")
# NOTE: `variant_split = "<variant ID>"` splits reads into ref/alt virtual
# samples, but these sawfish calls carry no ID (VID "."), so there is nothing
# to split on here; the per-sample VCF figure above is the multi-sample case.
# type filter + per-type shape/palette (named vectors)
save_plot(plot_locus(H$pb_use1, region = PB_REGION, mods = "5mC", max_reads = 40,
  vcf_file = H$vcf_use1, variant_type = "INDEL",
  variant_shape = c(SNV = 17, INDEL = "inverted-triangle"),
  variant_palette = c(SNV = "#377EB8", INDEL = "#E41A1C")),
  "output/human/locus_variant_typed.pdf")

## ---- HUMAN / layer-composable API --------------------------------------------
tgroup("human: layer API")
prd <- prepare_per_read_data(md, "chr17", OD_START, OD_END)
cfd <- create_frequency_data(md, OD_START, OD_END)
cat(sprintf("layer API: %d reads, %d freq bins\n", prd$n_reads, nrow(cfd)))
save_plot(custom_mod_plot(md, "chr17", OD_START, OD_END) + theme_nanopre(), "output/human/layer_custom.pdf")
save_plot(ggplot2::ggplot() + layer_read_segments(prd$reads) + layer_mod_marks(prd$mods) + theme_nanopre(), "output/human/layer_build.pdf")
save_plot(ggplot2::ggplot() + layer_frequency_track(cfd, ymin = 0, ymax = 1, track_height = 1, line_color = "#377EB8", fill_color = "#377EB8"), "output/human/layer_freq_track.pdf")
save_plot(ggplot2::ggplot() + layer_smoothed_heatmap(cfd, y_base = 0, y_top = 1, na_color = "grey80", low_color = "#FFFFFF", high_color = "#E41A1C"), "output/human/layer_smoothed_heatmap.pdf")
save_plot(ggplot2::ggplot() + layer_smoothed_frequency(cfd), "output/human/layer_smoothed_freq.pdf")
save_plot(ggplot2::ggplot() + layer_raw_probability(md), "output/human/layer_raw_prob.pdf")
# BED annotations can be built in memory (no BED file needed for a composer)
bda <- pack_bed_annotations(data.frame(
  chrom = c("chr17", "chr17"), start = c(31280000, 31290000),
  end = c(31281000, 31291000), label = c("demo1", "demo2"),
  color = c("#4A90D9", "#E41A1C"), stringsAsFactors = FALSE),
  region_start = OD_START)
save_plot(ggplot2::ggplot() + layer_bed_annotations(bda, height = 0.3, show_labels = TRUE, label_size = 3), "output/human/layer_bed_annot.pdf")
save_plot(ggplot2::ggplot() + layer_coverage(calculate_bam_coverage(H$ont13, "chr17", OD_START, OD_END)) + ggplot2::theme_void(), "output/human/layer_coverage.pdf")
save_plot(ggplot2::ggplot() + layer_mod_link(build_mod_space_link_data(build_mod_space_map(md$pos), OD_START, OD_END)) + ggplot2::theme_void(), "output/human/layer_mod_link.pdf")

## ---- HUMAN / xfm-modspace (transforms + smoothing utilities) ----------------
tgroup("human: xfm-modspace")
cat(sprintf("xfm: to_mod_space -> %d positions\n", length(to_mod_space(md$pos))))
# methylation entropy (strand-split: a CpG's two positions live on different strands)
ent <- methylation_entropy(md[md$call != "ambiguous", ], k = 4, by_strand = TRUE)
cat(sprintf("entropy: %d windows, median %.3f bits (k=4, by strand)\n",
            nrow(ent), median(ent$entropy, na.rm = TRUE)))
cat(sprintf("xfm: smooth_np len=%d; generate_window dim=%s\n", length(smooth_np(1:100, 11, "hanning")), paste(dim(generate_window(11, "hanning")), collapse = "x")))
cat(sprintf("xfm: mask_meth_frac -> %d rows\n", nrow(mask_meth_frac(md, cutoff = 5))))
mmap <- build_mod_space_map(md$pos)
cat(sprintf("xfm: build_mod_space_map -> %d rows; link_data -> %d; auto ticks -> %d\n", nrow(mmap), nrow(build_mod_space_link_data(mmap, OD_START, OD_END)), length(auto_mod_space(mmap))))
cat("auto_smooth_window_size(1000):", auto_smooth_window_size(1000), "\n")
cat(sprintf("subsample_mod_space -> %d rows; mod_to_genomic -> %d mapped\n", nrow(subsample_mod_space(mmap, spacing = 5)), length(mod_to_genomic(head(mmap$mod_space_pos, 10), mmap))))

## ---- HUMAN / themes + circos -------------------------------------------------
tgroup("human: themes + circos")
save_plot(custom_mod_plot(md, "chr17", OD_START, OD_END) + theme_ggmod(), "output/human/theme_ggmod.pdf")
save_plot(custom_mod_plot(md, "chr17", OD_START, OD_END) + theme_track(), "output/human/theme_track.pdf")
save_plot(custom_mod_plot(md, "chr17", OD_START, OD_END) + theme_chrom(), "output/human/theme_chrom.pdf")
save_plot(plot_circos(H$ont13, OD_REGION, labels = "barcode13", mods = "5mC",
  gene_ring_show = TRUE, gtf_file = H$gtf,
  read_marker_size = 0.8, marker_alpha = 0.7), "output/human/circos.pdf")

# ###########################################################################
##  MOUSE  (mm10)
# ###########################################################################

## ---- MOUSE / bigWig (GSE242515 H3K4me3 RS2/RS4/RS8 over the Itfg1 locus) -----
tgroup("mouse: bigwig")
save_plot(plot_bigwig(M$bw1, region = BW_REGION, bw_labels = "RS2"), "output/mouse/bigwig_single.pdf")
save_plot(plot_bigwig(c(M$bw1, M$bw2), region = BW_REGION, bw_labels = c("RS2", "RS4"), bw_colors = c("#E41A1C", "#377EB8"), bw_alpha = 0.5, binSize = 200, baseline_width = 1.5), "output/mouse/bigwig_two_styled.pdf")
save_plot(plot_bigwig(M$bw1, region = BW_REGION, bw_labels = "RS2", bw_ht = TRUE, bw_ht_low = "#FFFFFF", bw_ht_high = "#E41A1C"), "output/mouse/bigwig_heatmap.pdf")
save_plot(plot_bigwig(c(M$bw1, M$bw2, M$bw3), region = BW_REGION, bw_labels = c("RS2", "RS4", "RS8"), back_color = TRUE, back_alpha = 0.4, y_scale = "free", bw_space = 0.3, base_size = 9), "output/mouse/bigwig_backcolor_free.pdf")
save_plot(plot_bigwig(M$bw1, region = BW_REGION, bw_labels = "RS2", bw_label_pos = "inside", bw_label_colors = "#E41A1C", show_ylim = TRUE, ylim_pos_ratio = 0.95), "output/mouse/bigwig_inside_label.pdf")
save_plot(plot_bigwig(c(M$bw1, M$bw2, M$bw3), region = BW_REGION, bw_labels = c("RS2", "RS4", "RS8"), y_scale = "fixed", ylim = c(-2, 20), bw_label_pos = "strip"), "output/mouse/bigwig_fixed_ylim.pdf")
save_plot(plot_bigwig(c(M$bw1, M$bw2, M$bw3), region = BW_REGION, bw_labels = c("RS2", "RS4", "RS8"), ylim = list(RS2 = c(0, 10), RS4 = c(0, 10), RS8 = c(0, 100))), "output/mouse/bigwig_pertrack_ylim.pdf")
save_plot(plot_bigwig(M$bw1, region = BW_REGION, bw_labels = "RS2", highlight_region = "85030000-85040000", highlight_color = "#FFE066", highlight_alpha = 0.3), "output/mouse/bigwig_highlight.pdf")
save_plot(plot_bigwig(M$bw1, region = BW_REGION, bw_labels = "RS2", gtf_file = M$gtf, gene = BW_GENE, upstream = 3000, downstream = 3000, gene_track_pos = "bottom", transcript_style = "expand"), "output/mouse/bigwig_gene.pdf")
save_plot(plot_bigwig(M$bw1, region = BW_REGION, bw_labels = "RS2", x_axis_angle = 45, x_axis_pos = "bottom", x_axis_breaks = 5, x_label = "chr8"), "output/mouse/bigwig_xaxis.pdf")
save_plot(plot_bigwig(c(M$bw1, M$bw2, M$bw3), region = BW_REGION, bw_labels = c("RS2", "RS4", "RS8"), sample_order = c("RS8", "RS4", "RS2")), "output/mouse/bigwig_sample_order.pdf")
# BED peak tracks stacked below the signal (one row per BED file, like plot_bed)
save_plot(plot_bigwig(c(M$bw1, M$bw2, M$bw3), region = BW_PEAK_REGION, bw_labels = c("RS2", "RS4", "RS8"),
  bed_files = c(M$bed1, M$bed2, M$bed3),
  bed_labels = c("RS2 peaks", "RS4 peaks", "RS8 peaks"),
  bed_height = 0.1, bed_space = 0.2,
  bed_color = c("#E41A1C", "#377EB8", "#4DAF4A")), "output/mouse/bigwig_bed_peaks.pdf")
# link arcs below the signal (link file/data.frame, per-track rows)
lk_df <- data.frame(start = c(4410000, 4490000, 4580000),
                    end = c(4490000, 4580000, 4660000),
                    value = c(1.2, 0.8, 2.4), stringsAsFactors = FALSE)
save_plot(plot_bigwig(c(M$bw1, M$bw2, M$bw3), region = BW_PEAK_REGION, bw_labels = c("RS2", "RS4", "RS8"),
  link_files = lk_df, link_labels = "loops", link_color_col = "value",
  link_palette = c("#440154", "#FDE725"), link_linewidth = 0.8,
  link_linetype = "dashed", link_arc_height = 0.4, link_space = 0.2),
  "output/mouse/bigwig_link.pdf")
# RNA expression heatmap beside the tracks (rows = samples; right by default)
ht_expr <- data.frame(
  row.names = c("RS2", "RS4", "RS8"),
  geneA = c(1.2, -0.5, 2.1), geneB = c(-1.8, 0.3, 1.1),
  geneC = c(0.4, 1.9, -2.0), geneD = c(0.9, -1.2, 0.6))
save_plot(plot_bigwig(c(M$bw1, M$bw2, M$bw3), region = BW_PEAK_REGION, bw_labels = c("RS2", "RS4", "RS8"),
  ht_matrix = ht_expr, ht_color = c("blue", "red"),
  ht_color_range = c(-2, 0, 2), ht_scale = "row", ht_pos = "right"),
  "output/mouse/bigwig_ht_heatmap.pdf")
save_plot(plot_bigwig(c(M$bw1, M$bw2, M$bw3), region = BW_PEAK_REGION, bw_labels = c("RS2", "RS4", "RS8"),
  ht_matrix = ht_expr, ht_pos = "left"),
  "output/mouse/bigwig_ht_heatmap_left.pdf")
# theme variants + grid control (grid defaults off -> clean blank background, like classic)
save_plot(plot_bigwig(c(M$bw1, M$bw2, M$bw3), region = BW_REGION, bw_labels = c("RS2", "RS4", "RS8"), theme = "bw"), "output/mouse/bigwig_theme_bw.pdf")
save_plot(plot_bigwig(c(M$bw1, M$bw2, M$bw3), region = BW_REGION, bw_labels = c("RS2", "RS4", "RS8"), theme = "bw", grid = TRUE), "output/mouse/bigwig_theme_bw_grid.pdf")
# multi-colour track labels (per-track bw_label_colors; left margin auto-widens for strip)
save_plot(plot_bigwig(c(M$bw1, M$bw2, M$bw3), region = BW_REGION, bw_labels = c("RS2", "RS4", "RS8"), bw_label_pos = "strip", bw_label_colors = c("#E41A1C", "#377EB8", "#4DAF4A")), "output/mouse/bigwig_multicolor_strip.pdf")
save_plot(plot_bigwig(c(M$bw1, M$bw2, M$bw3), region = BW_REGION, bw_labels = c("RS2", "RS4", "RS8"), bw_label_pos = "inside", bw_label_colors = c("#E41A1C", "#377EB8", "#4DAF4A")), "output/mouse/bigwig_multicolor_inside.pdf")
# x_label_pos: "top" promotes x_label to a centred title and drops the region subtitle; "none" hides it
save_plot(plot_bigwig(c(M$bw1, M$bw2, M$bw3), region = BW_REGION, bw_labels = c("RS2", "RS4", "RS8"), theme = "bw", x_label = paste0(BW_REGION, "  H3K4me3"), x_label_pos = "top", bw_label_colors = c("#E41A1C", "#377EB8", "#4DAF4A")), "output/mouse/bigwig_xlabel_top.pdf")
save_plot(plot_bigwig(M$bw1, region = BW_REGION, bw_labels = "RS2", theme = "bw", x_label_pos = "none"), "output/mouse/bigwig_xlabel_none.pdf")
# grid (multi-region / multi-gene)
save_plot(plot_bigwig_grid(regions = c("chr8:84200000-84400000", BW_REGION), bw_files = c(M$bw1, M$bw2), bw_labels = c("RS2", "RS4"), ncol = 2, facet_yscale = "free", region_colors = c("#E41A1C", "#377EB8")), "output/mouse/bigwig_grid_region.pdf")
save_plot(plot_bigwig_grid(genes = c("Itfg1", "Phkb", "Trir"), gtf_file = M$gtf, bw_files = c(M$bw1, M$bw2, M$bw3), bw_labels = c("RS2", "RS4", "RS8"), ncol = 3, upstream = 5000, downstream = 5000), "output/mouse/bigwig_grid_gene.pdf")
# chr_axis: ideogram (whole-chromosome cytoband strip, red window frame), ticks above
save_plot(plot_bigwig(c(M$bw1, M$bw2), region = BW_REGION, bw_labels = c("RS2", "RS4"),
  gtf_file = M$gtf,
  chr_axis = "ideogram", cytoband_file = M$cytoband), "output/mouse/bigwig_chr_axis_ideogram.pdf")
save_plot(plot_bigwig(M$bw1, region = BW_REGION, bw_labels = "RS2",
  chr_axis = "ideogram", cytoband_file = M$cytoband,
  chr_ticklabels_pos = "above"), "output/mouse/bigwig_chr_axis_ticks_above.pdf")

## ---- MOUSE / circos bigwig (chrM rings; UCSC chrM vs Ensembl MT bridged) ----
tgroup("mouse: circos bigwig")
# strand-specific coverage: forward blue, reverse red; per-ring scale
save_plot(plot_circos_bigwig(c(M$chrm_nc_f, M$chrm_nc_r, M$chrm_t1_f, M$chrm_t1_r),
  region = "chrM:1-16299", labels = c("NC fwd", "NC rev", "Treat1 fwd", "Treat1 rev"),
  colors = c("#3B6FB6", "#D64550", "#3B6FB6", "#D64550"),
  gtf_file = M$gtf_full, bw_label_pos = "radial"), "output/mouse/circos_bigwig_chrm.pdf")
# line rings on a shared scale, labels stacked in the centre, wider gaps
save_plot(plot_circos_bigwig(c(M$chrm_nc_f, M$chrm_nc_r, M$chrm_t1_f, M$chrm_t1_r),
  region = "chrM:1-16299", labels = c("NC fwd", "NC rev", "Treat1 fwd", "Treat1 rev"),
  colors = c("#3B6FB6", "#D64550", "#3B6FB6", "#D64550"),
  track_type = "line", shared_scale = TRUE, ring_gap = 0.8,
  gtf_file = M$gtf_full, bw_label_pos = "center"), "output/mouse/circos_bigwig_line.pdf")
# Dam/GATC: signal rings + the GATC motif BED as an innermost tick ring
save_plot(plot_circos_bigwig(c(M$chrm_gatc_f, M$chrm_gatc_r),
  region = "chrM:1-16299", bw_labels = c("GATC fwd", "GATC rev"),
  bw_colors = c("#D64550", "#3B6FB6"),
  gtf_file = M$gtf_full, bed_files = M$chrm_gatc_bed, bed_labels = "GATC",
  bw_label_pos = "radial"), "output/mouse/circos_bigwig_gatc_bed.pdf")

# motif track: the shipped fake CTCF sites over the Dazl locus (chr17) - a
# coordinate table, drawn under the signal with directional glyphs
save_plot(plot_bigwig(M$bw1, region = DAZL_REGION, bw_labels = "RS2",
  gtf_file = M$gtf_full, motif_files = M$motif,
  motif_labels = "CTCF (fake)"), "output/mouse/bigwig_motif_dazl.pdf")
# motif + whole-chromosome ideogram strip in one figure
save_plot(plot_bigwig(c(M$bw1, M$bw2, M$bw3), region = DAZL_REGION,
  bw_labels = c("RS2", "RS4", "RS8"), gtf_file = M$gtf_full,
  motif_files = M$motif, chr_axis = "ideogram",
  cytoband_file = M$cytoband), "output/mouse/bigwig_motif_dazl_chr_axis.pdf")

cat("Done. Outputs under output/{human,mouse}/\n")
.print_timing()
