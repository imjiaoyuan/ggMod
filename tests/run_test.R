#!/usr/bin/env Rscript
# ggMod manual driver — comprehensive, user-style usage examples.
# Every exported function is called the way a user would call it: direct calls,
# no tryCatch, no loops. Organised by species (human / mouse), then data type.
# Usage: Rscript tests/run_test.R   (writes PDFs/TSVs under output/)
suppressPackageStartupMessages(library(ggMod))

## ---- test data, grouped by species (mirrors test/human + test/mouse) ----------
H <- list(
  bam     = "test/human/dna_bam/MCF7_ATCC.modification_tags.caps_MM_ML.bam",
  ct      = "test/human/dna_bam/NA12878.EMSEQ.GAPDH.bam",
  gtf     = "test/human/gtf/Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz",
  bed     = "test/human/bed/MCF7.example.segments.bed",
  fa      = "test/human/ref/hg38_chr19.fa",
  vcf     = "inst/extdata/variants.vcf.gz",
  rna_bam = "test/human/rna_bam/HG002_barcode01_reads.bam",
  rna_bm  = "test/human/bedmethyl/HG002_barcode01.mods.bedmethyl.gz",
  rna_bw  = "test/human/bigwig/HG002_barcode01.mods.m6A.bw",
  cytoband = "test/human/cytoband/hg38.cytoBand.txt.gz",
  # PacBio open dataset, HG002 GRCh38 haplotagged chr19 subsets: the 2022
  # CpG methylation release (MM/Ml + HP/PS) and two Revio movies
  # (MM/ML + HP/PS) usable as
  # multi-sample phased input
  pb_hg002 = "test/human/pacbio/Pacbio_HG002_GRCh38_haplotagged_sort_chr19.bam",
  pb_use1  = "test/human/pacbio/pb_hg002_use1_haplotagged_chr19.bam",
  pb_use2  = "test/human/pacbio/pb_hg002_use2_haplotagged_chr19.bam",
  # EA260778 Revio (RAVEN-D-1-120Gb) haplotagged chr19 BAM + sawfish 2.1.1
  # calls: structural (BND/DEL/DUP/INS/INV) and small (SNV/INDEL) variants,
  # both phased — the plot_locus variant-strip fixtures
  raven    = "test/human/pacbio/m84009_250920_065744_s3.120Gb.GRCh38.haplotagged_sort_chr19.bam",
  raven_sv = "test/human/vcf/m84009_250920_065744_s3.120Gb.structural_variants.phased.vcf.gz",
  raven_sm = "test/human/vcf/m84009_250920_065744_s3.120Gb.small_variants.phased.vcf.gz",
  # ONT dorado 2.1.2 hereditary-cancer positive control, chr2/13/17 subset:
  # each read joins three modifications in ONE MM tag (A+a 6mA; C+h 5hmC;
  # C+m 5mC), and the three barcodes of the run form a multi-sample panel
  ont13 = "test/human/ont_dorado/barcode13_dorado_2.1.2_5mC_5hmC_6mA_hg38_chr2_13_17_sort.bam",
  ont14 = "test/human/ont_dorado/barcode14_dorado_2.1.2_5mC_5hmC_6mA_hg38_chr2_13_17_sort.bam",
  ont15 = "test/human/ont_dorado/barcode15_dorado_2.1.2_5mC_5hmC_6mA_hg38_chr2_13_17_sort.bam"
)
M <- list(
  nc   = "test/mouse/dna_bam/Mouse_PTFE_NC_dorado_1.0.2_5mC_5hmC_6mA_model_align_mm10_sort_Agrp_gene.bam",
  ptfe = "test/mouse/dna_bam/Mouse_PTFE_400_merge_dorado_1.0.2_5mC_5hmC_6mA_model_align_mm10_sort_Agrp_gene.bam",
  ig_nc = "test/mouse/dna_bam/Mouse_NC_dorado_5mC_5hmC_6mA_model_interest_genes_sort.bam",
  ig_t1 = "test/mouse/dna_bam/Mouse_Treat1_dorado_5mC_5hmC_6mA_model_interest_genes_sort.bam",
  ig_t2 = "test/mouse/dna_bam/Mouse_Treat2_dorado_5mC_5hmC_6mA_model_interest_genes_sort.bam",
  gtf  = "test/mouse/gtf/mm10_ensembl_chr8.gtf.gz",
  gtf1 = "test/mouse/gtf/mm10_ensembl_chr1.gtf.gz",
  gtf_full = "test/mouse/gtf/mm10_ensembl_full.gtf.gz",
  cytoband = "test/mouse/cytoband/mm10.cytoBand.txt.gz",
  ig_bed = "test/mouse/bed/interest_genes.bed",
  fa   = "test/mouse/ref/mm10_chr8.fa",
  bw1  = "test/mouse/bigwig/GSE242515_H3K4me3.RS2.merged.ext150.bigWig",
  bw2  = "test/mouse/bigwig/GSE242515_H3K4me3.RS4.merged.ext150.bigWig",
  bw3  = "test/mouse/bigwig/GSE242515_H3K4me3.RS8.merged.ext150.bigWig",
  # MACS2 peak calls for the same GSE242515 samples (chr1, mm10); each file
  # pairs 1:1 with the bigwig of the same sample (RS2/RS4/RS8)
  bed1 = "test/mouse/bed/GSE242515_H3K4me3_RS2_peaks.bed",
  bed2 = "test/mouse/bed/GSE242515_H3K4me3_RS4_peaks.bed",
  bed3 = "test/mouse/bed/GSE242515_H3K4me3_RS8_peaks.bed",
  bm_nc = "test/mouse/bedmethyl/Mouse_NC_dorado_1.0.2_5mC_5hmC_6mA_model_chr1_modkit_pileup_bedMethyl.gz",
  bm_t1 = "test/mouse/bedmethyl/Mouse_Treat1_dorado_1.0.2_5mC_5hmC_6mA_model_chr1_modkit_pileup_bedMethyl.gz",
  bm_t2 = "test/mouse/bedmethyl/Mouse_Treat2_dorado_1.0.2_5mC_5hmC_6mA_model_chr1_modkit_pileup_bedMethyl.gz",
  # interest-gene modkit outputs (Mouse_hypothalamus_modkit.zip): pileup +
  # extract calls over 25 hypothalamus genes, 3 samples
  bm2_nc = "test/mouse/modkit_pileup/Mouse_NC_dorado_5mC_5hmC_6mA_model_interest_genes_modkit_pileup_bedMethyl.gz",
  bm2_t1 = "test/mouse/modkit_pileup/Mouse_Treat1_dorado_5mC_5hmC_6mA_model_interest_genes_modkit_pileup_bedMethyl.gz",
  ex_nc  = "test/mouse/modkit_extract_calls/Mouse_NC_dorado_5mC_5hmC_6mA_model_interest_genes_modkit_extract_calls_txt.gz",
  ex_t1  = "test/mouse/modkit_extract_calls/Mouse_Treat1_dorado_5mC_5hmC_6mA_model_interest_genes_modkit_extract_calls_txt.gz",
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
# Zebrafish GRCz11 RNA/PacBio brain-testis pools (AB/TU strains). The RNA files
# keep ~1800 sequences behind a multi-leaf chrom B+ tree (KZ alt scaffolds),
# the PacBio files a single leaf — the two layouts the bigwig parser must both
# walk correctly.
Z <- list(
  rna_ab = "test/zebrafish/bigwig/AB_Brain_Testis_pool_align_GRCz11_genome_uniq.sort.bigwig",
  rna_tu = "test/zebrafish/bigwig/TU_Brain_Testis_pool_align_GRCz11_genome_uniq.sort.bigwig",
  pb_ab  = "test/zebrafish/bigwig/AB_Brain_Testis_pool_Pacbio_align_GRCz11_sort.bigwig",
  pb_tu  = "test/zebrafish/bigwig/TU_Brain_Testis_pool_Pacbio_align_GRCz11_sort.bigwig"
)
## MCF7 vendor comparison (lowercase Mm/Ml tags — exercises tag coalescing)
H2 <- list(
  atcc  = "test/human/dna_bam/MCF7_ATCC.modification_tags.bam",
  ecacc = "test/human/dna_bam/MCF7_ECACC.modification_tags.bam"
)

## regions / genes
H_REGION   <- "chr19:56172382-56187168"; H_GENE <- "GALP"
CT_REGION  <- "chr12:6517169-6555718"
RNA_REGION <- "chr1:2220000-2330000";    RNA_GENE <- "SKI"
M_REGION   <- "chr8:105535000-105650000"; M_GENE <- "Agrp"
BW_REGION  <- "chr8:85000000-86000000";   BW_GENE <- "Itfg1"
BW_PEAK_REGION <- "chr1:4400000-4700000"  # GSE242515 H3K4me3 peaks (chr1)
BM_REGION  <- "chr1:4485000-4500000";     BM_GENE <- "Sox17"
EX_REGION  <- "chr16:23884573-23895958";  EX_GENE <- "Sst"
OD_REGION  <- "chr17:31278000-31338000"   # ONT dorado 60 kb walkthrough, ~700 reads
ZF_REGION  <- "chr18:1-17000"

## guard: stop (no silent skip) if core data is missing
need <- c(H$bam, H$ct, H$gtf, H$bed, H$fa, H$rna_bam, H$rna_bm, H$rna_bw,
          M$nc, M$ptfe, M$gtf, M$gtf1, M$bw1, M$bw2, M$bw3, M$bm_nc, M$bm_t1,
          H2$atcc, H2$ecacc, M$ig_nc, M$ig_t1, M$ig_t2, M$gtf_full, M$ig_bed,
          M$chrm_nc_f, M$chrm_nc_r, M$chrm_t1_f, M$chrm_t1_r,
          M$chrm_gatc_f, M$chrm_gatc_r, M$chrm_gatc_bed,
          Z$rna_ab, Z$rna_tu, Z$pb_ab, Z$pb_tu, H$pb_hg002, H$pb_use1, H$pb_use2,
          H$raven, H$raven_sv, H$raven_sm, H$ont13, H$ont14, H$ont15)
if (!all(file.exists(need)))
  stop("missing test data: ", paste(basename(need[!file.exists(need)]), collapse = ", "))

dir.create("output/human", recursive = TRUE, showWarnings = FALSE)
dir.create("output/mouse", recursive = TRUE, showWarnings = FALSE)
dir.create("output/zebrafish", recursive = TRUE, showWarnings = FALSE)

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

## ---- HUMAN / DNA BAM : plot_locus (broad parameter sweep) --------------------
tgroup("human: locus sweep")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", bam_labels = "MCF7"), "output/human/locus_basic.pdf")
# multi-mod single-sample: mods stack into separate lanes (one backbone block per mod)
save_plot(plot_locus(H$bam, region = H_REGION, mods = c("5mC", "5hmC"), bam_labels = "MCF7"), "output/human/locus_multimod_lanes.pdf")
# 3 mods (mouse 5mC/5hmC/6mA) — three lanes
save_plot(plot_locus(M$nc, region = M_REGION, mods = c("5mC", "5hmC", "6mA"), gtf_file = M$gtf, bam_labels = "NC"), "output/mouse/locus_multimod_3lane.pdf")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", meth_thresh = 0.9, can_thresh = 0.95, bam_labels = "MCF7"), "output/human/locus_thresh.pdf")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", show_canonical = FALSE, bam_labels = "MCF7"), "output/human/locus_no_canonical.pdf")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", show_mod_prob = TRUE, bam_labels = "MCF7"), "output/human/locus_raw_stat.pdf")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", show_mod_link = FALSE, show_meth_smooth = FALSE, bam_labels = "MCF7"), "output/human/locus_no_link_smooth.pdf")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", show_meth_heatmap = TRUE, bam_labels = "MCF7"), "output/human/locus_heatmap.pdf")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", panel_ratios = c(1, 4, 2, 1.5), panel_label_size = 5, bam_labels = "MCF7"), "output/human/locus_panel_ratios.pdf")
# read + mark styling
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", read_marker_shape = "triangle", read_marker_size = 1.2, read_marker_alpha = 0.8, bam_labels = "MCF7"), "output/human/locus_marks_triangle.pdf")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", meth_shape = 17, unmeth_shape = 1, meth_fill = "#D62728", unmeth_alpha = 0.5, bam_labels = "MCF7"), "output/human/locus_mark_colors.pdf")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", read_linewidth = 0.6, read_line_alpha = 0.7, read_line_type = "dotted", read_line_color = "#444444", show_read_lines = TRUE, bam_labels = "MCF7"), "output/human/locus_read_style.pdf")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", bam_labels = "MCF7"), "output/human/locus_sample_box.pdf")
# accessible-chromatin newstyle
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", read_newstyle = TRUE, newstyle_meth_fill = "#E41A1C", newstyle_unmeth_fill = "#377EB8", newstyle_mark_size = 2.5, newstyle_mark_alpha = 0.9, newstyle_meth_shape = 19, newstyle_unmeth_shape = 1, bam_labels = "MCF7"), "output/human/locus_newstyle.pdf")
# smoothing / masking
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", smooth_func = "hanning", smooth_window_size = 300, smooth_window_step = 50, smooth_line_alpha = 0.8, smooth_linewidth = 1.2, bam_labels = "MCF7"), "output/human/locus_smooth.pdf")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", nomask = TRUE, mask_cutoff = 5, min_mods_coverage = 3, bam_labels = "MCF7"), "output/human/locus_mask.pdf")
# gene model — the new browser-style renderer (white open chevrons on CDS, unified colour)
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", gtf_file = H$gtf, gene_show = H_GENE, exon_height = 0.6, utr_height_ratio = 0.4, exon_color = "#2E7D32", exon_color_by = "gene_name", intron_width = 0.5, arrow_size = 0.4, arrow_type = "open", arrow_height_ratio = 0.8, gene_palette = "Set2", gene_color = "#555555", transcript_style = "expand", gene_label = "gene_name", hide_gene_labels = FALSE, bam_labels = "MCF7"), "output/human/locus_gene_full.pdf")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", gtf_file = H$gtf, transcript_style = "collapse", bam_labels = "MCF7"), "output/human/locus_gene_collapse.pdf")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", gtf_file = H$gtf, gene_show = H_GENE, transcript_style = "expand", transcript_show = "GALP-201", arrow_type = "closed", arrow_color = "red", arrow_size = 1.2, bam_labels = "MCF7"), "output/human/locus_gene_show_isoform.pdf")
# highlight (character VECTOR of two regions) + x-axis zoom
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", highlight_regions = c("chr19:56178000-56180000", "chr19:56181000-56182000"), highlight_alpha = 0.25, highlight_color = "#FFC107", x_axis_limits = c(56175000, 56184000), x_axis_breaks = 6, x_axis_label = "chr19", x_axis_label_size = 9, x_axis_text_size = 7, x_axis_text_angle = 30, x_axis_pos = "bottom", bam_labels = "MCF7"), "output/human/locus_highlight_xlim.pdf")
# coverage panel (opt-in): per-bin depth stems (bar style, gxh 26-10-11)
# variant 1: per-sample coverage from the sample BAMs themselves (no plot_coverage)
save_plot(plot_locus(c(M$ig_nc, M$ig_t1, M$ig_t2), region = "chr12:3949951-3965642", mods = "5mC",
  bam_labels = c("NC", "Treat1", "Treat2"), bam_colors = c("#4DAF4A", "#E41A1C", "#377EB8"),
  gtf_file = M$gtf_full, gene_show = "Pomc", read_line_color = NULL,
  show_coverage = TRUE, coverage_nbins = 100), "output/mouse/interest_Pomc_coverage.pdf")
# variant 2: single external BAM coverage (area+line), log-transformed, fixed axis + colour + palette
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", coverage_bams = H$bam, show_coverage = TRUE,
  coverage_ylim_log = TRUE, coverage_nbins = 200,
  coverage_ylim = 0, bam_labels = "MCF7"),
  "output/human/locus_coverage.pdf")
# variant 3: coverage with log scale + y-range clamp + finer bins
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", show_coverage = TRUE, coverage_ylim_log = TRUE,
  coverage_nbins = 500, coverage_ylim = c(0, 5),
  bam_labels = "MCF7"), "output/human/locus_coverage_log_clamp.pdf")
# BED annotation track
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", bed_file = H$bed, bed_label = TRUE, bam_labels = "MCF7"), "output/human/locus_bed_annot.pdf")
# Reference-context (motif) filtering: keep only calls whose CpG/CHG context
# matches the reference. Also exercises the check_motif() path end to end.
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", ref_fasta = H$fa, motif = "CG", motif_size = 2, bam_labels = "MCF7"), "output/human/locus_motif_CG.pdf")
# IUPAC motif filter (CHG context for 5mC)
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", ref_fasta = H$fa, motif = "CHG", bam_labels = "MCF7"), "output/human/locus_motif_CHG.pdf")
cat(sprintf("expand_motif: DRACH -> %d literal 5-mers; resolve_motif(m6A) -> %s\n",
            length(expand_motif("DRACH")), resolve_motif("m6A")))
# theme variants (explicit, one call each)
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", theme = "classic",  bam_labels = "MCF7"), "output/human/locus_theme_classic.pdf")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", theme = "bw",       bam_labels = "MCF7"), "output/human/locus_theme_bw.pdf")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", theme = "minimal",  bam_labels = "MCF7"), "output/human/locus_theme_minimal.pdf")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", theme = "dark",     bam_labels = "MCF7"), "output/human/locus_theme_dark.pdf")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", theme = "light",    bam_labels = "MCF7"), "output/human/locus_theme_light.pdf")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", theme = "void",     bam_labels = "MCF7"), "output/human/locus_theme_void.pdf")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", theme = "nanopre",  bam_labels = "MCF7"), "output/human/locus_theme_nanopre.pdf")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", theme = "track",    bam_labels = "MCF7"), "output/human/locus_theme_track.pdf")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", theme = "chrom",    bam_labels = "MCF7"), "output/human/locus_theme_chrom.pdf")

## ---- smooth_window_size: prove the parameter is wired and effective ----
tgroup("human: smooth_window_size")
## (the dead --sliding-window-size flag was removed; the live flag is
##  --smooth-window-size (mod-call-space window width):
##  mod-call-space window width — larger value => smoother curve)
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", smooth_window_size = 5L, bam_labels = "MCF7"),   "output/human/locus_smooth_w5.pdf")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", smooth_window_size = 300L, bam_labels = "MCF7"),  "output/human/locus_smooth_w300.pdf")
# CLI form — exercises the --smooth-window-size flag end-to-end through ggMod_cli
ggMod_cli(c(H$bam, H_REGION, "--mods", "5mC", "--smooth-window-size", "200", "--output", "output/human/cli_smooth_window.pdf"))
# quantitative effect: roughness of the smoothed track must drop with a larger window
{
.smooth_roughness <- function(sw) {
  p <- plot_locus(H$bam, region = H_REGION, mods = "5mC", smooth_window_size = sw, output = NULL)
  pl <- if (inherits(p, "patchwork")) c(list(p), p$patches$plots) else list(p)
  for (g in pl) if (inherits(g, "ggplot")) for (l in g$layers) {
    d <- l$data
    if (is.data.frame(d) && all(c("genomic_pos","meth_frac") %in% names(d)) && nrow(d) > 10) {
      x <- d$meth_frac[!is.na(d$meth_frac)]
      return(mean(abs(diff(x))))
    }
  }
  NA_real_
}
.r5 <- .smooth_roughness(5L); .r300 <- .smooth_roughness(300L)
cat(sprintf("smooth_window_size effect: roughness sw=5 -> %.4f, sw=300 -> %.4f (%.1fx smoother)\n",
            .r5, .r300, .r5 / .r300))
if (!is.na(.r300) && !is.na(.r5) && .r300 >= .r5)
  stop("smooth_window_size had no effect (sw=300 should be smoother than sw=5)")
rm(.smooth_roughness, .r5, .r300)
}

## ---- unexercised styling/axis params (consolidated sweep) ----
tgroup("human: styling/axis sweep")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", bam_labels = "MCF7",
  gtf_file = H$gtf, gene_show = H_GENE, intron_color = "#888888", intron_linetype = "dashed",
  arrow_color = "#333333",
  unmeth_fill = "#1F77B4", meth_color = "#D62728", unmeth_size = 1.1,
  meth_ylim = c(-0.05, 0.6),
  highlight_regions = list(c(56178000, 56180000))),
  "output/human/locus_styling_sweep.pdf")

## ---- variant highlighting + phasing params: guarded (need dedicated fixtures) ----
tgroup("human: variants/phasing sweep")
# vcf_file / variant_split / variant_palette / variant_size require a bgzip+tabix VCF
# (inst/extdata/variants.vcf.gz); shuffle_samples / show_unphased require an
# HP-tagged (WhatsHap) BAM. Skip with a message if the fixtures appear later.
if (!is.null(H$vcf) && file.exists(H$vcf)) {
  save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", bam_labels = "MCF7",
    vcf_file = H$vcf, variant_split = "rs_test", variant_palette = "viridis",
    variant_size = 5), "output/human/locus_variants.pdf")
} else {
  message("variant params (vcf_file/variant_split/variant_*) need a VCF fixture — skipped")
}

# multi-sample (replicate the BAM as 3 virtual samples) + gene track
save_plot(plot_locus(rep(H$bam, 3), region = H_REGION, mods = "5mC", bam_labels = c("Rep1", "Rep2", "Rep3"), bam_colors = c("#1F77B4", "#FF7F0E", "#2CA02C"), read_newstyle = TRUE, gtf_file = H$gtf), "output/human/locus_multisample.pdf")
# strand split: each sample becomes +/- virtual samples (reads + freq tracks)
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", split_strand = TRUE, bam_labels = "MCF7"), "output/human/locus_split_strand.pdf")
# one-strand view + explicit strand palette (strand_show implies split_strand)
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", strand_show = "negative",
  strand_colors = c("+" = "#2166AC", "-" = "#B2182B"), bam_labels = "MCF7"),
  "output/human/locus_strand_show_negative.pdf")
# per-sample VCF markers: two synthetic VCFs, one per replicated sample
vcf_a <- tempfile(fileext = ".vcf"); vcf_b <- tempfile(fileext = ".vcf")
writeLines(c("##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
  "chr19\t56178000\tvA\tA\tG\t100\tPASS\t."), vcf_a)
writeLines(c("##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
  "chr19\t56180000\tvB\tC\tT\t100\tPASS\t."), vcf_b)
save_plot(plot_locus(rep(H$bam, 2), region = H_REGION, mods = "5mC", bam_labels = c("Rep1", "Rep2"),
  vcf_file = c(vcf_a, vcf_b)), "output/human/locus_persample_vcf.pdf")
# MOST COMPLETE locus: multi-sample + new the genome browser gene structure + every panel
# (reads / mod-link / raw-prob / smoothed / coverage) + highlight + BED + newstyle
save_plot(plot_locus(rep(H$bam, 2), region = H_REGION, mods = "5mC", bam_labels = c("Rep1", "Rep2"), bam_colors = c("#1F77B4", "#D62728"), gtf_file = H$gtf, gene_show = H_GENE, transcript_style = "expand", highlight_regions = "chr19:56178000-56180000", highlight_alpha = 0.25, show_mod_prob = TRUE, show_coverage = TRUE, coverage_bams = H$bam, read_newstyle = TRUE, bed_file = H$bed, bed_label = TRUE, smooth_func = "hanning", theme = "classic"), "output/human/locus_complete.pdf")

## ---- ONT dorado (chr17 walkthrough, 5mC/5hmC/6mA in one MM tag) --------------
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

## ---- HUMAN / DNA BAM : phasing + remaining locus params ----------------------
tgroup("human: phasing + named args")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", show_phased = TRUE, phase_colors = c(HP1 = "#D7301F", HP2 = "#2166AC"), phase_labels = c(HP1 = "H1", HP2 = "H2"), show_phasediff = TRUE, phased_linewidth = 1, show_phaseset = FALSE, show_unphased = TRUE, bam_labels = "MCF7"), "output/human/locus_phasing.pdf")

## ---- PacBio HG002 haplotagged (phased walkthrough) ----------------------------
# test/human/pacbio/ holds the HG002 GRCh38 haplotagged chr19 subsets from the
# PacBio open dataset: the 2022 CpG methylation release BAM (H$pb_hg002)
# plus two Revio movies
# (H$pb_use1/pb_use2) for multi-sample phasing.
tgroup("human: PacBio HG002 phased")
# phase_labels in the "hp:name" spelling exercises parse_phase_labels();
# the phasediff panel takes a full ratio unit and is coloured with the
# pair's sample colour (HP1).
save_plot(plot_locus(H$pb_hg002, region = "chr19:56779437-56871371", mods = "5mC",
  show_phased = TRUE, phase_labels = "1:Father,2:Mother",
  phase_colors = c(HP1 = "#D7301F", HP2 = "#2166AC"),
  show_phasediff = TRUE, max_reads = 100,
  panel_ratios = c(1, 4, 1, 2, 3, 3), height = 10),
  "output/human/locus_pacbio_hg002_phasediff.pdf")
# Same region, defaults everywhere (no phasediff): HP groups keep per-sample
# colours, exercising the plain --phased path.
save_plot(plot_locus(H$pb_hg002, region = "chr19:56779437-56871371", mods = "5mC",
  show_phased = TRUE, max_reads = 80),
  "output/human/locus_pacbio_hg002_phased.pdf")
# Two Revio movies over the same region: one phased call per BAM in one
# figure (multi-sample + phased together).
save_plot(plot_locus(c(H$pb_use1, H$pb_use2),
  region = "chr19:56779437-56871371", mods = "5mC", show_phased = TRUE,
  bam_labels = c("Use1", "Use2"), bam_colors = c("#4C72B0", "#DD8452"),
  max_reads = 50),
  "output/human/locus_pacbio_multisample_phased.pdf")

## ---- EA260778 Revio + sawfish SVs: the variant strip (PDF 27-11 requests) -----
# test/human/vcf/ holds the sawfish 2.1.1 calls for the EA260778 Revio run
# (H$raven BAM): structural variants (BND/DEL/DUP/INS/INV, SVLEN/END/PS) and
# small variants (SNV/INDEL). Window chr19:56600000-57000000 carries 13 SVs
# (7 DEL + 6 INS, 2 phased: one 1|0 one 0|1) — the dedicated strip above the
# reads band renders them without touching the reads themselves.
tgroup("human: Revio sawfish SV variant strip")
# Shared single VCF: strip slot 9, one row (unphased), type palette + legend
save_plot(plot_locus(H$raven, region = "chr19:56600000-57000000", mods = "5mC",
  max_reads = 40, vcf_file = H$raven_sv, gtf_file = H$gtf),
  "output/human/locus_raven_sv_strip.pdf")
# Phased: HP1/HP2 two rows in the strip (phase fill, type shape) + phasediff
save_plot(plot_locus(H$raven, region = "chr19:56600000-57000000", mods = "5mC",
  max_reads = 40, vcf_file = H$raven_sv, gtf_file = H$gtf, show_phased = TRUE),
  "output/human/locus_raven_sv_strip_phased.pdf")
# Type filter + per-type shapes and palette (named vectors)
save_plot(plot_locus(H$raven, region = "chr19:56600000-57000000", mods = "5mC",
  max_reads = 40, vcf_file = H$raven_sv, variant_type = c("DEL"),
  variant_shape = c(DEL = "inverted-triangle", INS = 17),
  variant_palette = c(DEL = "#E41A1C", INS = "#377EB8")),
  "output/human/locus_raven_sv_typed.pdf")
# Small variants over the phased walkthrough region: 79 SNV/INDEL,
# 63 phased — the variant_split ref/alt virtual-sample split with the
# per-variant highlight
save_plot(plot_locus(H$raven, region = "chr19:56779437-56871371", mods = "5mC",
  max_reads = 40, vcf_file = H$raven_sm, variant_split = "rs"),
  "output/human/locus_raven_smallvars.pdf")

## ---- HUMAN / DNA BAM : phasing + remaining locus params ----------------------
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", min_mapq = 20, min_mods_calls = 1, min_mods_frac = 0, max_mods_frac = 1, reads_mask = NULL, meth_ylim = c(0, 1), show_gene_panel = TRUE, mod_prob_label = NULL, show_mod_align = TRUE, width = 10, height = 4, max_mask_frac = 0.5, bam_labels = "MCF7"), "output/human/locus_misc_params.pdf")
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", meth_smooth_csv = "output/human/locus_calls.csv", bam_labels = "MCF7"), "output/human/locus_output_csv.pdf")

## ---- remaining locus params: named/optional arguments --------------------------
# Named input (bam_files) + ambiguous-call styling + read-cap
save_plot(plot_locus(bam_files = H$bam, region = H_REGION, mods = "5mC",
  show_ambiguous = TRUE, ambig_color = "#BDBDBD", ambig_alpha = 0.6, ambig_size = 0.9,
  max_reads = 20, bam_labels = "MCF7"), "output/human/locus_ambiguous_params.pdf")
# exact modified-mark styling (size / alpha / canonical colour)
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC",
  meth_size = 1.4, meth_alpha = 0.7, meth_fill = "#D62728",
  unmeth_color = "#377EB8", unmeth_alpha = 0.5, read_marker_alpha = 0.9,
  bam_labels = "MCF7"), "output/human/locus_mark_size_alpha.pdf")
# coverage line style
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", coverage_bams = H$bam,
  show_coverage = TRUE, coverage_linetype = "dashed", coverage_linewidth = 0.8,
  coverage_nbins = 100, bam_labels = "MCF7"), "output/human/locus_coverage_style.pdf")
# gene-label size override + cytoband ideogram strip on the locus plot
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", gtf_file = H$gtf, gene_show = H_GENE,
  gene_label_size = 6, chr_axis = "ideogram", cytoband_file = H$cytoband,
  chr_ticklabels_pos = "below", bam_labels = "MCF7"), "output/human/locus_chr_axis_ideogram.pdf")
# per-modification colours (registry override, multi-mod lanes below)
save_plot(plot_locus(H$bam, region = H_REGION, mods = c("5mC", "5hmC"),
  mod_colors = c("5mC" = "#E69F00", "5hmC" = "#56B4E9"), bam_labels = "MCF7"),
  "output/human/locus_mod_colors.pdf")
# `highlight` (deprecated alias of highlight_regions) is deliberately not run here
# to keep the sweep warning-free — tests/testthat/test-pl-locus.R covers it.

## ---- HUMAN / MCF7 ATCC vs ECACC (lowercase Mm/Ml tag BAMs) -------------------
tgroup("human: MCF7 ATCC vs ECACC")
# These two BAMs carry the current-spec lowercase Mm/Ml mod tags (not MM/ML),
# exercising the tag coalescing in every read path. ATCC vs ECACC = the two
# MCF7 sources compared over the GALP locus.
save_plot(plot_locus(c(H2$atcc, H2$ecacc), region = H_REGION, mods = "5mC",
  bam_labels = c("ATCC", "ECACC"), bam_colors = c("#1F77B4", "#D62728"),
  gtf_file = H$gtf, gene_show = H_GENE, read_line_color = NULL),
  "output/human/mcf7_atcc_ecacc.pdf")
ig_segs_h <- time_step("run_segmeth(H2 ATCC+ECACC)",
  run_segmeth(c(H2$atcc, H2$ecacc), H$bed, mods = "5mC",
  labels = c("ATCC", "ECACC"), verbose = FALSE))
write.table(ig_segs_h, "output/human/mcf7_segmeth.tsv", sep = "\t",
  row.names = FALSE, quote = FALSE)
save_plot(plot_segplot(ig_segs_h, type = "strip", group_by_annotation = TRUE,
  palette = "Set2", min_calls = 1), "output/human/mcf7_segplot.pdf")
save_plot(plot_correlation(ig_segs_h, mod = "5mC", method = "pearson",
  min_calls = 1, show_values = TRUE), "output/human/mcf7_correlation.pdf")

## ---- HUMAN / DNA BAM : C/T substitution --------------------------------------
tgroup("human: C/T substitution")
save_plot(plot_locus(character(0), region = CT_REGION, ctbam_files = H$ct, bam_labels = "NA12878"), "output/human/locus_ctbam.pdf")

## ---- HUMAN / DNA BAM : .modcalls round-trip (extract once, plot many) --------
tgroup("human: .modcalls round-trip")
mc <- file.path("output/human", "MCF7.modcalls")
unlink(mc, recursive = TRUE)
md <- time_step("read_mod_bam(MCF7, whole BAM)",
  read_mod_bam(H$bam, mods = "5mC", verbose = FALSE))
write_modcalls(md, mc)
write_modpos(summarize_mod_positions(md), file.path("output/human", "MCF7.modpos"))
cat(sprintf("modcalls round-trip: %d calls\n", nrow(read_modcalls(mc, "chr19", 56172382, 56187168))))
save_plot(plot_locus(character(0), region = H_REGION, modcalls_dir = mc, mods = "5mC", gtf_file = H$gtf, bam_labels = "MCF7"), "output/human/locus_modcalls.pdf")

## ---- HUMAN / DNA BAM : run_segmeth + downstream plots ------------------------
tgroup("human: segmeth + downstream")
segs <- time_step("run_segmeth(H$bam x2)",
  run_segmeth(c(H$bam, H$bam), H$bed, mods = "5mC", labels = c("S1", "S2"), verbose = FALSE))
segs_dmr <- time_step("run_segmeth(H$bam x2, predict_dmr)",
  run_segmeth(c(H$bam, H$bam), H$bed, mods = "5mC", labels = c("S1", "S2"), predict_dmr = TRUE, dmr_minreads = 5, dmr_minratio = 0.1, dmr_maxoverlap = 0.5, dmr_mindiff = 0.25, verbose = FALSE))
write.table(segs, "output/human/segmeth.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
write_segmeth(segs, "output/human/segmeth_write.tsv")
# segplot — one call per type
save_plot(plot_segplot(segs, type = "strip",  group_by_annotation = TRUE,  palette = "Set2", min_calls = 1, y_label = "methylation"), "output/human/segplot_strip.pdf")
save_plot(plot_segplot(segs, type = "violin", group_by_annotation = FALSE, palette = "Set2", min_calls = 1, y_label = "methylation"), "output/human/segplot_violin.pdf")
save_plot(plot_segplot(segs, type = "ridge",  group_by_annotation = FALSE, palette = "Set2", min_calls = 1, y_label = "methylation"), "output/human/segplot_ridge.pdf")
save_plot(plot_scoredist(H$bam, mods = "5mC", meth_thresh = 0.8, can_thresh = 0.8, n_sample = 500, palette = "viridis", xmin = 0, xmax = 1), "output/human/scoredist.pdf")
save_plot(plot_meth_heatmap(segs, cluster_samples = FALSE, cluster_intervals = TRUE, palette = "RdYlBu", na_color = "grey80", show_interval_labels = TRUE), "output/human/meth_heatmap.pdf")
save_plot(plot_scatter(segs_dmr, sampleA = "S1", sampleB = "S2", mod = "5mC", highlight_dmr = TRUE, min_calls = 1, palette = "Spectral", alpha = 0.6, size = 1.5, show_density = TRUE, show_smooth = TRUE), "output/human/scatter_dmr.pdf")
# correlation needs two DIFFERENT samples to show a gradient — plotting the
# same BAM twice yields r = 1 everywhere (uniform tiles). The mouse NC/PTFE
# comparison below provides genuinely different methylation.
time_step("write_wgmeth(H$bam)",
  write_wgmeth(H$bam, mods = "5mC", window = 500, min_coverage = 5, format = "bedmethyl", output_path = "output/human/wgmeth.bedmethyl.tsv"))

## ---- HUMAN / DNA BAM : QC composite + individual QC --------------------------
tgroup("human: QC")
# region-restricted scan: one gene-sized window instead of the whole
# chromosome (the memory-light path for large BAMs), keeping ambiguous calls
qc <- time_step("read_mod_bam(qc, chr19 region, 200 reads)",
  read_mod_bam(H$bam, region = "chr19:56172382-56187168",
    keep_ambiguous = TRUE, max_reads = 200, verbose = FALSE))
plot_summary_composite(qc, type = "composition", output_dir = "output/human")
plot_summary_composite(qc, type = "genomic", output_dir = "output/human")
# per-read modification summary (fraction of reads with >= 1 mod)
rs <- time_step("summarize_read_mods(qc)", summarize_read_mods(qc, file = "output/human/read_summary.tsv"))
cat(sprintf("read summary: %.1f%% of %d reads carry >= 1 modified call\n",
            100 * rs$summary$frac_reads_with_mod, rs$summary$n_reads))
save_plot(plot_mod_frequency(qc, top_n = 8), "output/human/qc_frequency.pdf")
save_plot(plot_mod_frequency(qc, top_n = 8, theme = "bw"), "output/human/qc_frequency_theme_bw.pdf")
# calls_show splits the bars/segments by call class (ambiguous needs the
# keep_ambiguous = TRUE read above)
save_plot(plot_mod_frequency(qc, calls_show = "all"), "output/human/qc_frequency_calls_all.pdf")
save_plot(plot_mod_composition(qc, calls_show = "all"), "output/human/qc_composition_calls_all.pdf")
save_plot(plot_mod_density(qc, separate = TRUE), "output/human/qc_density.pdf")
save_plot(plot_mod_density(qc, separate = TRUE, sample_alpha = 0.6), "output/human/qc_density_alpha.pdf")
save_plot(plot_mod_composition(qc), "output/human/qc_composition.pdf")
save_plot(plot_mod_composition(qc,
  mod_colors = c("5mC" = "#E69F00", "5hmC" = "#56B4E9", "6mA" = "#0072B2")),
  "output/human/qc_composition_mod_colors.pdf")
save_plot(plot_mod_landscape(qc, bin_width = 100000, chroms = "chr19"), "output/human/qc_landscape.pdf")
save_plot(plot_genome_track(qc, chrom = "chr19", start = min(qc$pos), end = max(qc$pos), bin_width = 500, smooth_method = "none", smooth_span = 0.3), "output/human/qc_genome_track.pdf")
save_plot(plot_metagene(qc, n_bins = 50), "output/human/qc_metagene.pdf")
save_plot(plot_cooccurrence(qc), "output/human/qc_cooccurrence.pdf")

## ---- HUMAN / DNA BAM : layer-composable API ---------------------------------
tgroup("human: layer API")
prd <- prepare_per_read_data(md, "chr19", 56172382, 56187168)
cfd <- create_frequency_data(md, 56172382, 56187168)
cat(sprintf("layer API: %d reads, %d freq bins\n", prd$n_reads, nrow(cfd)))
save_plot(custom_mod_plot(md, "chr19", 56172382, 56187168) + theme_nanopre(), "output/human/layer_custom.pdf")
save_plot(ggplot2::ggplot() + layer_read_segments(prd$reads) + layer_mod_marks(prd$mods) + theme_nanopre(), "output/human/layer_build.pdf")
save_plot(ggplot2::ggplot() + layer_frequency_track(cfd, ymin = 0, ymax = 1, track_height = 1, line_color = "#377EB8", fill_color = "#377EB8"), "output/human/layer_freq_track.pdf")
save_plot(ggplot2::ggplot() + layer_smoothed_heatmap(cfd, y_base = 0, y_top = 1, na_color = "grey80", low_color = "#FFFFFF", high_color = "#E41A1C"), "output/human/layer_smoothed_heatmap.pdf")
save_plot(ggplot2::ggplot() + layer_smoothed_frequency(cfd), "output/human/layer_smoothed_freq.pdf")
save_plot(ggplot2::ggplot() + layer_raw_probability(md), "output/human/layer_raw_prob.pdf")
bda <- pack_bed_annotations(read_bed_annotations(H$bed, "chr19", 56172382, 56187168), region_start = 56172382)
save_plot(ggplot2::ggplot() + layer_bed_annotations(bda, height = 0.3, show_labels = TRUE, label_size = 3), "output/human/layer_bed_annot.pdf")
save_plot(ggplot2::ggplot() + layer_coverage(calculate_bam_coverage(H$bam, "chr19", 56172382, 56187168)) + ggplot2::theme_void(), "output/human/layer_coverage.pdf")
save_plot(ggplot2::ggplot() + layer_mod_link(build_mod_space_link_data(build_mod_space_map(md$pos), 56172382, 56187168)) + ggplot2::theme_void(), "output/human/layer_mod_link.pdf")

## ---- HUMAN / xfm-modspace (transforms + smoothing utilities) ----------------
tgroup("human: xfm-modspace")
cat(sprintf("xfm: to_mod_space -> %d positions\n", length(to_mod_space(md$pos))))
# methylation entropy (strand-split: a CpG's two positions live on different strands)
ent <- methylation_entropy(md[md$call != "ambiguous", ], k = 4, by_strand = TRUE)
cat(sprintf("entropy: %d windows, median %.3f bits (k=4, by strand)\n",
            nrow(ent), median(ent$entropy, na.rm = TRUE)))
cat(sprintf("xfm: smooth_np len=%d; generate_window dim=%s\n", length(smooth_np(1:100, 11, "hanning")), paste(dim(generate_window(11, "hanning")), collapse = "x")))
cat(sprintf("xfm: mask_meth_frac -> %d rows\n", nrow(mask_meth_frac(md, cutoff = 5))))
cat(sprintf("xfm: slide_window -> %d rows\n", nrow(slide_window(md, sample_id = "MCF7", width = 5, step = 1, call_col = "call"))))
mmap <- build_mod_space_map(md$pos)
cat(sprintf("xfm: build_mod_space_map -> %d rows; link_data -> %d; auto ticks -> %d\n", nrow(mmap), nrow(build_mod_space_link_data(mmap, 56172382, 56187168)), length(auto_mod_space(mmap))))
cat("auto_smooth_window_size(1000):", auto_smooth_window_size(1000), "\n")
cat(sprintf("subsample_mod_space -> %d rows; mod_to_genomic -> %d mapped\n", nrow(subsample_mod_space(mmap, spacing = 5)), length(mod_to_genomic(head(mmap$mod_space_pos, 10), mmap))))

## ---- HUMAN / remaining themes / readers / utilities -------------------------
tgroup("human: themes + pipeline")
save_plot(custom_mod_plot(md, "chr19", 56172382, 56187168) + theme_ggmod(), "output/human/theme_ggmod.pdf")
save_plot(custom_mod_plot(md, "chr19", 56172382, 56187168) + theme_track(), "output/human/theme_track.pdf")
save_plot(custom_mod_plot(md, "chr19", 56172382, 56187168) + theme_chrom(), "output/human/theme_chrom.pdf")
cat("read_modpos:", nrow(read_modpos(file.path("output", "human", "MCF7.modpos"), "chr19", 56172382, 56187168)), "rows\n")
clear_bedmethyl_cache()
clear_extract_cache()
time_step("run_pipeline(H$bam)",
  run_pipeline(H$bam, output_dir = "output/human/pipeline_out", mods = "5mC", verbose = FALSE))

## ---- HUMAN / dRNA (RNA mods: m6A/m5C/Inosine/pseU) ---------------------------
tgroup("human: dRNA")
save_plot(plot_locus(H$rna_bam, region = RNA_REGION, rna_mode = TRUE, mods = "m6A", gtf_file = H$gtf, gene_show = RNA_GENE, bam_labels = "HG002"), "output/human/rna_locus_m6A.pdf")
# exon-only mark filtering on/off (RNA mode + GTF)
save_plot(plot_locus(H$rna_bam, region = RNA_REGION, rna_mode = TRUE, mods = "m6A", gtf_file = H$gtf, exon_filter = FALSE, bam_labels = "HG002"), "output/human/rna_locus_exon_filter_off.pdf")
save_plot(plot_locus(H$rna_bam, region = RNA_REGION, rna_mode = TRUE, mods = c("m6A", "m5C"), gtf_file = H$gtf, bam_labels = "HG002"), "output/human/rna_locus_multi.pdf")
save_plot(plot_locus(H$rna_bam, region = RNA_REGION, rna_mode = TRUE, mods = "Inosine", gtf_file = H$gtf, bam_labels = "HG002"), "output/human/rna_locus_inosine.pdf")
save_plot(plot_locus(H$rna_bam, region = RNA_REGION, rna_mode = TRUE, mods = "pseU", gtf_file = H$gtf, bam_labels = "HG002"), "output/human/rna_locus_pseU.pdf")
save_plot(plot_locus(bedmethyl_files = H$rna_bm, region = RNA_REGION, mods = "m6A", rna_mode = TRUE, gtf_file = H$gtf, bam_labels = "HG002"), "output/human/rna_bedmethyl_m6A.pdf")
save_plot(plot_locus(bedmethyl_files = H$rna_bm, region = RNA_REGION, mods = "Inosine", rna_mode = TRUE, gtf_file = H$gtf, bam_labels = "HG002"), "output/human/rna_bedmethyl_inosine.pdf")
# per-mod frequency peak panel: RNA default-on (freq + coverage below reads)
save_plot(plot_locus(H$rna_bam, region = RNA_REGION, rna_mode = TRUE, mods = "m6A", gtf_file = H$gtf, gene_show = RNA_GENE, bam_labels = "HG002", show_coverage = TRUE), "output/human/rna_locus_freq.pdf")
# RNA coverage band: `rna_coverage` switches it (on by default), `rna_cov_ylim`
# sets its shared depth window
save_plot(plot_locus(H$rna_bam, region = RNA_REGION, rna_mode = TRUE, mods = "m6A", gtf_file = H$gtf, bam_labels = "HG002", rna_cov_ylim = c(0, 50)), "output/human/rna_locus_cov_ylim.pdf")
save_plot(plot_locus(H$rna_bam, region = RNA_REGION, rna_mode = TRUE, mods = "m6A", gtf_file = H$gtf, bam_labels = "HG002", rna_coverage = FALSE), "output/human/rna_locus_no_cov.pdf")
# explicit DNA freq panel (rare: stacked on top of the smooth panel)
save_plot(plot_locus(H$bam, region = H_REGION, mods = "5mC", show_mod_freq = TRUE), "output/human/dna_locus_freq.pdf")
save_plot(plot_bigwig(H$rna_bw, region = RNA_REGION, bw_labels = "HG002 m6A", gtf_file = H$gtf, gene = RNA_GENE), "output/human/rna_bigwig_m6A.pdf")
# chr_axis ideogram: p/q arm split with centromere tips, red window frame
save_plot(plot_bigwig(H$rna_bw, region = RNA_REGION, bw_labels = "HG002 m6A",
  chr_axis = "ideogram", cytoband_file = H$cytoband), "output/human/rna_bigwig_chr_axis.pdf")
write.table(time_step("run_segmeth(H$rna_bam, rna)",
  run_segmeth(H$rna_bam, H$bed, rna_mode = TRUE, mods = "m5C", gtf_file = H$gtf, verbose = FALSE)),
  "output/human/rna_segmeth.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
time_step("write_wgmeth(H$rna_bam, rna)",
  write_wgmeth(H$rna_bam, chroms = "chr19", rna_mode = TRUE, mods = "m5C", output_path = "output/human/rna_wgmeth.tsv"))

## ---- HUMAN / circos (polar, single region) -----------------------------------
tgroup("human: circos")
save_plot(plot_circos(H$bam, H_REGION, labels = "MCF7", mods = "5mC", gene_ring_show = TRUE, gtf_file = H$gtf, read_marker_size = 0.8, marker_alpha = 0.7), "output/human/circos.pdf")

# ###########################################################################
##  MOUSE  (mm10)
# ###########################################################################

## ---- MOUSE / DNA BAM : plot_locus (multi-sample Agrp) ------------------------
tgroup("mouse: locus sweep")
save_plot(plot_locus(c(M$nc, M$ptfe), region = M_REGION, mods = "5mC", bam_labels = c("NC", "PTFE_400"), bam_colors = c("#1F77B4", "#D62728"), gtf_file = M$gtf, gene_show = M_GENE, highlight_regions = "chr8:105566698-105637393", highlight_alpha = 0.2, read_newstyle = TRUE), "output/mouse/locus_Agrp.pdf")
# gene_biotype: drop Gm* pseudogenes, keep coding + lncRNA only
# (unfiltered chr8 Agrp window: Atp6v0d1, Gm38250, Agrp, Gm45855, Ripor1, Mir1966, Gm5914, Gm38384, Ctcf)
save_plot(plot_locus(M$nc, region = M_REGION, mods = "5mC", gtf_file = M$gtf, bam_labels = "NC",
  gene_biotype = c("protein_coding", "lncRNA")), "output/mouse/locus_gene_biotype.pdf")
save_plot(plot_locus(M$nc, region = M_REGION, mods = "5mC", gtf_file = M$gtf, bam_labels = "NC",
  gene_biotype = "protein_coding"), "output/mouse/locus_gene_biotype_pc.pdf")
save_plot(plot_locus(M$nc, region = M_REGION, mods = "5mC", ref_fasta = M$fa, motif = "CG", gtf_file = M$gtf, bam_labels = "NC"), "output/mouse/locus_motif_CG.pdf")
# two ways of narrowing the annotation: regex name/id exclusion and biotype keep
save_plot(plot_locus(M$nc, region = M_REGION, mods = "5mC", gtf_file = M$gtf,
  exclude_genes = "^Gm[0-9]+$"), "output/mouse/locus_exclude_genes.pdf")
# per-modification colours on the 5mC/5hmC/6mA lanes
save_plot(plot_locus(M$nc, region = M_REGION, mods = c("5mC", "5hmC", "6mA"), gtf_file = M$gtf,
  mod_colors = c("5mC" = "#E69F00", "5hmC" = "#56B4E9", "6mA" = "#0072B2"),
  bam_labels = "NC"), "output/mouse/locus_mod_colors_3lane.pdf")

## ---- MOUSE / interest-genes BAMs (NC / Treat1 / Treat2 over 26 gene loci) -----
tgroup("mouse: interest genes")
# The interest_genes BED + BAM trio cover the neuronal / neuropeptide gene
# panel (Dlx1, Avp, Pomc, Npy, Th, Agrp, ...). Locus plots over a few genes
# on different chromosomes (full mm10 GTF is tabix-indexed on first use).
save_plot(plot_locus(c(M$ig_nc, M$ig_t1, M$ig_t2), region = "chr2:71523113-71538981",
  mods = "5mC", bam_labels = c("NC", "Treat1", "Treat2"),
  bam_colors = c("#4DAF4A", "#E41A1C", "#377EB8"),
  gtf_file = M$gtf_full, gene_show = "Dlx1", read_line_color = NULL),
  "output/mouse/interest_Dlx1.pdf")
save_plot(plot_locus(c(M$ig_nc, M$ig_t1, M$ig_t2), region = "chr12:3949951-3965642",
  mods = "5mC", bam_labels = c("NC", "Treat1", "Treat2"),
  bam_colors = c("#4DAF4A", "#E41A1C", "#377EB8"),
  gtf_file = M$gtf_full, gene_show = "Pomc", read_line_color = NULL),
  "output/mouse/interest_Pomc.pdf")
save_plot(plot_locus(c(M$ig_nc, M$ig_t1, M$ig_t2), region = "chr7:142887752-142936128",
  mods = "5mC", bam_labels = c("NC", "Treat1", "Treat2"),
  bam_colors = c("#4DAF4A", "#E41A1C", "#377EB8"),
  gtf_file = M$gtf_full, gene_show = "Th", read_line_color = NULL),
  "output/mouse/interest_Th.pdf")
# Aggregate methylation over all 26 interest-gene intervals
ig_segs <- time_step("run_segmeth(interest x3)",
  run_segmeth(c(M$ig_nc, M$ig_t1, M$ig_t2), M$ig_bed, mods = "5mC",
  labels = c("NC", "Treat1", "Treat2"), verbose = FALSE))
write.table(ig_segs, "output/mouse/interest_segmeth.tsv", sep = "\t",
  row.names = FALSE, quote = FALSE)
# two-sample DMR test (Fisher exact + BH, per mod) and KS between methylomes
ig_pair <- time_step("run_segmeth(interest x2, pairwise)",
  run_segmeth(c(M$ig_nc, M$ig_t1), M$ig_bed, mods = "5mC",
  labels = c("NC", "Treat1"), pairwise_test = TRUE, verbose = FALSE))
write.table(ig_pair, "output/mouse/interest_pairwise_dmr.tsv", sep = "\t",
  row.names = FALSE, quote = FALSE)
cat(sprintf("pairwise DMR: %d/%d intervals significant (NC vs Treat1, 5mC)\n",
            sum(ig_pair$dmr_5mC_sig == "Y", na.rm = TRUE), nrow(ig_pair)))
print(ks_test_segmeth(ig_segs, "NC", "Treat1"))
print(ks_test_segmeth(ig_segs, "Treat1", "Treat2"))
# DMR downstream: dmr_test long table -> volcano; annotate -> feature bars.
# Two mods widen the table (26 x 2 rows) so the volcano splits by mod colour.
ig_pair2 <- time_step("run_segmeth(interest x2, pairwise 2 mods)",
  run_segmeth(c(M$ig_nc, M$ig_t1), M$ig_bed, mods = c("5mC", "6mA"),
  labels = c("NC", "Treat1"), pairwise_test = TRUE, verbose = FALSE))
ig_dmrs <- time_step("dmr_test(NC vs Treat1)", dmr_test(ig_pair2, "NC", "Treat1"))
write.table(ig_dmrs, "output/mouse/interest_dmr_test.tsv", sep = "\t",
            row.names = FALSE, quote = FALSE)
save_plot(plot_dmr_volcano(ig_dmrs, label_top = 5),
          "output/mouse/interest_dmr_volcano.pdf")
ig_ann <- time_step("annotate_regions(dmr_test table)",
  annotate_regions(ig_dmrs, gtf_file = M$gtf_full, verbose = FALSE))
write.table(ig_ann, "output/mouse/interest_dmr_annotated.tsv", sep = "\t",
            row.names = FALSE, quote = FALSE)
ig_feats <- summarize_region_features(ig_ann)
print(ig_feats)
save_plot(plot_annotation_bar(ig_feats),
          "output/mouse/interest_annotation_bar.pdf")
# modkit dmr segments: synthetic 16-col file through the real reader + volcano
mkseg <- "output/mouse/interest_modkit_segments.bed"
writeLines(c(
  "chr12\t3949950\t3951000\tdifferent\t42.7\t18\t12\t21.1\t80\t80.0\t0.211\t0.800\t-0.589\t1.1\t0.8\t1.3",
  "chr7\t142887751\t142889000\tsame\t1.1\t9\t5\t80.0\t5\t94.7\t0.800\t0.947\t0.147\t-0.9\t-1.1\t-0.7"),
  mkseg)
mk_segdf <- read_modkit_segments(mkseg)
save_plot(plot_dmr_volcano(mk_segdf, title = "modkit dmr segments"),
          "output/mouse/interest_modkit_segments_volcano.pdf")
unlink(mkseg)
# gene-body methylation profile with flanks (Agrp locus genes)
mg_md <- time_step("read_mod_bam(mg, chr8, 3000 reads)",
  read_mod_bam(M$nc, chroms = "chr8", max_reads = 3000, mods = "5mC", verbose = FALSE))
mg_genes <- load_gtf_genes(M$gtf, "chr8", 105535000, 105650000)
save_plot(plot_metagene_genes(mg_md, mg_genes, chrom = "chr8"),
          "output/mouse/metagene_genes.pdf")
save_plot(plot_segplot(ig_segs, type = "strip", group_by_annotation = TRUE,
  palette = "Set2", min_calls = 1), "output/mouse/interest_segplot.pdf")
save_plot(plot_meth_heatmap(ig_segs, cluster_samples = TRUE,
  cluster_intervals = TRUE, palette = "RdYlBu", na_color = "grey80"),
  "output/mouse/interest_heatmap.pdf")
save_plot(plot_correlation(ig_segs, mod = "5mC", method = "pearson",
  min_calls = 1, show_values = TRUE), "output/mouse/interest_correlation.pdf")
save_plot(plot_scatter(ig_segs, sampleA = "NC", sampleB = "Treat1", mod = "5mC",
  min_calls = 1, palette = "Spectral", alpha = 0.6, size = 1.5),
  "output/mouse/interest_scatter_NC_vs_Treat1.pdf")

## ---- MOUSE / enrichment (features + GO/KEGG/GREAT + one-shot plot) ---------
tgroup("mouse: enrichment")
# feature-category enrichment: the significant DMRs vs every tested interval.
# Both sides go through annotate_regions() (enrich_features consumes its
# output); dmr_test tables feed coerce_regions() via chrom/start/end columns.
# `categories` selects annotation COLUMNS to test over — the default tests the
# `feature` labels (Promoter/5'UTR/...) and `cpg_context`.
# This fixture yields 0/26 significant intervals, so fall back to the 8
# lowest-padj rows — the API chain stays exercised on any dataset.
enrich_query <- ig_dmrs[ig_dmrs$significant, , drop = FALSE]
if (nrow(enrich_query) == 0L)
  enrich_query <- ig_dmrs[order(ig_dmrs$padj), ][seq_len(min(8L, nrow(ig_dmrs))), ]
ig_dmr_ann <- time_step("annotate_regions(dmr query)",
  annotate_regions(enrich_query, gtf_file = M$gtf_full,
    tss_up = 2000, tss_down = 500, verbose = FALSE))
ig_bg_ann <- time_step("annotate_regions(all tested)",
  annotate_regions(ig_dmrs, gtf_file = M$gtf_full,
    tss_up = 2000, tss_down = 500, verbose = FALSE))
ig_fenrich <- time_step("enrich_features(dmr vs tested)",
  enrich_features(ig_dmr_ann, ig_bg_ann,
    categories = c("feature", "cpg_context")))
print(ig_fenrich)
write.table(ig_fenrich, "output/mouse/interest_dmr_feature_enrichment.tsv",
  sep = "\t", row.names = FALSE, quote = FALSE)
# gene targets from the same regions, custom flank radii + background-filtered
# universe (dmr_test tables are accepted directly as regions input)
ig_targets <- time_step("assign_region_genes(dmr)",
  assign_region_genes(enrich_query, gtf_file = M$gtf_full,
    background = ig_dmrs, upstream_kb = 5, downstream_kb = 2,
    verbose = FALSE))
cat(sprintf("gene targets: %d (universe %d)\n",
  length(unique(ig_targets$targets$gene_name)),
  nrow(ig_targets$universe)))
write.table(ig_targets$targets, "output/mouse/interest_dmr_gene_targets.tsv",
  sep = "\t", row.names = FALSE, quote = FALSE)
# Planted synthetic query: TSS+/-250bp of the GO neurogenesis / synapse genes
# on chr8 (same recipe as the smoke test) - guarantees a interpretable hit.
enrich_seed <- function(terms) {
  suppressPackageStartupMessages(library(org.Mm.eg.db))
  ens <- unique(AnnotationDbi::select(org.Mm.eg.db, keys = terms,
    keytype = "GO", columns = "ENSEMBL")$ENSEMBL)
  ens <- ens[!is.na(ens) & nzchar(ens)]
  genes <- load_gtf_genes(M$gtf_full, chrom = "chr8",
    region_start = 1e6, region_end = 129e6)
  gid <- vapply(genes, `[[`, character(1), "gene_id")
  tss <- vapply(genes, function(g) as.numeric(g$start), numeric(1))
  hit <- match(ens, sub("\\..*$", "", gid))
  hit <- hit[!is.na(hit)]
  data.frame(chrom = "chr8", start = as.integer(tss[hit] - 250),
    end = as.integer(tss[hit] + 249), stringsAsFactors = FALSE)
}
enrich_q <- time_step("build synthetic GO query (TSS+/-250bp)",
  enrich_seed(c("GO:0007399", "GO:0050808")))
set.seed(7)
enrich_bg <- local({
  s <- as.integer(runif(600, 1e6, 129e6))
  data.frame(chrom = "chr8", start = s, end = s + 499L)
})
# one-shot wrapper: assign -> enrichGO -> dotplot | barplot figure.
# pvalue_cutoff = 0.2, not 0.1: clusterProfiler filters on the BH-ADJUSTED p,
# and with these region counts the single real hit (GO:0050808, raw p 6.6e-4)
# comes out at padj ~0.163 - a 0.1 cutoff silently drops every term. The exact
# padj moves with the org.Mm.eg.db / GO.db build, so leave headroom here.
ego_p <- time_step("plot_enrichment(go)",
  plot_enrichment(enrich_q, background = enrich_bg, gtf_file = M$gtf_full,
    method = "go", species = "mouse", show_category = 8,
    pvalue_cutoff = 0.2))
save_plot(ego_p, "output/mouse/enrich_one_shot_go.pdf")
ego_res <- attr(ego_p, "enrichment")
cat(sprintf("plot_enrichment(go): %d BP terms pass p_adj < 0.2\n",
  nrow(as.data.frame(ego_res))))
head(as.data.frame(ego_res))
# plot = FALSE: skip drawing, reuse the clusterProfiler object directly
ego_df <- time_step("plot_enrichment(go, plot = FALSE)",
  plot_enrichment(enrich_q, background = enrich_bg, gtf_file = M$gtf_full,
    method = "go", species = "mouse", ont = "BP", pvalue_cutoff = 0.2,
    plot = FALSE))
print(head(as.data.frame(ego_df)[, c("ID", "Description", "pvalue", "Count")]))
# native ggplot2 visualisations (no enrichplot): dotplot / barplot / lollipop
# share one input family (clusterProfiler result, GREAT table, features table)
# and select terms by ID or description via terms =, not just top-N
save_plot(patchwork::wrap_plots(
  plot_enrich_dotplot(ego_res, n_terms = 6) + ggplot2::ggtitle("native dotplot"),
  plot_enrich_barplot(ego_res, n_terms = 6) + ggplot2::ggtitle("native barplot"), ncol = 2),
  "output/mouse/enrich_native_dot_bar.pdf")
save_plot(plot_enrich_lollipop(ego_res, n_terms = 6, x_metric = "log10p"),
  "output/mouse/enrich_native_lollipop.pdf")
seed_hits <- head(as.data.frame(ego_res)$ID, 2)
save_plot(plot_enrich_dotplot(ego_res, terms = seed_hits),
  "output/mouse/enrich_native_terms_selected.pdf")
save_plot(plot_enrich_genes(ego_res, n_terms = 4, max_genes = 15),
  "output/mouse/enrich_native_gene_membership.pdf")
# every enrichplot visualisation stays reachable from the returned object
suppressPackageStartupMessages(library(clusterProfiler))
save_plot(patchwork::wrap_plots(
  enrichplot::dotplot(ego_res, showCategory = 6) +
    ggplot2::ggtitle("dotplot"),
  enrichplot::cnetplot(ego_res, showCategory = 4) +
    ggplot2::ggtitle("cnetplot"), ncol = 2),
  "output/mouse/enrich_enrichplot_gallery.pdf")
# KEGG pathway over the same query (needs internet - clusterProfiler downloads
# rest.kegg.jp/link/mmu/pathway at call time, so this step cannot run on a
# network-less compute node). The query is GO-seeded, not pathway-seeded, so
# the cutoff is loose to keep the KEGG branch drawable on this fixture.
ego_kegg <- time_step("plot_enrichment(kegg)",
  plot_enrichment(enrich_q, background = enrich_bg, gtf_file = M$gtf_full,
    method = "kegg", species = "mouse", show_category = 8,
    pvalue_cutoff = 0.5))
save_plot(ego_kegg, "output/mouse/enrich_one_shot_kegg.pdf")
cat(sprintf("plot_enrichment(kegg): %d pathways pass p < 0.5\n",
  nrow(as.data.frame(attr(ego_kegg, "enrichment")))))
# GREAT: regions go straight to the web service (basalPlusExt assignment),
# no GTF needed - method = "great", species passes the assembly, pvalue_cutoff
# filters the returned table. Opt-in (GG_MOD_GREAT_TEST=1): the GREAT server
# is a third-party web service and is frequently down.
if (identical(Sys.getenv("GG_MOD_GREAT_TEST"), "1")) {
  egreat <- time_step("plot_enrichment(great)",
    plot_enrichment(enrich_query, background = NULL,
      method = "great", species = "mm10", show_category = 8,
      pvalue_cutoff = 0.1))
  if (inherits(egreat, "ggplot"))
    save_plot(egreat, "output/mouse/enrich_one_shot_great.pdf")
} else {
  message("skipping GREAT (set GG_MOD_GREAT_TEST=1 to run; needs the web service)")
}
cat("enrichment done\n")

## ---- MOUSE / interest-genes BAMs : multi-sample QC (sample column) -----------
tgroup("mouse: multi-sample QC")
# Vector input: read_mod_bam() stacks the three BAMs directly — named paths
# name the samples (the pattern that used to die with "the condition has
# length > 1"). combine_mod_data() remains for merging frames from
# different readers and is exercised on the split below.
qc_comb <- time_step("read_mod_bam(interest x3 vector, 3000 reads each)",
  read_mod_bam(c(NC = M$ig_nc, Treat1 = M$ig_t1, Treat2 = M$ig_t2),
    max_reads = 3000, verbose = FALSE))
stopifnot(identical(levels(qc_comb$sample), c("NC", "Treat1", "Treat2")))
qc_comb2 <- time_step("combine_mod_data(split x3)",
  combine_mod_data(split(qc_comb, qc_comb$sample)))
# sample_labels renames the levels in place (legend/strips follow)
save_plot(plot_mod_frequency(qc_comb, sample = "dodge",
  sample_labels = c(NC = "Control", Treat1 = "Hypo-A", Treat2 = "Hypo-B")),
  "output/mouse/qc_ms_frequency_labels.pdf")
cat(sprintf("multi-sample QC: %d calls across %d samples\n",
            nrow(qc_comb), length(levels(qc_comb$sample))))
save_plot(plot_mod_frequency(qc_comb, sample = "dodge"), "output/mouse/qc_ms_frequency_dodge.pdf")
save_plot(plot_mod_frequency(qc_comb, sample = "stack"), "output/mouse/qc_ms_frequency_stack.pdf")
save_plot(plot_mod_frequency(qc_comb, sample = "facet"), "output/mouse/qc_ms_frequency_facet.pdf")
save_plot(plot_mod_density(qc_comb), "output/mouse/qc_ms_density.pdf")
save_plot(plot_mod_composition(qc_comb), "output/mouse/qc_ms_composition.pdf")
save_plot(plot_mod_landscape(qc_comb, bin_width = 2e6), "output/mouse/qc_ms_landscape.pdf")
save_plot(plot_genome_track(qc_comb, chrom = "chr12", start = 3949951, end = 3965642,
  bin_width = 200, smooth_method = "none"), "output/mouse/qc_ms_genome_track.pdf")
save_plot(plot_metagene(qc_comb), "output/mouse/qc_ms_metagene.pdf")
save_plot(plot_cooccurrence(qc_comb), "output/mouse/qc_ms_cooccurrence.pdf")
# sample_colors maps BY NAME — reverse the order to prove labels drive the
# assignment, not positions
save_plot(plot_mod_density(qc_comb,
  sample_colors = c(Treat2 = "#377EB8", Treat1 = "#E41A1C", NC = "#4DAF4A")),
  "output/mouse/qc_ms_density_named_colors.pdf")
# sample_alpha lightens every layer while keeping the internal shading order
save_plot(plot_mod_density(qc_comb, sample_alpha = 0.5),
  "output/mouse/qc_ms_density_alpha.pdf")
# theme switch on a second function + single-sample default check
save_plot(plot_genome_track(qc_comb, chrom = "chr12", start = 3949951,
  end = 3965642, bin_width = 200, smooth_method = "loess", theme = "bw"),
  "output/mouse/qc_ms_genome_track_bw.pdf")
save_plot(plot_mod_density(qc_comb, theme = "bw"), "output/mouse/qc_ms_theme_bw.pdf")
plot_summary_composite(qc_comb, type = "composition", output_dir = "output/mouse")
plot_summary_composite(qc_comb, type = "genomic", output_dir = "output/mouse")

## ---- MOUSE / DNA BAM : plot_haplotype (NC vs PTFE comparison) ----------------
tgroup("mouse: haplotype")
mk <- tempfile(fileext = ".bed")  # chr8 intervals (Agrp locus) for the two samples
writeLines(c("chr8\t105535000\t105560000\tA", "chr8\t105560000\t105585000\tB", "chr8\t105585000\t105610000\tC"), mk)
segs_nc <- time_step("run_segmeth(M$nc)",
  run_segmeth(M$nc, mk, mods = "5mC", labels = "NC", verbose = FALSE))
segs_ptfe <- time_step("run_segmeth(M$ptfe)",
  run_segmeth(M$ptfe, mk, mods = "5mC", labels = "PTFE", verbose = FALSE))
save_plot(plot_haplotype(segs_nc, segs_ptfe, label_a = "NC", label_b = "PTFE", mod = "5mC", min_calls = 1, highlight_asm = TRUE, asm_threshold = 0.3, palette = "Spectral", alpha = 0.6, size = 1.5), "output/mouse/haplotype.pdf")
save_plot(plot_correlation(time_step("run_segmeth(NC+PTFE)", run_segmeth(c(M$nc, M$ptfe), mk, mods = "5mC", labels = c("NC", "PTFE"), verbose = FALSE)), mod = "5mC", method = "pearson", min_calls = 1, show_values = TRUE, reorder = TRUE), "output/mouse/correlation.pdf")

## ---- MOUSE / bigWig (all 6 are mm10; H3K4me3 over the Itfg1 locus) -----------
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

## ---- MOUSE / bedMethyl (modkit pileup; NC/Treat1/Treat2 over Sox17) ----------
tgroup("mouse: bedMethyl")
save_plot(plot_locus(bedmethyl_files = M$bm_nc, region = BM_REGION, mods = "5mC", gtf_file = M$gtf1, bam_labels = "NC"), "output/mouse/bedmethyl_single.pdf")
save_plot(plot_locus(bedmethyl_files = c(M$bm_nc, M$bm_t1), region = BM_REGION, mods = "5mC", bam_labels = c("NC", "Treat1"), gtf_file = M$gtf1), "output/mouse/bedmethyl_two.pdf")
save_plot(plot_locus(bedmethyl_files = M$bm_nc, region = BM_REGION, mods = "5mC", smooth_window_size = 50, meth_ylim = c(0, 1), gtf_file = M$gtf1, bam_labels = "NC"), "output/mouse/bedmethyl_bin50.pdf")
# bedMethyl + per-sample coverage (derived from pileup counts; multi-file gives one line per sample)
if (file.exists(M$bm_t1))
  save_plot(plot_locus(bedmethyl_files = c(M$bm_nc, M$bm_t1), region = BM_REGION, mods = "5mC",
    bam_labels = c("NC", "Treat1"), gtf_file = M$gtf1, show_coverage = TRUE),
    "output/mouse/bedmethyl_coverage.pdf")
if (file.exists(M$bm_t2))
  save_plot(plot_locus(bedmethyl_files = c(M$bm_nc, M$bm_t1, M$bm_t2), region = BM_REGION, mods = "5mC", bam_labels = c("NC", "T1", "T2"), gtf_file = M$gtf1), "output/mouse/bedmethyl_three.pdf")

## ---- MOUSE / modkit extract calls (per-read text source; Sst locus) ----------
tgroup("mouse: modkit extract")
# alone: a complete read-level source — reads panel + per-read smooth/coverage
if (file.exists(M$ex_nc)) {
  save_plot(plot_locus(extract_files = M$ex_nc, region = EX_REGION, mods = "5mC",
    gtf_file = M$gtf, bam_labels = "NC"), "output/mouse/extract_alone.pdf")
  # 3 mods stack into per-mod lanes; coverage derives from extract read spans
  save_plot(plot_locus(extract_files = M$ex_nc, region = EX_REGION,
    mods = c("5mC", "5hmC", "6mA"), gtf_file = M$gtf, bam_labels = "NC",
    show_coverage = TRUE), "output/mouse/extract_multimod_lanes.pdf")
  save_plot(plot_locus(extract_files = M$ex_nc, region = EX_REGION, mods = "5mC",
    meth_thresh = 0.9, can_thresh = 0.95, gtf_file = M$gtf, bam_labels = "NC"),
    "output/mouse/extract_thresh.pdf")
  save_plot(plot_locus(extract_files = M$ex_nc, region = EX_REGION, mods = "5mC",
    show_meth_heatmap = TRUE, gtf_file = M$gtf, bam_labels = "NC"),
    "output/mouse/extract_heatmap.pdf")
}
# paired with bedMethyl: reads panel from extract, aggregate smooth/coverage
# track from pileup — the combined modkit visualisation
if (file.exists(M$ex_nc) && file.exists(M$ex_t1))
  save_plot(plot_locus(bedmethyl_files = c(M$bm2_nc, M$bm2_t1),
    extract_files = c(M$ex_nc, M$ex_t1), region = EX_REGION, mods = "5mC",
    bam_labels = c("NC", "Treat1"), gtf_file = M$gtf, show_coverage = TRUE),
    "output/mouse/bedmethyl_extract_paired.pdf")
if (file.exists(M$ex_nc))
  save_plot(plot_locus(extract_files = M$ex_nc, region = EX_REGION, mods = "6mA",
    gtf_file = M$gtf, bam_labels = "NC"), "output/mouse/extract_6ma.pdf")

## ---- MOUSE / BED track + link track -----------------------------------------
tgroup("mouse: bed/link")
save_plot(plot_bed(c(M$bed1, M$bed2), bed_labels = c("RS2 peaks", "RS4 peaks"),
  bed_height = 0.1, bed_space = 0.2), "output/mouse/bed_track.pdf")
lk <- data.frame(start = c(4410000, 4490000, 4580000),
                 end = c(4490000, 4580000, 4660000),
                 value = c(100, 200, 150), stringsAsFactors = FALSE)
save_plot(plot_link(lk, link_labels = "loops", link_color_col = "value",
  link_palette = c("#440154", "#FDE725"), link_linewidth = 0.8,
  link_linetype = "solid", link_arc_height = 0.3, link_space = 0.2,
  region = "chr8:4440000-4600000"),
  "output/mouse/link_track.pdf")

## ---- MOUSE / composite (TE consensus) ---------------------------------------
tgroup("mouse: composite (skipped — no fixture)")
# plot_composite needs a TE-consensus FASTA (ref_fasta) + TE-interval BED,
# which are not in test/, so it is omitted here.

## ---- readers (coverage of read_* params) ------------------------------------
tgroup("mouse: readers")
cat("read_mod_bam:", nrow(time_step("read_mod_bam(M$nc)", read_mod_bam(M$nc, chroms = "chr8", max_reads = 50, keep_ambiguous = TRUE, verbose = FALSE))), "rows\n")
cat("read_rna_bam:", nrow(time_step("read_rna_bam(H$rna_bam)", read_rna_bam(H$rna_bam, chroms = "chr1", max_reads = 50, exon_filter = TRUE, gtf_file = H$gtf, verbose = FALSE))), "rows\n")
cat("read_ct_bam:", nrow(time_step("read_ct_bam(H$ct)", read_ct_bam(H$ct, chroms = "chr12", max_reads = 50, min_qual = 20, verbose = FALSE))), "rows\n")
cat("read_bedmethyl:", nrow(time_step("read_bedmethyl(M$bm_nc)", read_bedmethyl(M$bm_nc, "chr1", 4485000, 4488000, mods = "5mC", min_coverage = 3, rna_mode = FALSE))), "rows\n")
if (file.exists(M$ex_nc)) {
  exr <- time_step("read_modkit_extract(M$ex_nc)", read_modkit_extract(M$ex_nc, "chr16", 23885000, 23890000, mods = "5mC",
    meth_thresh = 0.9, can_thresh = 0.95))
  cat("read_modkit_extract:", exr$n_reads, "reads,", nrow(exr$meth), "calls\n")
}
cat("read_bigwig:", nrow(time_step("read_bigwig(M$bw1)", read_bigwig(M$bw1, "chr8", 85000000, 85100000))), "pts\n")
cat("calculate_bam_coverage:", length(time_step("calculate_bam_coverage(M$nc)", calculate_bam_coverage(M$nc, "chr8", 105535000, 105540000))), "bins\n")

## ---- duplex dx tag (dorado) + csi index verification ------------------------
tgroup("mouse: duplex/csi")
# All reads in the NC BAM carry dx:i:0 (simplex), so "simplex" keeps everything
# and "duplex" keeps none — proving the filter follows the tag.
save_plot(plot_locus(M$nc, region = M_REGION, mods = "5mC", duplex = "simplex",
  gtf_file = M$gtf, bam_labels = "NC"), "output/mouse/locus_duplex_simplex.pdf")
cat("duplex filter:", nrow(read_mod_bam(M$nc, chroms = "chr8", max_reads = 200,
  mods = "5mC", duplex = "simplex", verbose = FALSE)), "simplex rows /",
  nrow(read_mod_bam(M$nc, chroms = "chr8", max_reads = 200, mods = "5mC",
  duplex = "duplex", verbose = FALSE)), "duplex rows\n")
if (nzchar(Sys.which("samtools"))) {
  csi_dir <- tempfile(); dir.create(csi_dir)
  csi_bam <- file.path(csi_dir, "csi.bam")
  file.copy(M$nc, csi_bam)
  system2("samtools", c("index", "--csi", shQuote(csi_bam)))
  csi_md <- time_step("read_mod_bam(csi-indexed)", read_mod_bam(csi_bam, chroms = "chr8", max_reads = 200,
    mods = "5mC", verbose = FALSE))
  bai_md <- time_step("read_mod_bam(bai-indexed)", read_mod_bam(M$nc, chroms = "chr8", max_reads = 200,
    mods = "5mC", verbose = FALSE))
  cat(sprintf("csi index: %d rows via .csi, %d via .bai, identical: %s\n",
              nrow(csi_md), nrow(bai_md), identical(csi_md, bai_md)))
  if (!identical(csi_md, bai_md)) stop("csi-indexed BAM reads differ from .bai")
  unlink(csi_dir, recursive = TRUE)
} else {
  message("csi check needs samtools — skipped")
}

# ###########################################################################
##  ZEBRAFISH  (GRCz11; RNA + PacBio bigWigs over an alt-scaffold-rich genome)
# ###########################################################################

## ---- ZEBRAFISH / bigWig (multi-leaf chrom B+ tree vs single-leaf) -----------
tgroup("zebrafish: bigwig")
# RNA short-read + PacBio long-read pools of the AB and TU strains
save_plot(plot_bigwig(c(Z$rna_ab, Z$rna_tu, Z$pb_ab, Z$pb_tu), region = ZF_REGION,
  bw_labels = c("AB_RNA", "TU_RNA", "AB_Pacbio", "TU_Pacbio"),
  bw_colors = c("#4C72B0", "#DD8452", "#55A868", "#C44E52")),
  "output/zebrafish/bigwig_brain_testis_chr18.pdf")
# free y scale: RNA depth and Pacbio coverage live on different magnitudes
save_plot(plot_bigwig(c(Z$rna_ab, Z$pb_ab), region = ZF_REGION,
  bw_labels = c("AB_RNA", "AB_Pacbio"), y_scale = "free",
  bw_colors = c("#4C72B0", "#55A868")), "output/zebrafish/bigwig_free_scale.pdf")

cat("Done. Outputs under output/{human,mouse,zebrafish}/\n")
.print_timing()
