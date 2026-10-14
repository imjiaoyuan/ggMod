#!/usr/bin/env Rscript
# Regenerate the docs/assets/*.webp figures + output/example_outputs.txt
# (console-output snippets quoted verbatim in README.md) from the current
# code + test data. Run from the repo root:
#   Rscript docs/regenerate_assets.R
# Requires ImageMagick (`magick`), ghostscript (`gs`), and ragg.
suppressPackageStartupMessages(devtools::load_all("."))

tmp <- "output/render_tmp"
unlink(tmp, recursive = TRUE)
dir.create(tmp, recursive = TRUE, showWarnings = FALSE)
assets <- "docs/assets"
dir.create(assets, showWarnings = FALSE, recursive = TRUE)
png_done <- list()
txt_con <- file("output/example_outputs.txt", open = "wt")

# Render a ggplot to PNG (ragg) then convert to webp. Per-plot failures are
# isolated; expr is a lazy promise so force() inside tryCatch.
render <- function(name, expr, w = 10, h = 6) {
  p <- tryCatch(force(expr),
    error = function(e) { cat("FAIL", name, ":", conditionMessage(e), "\n"); NULL })
  if (is.null(p)) return(invisible(NULL))
  path <- file.path(tmp, paste0(name, ".png"))
  ww <- attr(p, "width") %||% w
  hh <- attr(p, "height") %||% h
  tryCatch(ggplot2::ggsave(path, p, width = ww, height = hh, dpi = 110,
                           device = ragg::agg_png),
    error = function(e) cat("GGSAVE FAIL", name, ":", conditionMessage(e), "\n"))
  if (file.exists(path)) { png_done[[name]] <<- path; cat("rendered:", name, "\n") }
  rm(p); gc()
}

# Capture console output of an expression for the README text blocks.
cap <- function(name, expr) {
  out <- tryCatch(capture.output(force(expr)),
    error = function(e) paste("ERROR:", conditionMessage(e)))
  writeLines(c("", paste0("=== ", name, " ==="), out), txt_con)
  cat("captured:", name, "\n")
}

to_webp <- function(src, dst) {
  st <- system2("magick", c(src, "-quality", "90", dst), stdout = TRUE, stderr = TRUE)
  ok <- file.exists(dst) && file.info(dst)$size > 0
  if (!ok) cat("WEBP FAIL:", dst, "\n", paste(st, collapse = "\n"), "\n")
  ok
}
pdf_to_webp <- function(src, dst) {
  st <- system2("magick", c("-density", "140", src, "-quality", "90", dst),
                stdout = TRUE, stderr = TRUE)
  ok <- file.exists(dst) && file.info(dst)$size > 0
  if (!ok) cat("WEBP FAIL:", dst, "\n", paste(st, collapse = "\n"), "\n")
  ok
}

# ---- Test data (see AGENTS.md "Test Data") --------------------------------
human_bam    <- "test/human/dna_bam/MCF7_ATCC.modification_tags.caps_MM_ML.bam"
human_bam2   <- "test/human/dna_bam/MCF7_ECACC.modification_tags.bam"
human_ct     <- "test/human/dna_bam/NA12878.EMSEQ.GAPDH.bam"
human_gtf    <- "test/human/gtf/Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz"
human_bed    <- "test/human/bed/MCF7.example.segments.bed"
human_ref    <- "test/human/ref/hg38_chr19.fa"
human_region <- "chr19:56172382-56187168"
gapdh_region <- "chr12:6532000-6550000"
uhrr_bam     <- "test/human/rna_bam/UHRR_barcode02_reads.bam"
uhrr_bw      <- c(m6A  = "test/human/bigwig/UHRR_barcode01.mods.m6A.bw",
                  m5C  = "test/human/bigwig/UHRR_barcode01.mods.m5C.bw",
                  pseU = "test/human/bigwig/UHRR_barcode01.mods.pseU.bw")

mouse_nc     <- "test/mouse/dna_bam/Mouse_PTFE_NC_dorado_1.0.2_5mC_5hmC_6mA_model_align_mm10_sort_Agrp_gene.bam"
mouse_ptfe   <- "test/mouse/dna_bam/Mouse_PTFE_400_merge_dorado_1.0.2_5mC_5hmC_6mA_model_align_mm10_sort_Agrp_gene.bam"
mouse_gtf8   <- "test/mouse/gtf/mm10_ensembl_chr8.gtf.gz"
mouse_ref    <- "test/mouse/ref/mm10_chr8.fa"
mouse_region <- "chr8:105535000-105650000"
mouse_bw     <- c("test/mouse/bigwig/H3K4me3.L.rep1.rep2.merge.sort.bigwig",
                  "test/mouse/bigwig/H3K4me3.mP.rep1.rep2.merge.sort.bigwig")

ext_nc  <- "test/mouse/modkit_extract_calls/Mouse_NC_dorado_5mC_5hmC_6mA_model_interest_genes_modkit_extract_calls_txt.gz"
ext_t1  <- "test/mouse/modkit_extract_calls/Mouse_Treat1_dorado_5mC_5hmC_6mA_model_interest_genes_modkit_extract_calls_txt.gz"
ext_t2  <- "test/mouse/modkit_extract_calls/Mouse_Treat2_dorado_5mC_5hmC_6mA_model_interest_genes_modkit_extract_calls_txt.gz"
pile_nc <- "test/mouse/modkit_pileup/Mouse_NC_dorado_5mC_5hmC_6mA_model_interest_genes_modkit_pileup_bedMethyl.gz"
pile_t1 <- "test/mouse/modkit_pileup/Mouse_Treat1_dorado_5mC_5hmC_6mA_model_interest_genes_modkit_pileup_bedMethyl.gz"
pile_t2 <- "test/mouse/modkit_pileup/Mouse_Treat2_dorado_5mC_5hmC_6mA_model_interest_genes_modkit_pileup_bedMethyl.gz"
sst_region <- "chr16:23884573-23895958"

# Pick an RNA locus with real signal: SNAP25 first, GAPDH fallback.
rna_region <- local({
  s <- read_bigwig(unname(uhrr_bw[1]), "chr20", 10254500, 10262500, bins = 4)
  if (nrow(s) > 0 && sum(s$score, na.rm = TRUE) > 0) "chr20:10254500-10262500"
  else "chr12:6534000-6544000"
})
cat("rna_region =", rna_region, "\n")

# ---- Locus plots -----------------------------------------------------------
render("locus-basic",
  plot_locus(human_bam, region = human_region, mods = "5mC", bam_labels = "MCF7",
             gtf_file = human_gtf))
render("locus-two-samples",
  plot_locus(c(mouse_nc, mouse_ptfe), region = mouse_region, mods = "5mC",
             bam_labels = c("NC", "PTFE_400"),
             bam_colors = c("#1F77B4", "#D62728")))
render("locus-canonical",
  plot_locus(human_bam, region = human_region, mods = "5mC", bam_labels = "MCF7",
             gtf_file = human_gtf, show_canonical = TRUE))
render("locus-rawstat",
  plot_locus(human_bam, region = human_region, mods = "5mC", bam_labels = "MCF7",
             gtf_file = human_gtf, show_mod_prob = TRUE))
render("locus-split-strand",
  plot_locus(human_bam, region = human_region, mods = "5mC", bam_labels = "MCF7",
             gtf_file = human_gtf, split_strand = TRUE))
render("locus-heatmap",
  plot_locus(human_bam, region = human_region, mods = "5mC", bam_labels = "MCF7",
             gtf_file = human_gtf, show_meth_heatmap = TRUE))
render("locus-coverage",
  plot_locus(human_bam, region = human_region, mods = "5mC", bam_labels = "MCF7",
             gtf_file = human_gtf, coverage_bams = human_bam,
             show_coverage = TRUE, coverage_ylim_log = TRUE))
render("locus-phased",
  plot_locus(human_bam, region = human_region, mods = "5mC", bam_labels = "MCF7",
             gtf_file = human_gtf, show_phased = TRUE))
render("locus-motif",
  plot_locus(human_bam, region = human_region, mods = "5mC", bam_labels = "MCF7",
             gtf_file = human_gtf, ref_fasta = human_ref, motif = "CG"))
render("locus-ct",
  plot_locus(ctbam_files = human_ct, region = gapdh_region, mods = "5mC",
             bam_labels = "NA12878 EM-seq", gtf_file = human_gtf))
render("locus-rna",
  plot_locus(uhrr_bam, region = rna_region, rna_mode = TRUE, mods = "m6A",
             bam_labels = "UHRR", gtf_file = human_gtf))
render("locus-extract",
  plot_locus(extract_files = c(ext_nc, ext_t1, ext_t2), region = sst_region,
             mods = "5mC", bam_labels = c("NC", "Treat1", "Treat2")))
render("locus-extract-pileup",
  plot_locus(extract_files = c(ext_nc, ext_t1, ext_t2),
             bedmethyl_files = c(pile_nc, pile_t1, pile_t2),
             region = sst_region, mods = "5mC",
             bam_labels = c("NC", "Treat1", "Treat2")))

# ---- bigWig browser --------------------------------------------------------
render("bigwig-basic",
  plot_bigwig(mouse_bw, region = mouse_region, gtf_file = mouse_gtf8,
              bw_labels = c("H3K4me3 L", "H3K4me3 mP")))
render("bigwig-heatmap",
  plot_bigwig(mouse_bw, region = mouse_region, bw_ht = TRUE,
              bw_labels = c("H3K4me3 L", "H3K4me3 mP")))
render("bigwig-grid",
  plot_bigwig_grid(genes = c("Agrp"), gtf_file = mouse_gtf8,
                   bw_files = mouse_bw, bw_labels = c("H3K4me3 L", "H3K4me3 mP"),
                   ncol = 1))
render("bigwig-rna",
  plot_bigwig(unname(uhrr_bw), region = "chr7:5553000-5560000",
              bw_labels = names(uhrr_bw)))
render("bigwig-chr-axis",
  plot_bigwig(unname(uhrr_bw[1:2]), region = "chr7:5553000-5560000",
              bw_labels = names(uhrr_bw)[1:2], gtf_file = human_gtf,
              chr_axis = "ideogram",
              cytoband_file = "test/human/cytoband/hg38.cytoBand.txt.gz"))

# ---- Segmeth-backed analysis plots -----------------------------------------
segs1 <- run_segmeth(human_bam, human_bed, mods = "5mC", verbose = FALSE)
segs2 <- run_segmeth(human_bam2, human_bed, mods = "5mC", verbose = FALSE)
segs_multi <- run_segmeth(c(human_bam, human_bam2), human_bed, mods = "5mC",
                          labels = c("ATCC", "ECACC"), verbose = FALSE)

render("segplot-strip",    plot_segplot(segs_multi, type = "strip"))
render("segplot-violin",   plot_segplot(segs_multi, type = "violin"))
render("segplot-ridge",    plot_segplot(segs_multi, type = "ridge"))
render("segplot-combined", plot_segplot(segs_multi, type = "combined"))
render("scatter",
  plot_scatter(segs_multi, sampleA = "ATCC", sampleB = "ECACC"))
render("meth-heatmap",
  plot_meth_heatmap(segs_multi, cluster_intervals = TRUE))
render("correlation", plot_correlation(segs_multi))
render("haplotype",
  plot_haplotype(segs1, segs2, label_a = "MCF7 ATCC", label_b = "MCF7 ECACC"))
render("scoredist", plot_scoredist(c(human_bam, human_bam2),
                                   labels = c("ATCC", "ECACC")))
render("composite",
  plot_composite(human_bam, human_bed, human_ref, human_ref,
                 motif = "CG", mod = "5mC"))
render("circos",
  plot_circos(human_bam, region = "chr19:56160000-56200000",
              mods = "5mC", gtf_file = human_gtf))

# ---- QC plots (composites, as the README shows them) -----------------------
md <- read_mod_bam(human_bam, chroms = "chr19", max_reads = 4000, verbose = FALSE)
render("qc-panel-composition",
  arrange_plots(list(plot_mod_frequency(md, top_n = 8),
                     plot_mod_density(md),
                     plot_mod_composition(md),
                     plot_cooccurrence(md)), ncol = 2),
  w = 12, h = 9)
render("qc-panel-genomic",
  arrange_plots(list(plot_mod_landscape(md, bin_width = 1e5),
                     plot_genome_track(md, "chr19", 56172382, 56187168),
                     plot_metagene(md, n_bins = 50)), ncol = 2),
  w = 12, h = 8)
tryCatch(plot_summary_composite(md, type = "composition", output_dir = tmp),
  error = function(e) cat("FAIL qc_composition:", conditionMessage(e), "\n"))
tryCatch(plot_summary_composite(md, type = "genomic", output_dir = tmp),
  error = function(e) cat("FAIL qc_genomic:", conditionMessage(e), "\n"))

# ---- Gene-body metagene (RNA) ----------------------------------------------
rna_md <- read_rna_bam(uhrr_bam, chroms = "chr20", max_reads = 30000,
                       verbose = FALSE)
rna_genes <- load_gtf_genes(human_gtf, "chr20", 10200000, 10400000)
render("metagene-genes",
  plot_metagene_genes(rna_md, rna_genes, chrom = "chr20", mod = "m6A"))

# ---- Composable layer API ---------------------------------------------------
genes_df <- load_gtf_genes(human_gtf, "chr19", 56172382, 56187168)
render("layers-custom",
  custom_mod_plot(md, "chr19", 56172382, 56187168) +
    layer_gene_model(genes_df, y_position = -2) +
    theme_nanopre())
render("bed-track",
  plot_bed(human_bed, region = human_region))
render("link-arcs",
  plot_link(data.frame(
    chrom = "chr19",
    start = c(56172500, 56175000, 56179000),
    end   = c(56184000, 56187000, 56186000)),
    region = human_region, link_arc_height = 0.6))

# ---- Console-output snippets (README text blocks) ---------------------------
cap("read_mod_bam", {
  x <- read_mod_bam(human_bam, chroms = "chr19", max_reads = 2000, verbose = FALSE)
  cat("cols:", paste(names(x), collapse = ", "), "\n\n")
  print(head(x, 4))
})
cap("read_rna_bam", {
  x <- read_rna_bam(uhrr_bam, chroms = "chr20", max_reads = 2000,
                    mods = "m6A", verbose = FALSE)
  cat("cols:", paste(names(x), collapse = ", "), "\n\n")
  print(head(x, 3))
})
cap("read_ct_bam", {
  x <- read_ct_bam(human_ct, chroms = "chr12", max_reads = 1000, verbose = FALSE)
  cat("cols:", paste(names(x), collapse = ", "), "\n\n")
  print(head(x, 3))
})
cap("read_bedmethyl", {
  x <- read_bedmethyl(pile_nc, "chr16", 23884573, 23895958, mods = "5mC")
  print(head(x, 3))
})
cap("read_modkit_extract", {
  x <- read_modkit_extract(ext_nc, "chr16", 23884573, 23895958, mods = "5mC")
  cat("cols:", paste(names(x), collapse = ", "), "\n\n")
  print(head(x, 3))
})
cap("modcalls-roundtrip", {
  x <- read_mod_bam(human_bam, chroms = "chr19", max_reads = 500, verbose = FALSE)
  write_modcalls(x, "output/example.modcalls")
  y <- read_modcalls("output/example.modcalls", "chr19", 56172382, 56187168)
  cat("wrote output/example.modcalls ; read back", nrow(y), "rows\n\n")
  print(head(y, 3))
})
cap("modpos-roundtrip", {
  x <- read_mod_bam(human_bam, chroms = "chr19", max_reads = 500, verbose = FALSE)
  mp <- summarize_mod_positions(x)
  write_modpos(mp, "output/example.modpos")
  y <- read_modpos("output/example.modpos", "chr19", 56172382, 56187168)
  cat("cols:", paste(names(y), collapse = ", "), "\n\n")
  print(head(y, 3))
})
cap("load_gtf_genes", {
  g <- load_gtf_genes(human_gtf, "chr19", 56172382, 56187168)
  cat(length(g), "genes; first entry:\n\n")
  str(g[[1]], max.level = 1)
})
cap("read_bed_annotations",
  print(head(read_bed_annotations(human_bed, "chr19", 56172382, 56187168), 3)))
cap("read_bigwig",
  print(head(read_bigwig(mouse_bw[1], "chr8", 105535000, 105650000, bins = 5), 3)))
cap("classify_calls", {
  x <- classify_calls(c(0.05, 0.5, 0.82, 0.93, 0.19),
                      meth_thresh = 0.8, can_thresh = 0.8)
  print(x)
})
cap("auto_threshold", {
  set.seed(1)
  probs <- read_mod_bam(human_bam, chroms = "chr19", max_reads = 500,
                       verbose = FALSE)$probability
  print(auto_threshold(probs[1:10000]))
})
cap("filter_by_read", {
  x <- read_mod_bam(human_bam, chroms = "chr19", max_reads = 1000, verbose = FALSE)
  y <- filter_by_read(x, min_calls = 10, min_frac = 0.05, max_frac = 0.95)
  cat(nrow(x), "calls ->", nrow(y), "calls after per-read filtering\n")
})
cap("motif", {
  cat("resolve_motif('DRACH'):\n"); print(head(resolve_motif("DRACH")))
  cat("\nfind_motif_sites('ACGCGTTACG', 'CG'):\n")
  print(find_motif_sites("ACGCGTTACG", "CG"))
  m <- read_mod_bam(mouse_nc, chroms = "chr8", max_reads = 2000,
                    verbose = FALSE)
  m <- m[m$pos >= 105535000 & m$pos <= 105650000, ]
  cat("\ntable(check_motif(mm10_chr8.fa, chr8, positions, 'CG',",
      "is_reverse = strand == '-')):\n")
  print(table(check_motif(mouse_ref, "chr8", m$pos, "CG",
                          is_reverse = m$strand == "-")))
})
cap("mod-space", {
  pos <- sort(sample(56172382:56187168, 400))
  map <- build_mod_space_map(pos)
  cat("to_mod_space: genomic", pos[1], "and", pos[400], "-> mod-space",
      to_mod_space(pos)[1], "and", to_mod_space(pos)[400], "\n")
  cat("mod_to_genomic(1, map) =", mod_to_genomic(1, map), "\n")
  cat("auto_mod_space keeps", nrow(auto_mod_space(map)),
      "of", nrow(map), "ticks\n")
})
cap("smooth", {
  w <- generate_window(11, "hanning")
  cat("hanning(11):", sprintf("%.2f", w), "\n")
  x <- sin(seq(0, 2 * pi, length.out = 100)) + rnorm(100, 0, 0.2)
  y <- smooth_np(x, 11, "hanning")
  cat("smooth_np: first 5 raw  ", sprintf("%.2f", x[1:5]), "\n")
  cat("           first 5 smooth", sprintf("%.2f", y[1:5]), "\n")
})
cap("mask_meth_frac", {
  d <- data.frame(n_total = c(50, 3, 0),
                  frac = c(0.80, 0.33, 0.10))
  print(mask_meth_frac(d, cutoff = 20))
})
cap("run_segmeth", {
  cat("cols:", paste(names(segs_multi), collapse = ", "), "\n\n")
  print(segs_multi[1:3, c(1, 2, 6, 10)])
})
cap("dmr_test",
  print(dmr_test(segs_multi, sample1 = "ATCC", sample2 = "ECACC",
                 mods = "5mC", min_calls = 5)))
cap("ks_test", {
  a <- segs_multi$ATCC_5mC_methfrac[segs_multi$ATCC_5mC_meth_calls >= 5]
  b <- segs_multi$ECACC_5mC_methfrac[segs_multi$ECACC_5mC_meth_calls >= 5]
  print(ks_test_meth(a, b))
  print(ks_test_segmeth(segs_multi, sample1 = "ATCC", sample2 = "ECACC",
                        mods = "5mC"))
})
cap("summarize_read_mods", {
  s <- summarize_read_mods(md)
  cat("cols:", paste(names(s), collapse = ", "), "\n\n")
  print(head(s, 4))
})
cap("methylation_entropy", {
  e <- methylation_entropy(md, k = 4L)
  cat("cols:", paste(names(e), collapse = ", "), "\n\n")
  print(head(e, 4))
})
cap("write_wgmeth", {
  p <- write_wgmeth(human_bam, mods = "5mC", chroms = "chr19",
                    min_coverage = 3,
                    output_path = "output/wgmeth_example.bedmethyl")
  cat("wrote", p, "\n\n")
  cat(readLines(p, n = 4), sep = "\n")
})

# ---- Convert everything to webp ---------------------------------------------
close(txt_con)
n_ok <- 0; n_fail <- 0
for (nm in names(png_done)) {
  dst <- file.path(assets, paste0(nm, ".webp"))
  if (to_webp(png_done[[nm]], dst)) n_ok <- n_ok + 1 else n_fail <- n_fail + 1
}
for (pair in list(c("QC_composition.pdf", "qc-summary-composition.webp"),
                  c("QC_genomic.pdf",     "qc-summary-genomic.webp"))) {
  src <- file.path(tmp, pair[1])
  if (file.exists(src)) {
    if (pdf_to_webp(src, file.path(assets, pair[2]))) n_ok <- n_ok + 1 else n_fail <- n_fail + 1
  } else { cat("skip (no pdf):", pair[1], "\n"); n_fail <- n_fail + 1 }
}
unlink(tmp, recursive = TRUE)
unlink("Rplots.pdf")
cat(sprintf("\nDONE: %d ok, %d fail\n", n_ok, n_fail))
