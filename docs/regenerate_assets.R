#!/usr/bin/env Rscript
# Regenerate the docs/assets/*.webp screenshots from the current code + test data.
# Usage: Rscript docs/regenerate_assets.R   (run from the repo root)
# Requires ImageMagick (`magick`) and ghostscript (`gs`) on PATH for PDF->webp.
suppressPackageStartupMessages(library(ggMod))

tmp <- "output/render_tmp"
unlink(tmp, recursive = TRUE); dir.create(tmp, recursive = TRUE, showWarnings = FALSE)
assets <- "docs/assets"
png_done <- list()

# expr is a lazy promise; force() inside tryCatch isolates per-plot failures.
render <- function(name, expr, w = 10, h = 6) {
  p <- tryCatch(force(expr),
    error = function(e) { cat("FAIL", name, ":", conditionMessage(e), "\n"); NULL })
  if (is.null(p)) return(invisible(NULL))
  path <- file.path(tmp, paste0(name, ".png"))
  ww <- attr(p, "width") %||% w
  hh <- attr(p, "height") %||% h
  tryCatch(ggplot2::ggsave(path, p, width = ww, height = hh, dpi = 110, device = ragg::agg_png),
    error = function(e) cat("GGSAVE FAIL", name, ":", conditionMessage(e), "\n"))
  if (file.exists(path)) { png_done[[name]] <<- path; cat("rendered:", name, "\n") }
}

# Test data (see CLAUDE.md "Test Data" for how to obtain these)
human_bam  <- "test/-tests-main/data/MCF7_ATCC.modification_tags.caps_MM_ML.bam"
human_gtf  <- "test/-tests-main/data/Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz"
human_bed  <- "test/-tests-main/MCF7.example.segments.bed"
mouse_nc   <- "test/Mouse_PTFE_NC_dorado_1.0.2_5mC_5hmC_6mA_model_align_mm10_sort_Agrp_gene.bam"
mouse_ptfe <- "test/Mouse_PTFE_400_merge_dorado_1.0.2_5mC_5hmC_6mA_model_align_mm10_sort_Agrp_gene.bam"
human_region <- "chr19:56172382-56187168"
mouse_region <- "chr8:105535000-105650000"

# Locus variants
render("01_locus_mouse_nc",
  plot_locus(mouse_nc, mouse_region, mods = "5mC", labels = "NC"))
render("02_locus_mouse_two",
  plot_locus(c(mouse_nc, mouse_ptfe), mouse_region, mods = "5mC",
             labels = c("NC", "PTFE_400"), colors = c("#1F77B4", "#D62728")))
render("12_locus_canonical",
  plot_locus(human_bam, human_region, mods = "5mC", show_canonical = TRUE, labels = "MCF7"))
render("13_locus_rawstat",
  plot_locus(human_bam, human_region, mods = "5mC", show_raw_stat = TRUE, labels = "MCF7"))
render("14_locus_gene_vav1",
  plot_locus(human_bam, human_region, mods = "5mC", gtf_file = human_gtf, labels = "MCF7"))
render("15_locus_coverage",
  plot_locus(human_bam, human_region, mods = "5mC", plot_coverage = human_bam, labels = "MCF7"))

# Segmeth-backed plots
segs1 <- run_segmeth(human_bam, human_bed, mods = "5mC", verbose = FALSE)
segs_multi <- run_segmeth(rep(human_bam, 2), human_bed, mods = "5mC",
                          labels = c("ctl", "treat"), verbose = FALSE)
render("04_scatter",        plot_scatter(segs_multi, sampleA = "ctl", sampleB = "treat"))
render("05_heatmap",        plot_meth_heatmap(segs1))
render("06_segplot",        plot_segplot(segs1, type = "strip"))
render("07_segplot_violin", plot_segplot(segs1, type = "violin"))
render("08_scoredist",      plot_scoredist(human_bam, mods = "5mC"))

# QC composites (function writes PDFs directly)
md <- read_mod_bam(human_bam, max_reads = 200, verbose = FALSE)
tryCatch(plot_summary_composite(md, type = "composition", output_dir = tmp),
  error = function(e) cat("FAIL qc_composition:", conditionMessage(e), "\n"))
tryCatch(plot_summary_composite(md, type = "genomic", output_dir = tmp),
  error = function(e) cat("FAIL qc_genomic:", conditionMessage(e), "\n"))

# Convert. NB: pass -quality and its value as separate vector elements.
to_webp <- function(src, dst) {
  st <- system2("magick", c(src, "-quality", "90", dst), stdout = TRUE, stderr = TRUE)
  ok <- file.exists(dst) && file.info(dst)$size > 0
  if (!ok) cat("WEBP FAIL:", dst, "\n", paste(st, collapse = "\n"), "\n") else cat("webp:", basename(dst), "\n")
  ok
}
pdf_to_webp <- function(src, dst) {
  st <- system2("magick", c("-density", "140", src, "-quality", "90", dst), stdout = TRUE, stderr = TRUE)
  ok <- file.exists(dst) && file.info(dst)$size > 0
  if (!ok) cat("WEBP FAIL:", dst, "\n", paste(st, collapse = "\n"), "\n") else cat("webp:", basename(dst), "(pdf)\n")
  ok
}

n_ok <- 0; n_fail <- 0
for (nm in names(png_done))
  if (to_webp(png_done[[nm]], file.path(assets, paste0(nm, ".webp")))) n_ok <- n_ok + 1 else n_fail <- n_fail + 1
for (pair in list(c("QC_composition.pdf", "qc_summary_composition.webp"),
                  c("QC_genomic.pdf",     "qc_summary_genomic.webp"))) {
  src <- file.path(tmp, pair[1])
  if (file.exists(src)) {
    if (pdf_to_webp(src, file.path(assets, pair[2]))) n_ok <- n_ok + 1 else n_fail <- n_fail + 1
  } else { cat("skip (no pdf):", pair[1], "\n"); n_fail <- n_fail + 1 }
}
unlink(tmp, recursive = TRUE)
cat(sprintf("\nDONE: %d ok, %d fail\n", n_ok, n_fail))
