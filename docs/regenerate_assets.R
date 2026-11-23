#!/usr/bin/env Rscript
# Regenerate the docs/assets/*.webp figures + output/example_outputs.txt
# (console-output snippets for the guides) from the current code and curated
# local test dataset. Only supported local-data figures are rendered here;
# other existing assets stay untouched. Run from the repository root:
#   Rscript docs/regenerate_assets.R
# Dataset paths and boundaries: docs/test-data.md.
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

# ---- Test data (the four Zenodo groups; see AGENTS.md "Test Data") ----------
# mouse H3K4me3 (GSE242515) + MACS2 peaks + fake CTCF motif
mouse_bw     <- c("test/mouse/bigwig/GSE242515_H3K4me3.RS2.merged.ext150.bigWig",
                  "test/mouse/bigwig/GSE242515_H3K4me3.RS4.merged.ext150.bigWig",
                  "test/mouse/bigwig/GSE242515_H3K4me3.RS8.merged.ext150.bigWig")
mouse_bw_labels <- c("RS2", "RS4", "RS8")
mouse_peak   <- c("test/mouse/bed/GSE242515_H3K4me3_RS2_peaks.bed",
                  "test/mouse/bed/GSE242515_H3K4me3_RS4_peaks.bed",
                  "test/mouse/bed/GSE242515_H3K4me3_RS8_peaks.bed")
mouse_motif  <- "test/mouse/motif/DAZL_CTCF_motif.txt"
mouse_gtf    <- "test/mouse/gtf/mm10_ensembl_chr8.gtf.gz"
mouse_gtf_full <- "test/mouse/gtf/mm10_ensembl_full.gtf.gz"
mouse_cyto   <- "test/mouse/cytoband/mm10.cytoBand.txt.gz"
mouse_region <- "chr8:85000000-86000000"        # Itfg1, H3K4me3 signal
mouse_peak_region <- "chr1:4400000-4700000"     # MACS2 peaks
dazl_region  <- "chr17:50277393-50295620"       # fake CTCF motif window
chrm_bw      <- c("test/mouse/chrm/NC_forward.bigwig",
                  "test/mouse/chrm/NC_reverse.bigwig",
                  "test/mouse/chrm/Treat1_forward.bigwig",
                  "test/mouse/chrm/Treat1_reverse.bigwig")
chrm_gatc    <- c("test/mouse/chrm/Treat2_GATC_forward.bigwig",
                  "test/mouse/chrm/Treat2_GATC_reverse.bigwig")
chrm_gatc_bed <- "test/mouse/bed/mm10_chrM_GATC_locate.bed"
# human ONT dorado hereditary-cancer control (three mods in one MM tag, no VCFs)
ont_bam      <- "test/human/ont_dorado/barcode13_dorado_2.1.2_5mC_5hmC_6mA_hg38_chr2_13_17_sort.bam"
ont_bam2     <- "test/human/ont_dorado/barcode14_dorado_2.1.2_5mC_5hmC_6mA_hg38_chr2_13_17_sort.bam"
ont_region   <- "chr17:31278000-31338000"
ont_start    <- 31278000L
ont_end      <- 31338000L
# human PacBio Revio movies + sawfish phased small variants
pb_use1      <- "test/human/pacbio/m84009_250920_065744_s3.120Gb.GRCh38.haplotagged_sort_chr19.bam"
pb_use2      <- "test/human/pacbio/pb_hg002_use2_haplotagged_chr19.bam"
pb_vcf1      <- "test/human/vcf/m84009_250920_065744_s3.120Gb.small_variants.phased.vcf.gz"
pb_vcf2      <- "test/human/vcf/m84009_250921_121606_s3.120Gb.small_variants.phased.vcf.gz"
pb_region    <- "chr19:56779437-56871371"
# support: annotations + reference
human_gtf    <- "test/human/gtf/Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz"
human_ref17  <- "test/human/ref/hg38_chr17.fa"
human_cyto   <- "test/human/cytoband/hg38.cytoBand.txt.gz"
mouse_ref8   <- "test/mouse/ref/mm10_chr8.fa"

# One read-level table reused by the layer / reader / transform snippets.
md <- read_mod_bam(ont_bam, region = ont_region, mods = c("5mC", "5hmC", "6mA"),
                   verbose = FALSE)
cat(sprintf("ONT read table: %d calls over %d reads\n", nrow(md),
            length(unique(md$read_id))))

# ---- Locus plots (ONT walkthrough + PacBio phased/variant) ------------------
render("locus-basic",
  plot_locus(ont_bam, region = ont_region, mods = "5mC",
             bam_labels = "barcode13", gtf_file = human_gtf))
render("locus-two-samples",
  plot_locus(c(ont_bam, ont_bam2), region = ont_region, mods = "5mC",
             bam_labels = c("barcode13", "barcode14"),
             bam_colors = c("#1F77B4", "#D62728")))
render("locus-canonical",
  plot_locus(ont_bam, region = ont_region, mods = c("5mC", "5hmC", "6mA"),
             bam_labels = "barcode13", gtf_file = human_gtf,
             show_canonical = TRUE))
render("locus-rawstat",
  plot_locus(ont_bam, region = ont_region, mods = "5mC",
             bam_labels = "barcode13", gtf_file = human_gtf,
             show_mod_prob = TRUE))
render("locus-split-strand",
  plot_locus(ont_bam, region = ont_region, mods = "5mC",
             bam_labels = "barcode13", gtf_file = human_gtf,
             split_strand = TRUE))
render("locus-heatmap",
  plot_locus(ont_bam, region = ont_region, mods = "5mC",
             bam_labels = "barcode13", gtf_file = human_gtf,
             show_meth_heatmap = TRUE))
render("locus-coverage",
  plot_locus(ont_bam, region = ont_region, mods = "5mC",
             bam_labels = "barcode13", gtf_file = human_gtf,
             show_coverage = TRUE, coverage_ylim = c(0, 200)))
render("locus-phased",
  plot_locus(pb_use1, region = pb_region, mods = "5mC",
             bam_labels = "Use1", gtf_file = human_gtf,
             show_phased = TRUE, show_phasediff = TRUE,
             phase_labels = "1:Father,2:Mother"))
render("locus-motif",
  plot_locus(ont_bam, region = ont_region, mods = "5mC",
             bam_labels = "barcode13", gtf_file = human_gtf,
             ref_fasta = human_ref17, motif = "CG"))
render("variant-strip",
  plot_locus(pb_use1, region = pb_region, mods = "5mC", max_reads = 60,
             vcf_file = pb_vcf1, gtf_file = human_gtf))

# ---- bigWig browser (GSE242515 H3K4me3, mm10) -------------------------------
render("bigwig-basic",
  plot_bigwig(mouse_bw, region = mouse_region, gtf_file = mouse_gtf,
              bw_labels = mouse_bw_labels))
render("bigwig-heatmap",
  plot_bigwig(mouse_bw, region = mouse_region, bw_ht = TRUE,
              bw_labels = mouse_bw_labels))
render("bigwig-grid",
  plot_bigwig_grid(genes = c("Itfg1"), gtf_file = mouse_gtf,
                   bw_files = mouse_bw[1:2], bw_labels = mouse_bw_labels[1:2],
                   ncol = 1))
render("bigwig-chr-axis",
  plot_bigwig(mouse_bw[1:2], region = mouse_region,
              bw_labels = mouse_bw_labels[1:2], gtf_file = mouse_gtf,
              chr_axis = "ideogram", cytoband_file = mouse_cyto))
render("bigwig-peaks",
  plot_bigwig(mouse_bw, region = mouse_peak_region, bw_labels = mouse_bw_labels,
              bed_files = mouse_peak,
              bed_labels = paste0(mouse_bw_labels, " peaks")))
render("bigwig-motif",
  plot_bigwig(mouse_bw[1], region = dazl_region, bw_labels = "RS2",
              gtf_file = mouse_gtf_full, motif_files = mouse_motif,
              motif_labels = "CTCF (fake)"))

# ---- circos: locus rings (ONT) + chrM coverage rings ------------------------
render("circos",
  plot_circos(ont_bam, region = ont_region, labels = "barcode13", mods = "5mC",
              gene_ring_show = TRUE, gtf_file = human_gtf,
              read_marker_size = 0.8, marker_alpha = 0.7))
render("circos-chrm",
  plot_circos_bigwig(c(chrm_bw, chrm_gatc), region = "chrM:1-16299",
                     bw_labels = c("NC fwd", "NC rev", "Treat1 fwd", "Treat1 rev",
                                   "GATC fwd", "GATC rev"),
                     gtf_file = mouse_gtf_full,
                     bed_files = chrm_gatc_bed, bed_labels = "GATC",
                     bw_label_pos = "radial"))

# ---- Composable layer API + BED/link tracks ---------------------------------
render("layers-custom",
  custom_mod_plot(md, "chr17", ont_start, ont_end) +
    layer_gene_model(load_gtf_genes(human_gtf, "chr17", ont_start, ont_end),
                     y_position = -2) +
    theme_nanopre())
render("bed-track",
  plot_bed(mouse_peak[1], region = mouse_peak_region))
render("link-arcs",
  plot_link(data.frame(
    chrom = "chr1",
    start = c(4410000, 4490000, 4580000),
    end   = c(4490000, 4580000, 4660000)),
    region = mouse_peak_region, link_arc_height = 0.6))

# ---- Console-output snippets (guide text blocks) --------------------------
cap("read_mod_bam", {
  x <- md[md$pos >= ont_start & md$pos <= ont_start + 20000, ]
  cat("cols:", paste(names(x), collapse = ", "), "\n\n")
  print(head(x, 4))
})
cap("modcalls-roundtrip", {
  x <- md[md$pos >= ont_start & md$pos <= ont_start + 20000, ]
  unlink("output/example.modcalls", recursive = TRUE)
  write_modcalls(x, "output/example.modcalls")
  y <- read_modcalls("output/example.modcalls", "chr17", ont_start, ont_start + 20000)
  cat("wrote output/example.modcalls ; read back", nrow(y), "rows\n\n")
  print(head(y, 3))
})
cap("modpos-roundtrip", {
  x <- md[md$pos >= ont_start & md$pos <= ont_start + 20000, ]
  mp <- summarize_mod_positions(x)
  mp$meth_frac <- with(mp, ifelse(n_calls > 0, n_mod / n_calls, NA_real_))
  unlink("output/example.modpos", recursive = TRUE)
  write_modpos(mp, "output/example.modpos")
  y <- read_modpos("output/example.modpos", "chr17", ont_start, ont_start + 20000)
  cat("cols:", paste(names(y), collapse = ", "), "\n\n")
  print(head(y, 3))
})
cap("load_gtf_genes", {
  g <- load_gtf_genes(human_gtf, "chr17", ont_start, ont_end)
  cat(length(g), "genes; first entry:\n\n")
  str(g[[1]], max.level = 1)
})
cap("read_bed_annotations",
  print(head(read_bed_annotations(mouse_peak[1], "chr1", 4400000, 4700000), 3)))
cap("read_bigwig",
  print(head(read_bigwig(mouse_bw[1], "chr8", 85000000, 86000000, bins = 5), 3)))
cap("classify_calls", {
  x <- classify_calls(c(0.05, 0.5, 0.82, 0.93, 0.19),
                      meth_thresh = 0.8, can_thresh = 0.8)
  print(x)
})
cap("auto_threshold", {
  set.seed(1)
  print(auto_threshold(md$probability[1:10000]))
})
cap("filter_by_read", {
  y <- filter_by_read(md, min_calls = 10, min_frac = 0.05, max_frac = 0.95)
  cat(nrow(md), "calls ->", nrow(y), "calls after per-read filtering\n")
})
cap("motif", {
  cat("resolve_motif('DRACH'):\n"); print(head(resolve_motif("DRACH")))
  cat("\nfind_motif_sites('ACGCGTTACG', 'CG'):\n")
  print(find_motif_sites("ACGCGTTACG", "CG"))
  m <- md[md$mod_name == "5mC" & md$call == "modified", ]
  cat("\ntable(check_motif(hg38_chr17.fa, chr17, positions, 'CG',",
      "is_reverse = strand == '-')):\n")
  print(table(check_motif(human_ref17, "chr17", m$pos, "CG",
                          is_reverse = m$strand == "-")))
})
cap("mod-space", {
  pos <- sort(sample(ont_start:ont_end, 400))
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

# ---- Interval analysis: 1-kb bins over the ONT window (segmeth family) ------
# The DMR/scatter/heatmap demos need many intervals, not the 3-bin walkthrough
# BED; 1-kb tiles over the same curated window keep every figure regenerable.
ont_bam3 <- "test/human/ont_dorado/barcode15_dorado_2.1.2_5mC_5hmC_6mA_hg38_chr2_13_17_sort.bam"
dir.create("output/docs", recursive = TRUE, showWarnings = FALSE)
bins_bed <- "output/docs/regions_bins.bed"
bs <- seq(ont_start, ont_end - 1000L, by = 1000L)
write.table(data.frame(chrom = "chr17", start = bs, end = bs + 999L,
                       name = sprintf("bin%02d", seq_along(bs))),
            bins_bed, sep = "\t", quote = FALSE, row.names = FALSE,
            col.names = FALSE)
segs <- run_segmeth(c(ont_bam, ont_bam2), bins_bed, mods = "5mC",
                    labels = c("sample1", "sample2"), verbose = FALSE)
segs3 <- run_segmeth(c(ont_bam, ont_bam2, ont_bam3), bins_bed, mods = "5mC",
                     labels = c("sample1", "sample2", "sample3"),
                     verbose = FALSE)
dm <- dmr_test(segs, exper = "sample1", control = "sample2", mods = "5mC")

render("segplot-strip", plot_segplot(segs[seq_len(6), ], type = "strip"))
render("segplot-violin", plot_segplot(segs[seq_len(6), ], type = "violin"))
render("segplot-ridge", plot_segplot(segs[seq_len(6), ], type = "ridge"))
render("segplot-combined", plot_segplot(segs[seq_len(6), ], type = "combined"))
render("scatter",
  plot_meth_scatter(segs, exper = "sample1", control = "sample2",
                    show_density = TRUE))
render("meth-heatmap", plot_meth_heatmap(segs, cluster_intervals = TRUE))
render("correlation", plot_correlation(segs, method = "pearson"))
render("dmr-volcano", plot_dmr_volcano(dm, theme = "classic"))
render("dmr-heatmap", plot_dmr_heatmap(dm))
render("scoredist",
  plot_scoredist(c(ont_bam, ont_bam2), mods = "5mC",
                 labels = c("sample1", "sample2")))

# ---- Enrichment demo: 20 narrow tiles vs the full bin background -----------
enr_tiles <- data.frame(chrom = "chr17",
                        start = ont_start + seq(0L, 38000L, by = 2000L),
                        end = ont_start + seq(0L, 38000L, by = 2000L) + 399L)
annot <- annotate_regions(as_regions(enr_tiles), gtf_file = human_gtf)
bgannot <- annotate_regions(as_regions(data.frame(chrom = "chr17",
                                                  start = bs, end = bs + 999L)),
                            gtf_file = human_gtf)
enr <- enrich_features(annot, bgannot)
render("enrich-dotplot", plot_enrich_dotplot(enr))
render("enrich-barplot", plot_enrich_barplot(enr))
render("enrich-lollipop", plot_enrich_lollipop(enr))
render("annotation-bar", plot_annotation_bar(annot))

# ---- QC composites (composition + genomic sides) ----------------------------
render("qc-panel-composition",
  arrange_plots(list(plot_mod_frequency(md, top_n = 8),
                     plot_mod_density(md),
                     plot_mod_composition(md),
                     plot_cooccurrence(md)), ncol = 2))
render("qc-panel-genomic",
  arrange_plots(list(plot_mod_landscape(md, bin_width = 5000),
                     plot_genome_track(md, "chr17", ont_start, ont_end),
                     plot_metagene(md, n_bins = 50)), ncol = 2))
render("qc-summary-composition", plot_summary_composite(md, type = "composition"))
render("qc-summary-genomic",
  plot_summary_composite(md, type = "genomic", chrom = "chr17", bin_width = 5000))

# ---- Metagene: per-gene profiles + the CLI heatmap mode ---------------------
genes17 <- load_gtf_genes(human_gtf, "chr17", ont_start, ont_end)
render("metagene-genes", plot_metagene_genes(md, genes17, chrom = "chr17",
                                             mod = "5mC"))
unlink("output/docs/metagene.modcalls", recursive = TRUE)
write_modcalls(md, "output/docs/metagene.modcalls")
# gene-body rows need genes fully covered by the extracted window; the
# partially-covered NF1 body would tile almost entirely NA
in_win <- vapply(genes17,
                 function(g) g$start >= ont_start && g$end <= ont_end, logical(1))
render("metagene-heatmap",
  plot_metagene_heatmap("output/docs/metagene.modcalls", genes = genes17[in_win],
                        chrom = "chr17", mod = "5mC"))

# ---- MultiOmics composer: each block alone on the curated data --------------
render("multiomics-reads",
  plot_multiomics(bam_files = ont_bam, region = ont_region, gtf_file = human_gtf,
                  chr_axis = "default",
                  locus_args = list(mods = "5mC", max_reads = 80,
                                    bam_labels = "barcode13")))
render("multiomics-signal",
  plot_multiomics(bw_files = mouse_bw[1:2], region = mouse_region,
                  gtf_file = mouse_gtf, chr_axis = "default",
                  bw_args = list(bw_labels = mouse_bw_labels[1:2])))

# ---- Convert everything to webp ---------------------------------------------
close(txt_con)
n_ok <- 0; n_fail <- 0
for (nm in names(png_done)) {
  dst <- file.path(assets, paste0(nm, ".webp"))
  if (to_webp(png_done[[nm]], dst)) n_ok <- n_ok + 1 else n_fail <- n_fail + 1
}
unlink(tmp, recursive = TRUE)
unlink("Rplots.pdf")
cat(sprintf("\nDONE: %d ok, %d fail\n", n_ok, n_fail))
