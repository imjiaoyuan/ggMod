context("Bigwig I/O")

test_that("read_bigwig returns NULL for non-existent file", {
  result <- suppressWarnings(
    read_bigwig("/nonexistent/file.bw", "chr1", 1, 1000)
  )
  expect_null(result)
})

test_that("read_bigwig accepts bins parameter", {
  result <- suppressWarnings(
    read_bigwig("/nonexistent/file.bw", "chr1", 1, 1000, bins = 200)
  )
  expect_null(result)
})


test_that("plot_bigwig errors gracefully on non-existent file", {
  # plot_bigwig reads the bigwig file and will fail when file doesn't exist
  p <- tryCatch(
    suppressWarnings(plot_bigwig("/nonexistent/file.bw", "chr1", 1, 1000)),
    error = function(e) NULL
  )
  # Either NULL (error) or a ggplot (if it created something empty)
  expect_true(is.null(p) || inherits(p, "ggplot"))
})

# ---- bigwig test data fixtures (skip if absent; test/ is gitignored) ----
bigwig_fixtures <- function() {
  # testthat may run with a different wd; resolve repo root robustly
  root <- "."
  if (!file.exists(file.path(root, "test"))) root <- "../.."  # tests/testthat -> repo root
  bw  <- file.path(root, "test/mouse/bigwig/GSE242515_H3K4me3.RS2.merged.ext150.bigWig")
  bw2 <- file.path(root, "test/mouse/bigwig/GSE242515_H3K4me3.RS4.merged.ext150.bigWig")
  gtf <- file.path(root, "test/human/gtf/Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz")
  # Mouse Ensembl GTF uses bare "8" (no "chr"); the bigWig uses "chr8" — the
  # naming mismatch that reconcile_chrom / gene-mode must bridge.
  mouse_gtf <- file.path(root, "test/mouse/gtf/mm10_ensembl_chr8.gtf.gz")
  if (!file.exists(bw) || !file.exists(gtf)) return(NULL)
  list(bw = bw, bw2 = bw2, gtf = gtf, mouse_gtf = mouse_gtf,
       region = "chr17:50277393-50295620",
       region2 = "chr17:43040000-43175000",
       gene = "Itfg1", gene_region = "chr8:85000000-86000000")
}

test_that("plot_bigwig single-region structure is stable (signal + gene track)", {
  fx <- bigwig_fixtures()
  skip_if(is.null(fx), "bigwig/gtf test data not available")

  # single bigwig file + gene track => patchwork with 2 panels (signal, gene)
  p <- plot_bigwig(fx$bw, region = fx$region, gtf_file = fx$gtf,
                   show_gene_track = TRUE, height = NULL)

  # assembleable into a grob (valid patchwork composition)
  grob <- patchwork::patchworkGrob(p)
  panel_names <- grob$layout$name[grepl("^panel", grob$layout$name)]
  # signal panel(s) + gene panel: at least 2 panel grobs
  expect_gte(length(panel_names), 2L)

  # width/height attributes are attached and numeric
  expect_false(is.null(attr(p, "width")))
  expect_false(is.null(attr(p, "height")))
  expect_type(attr(p, "width"),  "double")
  expect_type(attr(p, "height"), "double")
})

test_that("plot_bigwig_grid builds a flat aligned design matrix", {
  fx <- bigwig_fixtures()
  skip_if(is.null(fx), "bigwig/gtf test data not available")
  bws <- c(fx$bw, fx$bw2)

  # 2 regions side by side + gene track => design with 4 areas in 2 rows
  # (signal row, gene row) and 3 columns (plot, gap, plot). The gene track is
  # on by default because a gtf_file is supplied.
  p <- plot_bigwig_grid(regions = c(fx$region, fx$region2),
                        bw_files = bws, bw_labels = c("RS2", "RS4"),
                        gtf_file = fx$gtf, ncol = 2, col_space = 0.3)

  expect_s3_class(p, "ggplot")
  lay <- p$patches$layout
  # 4 design areas (2 signal + 2 gene), 2 design rows (signal, gene)
  expect_equal(length(lay$design$t), 4L)
  expect_equal(max(lay$design$t), 2L)   # 2 rows: signal + gene
  expect_equal(max(lay$design$l), 3L)   # 3 cols: plot, gap, plot

  # cross-column alignment: within each column, the signal (row 1) and gene
  # (row 2) panels share the same column index.
  d <- lay$design
  expect_true(d$l[1] == d$l[3])   # region 1: signal & gene same column
  expect_true(d$l[2] == d$l[4])   # region 2: signal & gene same column

  # assembleable
  expect_silent(patchwork::patchworkGrob(p))
})

test_that("plot_bigwig_grid shows gene track by default when gtf is supplied", {
  fx <- bigwig_fixtures()
  skip_if(is.null(fx), "bigwig/gtf test data not available")

  p <- plot_bigwig_grid(regions = c(fx$region, fx$region2),
                        bw_files = c(fx$bw, fx$bw2), bw_labels = c("RS2", "RS4"),
                        gtf_file = fx$gtf, ncol = 2)
  # gene row present => 2 design rows (signal + gene), not 1
  expect_equal(max(p$patches$layout$design$t), 2L)

  # ...but can be suppressed explicitly
  p2 <- plot_bigwig_grid(regions = c(fx$region, fx$region2),
                         bw_files = c(fx$bw, fx$bw2), bw_labels = c("RS2", "RS4"),
                         gtf_file = fx$gtf, ncol = 2, show_gene_track = FALSE)
  expect_equal(max(p2$patches$layout$design$t), 1L)
})

test_that("plot_bigwig_grid rejects region_colors used with bw_colors", {
  fx <- bigwig_fixtures()
  skip_if(is.null(fx), "bigwig/gtf test data not available")
  expect_error(
    plot_bigwig_grid(regions = c(fx$region, fx$region2),
                     bw_files = c(fx$bw, fx$bw2), bw_labels = c("RS2", "RS4"),
                     bw_colors = c("red", "blue"), region_colors = c("green", "purple")),
    class = "simpleError"
  )
})

# ---- plot_bigwig regression tests (bw_label_colors / ylim / x_axis_breaks) ----

test_that("bw_label_colors applies distinct per-track colours in inside mode", {
  fx <- bigwig_fixtures()
  skip_if(is.null(fx), "bigwig/gtf test data not available")
  p <- plot_bigwig(c(fx$bw, fx$bw2), region = fx$region, bw_labels = c("RS2", "RS4"),
                   bw_label_pos = "inside", bw_label_colors = c("red", "blue"))
  b <- ggplot2::ggplot_build(p)
  # Collect colours from GeomText layers that map a colour aesthetic (the
  # inside-label layer); the show_ylim text layer has no mapped colour.
  txt_cols <- character()
  for (i in seq_along(p$layers)) {
    if (inherits(p$layers[[i]]$geom, "GeomText") &&
        !is.null(p$layers[[i]]$mapping$colour)) {
      txt_cols <- c(txt_cols, unique(b$data[[i]]$colour))
    }
  }
  expect_setequal(txt_cols, c("red", "blue"))
})

test_that("bw_label_colors applies distinct per-track colours in strip mode", {
  fx <- bigwig_fixtures()
  skip_if(is.null(fx), "bigwig/gtf test data not available")
  # strip mode: native facet strip text only carries one colour, so a manual
  # coloured-text layer must be used when >1 colour is requested.
  p <- plot_bigwig(c(fx$bw, fx$bw2), region = fx$region, bw_labels = c("RS2", "RS4"),
                   bw_label_pos = "strip", bw_label_colors = c("#1F77B4", "#FF7F0E"))
  b <- ggplot2::ggplot_build(p)
  txt_cols <- character()
  for (i in seq_along(p$layers)) {
    if (inherits(p$layers[[i]]$geom, "GeomText") &&
        !is.null(p$layers[[i]]$mapping$colour)) {
      txt_cols <- c(txt_cols, unique(b$data[[i]]$colour))
    }
  }
  expect_setequal(txt_cols, c("#1F77B4", "#FF7F0E"))
})

test_that("ylim clamps (truncates) the ribbon at the limit, not just the coord", {
  fx <- bigwig_fixtures()
  skip_if(is.null(fx), "bigwig/gtf test data not available")
  p <- plot_bigwig(c(fx$bw, fx$bw2), region = fx$region,
                   bw_labels = c("RS2", "RS4"), ylim = c(0, 30))
  b <- ggplot2::ggplot_build(p)
  # The ribbon's ymax must never exceed the clamp (30), proving the signal is
  # truncated rather than overflowing past the coord limit (clip = "off").
  ymax <- max(vapply(seq_along(p$layers), function(i) {
    if (inherits(p$layers[[i]]$geom, "GeomRibbon")) max(b$data[[i]]$ymax, na.rm = TRUE)
    else NA_real_
  }, numeric(1)), na.rm = TRUE)
  expect_lte(ymax, 30)
})

test_that("ylim clamps the y-axis in free and fixed modes", {
  fx <- bigwig_fixtures()
  skip_if(is.null(fx), "bigwig/gtf test data not available")
  # default (free) mode now honours ylim instead of ignoring it
  pf <- plot_bigwig(c(fx$bw, fx$bw2), region = fx$region, ylim = c(0, 30))
  expect_equal(pf$coordinates$limits$y, c(0, 30))
  # fixed mode clamps too (no expansion to data peaks)
  pfx <- plot_bigwig(c(fx$bw, fx$bw2), region = fx$region,
                     y_scale = "fixed", ylim = c(0, 50))
  expect_equal(pfx$coordinates$limits$y, c(0, 50))
  # without ylim, free mode leaves the y range automatic
  pn <- plot_bigwig(c(fx$bw, fx$bw2), region = fx$region)
  expect_null(pn$coordinates$limits$y)
})

test_that("x_axis_breaks integer yields exactly that many breaks", {
  fx <- bigwig_fixtures()
  skip_if(is.null(fx), "bigwig/gtf test data not available")
  p <- plot_bigwig(fx$bw, region = fx$region, x_axis_breaks = 6)
  br <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$x$break_positions()
  expect_length(br, 6L)
})

test_that("theme dispatches every supported value without error", {
  fx <- bigwig_fixtures()
  skip_if(is.null(fx), "bigwig/gtf test data not available")
  for (th in c("classic", "bw", "minimal", "gray", "dark", "light",
               "void", "nanopre", "track")) {
    p <- plot_bigwig(fx$bw, region = fx$region, theme = th)
    # single-file bigwig returns a plain ggplot (no patchwork assembly); a valid
    # theme must still convert to a grob.
    expect_silent(ggplot2::ggplotGrob(p))
  }
  # unknown theme rejected by match.arg
  expect_error(plot_bigwig(fx$bw, region = fx$region, theme = "nope"),
               class = "simpleError")
})

# ---- chromosome reconciliation (Ensembl "8" vs UCSC "chr8") ----

test_that("bigwig_chroms lists the bigWig's chromosomes", {
  fx <- bigwig_fixtures()
  skip_if(is.null(fx), "bigwig/gtf test data not available")
  chrs <- bigwig_chroms(fx$bw)
  expect_true("chr8" %in% chrs)
})

test_that("reconcile_chrom bridges the chr-prefix naming mismatch", {
  fx <- bigwig_fixtures()
  skip_if(is.null(fx), "bigwig/gtf test data not available")
  # Ensembl bare name -> resolved to the UCSC form present in the bigWig
  expect_equal(reconcile_chrom("8", fx$bw), "chr8")
  # already-correct name passes through unchanged
  expect_equal(reconcile_chrom("chr8", fx$bw), "chr8")
  # a name with no match in either form is returned as-is (read_bigwig warns)
  expect_equal(reconcile_chrom("chrDoesNotExist", fx$bw), "chrDoesNotExist")
})

test_that("gene mode reconciles the GTF chromosome and still reads signal", {
  fx <- bigwig_fixtures()
  skip_if(is.null(fx) || !file.exists(fx$mouse_gtf),
          "mouse GTF test data not available")
  # GTF reports Itfg1 on bare "8"; the bigWig keys it as "chr8". Before the fix
  # the signal panel was empty (chromosome "8" not found). The message confirms
  # the remap; the built ribbon data must be non-trivial (peak height > 0).
  p <- suppressMessages(
    plot_bigwig(fx$bw, region = fx$gene_region, bw_labels = "RS2",
                gtf_file = fx$mouse_gtf, gene = fx$gene,
                upstream = 3000, downstream = 3000))
  expect_s3_class(p, "ggplot")
  # gene track => patchwork; the signal panel is the first patch. A plain
  # ggplot (no gene track) is inspected directly.
  sig <- if (inherits(p, "patchwork")) p[[1]] else p
  b <- ggplot2::ggplot_build(sig)
  # find the ribbon layer's ymax column and confirm real signal was read
  ribbon_max <- max(vapply(seq_along(sig$layers), function(i) {
    if (inherits(sig$layers[[i]]$geom, "GeomRibbon")) max(b$data[[i]]$ymax, na.rm = TRUE) else NA_real_
  }, numeric(1)), na.rm = TRUE)
  expect_gt(ribbon_max, 0)
})

# ---- zebrafish GRCz11: multi-leaf chrom B+ tree regression ----
# GRCz11 carries ~1900 sequences (25 chromosomes + KZ alt scaffolds + KN/Un
# scaffolds), so bigWigs written by Kent tools (blockSize 256) store the chrom
# tree as an interior root over 8+ leaves. The RNA files use that layout; the
# PacBio files keep every chromosome in a single leaf. Regression for the
# interleaved child offsets and first-key separators in the B+ tree walk.
zebrafish_fixtures <- function() {
  root <- "."
  if (!file.exists(file.path(root, "test"))) root <- "../.."
  rna <- file.path(root, "test/zebrafish/bigwig/AB_Brain_Testis_pool_align_GRCz11_genome_uniq.sort.bigwig")
  pb  <- file.path(root, "test/zebrafish/bigwig/AB_Brain_Testis_pool_Pacbio_align_GRCz11_sort.bigwig")
  if (!file.exists(rna) || !file.exists(pb)) return(NULL)
  list(rna = rna, pb = pb, region = "chr18:1-17000")
}

test_that("bigwig_chroms walks a multi-leaf B+ tree (GRCz11 alt scaffolds)", {
  fx <- zebrafish_fixtures()
  skip_if(is.null(fx), "zebrafish bigwig test data not available")
  chrs <- bigwig_chroms(fx$rna)
  # full assembly listed: 1800+ sequences incl. chr18 and KZ alt scaffolds
  expect_gte(length(chrs), 1800L)
  expect_true("chr18" %in% chrs)
  expect_true(any(grepl("^chr18_KZ.*v1_alt$", chrs)))
  # names exist that exactly fill the fixed-width key slot (20 chars, no NUL)
  expect_true(any(nchar(chrs) == 20L))
  # all names clean printable ASCII: a mis-read tree leaks control bytes
  expect_true(all(grepl("^[[:print:]]+$", chrs)))
})

test_that("read_bigwig descends interior nodes correctly on GRCz11", {
  fx <- zebrafish_fixtures()
  skip_if(is.null(fx), "zebrafish bigwig test data not available")
  # chr18 sits one leaf past its separator (first-key semantics): a wrong
  # descent lands on the next leaf and reports the chromosome as missing
  r <- read_bigwig(fx$rna, "chr18", 1, 17000, bins = 170)
  expect_false(is.null(r))
  expect_gt(max(r$score), 0)
  # a 20-char name is an exact leaf separator and fills the key slot without
  # a NUL terminator; it must still be found and carry signal
  alt <- read_bigwig(fx$rna, "chr16_KZ115505v1_alt", 1, 200000, bins = 200)
  expect_false(is.null(alt))
  expect_gt(max(alt$score), 0)
  # the single-leaf layout (all chromosomes in one leaf) keeps working
  pb <- read_bigwig(fx$pb, "chr18", 1, 17000, bins = 170)
  expect_gt(max(pb$score), 0)
})

test_that("plot_bigwig renders RNA and PacBio tracks over GRCz11", {
  fx <- zebrafish_fixtures()
  skip_if(is.null(fx), "zebrafish bigwig test data not available")
  p <- plot_bigwig(c(fx$rna, fx$pb), region = fx$region,
                   bw_labels = c("AB_RNA", "AB_Pacbio"))
  expect_s3_class(p, "ggplot")
  # plain ggplot or patchwork depending on panels; ggplotGrob covers both
  expect_silent(ggplot2::ggplotGrob(p))
})

# ---- Dam-treatment chrM GATC bigWigs (single-chrom mito tracks) ----
gatc_bw_fixtures <- function() {
  root <- "."
  if (!file.exists(file.path(root, "test"))) root <- "../.."
  bw <- file.path(root, "test/mouse/chrm",
                  c("Treat2_GATC_forward.bigwig", "Treat2_GATC_reverse.bigwig"))
  if (!all(file.exists(bw))) return(NULL)
  list(bw = bw, region = "chrM:1-16299")
}

test_that("bigwig_chroms lists chrM for the GATC Dam-treatment tracks", {
  fx <- gatc_bw_fixtures()
  skip_if(is.null(fx), "chrM GATC bigwig test data not available")
  expect_equal(bigwig_chroms(fx$bw[1]), "chrM")
  expect_equal(bigwig_chroms(fx$bw[2]), "chrM")
})

test_that("read_bigwig reads GATC forward and reverse signal over chrM", {
  fx <- gatc_bw_fixtures()
  skip_if(is.null(fx), "chrM GATC bigwig test data not available")
  fwd <- read_bigwig(fx$bw[1], "chrM", 1, 16299, bins = 200)
  rev <- read_bigwig(fx$bw[2], "chrM", 1, 16299, bins = 200)
  expect_equal(nrow(fwd), 200L)
  expect_equal(nrow(rev), 200L)
  expect_gt(max(fwd$score), 0)
  expect_gt(max(rev$score), 0)
  # strand-specific GATC signal: the two tracks are not the same profile
  expect_lt(stats::cor(fwd$score, rev$score), 0.95)
  # bins tile the region without running past its end
  expect_equal(min(fwd$start), 1L)
  expect_lte(max(fwd$end), 16299L)
})

test_that("read_bigwig returns binned GATC signal with the default binning", {
  fx <- gatc_bw_fixtures()
  skip_if(is.null(fx), "chrM GATC bigwig test data not available")
  d <- read_bigwig(fx$bw[1], "chrM", 1, 16299)
  expect_gt(nrow(d), 100L)
  expect_gt(max(d$score), 0)
  # a chromosome absent from the file warns and yields NULL
  expect_null(suppressWarnings(read_bigwig(fx$bw[1], "chr1", 1, 1000)))
})
