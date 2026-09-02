context("Chromosome axis - cytoband reader and chr_axis panel")

# Synthetic cytoBand covering the two naming styles and every stain class
synth_cytoband <- function(dir = tempdir()) {
  path <- file.path(dir, "cytoBand.txt.gz")
  lines <- c(
    "#chrom\tchromStart\tchromEnd\tname\tgieStain",
    "chr1\t0\t1000000\tp1.1\tgneg",
    "chr1\t1000000\t3000000\tp1.2\tgpos50",
    "chr1\t3000000\t6000000\tp1.3\tacen",
    "chr1\t6000000\t9000000\tq1.1\tgpos100",
    "chr1\t9000000\t10000000\tq1.2\tgvar",
    "chr2\t0\t5000000\tp2.1\tstalk",
    "chr2\t5000000\t8000000\tp2.2\tgpos33"
  )
  con <- gzfile(path, "wt")
  writeLines(lines, con)
  close(con)
  path
}

test_that("read_cytoband parses coordinates and bridges naming styles", {
  path <- synth_cytoband()
  cb <- read_cytoband(path, "chr1")
  expect_s3_class(cb, "data.frame")
  expect_equal(nrow(cb), 5)
  # 0-based half-open -> 1-based inclusive
  expect_equal(cb$start[1], 1L)
  expect_equal(cb$end[1], 1000000L)
  expect_equal(cb$name[3], "p1.3")
  # UCSC "chr1" rows match an Ensembl-style "1" query
  expect_equal(nrow(read_cytoband(path, "1")), 5)
  # absent chromosome -> NULL (mitochondria carry no bands)
  expect_null(read_cytoband(path, "chrM"))
  # chrom = NULL keeps every chromosome
  expect_equal(nrow(read_cytoband(path)), 7)
  # missing file is a hard error
  expect_error(read_cytoband("nope.txt.gz"), "not found")
})

test_that("cytoband_colors maps stains to the UCSC convention", {
  cols <- cytoband_colors(c("gneg", "gpos25", "gpos66", "gpos100", "acen",
                            "stalk", "madeup"))
  expect_equal(cols[1], "#FFFFFF")
  expect_equal(cols[5], "#B4014A")
  # darker stain -> darker grey
  g25 <- sum(grDevices::col2rgb(cols[2]))
  g66 <- sum(grDevices::col2rgb(cols[3]))
  g100 <- sum(grDevices::col2rgb(cols[4]))
  expect_gt(g25, g66)
  expect_gt(g66, g100)
  # unknown stains still yield a colour
  expect_true(grepl("^#[0-9A-F]{6}$", cols[7]))
})

test_that("build_chr_axis_panel draws bands, highlight and ticks", {
  path <- synth_cytoband()
  cb <- read_cytoband(path, "chr1")
  # sub-window: whole chromosome + window highlight (rect layer present)
  p <- build_chr_axis_panel("ideogram", start = 2e6, end = 4e6, cytoband = cb)
  expect_s3_class(p, "ggplot")
  expect_gte(length(p$layers), 5)  # 5 band rects + outline + highlight + ticks
  # full-chromosome window: no highlight layer
  p_full <- build_chr_axis_panel("ideogram", start = 1L, end = 1e7,
                                 cytoband = cb)
  expect_lt(length(p_full$layers), length(p$layers))
  # arrow style needs no cytoband data
  p_arrow <- build_chr_axis_panel("arrow", start = 1L, end = 1e7)
  expect_s3_class(p_arrow, "ggplot")
  # degenerate span draws nothing
  expect_null(build_chr_axis_panel("arrow", start = 1L, end = 1L))
})

test_that("plot_bigwig wires the chr panel with fallback and grid guard", {
  bw <- file.path(
    if (dir.exists("test/mouse/bigwig")) "test/mouse/bigwig"
    else if (dir.exists("../../test/mouse/bigwig")) "../../test/mouse/bigwig"
    else ".",
    "H3K4me3.mP.rep1.rep2.merge.sort.bigwig")
  skip_if(!file.exists(bw), "mouse bigwig fixture missing")

  # arrow style: panel list gains a chr entry and the result is a patchwork
  panels <- plot_bigwig(bw, region = "chr8:46000000-46100000",
                        chr_axis = "arrow", show_gene_track = FALSE,
                        .return_panels = TRUE)
  expect_false(is.null(panels$chr))
  expect_s3_class(panels$chr, "ggplot")

  # ideogram without cytoband_file warns and falls back to arrow
  expect_warning(
    plot_bigwig(bw, region = "chr8:46000000-46100000",
                chr_axis = "ideogram", show_gene_track = FALSE),
    "falling back")

  # default: no chr panel at all
  plain <- plot_bigwig(bw, region = "chr8:46000000-46100000",
                       show_gene_track = FALSE, .return_panels = TRUE)
  expect_null(plain$chr)

  # grid mode ignores the axis with a warning
  expect_warning(
    plot_bigwig(bw, regions = "chr8:46000000-46100000",
                chr_axis = "arrow", show_gene_track = FALSE),
    "grid mode")
})

test_that("plot_bigwig renders a real UCSC ideogram when fixtures exist", {
  root <- if (dir.exists("test/mouse/cytoband")) "." else "../.."
  cb <- file.path(root, "test/mouse/cytoband/mm10.cytoBand.txt.gz")
  bw <- file.path(dirname(dirname(cb)), "bigwig",
                  "H3K4me3.mP.rep1.rep2.merge.sort.bigwig")
  skip_if(!file.exists(cb) || !file.exists(bw), "mm10 cytoband/bigwig missing")

  p <- plot_bigwig(bw, region = "chr8:1-130694993",
                   chr_axis = "ideogram", cytoband_file = cb,
                   show_gene_track = FALSE)
  expect_s3_class(p, "patchwork")
  expect_false(is.null(attr(p, "width")))
})
