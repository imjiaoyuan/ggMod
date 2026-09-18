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

test_that("build_chr_axis_panel draws bands, window frame and ticks", {
  path <- synth_cytoband()
  cb <- read_cytoband(path, "chr1")
  # sub-window: whole chromosome + red window frame layer
  p <- build_chr_axis_panel(start = 2e6, end = 4e6, cytoband = cb)
  expect_s3_class(p, "ggplot")
  expect_gte(length(p$layers), 5)  # band rects + arm outlines + frame + ticks
  # full-chromosome window: no window frame layer
  p_full <- build_chr_axis_panel(start = 1L, end = 1e7, cytoband = cb)
  expect_lt(length(p_full$layers), length(p$layers))
  # ticklabels "none": ticks and labels gone
  p_none <- build_chr_axis_panel(start = 2e6, end = 4e6, cytoband = cb,
                                 chr_ticklabels_pos = "none")
  build_none <- ggplot2::ggplot_build(p_none)
  labels_none <- unlist(lapply(build_none$data,
    function(d) if ("label" %in% names(d)) d$label else NULL))
  expect_false(any(grepl("Mb", labels_none)))
  # without cytoband data nothing is drawn
  expect_null(build_chr_axis_panel(start = 2e6, end = 4e6))
})

test_that("ideogram splits p/q arms at the centromere with a red frame", {
  cb <- read_cytoband(synth_cytoband(), "chr1")  # acen band at 3-6 Mb
  p <- build_chr_axis_panel(start = 6500000, end = 8000000, cytoband = cb)
  labels <- unlist(lapply(ggplot2::ggplot_build(p)$data,
                          function(d) if ("label" %in% names(d)) d$label else NULL))
  expect_true(all(c("p", "q") %in% labels))
  # window frame in the marker red (annotate() stores fill in aes_params)
  expect_true(any(vapply(p$layers, function(l)
    identical(l$aes_params$fill, "#E11F26") ||
    identical(l$geom_params$fill, "#E11F26"), logical(1))))
  # acen bands are excluded from the band rects (drawn as the pinch instead)
  band_layers <- Filter(function(l) inherits(l$geom, "GeomRect"), p$layers)
  acen_drawn <- any(vapply(band_layers, function(l)
    any(!is.na(l$data$gieStain) & l$data$gieStain == "acen"), logical(1)))
  expect_false(acen_drawn)
})

test_that("tables without acen rows draw no centromere at all", {
  # mm10/zebrafish style table: q-only names, no acen row. UCSC simply omits
  # the centromere there, so the strip must stay one flat block - no invented
  # acen band, and no p/q arm letters (there is no acen boundary to label
  # against).
  path <- file.path(tempdir(), "cytoBand_acro.txt.gz")
  con <- gzfile(path, "wt")
  writeLines(c(
    "#chrom\tchromStart\tchromEnd\tname\tgieStain",
    "chr1\t0\t2000000\tqA1\tgpos100",
    "chr1\t2000000\t5000000\tqA2\tgneg",
    "chr1\t5000000\t8000000\tqA3\tgpos50"
  ), con)
  close(con)
  cb <- read_cytoband(path, "chr1")
  p <- build_chr_axis_panel(start = 6e6, end = 7e6, cytoband = cb)
  # no p/q tip polygons and no acen-coloured rect: only the band fills plus
  # the outline and window frame
  expect_false(any(vapply(p$layers, function(l)
    inherits(l$geom, "GeomPolygon"), logical(1))))
  rects <- Filter(function(l) inherits(l$geom, "GeomRect"), p$layers)
  acen_rect <- vapply(rects, function(l)
    identical(l$aes_params$fill, cytoband_colors("acen")), logical(1))
  expect_false(any(acen_rect))
  # every band keeps its full data extent, none gets clipped away
  band_data <- Filter(function(l) "gieStain" %in% names(l$data), rects)[[1]]$data
  expect_equal(nrow(band_data), nrow(cb))
  expect_equal(min(band_data$xmin), min(cb$start))
  # no arm letters
  labels <- unlist(lapply(ggplot2::ggplot_build(p)$data,
                          function(d) if ("label" %in% names(d)) d$label else NULL))
  expect_false(any(c("p", "q") %in% labels))
})

test_that("plot_bigwig wires the chr panel with guards", {
  bw <- file.path(
    if (dir.exists("test/mouse/bigwig")) "test/mouse/bigwig"
    else if (dir.exists("../../test/mouse/bigwig")) "../../test/mouse/bigwig"
    else ".",
    "H3K4me3.mP.rep1.rep2.merge.sort.bigwig")
  skip_if(!file.exists(bw), "mouse bigwig fixture missing")

  # the legacy "arrow" style is gone from the parameter, not just deprecated:
  # match.arg() rejects it instead of silently drawing a plain axis
  expect_error(
    plot_bigwig(bw, region = "chr8:46000000-46100000",
                chr_axis = "arrow", show_gene_track = FALSE,
                .return_panels = TRUE),
    "should be one of")

  # ideogram without cytoband_file warns and draws no strip
  expect_warning(
    plot_bigwig(bw, region = "chr8:46000000-46100000",
                chr_axis = "ideogram", show_gene_track = FALSE),
    "needs cytoband_file")

  # default: no chr panel at all
  plain <- plot_bigwig(bw, region = "chr8:46000000-46100000",
                       show_gene_track = FALSE, .return_panels = TRUE)
  expect_null(plain$chr)

  # grid mode ignores the axis with a warning
  expect_warning(
    plot_bigwig(bw, regions = "chr8:46000000-46100000",
                chr_axis = "ideogram", show_gene_track = FALSE),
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
