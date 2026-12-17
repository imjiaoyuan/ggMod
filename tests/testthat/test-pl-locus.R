# plot_locus parameter behavior: `highlight` removal + multi-region highlights

NC_BAM <- "../../test/mouse/dna_bam/Mouse_PTFE_NC_dorado_1.0.2_5mC_5hmC_6mA_model_align_mm10_sort_Agrp_gene.bam"

has_test_data <- file.exists(NC_BAM)

# ONT dorado fixture (test/human/ont_dorado/, gitignored): the hereditary-cancer
# positive-control run, subsampled to chr2/chr13/chr17. Every read joins three
# modifications in ONE semicolon-joined MM tag (`A+a` 6mA; `C+h` 5hmC; `C+m`
# 5mC), the three barcodes of the run double as a multi-sample panel, and the
# 60 kb walkthrough window holds ~700 reads — unlike the single-gene crops the
# other BAM fixtures use.
OD_DIR <- "../../test/human/ont_dorado"
OD_BAMS <- file.path(OD_DIR, sprintf(
  "barcode%d_dorado_2.1.2_5mC_5hmC_6mA_hg38_chr2_13_17_sort.bam", 13:15))
OD_REGION <- "chr17:31290000-31300000"
OD_WIDE_REGION <- "chr17:31278000-31338000"

od_n_call <- function(p, cls) {
  sum(vapply(p$layers, function(l)
    if (is.null(l$data$call)) 0L else sum(l$data$call == cls), numeric(1)))
}

test_that("removed `highlight` errors as an ambiguous partial match", {
  # The formal is gone; R matches it against the three `highlight_*` formals
  # before the body runs, so the failure is loud (and needs no test data).
  expect_error(
    plot_locus("x.bam", region = "chr8:105535000-105570000", mods = "5mC",
      highlight = "105540000-105545000"),
    "matches multiple formal arguments"
  )
  # the supported spelling still parses: it gets past argument matching and
  # dies later on the missing file instead of on the ambiguity
  expect_error(
    plot_locus("x.bam", region = "chr8:105535000-105570000", mods = "5mC",
      highlight_regions = "105540000-105545000"),
    "x[.]bam"
  )
})

test_that("highlight_regions accepts multiple regions in one vector", {
  skip_if_not(has_test_data, "Test BAM files not available")
  p <- plot_locus(NC_BAM, region = "chr8:105535000-105570000", mods = "5mC",
    highlight_regions = c("105540000-105545000", "105550000-105552000"))
  expect_s3_class(p, "ggplot")
})

test_that("highlight_regions accepts comma-separated and chr-prefixed tokens", {
  skip_if_not(has_test_data, "Test BAM files not available")
  p <- plot_locus(NC_BAM, region = "chr8:105535000-105570000", mods = "5mC",
    highlight_regions = "chr8:105540000-105545000,105550000-105552000")
  expect_s3_class(p, "ggplot")
  expect_warning(
    plot_locus(NC_BAM, region = "chr8:105535000-105570000", mods = "5mC",
      highlight_regions = "chr1:105540000-105545000"),
    "chromosome"
  )
})

test_that("per-modification thresholds re-derive calls from probability", {
  skip_if_not(has_test_data, "Test BAM files not available")
  region <- "chr8:105535000-105570000"
  n_mod <- function(p) {
    sum(vapply(p$layers, function(l)
      if (is.null(l$data$call)) 0L else sum(l$data$call == "modified"),
      numeric(1)))
  }
  base   <- plot_locus(NC_BAM, region = region, mods = c("5mC", "6mA"))
  loose  <- plot_locus(NC_BAM, region = region, mods = c("5mC", "6mA"),
                       meth_thresh = c("5mC" = 0.8, "6mA" = 0.3))
  strict <- plot_locus(NC_BAM, region = region, mods = c("5mC", "6mA"),
                       meth_thresh = c("5mC" = 0.95, "6mA" = 0.8))
  expect_gt(n_mod(loose), n_mod(base))
  expect_lt(n_mod(strict), n_mod(base))
})

test_that("unnamed multi-value thresholds and out-of-range values stop()", {
  skip_if_not(has_test_data, "Test BAM files not available")
  expect_error(
    plot_locus(NC_BAM, region = "chr8:105535000-105570000", mods = "5mC",
               meth_thresh = c(0.8, 0.5)),
    "named value per modification"
  )
  expect_error(
    plot_locus(NC_BAM, region = "chr8:105535000-105570000", mods = "5mC",
               can_thresh = 2),
    "must be numeric in \\[0, 1\\]"
  )
})

test_that("BED annotation rows are drawn inside the gene panel", {
  bed <- data.frame(chrom = "chr8", start = c(105540000, 105550000),
                    end = c(105541000, 105551000), label = c("A", "B"),
                    color = c("#4A90D9", "#4A90D9"), stringsAsFactors = FALSE)
  gene_model <- list(list(gene_name = "G1", start = 105539000, end = 105552000,
                          strand = "+",
                          exons = data.frame(start = 105540000, end = 105542000)))
  layers <- panel_genes(gene_model, bed_data = cbind(bed, ypos = c(0L, 1L)),
                        r_start = 105535000, r_end = 105570000,
                        yb = 10, yt = 12, gene_h = 2)
  ys <- unlist(lapply(layers, function(l) {
    d <- l$data
    if (is.data.frame(d) && all(c("ymin", "ymax") %in% names(d)) &&
        !is.null(d$color) && any(!is.na(d$color))) d$ymin else NULL
  }))
  expect_true(length(ys) > 0)
  # gxh 26-9-10: BED rows sit ABOVE the gene row in a band at the top of
  # the panel (the old assertion pinned them to the panel base yb).
  expect_gte(min(ys), 11)
  expect_lt(min(ys), 12)
})

test_that("show_mod_align controls the reads panel and skip_align_plot still maps", {
  skip_if_not(has_test_data, "Test BAM files not available")
  region <- "chr8:105535000-105570000"
  has_reads <- function(p) {
    any(vapply(p$layers, function(l)
      is.data.frame(l$data) && all(c("start", "end") %in% names(l$data)) &&
        nrow(l$data) > 0, logical(1)))
  }
  expect_true(has_reads(plot_locus(NC_BAM, region = region, mods = "5mC")))
  expect_false(has_reads(plot_locus(NC_BAM, region = region, mods = "5mC",
                                    show_mod_align = FALSE)))
  expect_warning(
    p <- plot_locus(NC_BAM, region = region, mods = "5mC", skip_align_plot = TRUE),
    "skip_align_plot.*deprecated"
  )
  expect_false(has_reads(p))
})

test_that("coverage panel is drawn below the frequency panel", {
  skip_if_not(has_test_data, "Test BAM files not available")
  p <- plot_locus(NC_BAM, region = "chr8:105535000-105570000", mods = "5mC",
                  show_coverage = TRUE, coverage_linetype = "dashed")
  cov <- Filter(function(l)
    is.data.frame(l$data) && all(c("pos", "count", "yplot") %in% names(l$data)),
    p$layers)
  expect_gt(length(cov), 0)
  # coverage_linetype reaches the line layer (the area stays solid)
  lts <- unlist(lapply(cov, function(l) as.character(l$aes_params$linetype)))
  expect_true(any(lts %in% "dashed", na.rm = TRUE))
  # and its y band sits below the smoothed panel's y band
  cov_y <- unlist(lapply(cov, function(l) l$data$yplot))
  smooth_y <- unlist(lapply(Filter(function(l)
    is.data.frame(l$data) && all(c("genomic_pos", "yplot") %in% names(l$data)),
    p$layers), function(l) l$data$yplot))
  expect_lt(max(cov_y), min(smooth_y))
})

test_that("RNA_coverage switches the RNA coverage band", {
  skip_if_not(has_test_data, "Test BAM files not available")
  region <- "chr8:105535000-105570000"
  has_band <- function(p) "coverage" %in% names(p$panels)
  # RNA draws the depth band by default and `RNA_coverage = FALSE` drops it
  # (it used to come along with the frequency panel, with no switch at all).
  expect_true(has_band(plot_locus(NC_BAM, region = region, mods = "m6A",
                                  RNA_mode = TRUE, .return_panels = TRUE)))
  expect_false(has_band(plot_locus(NC_BAM, region = region, mods = "m6A",
                                   RNA_mode = TRUE, RNA_coverage = FALSE,
                                   .return_panels = TRUE)))
  # DNA keeps the opt-in `show_coverage`
  expect_false(has_band(plot_locus(NC_BAM, region = region, mods = "5mC",
                                   .return_panels = TRUE)))
  expect_true(has_band(plot_locus(NC_BAM, region = region, mods = "5mC",
                                  show_coverage = TRUE,
                                  .return_panels = TRUE)))
  # RNA_cov_ylim is the RNA depth window: a two-sample RNA figure stacks one
  # coverage lane per sample and prints the SHARED window as a "[min-max]"
  # label in each lane, so the label proves the cap.
  ptfe <- sub("PTFE_NC_", "PTFE_400_merge_", NC_BAM)
  skip_if_not(file.exists(ptfe), "second mouse BAM fixture not available")
  lane_range <- function(p) {
    labs <- unlist(lapply(p$layers, function(l)
      if (inherits(l$geom, "GeomText")) as.character(l$aes_params$label) else NULL))
    labs[grepl("^\\[.*\\]$", labs)]
  }
  cov_lanes <- function(ylim) lane_range(plot_locus(c(NC_BAM, ptfe),
    region = region, mods = "m6A", RNA_mode = TRUE, RNA_cov_ylim = ylim,
    max_reads = 5))
  expect_true("[0-10]" %in% cov_lanes(c(0, 10)))
  expect_true("[0-25]" %in% cov_lanes(c(0, 25)))
  # ... and it is the RNA override of `coverage_ylim`
  expect_true("[0-7]" %in% lane_range(plot_locus(c(NC_BAM, ptfe),
    region = region, mods = "m6A", RNA_mode = TRUE,
    coverage_ylim = c(0, 7), RNA_cov_ylim = c(0, 7), max_reads = 5)))
  # RNA_cov_ylim is RNA-only: DNA warns instead of silently using it
  expect_warning(
    plot_locus(NC_BAM, region = region, mods = "5mC", RNA_cov_ylim = c(0, 5),
               max_reads = 5),
    "RNA_cov_ylim.*RNA-only")
})

test_that("read_line_type reaches the read backbones", {
  skip_if_not(has_test_data, "Test BAM files not available")
  backbone_lt <- function(p) {
    unique(unlist(lapply(p$layers, function(l) {
      if (is.data.frame(l$data) && all(c("start", "end", "yplot") %in% names(l$data)))
        as.character(l$aes_params$linetype) else NULL
    })))
  }
  region <- "chr8:105535000-105570000"
  expect_setequal(
    backbone_lt(plot_locus(NC_BAM, region = region, mods = "5mC",
                           read_line_type = "dotted")),
    "dotted"
  )
  expect_setequal(
    backbone_lt(plot_locus(NC_BAM, region = region, mods = "5mC",
                           read_line_type = "dashed")),
    "dashed"
  )
})

test_that("coverage ticks form a ladder over coverage_ylim", {
  cov <- data.frame(pos = 105535000 + seq(0, 30000, by = 10), count = rep(c(5, 20), length.out = 3001))
  layers <- panel_coverage(cov, 105535000, 105570000, 0, 1, 1,
                           coverage_ylim = c(0, 20), coverage_linetype = "solid")
  ticks <- unlist(lapply(layers, function(l) {
    if (inherits(l$geom, "GeomText")) as.character(l$aes_params$label) else NULL
  }))
  ticks <- ticks[grepl("^[0-9,]+$", ticks)]
  expect_true(length(ticks) >= 3)
  expect_true(any(ticks == "0"))
  expect_true(any(ticks == "20"))
})

test_that("frequency band draws per-site bars, never connectors", {
  # gxh 26-10-21: a frequency site is a measurement - the default style draws
  # one narrow bar per site. Only the explicit "line" style may connect two
  # sites (it interpolated and showed connector triangles where sites thin
  # out, which the reviewer rejected twice).
  fr <- data.frame(
    genomic_pos = c(1000, 1010, 1025, 5000, 5004, 9000),
    meth_frac = c(0.2, 0.9, 0.4, 1, 0.3, 0.6),
    sample = rep(c("s1", "s2"), each = 3),
    mod_name = "5mC",
    yplot = c(0.2, 0.9, 0.4, 1, 0.3, 0.6),
    stringsAsFactors = FALSE)
  # Only the data layers (ladder ticks are segments without these columns).
  site_geoms <- function(layers) {
    keep <- vapply(layers, function(l)
      is.data.frame(l$data) && all(c("mod_name", "yplot") %in% names(l$data)),
      logical(1))
    vapply(layers[keep], function(l) class(l$geom)[1], character(1))
  }
  for (split in c(FALSE, TRUE)) {
    bars <- site_geoms(panel_mod_freq(fr, 1000, 9000, 0, 1, 1,
                                      split_tracks = split))
    expect_true("GeomRect" %in% bars)
    expect_false("GeomLine" %in% bars)
    expect_false("GeomSegment" %in% bars)
    # The retired "line" style warns and falls back to bars, never a curve.
    retired <- suppressWarnings(site_geoms(panel_mod_freq(
      fr, 1000, 9000, 0, 1, 1, Freq_style = "line", split_tracks = split)))
    expect_true("GeomRect" %in% retired)
    expect_false("GeomLine" %in% retired)
  }
  expect_warning(panel_mod_freq(fr, 1000, 9000, 0, 1, 1, Freq_style = "line"),
                 "retired")
  # bar thickness is the caller's point width (converted to x units upstream);
  # a NULL bar_w keeps the pitch-derived auto width
  bar_w <- function(layers) {
    keep <- vapply(layers, function(l)
      inherits(l$geom, "GeomRect") && is.data.frame(l$data) &&
        "yplot" %in% names(l$data), logical(1))
    d <- layers[keep][[1]]$data
    d$xmax_bar[1] - d$xmin_bar[1]
  }
  auto <- bar_w(panel_mod_freq(fr, 1000, 9000, 0, 1, 1))
  wide <- bar_w(panel_mod_freq(fr, 1000, 9000, 0, 1, 1, bar_w = 40))
  expect_equal(wide, 40)
  expect_lt(auto, wide)
})

test_that("gutter annotations never widen the x-scale (fixed cartesian window)", {
  skip_if_not(has_test_data, "Test BAM files not available")
  gutter_bp <- function(w, region) {
    p <- plot_locus(NC_BAM, region = region, mods = "5mC", width = w)
    pp <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]
    r <- as.numeric(sub(".*:", "", strsplit(region, "-")[[1]][1]))
    r - pp$x.range[1]
  }
  # The gutter (ticks, ladder numbers, panel names) lives in the LEFT MARGIN
  # at a fixed point width, so the data window must stay EXACTLY the queried
  # region at any device width. Annotation x left of x0 used to widen the
  # scale itself (expand = c(0, 0)) and squeezed the bands - the RNA track
  # names once pulled the range 58% left (gxh 26-10-5).
  expect_equal(gutter_bp(8, "chr8:105535000-105570000"), 0, tolerance = 1e-6)
  expect_equal(gutter_bp(16, "chr8:105535000-105570000"), 0, tolerance = 1e-6)
  wide <- plot_locus(NC_BAM, region = "chr8:105200000-105900000", mods = "5mC")
  pw <- ggplot2::ggplot_build(wide)$layout$panel_params[[1]]
  expect_equal(pw$x.range[1], 105200000, tolerance = 1e-6)
  expect_equal(pw$x.range[2], 105900000, tolerance = 1e-6)
})

test_that("x_axis_pos = \"none\" suppresses both axis variants", {
  skip_if_not(has_test_data, "Test BAM files not available")
  p <- plot_locus(NC_BAM, region = "chr8:105535000-105570000", mods = "5mC",
                  x_axis_pos = "none")
  # ggplot draws whichever x-axis variant matches the scale's position, so
  # "none" has to blank the bottom AND .top elements: blanking only one left
  # the other axis fully drawn (plot_multiomics leans on this to give the
  # shared axis to exactly one block).
  for (el in c("axis.text.x", "axis.text.x.top", "axis.ticks.x",
               "axis.ticks.x.top", "axis.title.x", "axis.title.x.top")) {
    expect_s3_class(ggplot2::calc_element(el, p$theme), "element_blank")
  }
})

test_that("no axis line is drawn beside the panel frames", {
  skip_if_not(has_test_data, "Test BAM files not available")
  # A theme axis line runs along the PANEL edge, and the left gutter stretches
  # the panel past the frames, so it used to overhang them (gxh 26-9-14).
  p <- plot_locus(NC_BAM, region = "chr8:105535000-105570000", mods = "5mC")
  for (el in c("axis.line.x", "axis.line.x.top", "axis.line.x.bottom")) {
    expect_s3_class(ggplot2::calc_element(el, p$theme), "element_blank")
  }
})

test_that("panel names clear a ladder only where the band draws one", {
  cov <- data.frame(pos = 105535000 + seq(0, 30000, by = 10), count = 5)
  frame <- c(105520000, 105585000)
  gutter <- c(tick = 0.002, text = 0.003, name = 0.006, name_ladder = 0.012)
  # annotate("text") carries its label as a fixed aesthetic, not in `data`.
  name_x <- function(layers, want) {
    xs <- unlist(lapply(layers, function(l) {
      lab <- l$data$label
      if (is.null(lab) || !length(lab) || !any(nzchar(lab)))
        lab <- l$aes_params$label
      if (inherits(l$geom, "GeomText") && any(lab %in% want)) l$data$x else NULL
    }))
    xs[!is.na(xs)]
  }
  cov_layers <- panel_coverage(cov, 105535000, 105570000, 0, 1, 1,
                               frame_xlim = frame, coverage_ylim = c(0, 10),
                               gutter = gutter)
  expect_equal(name_x(cov_layers, "Coverage"),
               frame[1] - diff(frame) * gutter[["name_ladder"]])
  # A band with no ladder of its own sits in the tighter column instead of
  # reserving room for labels it never draws.
  genes <- panel_genes(list(), NULL, 105535000, 105570000, 0, 1, 1,
                       frame_xlim = frame, gutter = gutter)
  expect_equal(name_x(genes, "Genes"),
               frame[1] - diff(frame) * gutter[["name"]])
  expect_gt(gutter[["name"]], 0)
  expect_lt(gutter[["name"]], gutter[["name_ladder"]])
})

test_that("rotated panel names are shrunk to fit their band", {
  skip_if_not(has_test_data, "Test BAM files not available")
  # A rotated name reads along its band, so a 12.5 mm "Genes" in an 8 mm gene
  # band used to cross the frame rules above and below it (gxh 26-9-14).
  p <- plot_locus(NC_BAM, region = "chr8:105535000-105570000", mods = "5mC",
                  gtf_file = "../../test/mouse/gtf/mm10_ensembl_full.gtf.bgz.gz")
  name_size <- function(p, want) {
    for (l in p$layers) {
      if (!inherits(l$geom, "GeomText")) next
      lab <- l$aes_params$label
      if (!is.null(lab) && identical(lab, want)) return(l$aes_params$size)
    }
    NA_real_
  }
  genes <- name_size(p, "Genes")
  expect_true(is.na(genes) || genes <= 3.5)
  # short bands shrink, tall bands keep the requested size
  cov <- plot_locus(NC_BAM, region = "chr8:105535000-105570000", mods = "5mC",
                    gtf_file = "../../test/mouse/gtf/mm10_ensembl_full.gtf.bgz.gz",
                    show_coverage = TRUE)
  expect_equal(name_size(cov, "Reads"), 2.8)
  genes_cov <- name_size(cov, "Genes")
  expect_true(is.na(genes_cov) || genes_cov <= 3.5)
  # a plot with no gene panel simply drops the name instead of guessing
  expect_true(is.na(name_size(plot_locus(NC_BAM, region = "chr8:105535000-105570000",
                                         mods = "5mC"), "Genes")))
})

test_that("mark sizes scale off the read_marker_size anchor", {
  # gxh: the filled modified dot is 0.55 x the anchor and the hollow canonical
  # mark 0.65 x (a 26-9-10 rewrite drew the modified dot at the full anchor,
  # which made every mark family ~1.8x too large).
  skip_if_not(has_test_data, "Test BAM files not available")
  sizes <- function(p) {
    vapply(p$layers, function(l) {
      v <- l$aes_params$size
      if (is.null(v)) NA_real_ else as.numeric(v)
    }, numeric(1))
  }
  s <- sizes(plot_locus(NC_BAM, region = "chr8:105535000-105570000", mods = "5mC",
                        read_marker_size = 2))
  expect_true(any(abs(s - 1.1) < 1e-9))  # 2 * 0.55
  expect_true(any(abs(s - 1.3) < 1e-9))  # 2 * 0.65
  # an explicit per-group size wins over the anchor
  s2 <- sizes(plot_locus(NC_BAM, region = "chr8:105535000-105570000", mods = "5mC",
                         read_marker_size = 2, meth_size = 3, unmeth_size = 4))
  expect_true(any(abs(s2 - 3) < 1e-9))
  expect_true(any(abs(s2 - 4) < 1e-9))
})

test_that("panel gutter labels anchor on the drawn frame, not the region", {
  cov <- data.frame(pos = 105535000 + seq(0, 30000, by = 10), count = 5)
  # region is inside a wider x_axis_limits window: the tick marks and the
  # panel name must sit left of the FRAME edge (gxh 26-9-10).
  frame <- c(105520000, 105585000)
  layers <- panel_coverage(cov, 105535000, 105570000, 0, 1, 1,
                           frame_xlim = frame, coverage_ylim = c(0, 10))
  xs <- unlist(lapply(layers, function(l) {
    if (inherits(l$geom, "GeomText") && !is.null(l$data$x)) l$data$x else NULL
  }))
  xs <- xs[!is.na(xs)]
  expect_true(length(xs) > 0)
  expect_true(all(xs < frame[1]))
})

test_that("gene_color also recolours matching BED row labels", {
  skip_if_not(has_test_data, "Test BAM files not available")
  bed <- data.frame(chrom = "chr8", start = 105539000, end = 105541000,
                    label = "Agrp", color = "#4A90D9", stringsAsFactors = FALSE)
  gene_model <- list(list(gene_name = "Atp6v0d1", start = 105539000,
                          end = 105552000, strand = "+",
                          exons = data.frame(start = 105540000, end = 105542000)))
  bed_plot <- cbind(bed, ypos = 0L)
  cols <- function(L) unique(unlist(lapply(L, function(l) {
    if (is.data.frame(l$data) && "color" %in% names(l$data)) l$data$color else NULL
  })))
  plain <- panel_genes(gene_model, bed_plot, 105535000, 105570000, 10, 12, 2)
  tinted <- panel_genes(gene_model, bed_plot, 105535000, 105570000, 10, 12, 2,
                        gene_color = c("Agrp" = "red"))
  expect_false(any(grepl("red", cols(plain))))
  expect_true(any(grepl("red", cols(tinted))))
})

test_that("plot_locus argument order follows the 27-9-18 final list", {
  # gxh 27-9-18: the atomic-input/mark-styling/read-styling/coverage/gene
  # families were regrouped and the whole mark + coverage + gene vocabulary
  # renamed (read_marker_shape, min_mods_coverage, show_meth_smooth, ...).
  # `...` stays last; the pre-rename spellings keep working as deprecated
  # aliases resolved in the `...` block.
  expected_head <- c(
    "bam_files", "gtf_file", "region", "mods", "meth_thresh", "can_thresh",
    "mod_colors", "bam_colors", "bam_labels", "modcalls_dir", "show_mod_align",
    "read_marker_shape", "read_marker_size", "read_marker_alpha",
    "show_canonical", "meth_shape", "unmeth_shape", "meth_size",
    "unmeth_size", "meth_fill", "unmeth_fill", "meth_color", "unmeth_color",
    "meth_alpha", "unmeth_alpha", "show_ambiguous", "ambig_shape",
    "ambig_size", "ambig_color", "ambig_alpha", "read_newstyle",
    "newstyle_mark_size", "newstyle_mark_alpha", "newstyle_meth_fill",
    "newstyle_unmeth_fill", "newstyle_meth_shape", "newstyle_unmeth_shape",
    "show_read_lines", "Read_splice", "read_line_type", "read_linewidth",
    "read_line_color",
    "read_line_alpha", "raster_reads", "raster_dpi",
    "min_mapq", "read_flags", "merge_mates", "min_mods_calls", "min_mods_coverage",
    "min_mods_frac", "max_mods_frac", "split_strand", "strand_show",
    "strand_colors", "highlight_regions", "highlight_color", "highlight_alpha",
    "show_mod_link", "show_mod_prob", "mod_prob_size", "mod_prob_color",
    "mod_prob_alpha", "mod_prob_label", "show_meth_smooth",
    "meth_ylim", "smooth_func", "smooth_linewidth", "smooth_line_alpha",
    "smooth_window_size", "smooth_window_step", "meth_smooth_csv",
    "show_meth_heatmap", "meth_ht_color", "meth_ht_range",
    "Show_mod_freq", "Freq_mincalls", "Freq_linewidth", "Freq_barwidth",
    "Freq_alpha", "Freq_style", "Freq_color_by", "Freq_ylim", "Freq_ht_color",
    "Freq_ht_range", "show_coverage",
    "RNA_coverage", "coverage_bams", "coverage_style", "coverage_smooth",
    "coverage_ylim", "RNA_cov_ylim", "coverage_ylim_log",
    "coverage_nbins", "coverage_linetype", "coverage_linewidth",
    "panel_ratios", "panel_label_size", "gutter_labels", "chr_axis", "cytoband_file",
    "chr_ticklabels_pos", "x_axis_pos", "x_axis_label", "x_axis_limits",
    "x_axis_breaks", "x_axis_label_size", "x_axis_text_size",
    "x_axis_text_angle", "bed_file", "bed_label", "gene_show", "gene_color",
    "gene_palette", "gene_label", "gene_biotype", "exclude_genes",
    "gene_label_size", "hide_gene_labels", "show_gene_panel",
    "transcript_style", "transcript_show", "exon_height", "exon_color",
    "exon_color_by", "exon_color_palette", "intron_width", "intron_color",
    "intron_linetype", "arrow_size", "arrow_color", "arrow_type",
    "arrow_height_ratio", "utr_height_ratio", "duplex", "motif",
    "ref_fasta", "motif_size", "nomask", "reads_mask", "mask_cutoff",
    "max_mask_frac", "ctbam_files", "agbam_files", "show_phased", "phase_labels",
    "phase_colors", "phased_linewidth", "show_phasediff", "phasediff_ylim",
    "show_phaseset", "show_unphased",
    "vcf_file", "variant_type", "variant_shape", "variant_split",
    "variant_palette", "variant_size",
    "extract_files", "bedmethyl_files", "RNA_mode", "Exon_filter",
    "max_reads", "theme", "width", "height", "...",
    # `.return_panels` is the composer hook: it sits AFTER `...` (naming-only
    # argument) exactly as in plot_bigwig(), so a caller can never shift it by
    # position (gxh 26-9-28).
    "smooth_bin_size", ".return_panels"
  )
  nm <- names(formals(plot_locus))
  expect_identical(nm, expected_head)
  # `highlight` was dropped from the signature in this pass (its old meaning is
  # covered by highlight_regions); it still resolves through `...` with a
  # warning, so an old call warns instead of dying or being silently ignored.
  expect_false("highlight" %in% nm)
})

test_that("strand split draws the minus track dashed", {
  # gxh 26-9-10: a lighter shade of the same hue was not readable, so the
  # '-' strand is dashed in every panel.
  expect_identical(strand_linetype("NC_+"), "solid")
  expect_identical(strand_linetype("NC_-"), "dashed")
  expect_identical(strand_linetype("NC_-", base = "dotted"), "dashed")
  expect_identical(strand_linetype("sample1"), "solid")
  expect_identical(strand_linetype(character(0)), "solid")
})

test_that("chr_axis = ideogram stacks the cytoband strip on top", {
  cb <- "../../test/human/cytoband/hg38.cytoBand.txt.gz"
  skip_if_not(file.exists(cb), "hg38 cytoband fixture not available")
  bam <- "../../test/human/dna_bam/MCF7_ATCC.modification_tags.caps_MM_ML.bam"
  skip_if_not(file.exists(bam), "human DNA BAM fixture not available")
  p <- plot_locus(bam, region = "chr19:56172382-56187168", mods = "5mC",
    max_reads = 20, chr_axis = "ideogram", cytoband_file = cb)
  expect_s3_class(p, "patchwork")
  # default (no cytoband file) stays a single ggplot with a warning
  expect_warning({ p0 <- plot_locus(bam, region = "chr19:56172382-56187168",
    mods = "5mC", max_reads = 20, chr_axis = "ideogram") }, "cytoband_file")
  expect_s3_class(p0, "ggplot")
  expect_false(inherits(p0, "patchwork"))
})

test_that("plot_locus_dna / plot_locus_rna forward to plot_locus", {
  # gxh 26-9-10: named DNA/RNA entry points instead of the RNA_mode boolean.
  # Thin wrappers: the RNA_mode folding warns before plot_locus() rejects the
  # empty input, proving both wrappers route through the shared body.
  expect_error(expect_warning(plot_locus_dna(RNA_mode = TRUE), "RNA_mode"),
               "Region required")
  expect_error(expect_warning(plot_locus_rna(RNA_mode = FALSE), "RNA_mode"),
               "Region required")
  # rna wrapper forces the RNA naming registry: m6A stays m6A instead of
  # resolving to the DNA name 6mA
  expect_identical(MOD_CONSTANTS$RNA_NAMES[["a"]], "m6A")
  expect_identical(MOD_CONSTANTS$MOD_NAMES[["a"]], "6mA")
})

test_that("ref_fasta + motif keep only calls matching the reference context", {
  # the dataset ships no reference FASTA; place mm10_chr8.fa here to run this
  fa <- "../../test/mouse/ref/mm10_chr8.fa"
  skip_if_not(has_test_data && file.exists(fa), "Test BAM/FASTA fixtures not available")
  region <- "chr8:105535000-105570000"
  n_mod <- function(p) {
    sum(vapply(p$layers, function(l)
      if (is.null(l$data$call)) 0L else sum(l$data$call == "modified"),
      numeric(1)))
  }
  base <- plot_locus(NC_BAM, region = region, mods = "5mC")
  # CHG (H = A/C/T) is a strict subset of the dorado all-context calls, so the
  # filter must drop marks; CpG matches every call on this sample.
  chg  <- plot_locus(NC_BAM, region = region, mods = "5mC",
                     ref_fasta = fa, motif = "CHG")
  expect_lt(n_mod(chg), n_mod(base))
  # motif_size is the reverse-strand shift; accepting it must not
  # error and must not change a forward-strand-only subset.
  expect_s3_class(plot_locus(NC_BAM, region = region, mods = "5mC",
                             ref_fasta = fa, motif = "CHG", motif_size = 3),
                  "ggplot")
  # .modcalls replays per-call strand, so the same filter applies there (the
  # webui's cached window path relies on this).
  dir <- file.path(tempdir(), "motif_modcalls")
  suppressWarnings(write_modcalls(read_mod_bam(NC_BAM, chroms = "chr8", verbose = FALSE), dir))
  expect_lt(n_mod(plot_locus(modcalls_dir = dir, region = region, mods = "5mC",
                             ref_fasta = fa, motif = "CHG")),
            n_mod(plot_locus(modcalls_dir = dir, region = region, mods = "5mC")))
  # bedMethyl-only input is a per-position aggregate with no strand: warn
  bm <- "../../test/mouse/bedmethyl/Mouse_NC_dorado_1.0.2_5mC_5hmC_6mA_model_chr1_modkit_pileup_bedMethyl.gz"
  skip_if_not(file.exists(bm), "bedMethyl fixture not available")
  expect_warning(plot_locus(bedmethyl_files = bm, region = "chr1:4485000-4500000",
                            mods = "5mC", ref_fasta = fa, motif = "CG"),
                 "bedMethyl-only")
})

test_that("show_phased + show_unphased keeps per-BAM metadata aligned", {
  bam <- "../../test/human/dna_bam/MCF7_ATCC.modification_tags.caps_MM_ML.bam"
  skip_if_not(file.exists(bam), "HP-tagged test BAM not available")
  # A partially phased BAM yields an unphased + HP1 group; is_ct/extract_files
  # must expand with them (group 2 used to read NA and fail in `if (ct_bam)`).
  expect_s3_class(
    plot_locus(bam, region = "chr19:56172382-56187168", mods = "5mC", show_phased = TRUE,
               show_unphased = TRUE, bam_labels = "MCF7"),
    "ggplot"
  )
  # `show_unphased`/`show_phaseset` are the 26-10-3 renames. The old
  # `phased` spelling cannot be kept: as a call tag it is a prefix of both
  # `phased_linewidth` and `phasediff_ylim`, so R's partial matching rejects
  # the call outright ("matches multiple formal arguments").
  expect_error(
    plot_locus(bam, region = "chr19:56172382-56187168", mods = "5mC",
               phased = TRUE),
    "matches multiple formal arguments")
  g <- build_haplotype_groups(
    hp_by_read = list("a.bam" = c(r1 = 0L, r2 = 1L, r3 = 1L), "b.bam" = c(r4 = 2L)),
    labels = c("A", "B"), colors = c("blue", "red"),
    bam_paths = c("a.bam", "b.bam"), show_unphased = TRUE)
  expect_identical(g$orig_index, c(1L, 1L, 2L))
  expect_identical(g$labels, c("A_unphased", "A_HP1", "B_HP2"))
  expect_identical(g$group_keys, c("unphased", "HP1", "HP2"))
})

test_that("parse_phase_labels accepts hp:name and key=value forms", {
  # "hp:name" pairs in one string
  expect_identical(parse_phase_labels("1:Father,2:Mother"),
                   list(HP1 = "Father", HP2 = "Mother"))
  # one entry per vector element
  expect_identical(parse_phase_labels(c("1:Father", "2:Mother")),
                   list(HP1 = "Father", HP2 = "Mother"))
  # ggMod's original "key=label" spelling keeps working
  expect_identical(parse_phase_labels(c("HP1=Maternal", "HP2=Paternal")),
                   list(HP1 = "Maternal", HP2 = "Paternal"))
  # named vectors pass through with keys normalised (unphased stays lowercase)
  expect_identical(parse_phase_labels(c(HP1 = "Dad", unphased = "NoData")),
                   list(HP1 = "Dad", unphased = "NoData"))
  # unrecognised entries warn and drop
  expect_warning(out <- parse_phase_labels("bogus"), "Unrecognised phase_labels")
  expect_identical(out, list())
  expect_identical(parse_phase_labels(NULL), list())
})

test_that("phase_colors + show_phasediff colour HP groups and draw the diff panel", {
  # HG002 PacBio haplotagged BAM: test/ fixture first (gitignored, created
  # by copying from the PacBio open dataset), downloads fallback second.
  cands <- c(
    "../../test/human/pacbio/Pacbio_HG002_GRCh38_haplotagged_sort_chr19.bam",
    "/home/jiaoyuan/downloads/Pacbio_open_dataset/HG002_CpG_methylation_202202/Pacbio_HG002_GRCh38_haplotagged_sort_chr19.bam")
  cands <- cands[file.exists(cands)]
  skip_if_not(length(cands) > 0, "HG002 haplotagged BAM not available")
  bam <- cands[1]
  res <- plot_locus(bam, region = "chr19:56779437-56871371", mods = "5mC",
                    show_phased = TRUE, show_phasediff = TRUE,
                    phase_colors = c(HP1 = "#D7301F", HP2 = "#2166AC"),
                    phase_labels = "1:Father,2:Mother",
                    show_unphased = FALSE, max_reads = 60,
                    .return_panels = TRUE)
  expect_true("phasediff" %in% names(res$panels))
  expect_s3_class(res$panels$phasediff, "ggplot")
  # Built layers contain the diff curve (geom_line per HP pair)
  pb <- ggplot2::ggplot_build(res$panels$phasediff)
  expect_true(any(vapply(pb$data, function(d) "colour" %in% names(d), logical(1))))
  # The full figure renders with the 8-band stack
  p <- plot_locus(bam, region = "chr19:56779437-56871371", mods = "5mC",
                  show_phased = TRUE, show_phasediff = TRUE,
                  phase_colors = c(HP1 = "#D7301F", HP2 = "#2166AC"),
                  phase_labels = "1:Father,2:Mother",
                  show_unphased = FALSE, max_reads = 60)
  expect_s3_class(p, "ggplot")
})

test_that("deprecated phase aliases warn and redirect", {
  bam <- "../../test/human/dna_bam/MCF7_ATCC.modification_tags.caps_MM_ML.bam"
  skip_if_not(file.exists(bam), "HP-tagged test BAM not available")
  expect_warning(
    p <- plot_locus(bam, region = "chr19:56172382-56187168", mods = "5mC",
                    color_by_hp = TRUE),
    "`color_by_hp` is deprecated")
  expect_s3_class(p, "ggplot")
  # 26-10-3 renames: include_unphased redirects; ignore_ps inverts
  expect_warning(
    p <- plot_locus(bam, region = "chr19:56172382-56187168", mods = "5mC",
                    show_phased = TRUE, include_unphased = TRUE,
                    bam_labels = "MCF7"),
    "`include_unphased` is deprecated")
  expect_s3_class(p, "ggplot")
  expect_warning(
    p <- plot_locus(bam, region = "chr19:56172382-56187168", mods = "5mC",
                    show_phased = TRUE, ignore_ps = TRUE),
    "`ignore_ps` is deprecated")
  expect_s3_class(p, "ggplot")
})

test_that("a BAM without MM/ML tags is rejected with a readable error", {
  tagged   <- "../../test/human/dna_bam/MCF7_ATCC.modification_tags.caps_MM_ML.bam"
  untagged <- "../../test/human/dna_bam/NA12878.EMSEQ.GAPDH.bam"
  skip_if_not(file.exists(tagged) && file.exists(untagged),
              "human DNA BAM fixtures not available")
  # A mixed bam_files vector used to die inside C with the unreadable
  # "attempt access index 0/0 in STRING_ELT" as soon as the untagged file was
  # reached; the R layer must name the file and the missing tags instead.
  expect_error(
    plot_locus(c(tagged, untagged), region = "chr12:6517169-6555718",
               mods = "5mC"),
    "no MM/ML tag"
  )
  expect_error(read_mod_bam(untagged, chroms = "chr12"), "no MM/ML tag")
})

test_that("ctbam_files works without bam_files", {
  ct <- "../../test/human/dna_bam/NA12878.EMSEQ.GAPDH.bam"
  skip_if_not(file.exists(ct), "EM-seq BAM fixture not available")
  # A NULL bam_files used to abort in basename(NULL) before the C/T BAM was
  # ever opened (the CLI's documented `--ctbams`-only invocation).
  expect_s3_class(
    plot_locus(ctbam_files = ct, region = "chr12:6517169-6555718", mods = "5mC"),
    "ggplot"
  )
})

test_that("agbam_files works without bam_files", {
  ag <- "../../test/human/agbam/hg38_chrM_6mA_AtoG_forward.bam"
  skip_if_not(file.exists(ag), "6mA A/G BAM fixture not available")
  expect_s3_class(
    plot_locus(agbam_files = ag, region = "chrM:2500-3500", mods = "6mA",
               max_reads = 20),
    "ggplot"
  )
})

test_that("plot_locus_6ma() sets the 6mA-viewer defaults", {
  ag <- "../../test/human/agbam/hg38_chrM_6mA_AtoG_forward.bam"
  skip_if_not(file.exists(ag), "6mA A/G BAM fixture not available")
  calls <- character(0)
  withCallingHandlers({
    p <- plot_locus_6ma(ag, "chrM:2500-3500", max_reads = 20)
  }, message = function(m) {
    calls <<- c(calls, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  expect_s3_class(p, "ggplot")
  # The wrapper asks for 6mA only and the raw-probability panel; the C layer
  # confirms the A/G substitution path was taken.
  expect_true(any(grepl("A/G substitution mode", calls)))
  expect_true(any(grepl("6mA", calls)))
})

test_that("a path cannot be both ctbam_files and agbam_files", {
  skip_if_not(has_test_data, "Test BAM files not available")
  expect_error(
    plot_locus(ctbam_files = NC_BAM, agbam_files = NC_BAM,
               region = "chr8:105535000-105570000", mods = "5mC"),
    "cannot be both"
  )
})

test_that("`.return_panels` splits the bands on contiguous frame windows", {
  # plot_multiomics assembles the locus block out of these sub-plots. Two
  # invariants keep the assembled bands looking like ONE plot_locus(): every
  # band's y window IS its own frame box (so the band's border sits exactly on
  # its panel edge) and neighbouring windows are contiguous (so the border the
  # two bands share lands on ONE device line instead of two parallel ones).
  # Windowing the padded band slots instead left each frame inset from its own
  # panel and doubled every inter-band rule (gxh 26-9-28).
  skip_if_not(has_test_data, "Test BAM files not available")
  loc <- plot_locus(NC_BAM, region = "chr8:105535000-105570000", mods = "5mC",
                    .return_panels = TRUE)
  expect_type(loc, "list")
  expect_named(loc, c("panels", "heights", "region_label", "frame_xlim",
                      "band_mm"))
  expect_gte(length(loc$panels), 2L)
  expect_identical(names(loc$panels), names(loc$heights))
  pp <- lapply(loc$panels, function(p)
    ggplot2::ggplot_build(p)$layout$panel_params[[1]])
  yr <- lapply(pp, function(x) x$y.range)
  expect_equal(unname(loc$heights),
               unname(vapply(yr, function(r) r[2] - r[1], numeric(1))))
  # Identical x window: the shared highlight has to land on the same
  # coordinate in every band (and in the bigWig block's panels).
  xref <- pp[[1L]]$x.range
  for (x in pp) expect_equal(x$x.range, xref)
  # Top-down order: band i's window bottom is band i+1's window top.
  for (i in seq_len(length(yr) - 1L)) {
    expect_equal(yr[[i]][1L], yr[[i + 1L]][2L], tolerance = 1e-8)
  }
})

test_that("a missing region is reported as such", {
  expect_error(plot_locus(), "Region required")
})

# ---- mod-frequency panel (per-mod frequency peaks) -------------------------

# The assembled figure is a patchwork when the freq legend rides along, so
# layer inspection goes through the composer hook's per-band sub-plots.
freq_band <- function(...) {
  loc <- plot_locus(..., .return_panels = TRUE)
  loc$panels$freq
}

freq_line_layers <- function(band) {
  # a layer's $data is the plot data it was created with (not the built aes
  # columns), so match on the freq block's own columns: mod_name + yplot.
  # The band's bars are GeomRect (default), stems GeomSegment, curves GeomLine -
  # the ladder ticks are segments WITHOUT these columns, so they drop out.
  Filter(function(l)
    inherits(l$geom, c("GeomLine", "GeomSegment", "GeomRect")) &&
      is.data.frame(l$data) &&
      all(c("mod_name", "yplot") %in% names(l$data)),
    band$layers)
}

freq_site_colour <- function(l) {
  if (inherits(l$geom, "GeomRect")) l$aes_params$fill else l$aes_params$colour
}

test_that("Show_mod_freq draws the frequency panel with fixed mod colours", {
  skip_if_not(has_test_data, "Test BAM files not available")
  band <- freq_band(NC_BAM, region = "chr8:105535000-105570000", mods = "5mC",
                    Show_mod_freq = TRUE)
  lines <- freq_line_layers(band)
  expect_gt(length(lines), 0)
  # no mapped colour scale of its own — fixed per-mod colours from the reads
  # panel's registry
  expect_true(all(vapply(lines, function(l) {
    cc <- freq_site_colour(l)
    is.character(cc) && cc %in% unlist(MOD_COLORS)
  }, logical(1))))
})

test_that("Show_mod_freq = FALSE and default DNA keep the panel off", {
  skip_if_not(has_test_data, "Test BAM files not available")
  loc <- plot_locus(NC_BAM, region = "chr8:105535000-105570000", mods = "5mC",
                    Show_mod_freq = FALSE, .return_panels = TRUE)
  expect_false("freq" %in% names(loc$panels))
  loc2 <- plot_locus(NC_BAM, region = "chr8:105535000-105570000", mods = "5mC",
                     .return_panels = TRUE)
  expect_false("freq" %in% names(loc2$panels))
})

test_that("Freq_mincalls drops low-count sites", {
  skip_if_not(has_test_data, "Test BAM files not available")
  n_pts <- function(mc) {
    band <- freq_band(NC_BAM, region = "chr8:105535000-105570000",
      mods = "5mC", Show_mod_freq = TRUE, Freq_mincalls = mc)
    sum(vapply(freq_line_layers(band), function(l) nrow(l$data), numeric(1)))
  }
  expect_gt(n_pts(9), 0)
  expect_lt(n_pts(9), n_pts(1))
})

# ONT dorado: multi-modification parsing, multi-sample panels, canonical toggle.

test_that("dorado BAM resolves all three modifications from one MM tag", {
  skip_if_not(file.exists(OD_BAMS[1]), "ONT dorado fixture not available")
  calls <- read_mod_bam(OD_BAMS[1], region = OD_REGION, keep_ambiguous = TRUE)
  expect_setequal(unique(calls$mod_name), c("5mC", "5hmC", "6mA"))
  # every segment of the joined tag keeps its own call classes
  tab <- table(calls$mod_name, calls$call)
  expect_true(all(c("modified", "canonical") %in% colnames(tab)))
  # real ONT proportions: CpG 5mC is the common call, 5hmC the rare one
  expect_gt(tab["5mC", "modified"], tab["6mA", "modified"])
  expect_gt(tab["6mA", "modified"], tab["5hmC", "modified"])
})

test_that("mods = keeps only the requested segment of a shared MM tag", {
  skip_if_not(file.exists(OD_BAMS[1]), "ONT dorado fixture not available")
  calls <- read_mod_bam(OD_BAMS[1], region = OD_REGION, mods = "5hmC")
  expect_identical(unique(calls$mod_name), "5hmC")
  expect_s3_class(plot_locus(OD_BAMS[1], region = OD_REGION, mods = "5hmC"),
                  "ggplot")
})

test_that("three barcodes of the same run stack into one panel", {
  skip_if_not(all(file.exists(OD_BAMS)), "ONT dorado fixture not available")
  p <- plot_locus(OD_BAMS, region = OD_REGION,
                  mods = c("5mC", "5hmC", "6mA"),
                  bam_labels = c("b13", "b14", "b15"))
  expect_s3_class(p, "ggplot")
  # three samples occupy more read rows than one, so the figure grows taller
  one <- plot_locus(OD_BAMS[1], region = OD_REGION, mods = "5mC")
  expect_gt(attr(p, "height"), attr(one, "height"))
})

test_that("show_canonical = FALSE drops unmodified marks without touching calls", {
  skip_if_not(file.exists(OD_BAMS[1]), "ONT dorado fixture not available")
  mods <- c("5mC", "5hmC", "6mA")
  with_can <- plot_locus(OD_BAMS[1], region = OD_REGION, mods = mods)
  without <- plot_locus(OD_BAMS[1], region = OD_REGION, mods = mods,
                        show_canonical = FALSE)
  expect_gt(od_n_call(with_can, "canonical"), 0)
  expect_identical(od_n_call(without, "canonical"), 0)
  # the display switch never changes which calls are classified as modified
  expect_identical(od_n_call(with_can, "modified"), od_n_call(without, "modified"))
})

test_that("the 60 kb walkthrough window reads the full read set", {
  skip_if_not(file.exists(OD_BAMS[1]), "ONT dorado fixture not available")
  calls <- read_mod_bam(OD_BAMS[1], region = OD_WIDE_REGION, mods = "5mC")
  expect_gt(length(unique(calls$read_id)), 600)
  p <- plot_locus(OD_BAMS[1], region = OD_WIDE_REGION, mods = "5mC",
                  max_reads = 40)
  expect_s3_class(p, "ggplot")
})

test_that("RNA-family renames redirect through ... with a deprecation warning", {
  # The dots redirect runs before any input validation, so a missing BAM keeps
  # the test self-contained: the warning must fire ahead of the file error.
  expect_warning(
    try(plot_locus("/definitely/not/here.bam", region = "chr1:1-2000",
                   rna_mode = TRUE, freq_style = "heatmap", freq_ylim = c(0, 1)),
        silent = TRUE),
    "`rna_mode` is deprecated; use `RNA_mode`"
  )
  # New names are silent formals: no dots warning on this path.
  wts <- character(0)
  withCallingHandlers(
    try(plot_locus("/definitely/not/here.bam", region = "chr1:1-2000",
                   RNA_mode = TRUE, Freq_style = "heatmap", Freq_ylim = c(0, 1)),
        silent = TRUE),
    warning = function(w) {
      wts <<- c(wts, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_false(any(grepl("deprecated", wts)))
})
