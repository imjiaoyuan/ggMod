context("bigwig BED / link / heatmap tracks")

# Fixture: GSE242515 H3K4me3 bigwigs + matching MACS2 peak BEDs (chr1, mm10).
bigwig_bedlink_fixtures <- function() {
  root <- "."
  if (!file.exists(file.path(root, "test"))) root <- "../.."
  bw <- c(
    file.path(root, "test/mouse/bigwig/GSE242515_H3K4me3.RS2.merged.ext150.bigWig"),
    file.path(root, "test/mouse/bigwig/GSE242515_H3K4me3.RS4.merged.ext150.bigWig"),
    file.path(root, "test/mouse/bigwig/GSE242515_H3K4me3.RS8.merged.ext150.bigWig")
  )
  bed <- c(
    file.path(root, "test/mouse/bed/GSE242515_H3K4me3_RS2_peaks.bed"),
    file.path(root, "test/mouse/bed/GSE242515_H3K4me3_RS4_peaks.bed"),
    file.path(root, "test/mouse/bed/GSE242515_H3K4me3_RS8_peaks.bed")
  )
  if (!all(file.exists(bw)) || !all(file.exists(bed))) return(NULL)
  list(bw = bw, bed = bed, region = "chr1:4400000-4700000")
}

test_that("plot_bed stacks one row per BED file with height and spacing", {
  fx <- bigwig_bedlink_fixtures()
  skip_if(is.null(fx), "bigwig/bed test data not available")

  p <- plot_bed(fx$bed, bed_labels = c("RS2", "RS4", "RS8"),
                bed_height = 0.1, bed_space = 0.2)
  built <- ggplot2::ggplot_build(p)
  rects <- built$data[[1]]
  # three track rows, centres at 0.5 / 1.7 / 2.9 (row height 1 + 0.2 gap):
  # ymin/ymax land at 0.45/0.55, 1.65/1.75, 2.85/2.95
  expect_setequal(unique(round(rects$ymin, 2)), c(0.45, 1.65, 2.85))
  expect_setequal(unique(round(rects$ymax, 2)), c(0.55, 1.75, 2.95))
  labels <- built$data[[2]]
  expect_setequal(labels$label, c("RS2", "RS4", "RS8"))
})

test_that("plot_bed validates bed_labels length", {
  expect_error(plot_bed(c("a.bed", "b.bed"), bed_labels = "only-one"),
               "Length of bed_labels")
})

test_that("plot_link maps a value column to a gradient", {
  lk <- data.frame(start = c(4410000, 4490000), end = c(4490000, 4580000),
                   value = c(1, 3), stringsAsFactors = FALSE)
  p <- plot_link(lk, link_labels = "loops", link_color_col = "value",
                 link_palette = c("#440154", "#FDE725"),
                 link_linewidth = 0.8, link_linetype = "dashed",
                 link_arc_height = 0.3, link_space = 0.2)
  built <- ggplot2::ggplot_build(p)
  # path layer (arcs) + text layer (labels)
  expect_gte(length(built$data), 2L)
  paths <- built$data[[1]]
  expect_equal(length(unique(paths$group)), 2L)
})

test_that("plot_link reads BED5 files with score aliased to value", {
  tf <- tempfile(fileext = ".bed")
  writeLines(c("chr1\t4410000\t4490000\tloopA\t50",
               "chr1\t4490000\t4580000\tloopB\t120"), tf)
  on.exit(unlink(tf), add = TRUE)
  p <- plot_link(tf, link_labels = "bed5")
  expect_s3_class(p, "ggplot")
  # the gradient is derived from the score column
  expect_s3_class(p$scales$get_scales("colour"), "ScaleContinuous")
})

test_that("plot_link region filter keeps overlapping links and clips anchors", {
  lk <- data.frame(chrom = "chr1",
                   start = c(4410000, 4450000, 4600000),
                   end   = c(4490000, 4470000, 4660000),
                   value = c(1, 2, 3), stringsAsFactors = FALSE)
  # window [4440000, 4500000]: loop 1 overlaps (kept, anchors clipped),
  # loop 2 is inside, loop 3 is fully outside (dropped)
  p <- plot_link(lk, link_labels = "loops", region = "chr1:4440000-4500000")
  built <- ggplot2::ggplot_build(p)
  paths <- built$data[[1]]
  expect_equal(length(unique(paths$group)), 2L)
  # clipped anchors: no x before 4440000 or after 4500000
  expect_gte(min(paths$x), 4440000)
  expect_lte(max(paths$x), 4500000)
  # invalid region string is a hard error, matching plot_bed()
  expect_error(plot_link(lk, region = "chr1:zzz"), "Invalid region format")
})

test_that("read_expr_matrix reads tsv/csv with id first column", {
  tf <- tempfile(fileext = ".tsv")
  writeLines(c("sample\tSst\tNpy", "L\t2.1\t-1.2", "mP\t0.3\t1.4"), tf)
  on.exit(unlink(tf), add = TRUE)
  m <- read_expr_matrix(tf)
  expect_equal(rownames(m), c("L", "mP"))
  expect_equal(ncol(m), 2L)
  expect_error(read_expr_matrix(tempfile(fileext = ".tsv")), "not found")
})

test_that("build_bigwig_ht_panel rows align with bw_labels and z-scores", {
  m <- matrix(c(1, 2, 3, 4), nrow = 2,
              dimnames = list(c("s1", "s2"), c("g1", "g2")))
  # columns-oriented input is transposed automatically
  p <- build_bigwig_ht_panel(t(m), bw_labels = c("s1", "s2"),
                             ht_color = c("blue", "red"),
                             ht_color_range = c(-2, 0, 2),
                             ht_scale = "row", ht_pos = "right", base_size = 10)
  expect_setequal(as.character(p$data$sample), c("s1", "s2"))
  expect_equal(nrow(p$data), 4L)
})

test_that("arc endpoints land exactly on start and end", {
  # Regression: make_link_arcs used mid + half*t, so x ran from mid to
  # mid + half*pi -- arcs overshot the right anchor and spilled past the panel.
  arcs <- make_link_arcs(c(4410000, 4580000), c(4490000, 4660000), apex = 0.4)
  endpoints <- tapply(arcs$x, arcs$.id, function(x) range(x))
  expect_equal(unname(sapply(endpoints, `[`, 1L)),
               c(4410000, 4580000))
  expect_equal(unname(sapply(endpoints, `[`, 2L)),
               c(4490000, 4660000))
})

test_that("boundary-crossing loops are clipped to the region", {
  # A loop anchored outside the window must draw only its in-window portion;
  # otherwise its arc extends past the panels and off the figure.
  S <- 4400000; E <- 4700000
  lk <- data.frame(start = c(4300000, 4435000, 4600000, 4685000),
                   end   = c(4460000, 4480000, 4650000, 4750000),
                   value = c(1.2, 0.8, 2.4, 1.0))
  items <- normalize_link_input(list(lk), chrom = "chr1",
                                region_start = S, region_end = E)
  tr <- build_link_track_data(items, "loops", "value", 0.4, 0.2,
                              chrom = "chr1",
                              region_start = S, region_end = E)
  expect_gte(min(tr$arcs$x), S)
  expect_lte(max(tr$arcs$x), E)
})

test_that("plot_bigwig bed_* params add per-file stacked tracks", {
  fx <- bigwig_bedlink_fixtures()
  skip_if(is.null(fx), "bigwig/bed test data not available")

  panels <- plot_bigwig(
    fx$bw, region = fx$region, bw_labels = c("RS2", "RS4", "RS8"),
    bed_files = fx$bed, bed_labels = c("RS2 peaks", "RS4 peaks", "RS8 peaks"),
    bed_height = 0.1, bed_space = 0.2,
    bed_color = c("#E41A1C", "#377EB8", "#4DAF4A"),
    .return_panels = TRUE)
  expect_false(is.null(panels$bed))
  built <- ggplot2::ggplot_build(panels$bed)
  expect_setequal(built$data[[2]]$label, c("RS2 peaks", "RS4 peaks", "RS8 peaks"))
  # rect rows land on three distinct track centres
  expect_gte(length(unique(round(built$data[[1]]$ymin, 2))), 2L)
})

test_that("plot_bigwig link_* params add arc tracks", {
  fx <- bigwig_bedlink_fixtures()
  skip_if(is.null(fx), "bigwig/bed test data not available")

  lk <- data.frame(start = c(4410000, 4490000), end = c(4490000, 4580000),
                   value = c(1, 3), stringsAsFactors = FALSE)
  panels <- plot_bigwig(
    fx$bw, region = fx$region, bw_labels = c("RS2", "RS4", "RS8"),
    link_files = lk, link_labels = "loops", link_color_col = "value",
    link_arc_height = 0.4, link_space = 0.2,
    .return_panels = TRUE)
  expect_false(is.null(panels$link))
  built <- ggplot2::ggplot_build(panels$link)
  expect_equal(length(unique(built$data[[1]]$group)), 2L)
})

test_that("plot_bigwig ht_matrix adds a sample-aligned heatmap panel", {
  fx <- bigwig_bedlink_fixtures()
  skip_if(is.null(fx), "bigwig/bed test data not available")

  ht <- data.frame(row.names = c("RS2", "RS4", "RS8"),
                   geneA = c(1.2, -0.5, 2.1), geneB = c(-1.8, 0.3, 1.1))
  p <- plot_bigwig(fx$bw, region = fx$region, bw_labels = c("RS2", "RS4", "RS8"),
                   ht_matrix = ht, ht_color = c("blue", "red"),
                   ht_color_range = c(-2, 0, 2), ht_scale = "row",
                   ht_pos = "right")
  expect_s3_class(p, "ggplot")
  expect_s3_class(patchwork::patchworkGrob(p), "gTree")
})

test_that("plot_bigwig validates ht_matrix sample labels", {
  fx <- bigwig_bedlink_fixtures()
  skip_if(is.null(fx), "bigwig/bed test data not available")

  ht <- data.frame(row.names = c("A", "B", "C"), g1 = c(1, 2, 3))
  expect_error(
    plot_bigwig(fx$bw, region = fx$region, bw_labels = c("RS2", "RS4", "RS8"),
                ht_matrix = ht),
    "must match bw_labels"
  )
})

test_that("plot_bigwig warns and ignores ht_matrix in grid mode", {
  fx <- bigwig_bedlink_fixtures()
  skip_if(is.null(fx), "bigwig/bed test data not available")

  ht <- data.frame(row.names = c("RS2", "RS4"), g1 = c(1, 2))
  expect_warning(
    plot_bigwig(fx$bw[1:2], regions = c(fx$region, "chr1:4800000-5000000"),
                bw_labels = c("RS2", "RS4"), ht_matrix = ht),
    "not supported in grid mode"
  )
})

# ---- 26-9-5 review regressions ------------------------------------------

rgb0 <- function(cols) t(grDevices::col2rgb(cols, alpha = FALSE))

test_that("link colours follow their track through link_order", {
  fx <- bigwig_bedlink_fixtures()
  skip_if(is.null(fx), "bigwig/bed test data not available")
  items <- list(
    data.frame(start = 4410000, end = 4490000, stringsAsFactors = FALSE),
    data.frame(start = 4450000, end = 4520000, stringsAsFactors = FALSE),
    data.frame(start = 4560000, end = 4620000, stringsAsFactors = FALSE))
  panels <- plot_bigwig(
    fx$bw[1], region = fx$region, show_gene_track = FALSE,
    .return_panels = TRUE,
    link_files = items, link_labels = c("A", "B", "C"),
    link_colors = c("red", "green", "blue"), link_color_col = NULL,
    link_order = c("C", "A", "B"))
  # link_order[1] sits on the TOP row; colours must be keyed by LABEL name,
  # not by row position (the 26-9-5 scramble bug mapped them positionally).
  # group ranks the tracks bottom-up after reordering: rows 1/2/3 = B/A/C,
  # so the colours must be green/red/blue (positional mapping would give
  # red/green/blue scrambled across the reordered rows).
  d <- ggplot2::ggplot_build(panels$link)$data[[1]]
  first_colour <- vapply(c("1", "2", "3"), function(g) {
    tolower(d$colour[as.character(d$group) == g][1])
  }, character(1))
  expect_equal(unname(first_colour), c("green", "red", "blue"))
})

test_that("bed colours follow their track through bed_order", {
  fx <- bigwig_bedlink_fixtures()
  skip_if(is.null(fx), "bigwig/bed test data not available")
  panels <- plot_bigwig(
    fx$bw, region = fx$region, bw_labels = c("RS2", "RS4", "RS8"),
    show_gene_track = FALSE, .return_panels = TRUE,
    bed_files = fx$bed, bed_labels = c("RS2", "RS4", "RS8"),
    bed_colors = c("red", "green", "blue"),
    bed_order = c("RS8", "RS2", "RS4"))
  rects <- ggplot2::ggplot_build(panels$bed)$data[[1]]
  # rows stack bottom-up: the topmost BED row must be RS8 (blue)
  top_y <- max(rects$ymin)
  expect_equal(rgb0(unique(rects$fill[rects$ymin == top_y])), rgb0("blue"))
})

test_that("build_bigwig_ht_panel z-scores a single-feature matrix", {
  m <- matrix(c(2, 4, 8), nrow = 1,
              dimnames = list("g", c("S1", "S2", "S3")))
  p <- build_bigwig_ht_panel(m, c("S1", "S2", "S3"),
                             ht_color = c("blue", "pink", "yellow"),
                             ht_color_range = c(-2, 2), ht_scale = "row",
                             ht_pos = "right", base_size = 10)
  d <- ggplot2::ggplot_build(p)$data[[1]]
  # three distinct colours: the raw 2/4/8 used to clip to the +2 bound and
  # render every tile the same top-of-ramp yellow
  expect_length(unique(d$fill), 3L)
})

test_that("ht colours with fewer breaks than the range spread evenly", {
  m <- matrix(c(-2, 0, 2), nrow = 3,
              dimnames = list(c("S1", "S2", "S3"), "g"))
  p <- build_bigwig_ht_panel(m, c("S1", "S2", "S3"),
                             ht_color = c("blue", "pink", "yellow"),
                             ht_color_range = c(-2, 2), ht_scale = "none",
                             ht_pos = "right", base_size = 10)
  sc <- p$scales$scales[[1]]
  mapped <- sc$map(c(-2, 0, 2))
  # the range ends must hit the FIRST and LAST supplied colours, and the
  # midpoint the MIDDLE colour (the old code dropped it entirely)
  expect_equal(rgb0(mapped[1]), rgb0("blue"))
  expect_equal(rgb0(mapped[3]), rgb0("yellow"))
  expect_equal(rgb0(mapped[2]), rgb0("pink"))
})

test_that("motif labels fall back to motifN for unnamed or filtered inputs", {
  fx <- bigwig_bedlink_fixtures()
  skip_if(is.null(fx), "bigwig/bed test data not available")

  # a data.frame carries no filename: basename() used to error out here
  panels <- plot_bigwig(
    fx$bw[1], region = fx$region, show_gene_track = FALSE,
    .return_panels = TRUE,
    motif_files = data.frame(start = 4410000, end = 4410004))
  labs <- ggplot2::ggplot_build(panels$motif)$data[[2]]$label
  expect_true(all(grepl("^motif[0-9]+$", labs)))

  # one of two files has no site in the region and is dropped: the default
  # labels must follow the SURVIVING tracks, not the input count
  tf <- tempfile(fileext = ".bed")
  writeLines("chr1\t1\t2", tf)
  on.exit(unlink(tf), add = TRUE)
  panels <- plot_bigwig(
    fx$bw[1], region = fx$region, show_gene_track = FALSE,
    .return_panels = TRUE,
    motif_files = c(tf, fx$bed[1]))
  labs <- ggplot2::ggplot_build(panels$motif)$data[[2]]$label
  expect_length(unique(labs), 1L)
})

test_that("plot_motif labels unnamed data.frame input", {
  m <- data.frame(start = c(10, 30), end = c(14, 34),
                  strand = c("+", "-"), stringsAsFactors = FALSE)
  p <- plot_motif(m, region = "chr1:1-100")
  # motif_strand = "both" splits into a "+"/"-" row pair, both labelled!
  # from the same placeholder track name
  labs <- unique(ggplot2::ggplot_build(p)$data[[2]]$label)
  expect_length(labs, 2L)
  expect_true(all(grepl("^motif1", labs)))
})

test_that("plot_bigwig bed_colors accepts a palette name and rejects junk", {
  fx <- bigwig_bedlink_fixtures()
  skip_if(is.null(fx), "bigwig/bed test data not available")
  panels <- plot_bigwig(
    fx$bw[1], region = fx$region, show_gene_track = FALSE,
    .return_panels = TRUE, bed_files = fx$bed, bed_colors = "Set1")
  rects <- ggplot2::ggplot_build(panels$bed)$data[[1]]
  # the palette must expand to its real colours; ggplot used to accept "Set1"
  # as a literal colour and only fail at draw time ("Problem while converting
  # geom to grob")
  expect_true(all(unique(rects$fill) %in% palette_colors("Set1", 3)))
  expect_silent(grDevices::col2rgb(unique(rects$fill)))
  expect_error(
    plot_bigwig(fx$bw[1], region = fx$region, show_gene_track = FALSE,
                bed_files = fx$bed, bed_colors = "notacolour"),
    "Invalid bed_colors")
  expect_error(plot_bed(fx$bed, bed_colors = "notacolour"),
               "Invalid bed_colors")
})

test_that("motif strand split yields two rows and two colours", {
  items <- list(data.frame(
    start = c(10, 20, 30), end = c(12, 22, 32),
    strand = c("+", "-", "+"), stringsAsFactors = FALSE))
  td <- build_motif_track_data(items, "M", "strand", 0.5, 0.2,
                               region_start = 0, region_end = 100)
  expect_equal(nrow(td$labels), 1L)  # one label centred on the two-row block
  fills <- unique(td$data$fill)
  expect_length(fills, 2L)
  expect_equal(sort(fills), sort(c("#E41A1C", "#377EB8")))
  # the "-" row sits BELOW the "+" row
  cy <- tapply(td$data$y, td$data$fill, mean)
  expect_lt(unname(cy[["#377EB8"]]), unname(cy[["#E41A1C"]]))
  # tip direction: "+" points right (apex x > base x), "-" points left
  plus <- td$data[td$data$fill == "#E41A1C", ]
  apex <- tapply(plus$x, plus$.id, function(v) v[3])
  base <- tapply(plus$x, plus$.id, function(v) v[1])
  expect_true(all(apex > base))
  minus <- td$data[td$data$fill == "#377EB8", ]
  apex_m <- tapply(minus$x, minus$.id, function(v) v[3])
  base_m <- tapply(minus$x, minus$.id, function(v) v[1])
  expect_true(all(apex_m < base_m))
  # strand_col = NULL: single row, single colour, no split
  td2 <- build_motif_track_data(items, "M", NULL, 0.5, 0.2,
                                region_start = 0, region_end = 100)
  expect_equal(length(unique(td2$data$fill)), 1L)
  expect_equal(nrow(td2$labels), 1L)
  expect_equal(td2$y_max, 1.2)
})

test_that("renamed plot_bigwig params redirect with a warning", {
  fx <- bigwig_bedlink_fixtures()
  skip_if(is.null(fx), "bigwig/bed test data not available")
  expect_warning(
    plot_bigwig(fx$bw[1], region = fx$region, show_gene_track = FALSE,
                label_pos = "inside", label_color = "red",
                track_space = 0.4, ticklabels_pos = "above",
                heatmap = TRUE, heatmap_low = "#FFF", heatmap_high = "#000"),
    "deprecated")
  # chrom/start/end are gone: the fold into `region` was dropped, so they now
  # surface as unknown arguments rather than building a region behind our back
  parts <- strsplit(fx$region, ":")[[1]]
  coords <- as.integer(strsplit(parts[2], "-")[[1]])
  expect_error(
    suppressWarnings(
      plot_bigwig(fx$bw[1], chrom = parts[1], start = coords[1],
                  end = coords[2], show_gene_track = FALSE)),
    "Region")
  expect_warning(
    plot_bigwig(fx$bw[1], region = fx$region, show_gene_track = FALSE,
                chrom = parts[1], start = coords[1], end = coords[2]),
    "unknown")
  # missing window errors
  expect_error(plot_bigwig(fx$bw[1], show_gene_track = FALSE), "Region")
})

# ---- per-track ylim windows (26-9-9) ------------------------------------

test_that("normalize_ylim_windows handles global, positional and named forms", {
  labs <- c("A", "B", "C")
  # global pair -> identical window everywhere
  w <- normalize_ylim_windows(c(0, 100), labs)
  expect_equal(w, list(A = c(0, 100), B = c(0, 100), C = c(0, 100)))
  # unnamed list -> positional (length 1 recycles, length n maps)
  expect_equal(normalize_ylim_windows(list(c(0, 10)), labs)$B, c(0, 10))
  expect_equal(normalize_ylim_windows(list(c(0, 10), c(0, 20), c(0, 30)), labs),
               list(A = c(0, 10), B = c(0, 20), C = c(0, 30)))
  # named list -> targeted, unlisted tracks stay free (NULL)
  w <- normalize_ylim_windows(list(A = c(0, 10), C = c(0, 100)), labs)
  expect_equal(w$A, c(0, 10)); expect_null(w$B); expect_equal(w$C, c(0, 100))
  # NULL -> all free
  expect_null(normalize_ylim_windows(NULL, labs)$A)
  # validation: bad window, wrong length, unknown label
  expect_error(normalize_ylim_windows(c(10, 0), labs), "min < max")
  expect_error(normalize_ylim_windows(c(0, 1, 2), labs), "length 2")
  expect_error(normalize_ylim_windows(list(c(0, 1), c(0, 2)), labs),
               "one c\\(min, max\\) per track")
  expect_error(normalize_ylim_windows(list("a", "b"), labs), "numeric")
  expect_warning(normalize_ylim_windows(list(Z = c(0, 5)), labs), "Z")
})

test_that("per-track ylim windows stretch each facet to its own range", {
  fx <- bigwig_bedlink_fixtures()
  skip_if(is.null(fx), "bigwig/bed test data not available")
  labs <- c("RS2", "RS4", "RS8")
  panels <- plot_bigwig(
    fx$bw, region = fx$region, bw_labels = labs,
    show_gene_track = FALSE, .return_panels = TRUE,
    ylim = list(RS2 = c(0, 10), RS4 = c(0, 10), RS8 = c(0, 100)))
  # free facets in file order: panels 1..3 = RS2/RS4/RS8
  yr <- lapply(ggplot2::ggplot_build(panels$signal)$layout$panel_params,
               function(pp) range(pp$y.range))
  expect_equal(yr[[1]], c(0, 10))
  expect_equal(yr[[2]], c(0, 10))
  expect_equal(yr[[3]], c(0, 100))
  # overflowing signal is clamped inside each window (ribbon layer 1)
  d <- ggplot2::ggplot_build(panels$signal)$data[[1]]
  ymax_by_panel <- tapply(d$ymax, d$PANEL, max)
  expect_lte(ymax_by_panel[[1]], 10)
  expect_lte(ymax_by_panel[[3]], 100)
  # show_ylim text reports the windows, not the data range: the GeomText
  # layers carry a `label` column in the built data
  built <- ggplot2::ggplot_build(panels$signal)
  all_labels <- unlist(lapply(built$data,
    function(d) if ("label" %in% names(d)) d$label else NULL))
  expect_true("[0-10]" %in% all_labels)
  expect_true("[0-100]" %in% all_labels)
})

test_that("partial windows leave unlisted tracks on their free scale", {
  fx <- bigwig_bedlink_fixtures()
  skip_if(is.null(fx), "bigwig/bed test data not available")
  labs <- c("RS2", "RS4", "RS8")
  panels <- plot_bigwig(
    fx$bw, region = fx$region, bw_labels = labs,
    show_gene_track = FALSE, .return_panels = TRUE,
    ylim = list(RS2 = c(0, 5)))   # RS4/RS8 free
  yr <- lapply(ggplot2::ggplot_build(panels$signal)$layout$panel_params,
               function(pp) range(pp$y.range))
  expect_equal(yr[[1]], c(0, 5))
  # free tracks are NOT pinned to 5 (their data max exceeds it in this region)
  expect_gt(yr[[2]][2], 5)
  expect_gt(yr[[3]][2], 5)
})

test_that("unnamed per-track list maps positionally", {
  fx <- bigwig_bedlink_fixtures()
  skip_if(is.null(fx), "bigwig/bed test data not available")
  labs <- c("RS2", "RS4", "RS8")
  panels <- plot_bigwig(
    fx$bw, region = fx$region, bw_labels = labs,
    show_gene_track = FALSE, .return_panels = TRUE,
    ylim = list(c(0, 4), c(0, 8), c(0, 12)))
  yr <- lapply(ggplot2::ggplot_build(panels$signal)$layout$panel_params,
               function(pp) range(pp$y.range))
  expect_equal(vapply(yr, function(r) r[2], numeric(1)), c(4, 8, 12))
})

test_that("per-track ylim overrides y_scale fixed and bw_ht with warnings", {
  fx <- bigwig_bedlink_fixtures()
  skip_if(is.null(fx), "bigwig/bed test data not available")
  # differing windows over two tracks => per-track mode
  expect_warning(
    p <- plot_bigwig(fx$bw[1:2], region = fx$region, show_gene_track = FALSE,
                     ylim = list(c(0, 10), c(0, 20)), y_scale = "fixed"),
    "free")
  expect_warning(
    p <- plot_bigwig(fx$bw[1:2], region = fx$region, show_gene_track = FALSE,
                     bw_ht = TRUE, ylim = list(c(0, 10), c(0, 20))),
    "bw_ht")
  # global numeric ylim keeps the historical single coord window
  p <- plot_bigwig(fx$bw[1], region = fx$region, show_gene_track = FALSE,
                   ylim = c(-2, 20))
  expect_s3_class(p, "ggplot")
})

test_that("the signal panel owns the x-axis, not the bottom-most panel", {
  fx <- bigwig_bedlink_fixtures()
  skip_if(is.null(fx), "bigwig/bed test data not available")

  # The old code blanked panels 1..n-1 by INDEX ("hide on all but the bottom
  # panel"), which blanked the signal panel itself whenever an accessory row
  # (gene with a GTF, BED, link, motif) sat below it - so x_axis_pos = "top"
  # and "bottom" rendered identically, with no axis anywhere.
  blank <- function(p, el) inherits(ggplot2::calc_element(el, p$theme), "element_blank")
  panels <- plot_bigwig(fx$bw[1:2], region = fx$region, bw_labels = c("RS2", "RS4"),
                        bed_files = fx$bed[1:2], bed_labels = c("p2", "p4"),
                        x_axis_pos = "bottom", .return_panels = TRUE)
  expect_false(blank(panels$signal, "axis.text.x"))
  expect_true(blank(panels$bed, "axis.text.x"))

  # "none" blanks the signal panel's axis in both position variants, so a
  # caller (plot_multiomics) can hand the axis to the other block.
  quiet <- plot_bigwig(fx$bw[1:2], region = fx$region, bw_labels = c("RS2", "RS4"),
                       show_gene_track = FALSE, x_axis_pos = "none",
                       .return_panels = TRUE)
  expect_true(blank(quiet$signal, "axis.text.x"))
  expect_true(blank(quiet$signal, "axis.text.x.top"))
})
