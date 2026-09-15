context("Circular plots - gene ring helper and bigwig rings")

# Synthetic gene model: exercises the shared ring helper without test data
synthetic_gene_model <- function() {
  list(
    list(start = 100, end = 400, gene_name = "g1", id = "g1",
         exons = data.frame(start = c(100, 300), end = c(200, 400))),
    list(start = 600, end = 900, gene_name = "g2", id = "g2",
         exons = data.frame(start = 600, end = 900))
  )
}

chrm_fixtures <- function() {
  root <- "."
  if (!file.exists(file.path(root, "test"))) root <- "../.."
  files <- file.path(root, "test/mouse/chrm",
                     c("NC_forward.bigwig", "NC_reverse.bigwig",
                       "Treat1_forward.bigwig", "Treat1_reverse.bigwig"))
  gtf <- file.path(root, "test/mouse/gtf/mm10_ensembl_full.gtf.bgz.gz")
  if (!all(file.exists(files)) || !file.exists(gtf)) return(NULL)
  list(files = files, gtf = gtf, region = "chrM:1-16299")
}

# GATC motif fixtures: two Dam-treatment chrM bigwigs (GATC-anchored signal)
# plus the BED of every GATC site on mm10 chrM (34 sites, BED3, 0-based).
gatc_fixtures <- function() {
  root <- "."
  if (!file.exists(file.path(root, "test"))) root <- "../.."
  bw <- file.path(root, "test/mouse/chrm",
                  c("Treat2_GATC_forward.bigwig", "Treat2_GATC_reverse.bigwig"))
  bed <- file.path(root, "test/mouse/bed/mm10_chrM_GATC_locate.bed")
  gtf <- file.path(root, "test/mouse/gtf/mm10_ensembl_full.gtf.bgz.gz")
  if (!all(file.exists(bw)) || !file.exists(bed)) return(NULL)
  list(bw = bw, bed = bed, gtf = gtf, region = "chrM:1-16299", n_sites = 35L)
}

test_that("circos_gene_ring_layers draws rects, border and labels", {
  ring <- circos_gene_ring_layers(synthetic_gene_model(), 1, 1000, 5, 6)
  L <- ring$layers
  # per-gene rect (1 each) + 1 intron connector (g1) + 2 leader ticks +
  # 2 labels + border
  expect_gte(length(L), 8)
  # labels docked outside the ring
  expect_gt(ring$label_max, 6)
  # narrow genes skip their label but keep the rect (both span 300 bp)
  ring2 <- circos_gene_ring_layers(synthetic_gene_model(), 1, 1000, 5, 6,
                                   min_label_span = 350)
  expect_gte(length(ring2$layers), 4)
  expect_lt(length(ring2$layers), length(L))
})

test_that("gene labels push outward at the horizontal spokes", {
  # A wide label centered at the 3 o'clock spoke must dock farther out than
  # the same label at 12 o'clock: its horizontal box would otherwise dip
  # into the ring by half its width.
  gm_side <- list(list(start = 240, end = 260, gene_name = "mt-Verylongname",
                       id = "x", exons = data.frame(start = 240, end = 260)))
  gm_top <- list(list(start = 1, end = 21, gene_name = "mt-Verylongname",
                      id = "x", exons = data.frame(start = 1, end = 21)))
  r1 <- circos_gene_ring_layers(gm_side, 1, 1000, 5, 6)
  r2 <- circos_gene_ring_layers(gm_top, 1, 1000, 5, 6)
  expect_gt(r1$label_max, r2$label_max)
})

test_that("plot_circos_bigwig requires a well-formed region", {
  expect_error(plot_circos_bigwig("x.bw", region = NULL),
               "Region is required")
  expect_error(plot_circos_bigwig("x.bw", region = "chrM"),
               "Invalid region format")
})

test_that("plot_circos_bigwig renders rings, gene ring and labels", {
  fx <- chrm_fixtures()
  skip_if(is.null(fx), "chrM bigwig/GTF test data not available")
  p <- plot_circos_bigwig(fx$files, region = fx$region,
    bw_labels = c("NC fwd", "NC rev", "Treat1 fwd", "Treat1 rev"),
    bw_colors = c("#3B6FB6", "#D64550", "#3B6FB6", "#D64550"),
    gtf_file = fx$gtf)
  expect_s3_class(p, "ggplot")
  expect_equal(attr(p, "width"), 8)
  expect_equal(attr(p, "height"), 8)
  # 4 signal layers + 4 baselines + gene ring layers + 4 radial labels
  n_with <- length(p$layers)
  p_nogene <- plot_circos_bigwig(fx$files, region = fx$region, gtf_file = NULL,
                                 gene_ring_show = FALSE)
  expect_gt(n_with, length(p_nogene$layers))
})

test_that("plot_circos_bigwig supports variants without error", {
  fx <- chrm_fixtures()
  skip_if(is.null(fx), "chrM bigwig/GTF test data not available")
  for (args in list(
    list(bw_label_pos = "center"),
    list(bw_label_pos = "none"),
    list(ring_type = "line", y_scale = "fixed"),
    list(ring_gap = 0.9, ring_width = 2, inner_radius = 3),
    list(bw_colors = c("#3B6FB6", "#D64550")),   # recycled to 4 tracks
    list(gene_ring_color = "#443983"),
    list(ylim = 0.5, binSize = 200)
  )) {
    expect_s3_class(do.call(plot_circos_bigwig,
      c(list(bw_files = fx$files, region = fx$region,
             gtf_file = fx$gtf), args)), "ggplot")
  }
})

test_that("plot_circos_bigwig bridges UCSC chrM to Ensembl MT genes", {
  fx <- chrm_fixtures()
  skip_if(is.null(fx), "chrM bigwig/GTF test data not available")
  gm <- circos_gtf_chrom(fx$gtf, "chrM", 1, 16299)
  expect_false(is.null(gm))
  expect_true(all(vapply(gm, function(g)
    grepl("^mt-", g$gene_name %||% g$id), logical(1))))
})

test_that("ring geometry params move the radial extent", {
  fx <- chrm_fixtures()
  skip_if(is.null(fx), "chrM bigwig/GTF test data not available")
  # coord_polar panel params are flat: r.range, not y$limits
  rl <- function(p) ggplot2::ggplot_build(p)$layout$panel_params[[1]]$r.range
  p1 <- plot_circos_bigwig(fx$files[1], region = fx$region)
  p2 <- plot_circos_bigwig(fx$files[1], region = fx$region,
                           inner_radius = 4, ring_width = 2)
  expect_gt(rl(p2)[2], rl(p1)[2])
})

# ---- BED / motif ring (GATC sites on mm10 chrM) ----

test_that("the GATC BED parses as non-overlapping BED3 sites", {
  fx <- gatc_fixtures()
  skip_if(is.null(fx), "chrM GATC test data not available")
  b <- read_bed_annotations(fx$bed, "chrM", 1, 16299)
  expect_equal(nrow(b), fx$n_sites)
  expect_true(all(b$start >= 1 & b$end <= 16299))
  # BED is 0-based half-open: 1889-1892 becomes the 1-based 1890-1892
  expect_equal(b$start[1], 1890L)
  expect_equal(b$end[1], 1892L)
  # every site is a distinct GATC position (one ring row, no packing)
  p <- pack_bed_annotations(b, region_start = 1)
  expect_equal(length(unique(p$ypos)), 1L)
})

test_that("plot_circos_bigwig draws the BED ring innermost", {
  fx <- gatc_fixtures()
  skip_if(is.null(fx), "chrM GATC test data not available")
  p <- plot_circos_bigwig(fx$bw, region = fx$region,
                          bw_labels = c("GATC fwd", "GATC rev"),
                          bed_files = fx$bed, bed_labels = "GATC")
  expect_s3_class(p, "ggplot")
  expect_equal(attr(p, "width"), 8)

  # one GeomRect layer per BED file, holding the 35 sites
  rects <- Filter(function(l) inherits(l$geom, "GeomRect"), p$layers)
  b <- ggplot2::ggplot_build(p)
  idx <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomRect"), logical(1)))
  # the widest rect data = the BED band background; the tick layer has 35 rows
  n_rows <- vapply(idx, function(i) nrow(b$data[[i]]), integer(1))
  expect_true(fx$n_sites %in% n_rows)
  tick_layer <- idx[which(n_rows == fx$n_sites)[1]]
  expect_equal(unique(b$data[[tick_layer]]$fill), "#E6A700")

  # the tick ring lies INSIDE every signal ring (inner_radius default 2)
  expect_lt(max(b$data[[tick_layer]]$ymax), 2)
  expect_lt(max(b$data[[tick_layer]]$ymax),
            min(vapply(seq_along(p$layers), function(i)
              if (inherits(p$layers[[i]]$geom, "GeomSegment"))
                min(b$data[[i]]$y, na.rm = TRUE) else Inf, numeric(1))))
})

test_that("narrow motif sites are widened to a visible tick", {
  fx <- gatc_fixtures()
  skip_if(is.null(fx), "chrM GATC test data not available")
  p <- plot_circos_bigwig(fx$bw, region = fx$region, bed_files = fx$bed)
  b <- ggplot2::ggplot_build(p)
  idx <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomRect"), logical(1)))
  n_rows <- vapply(idx, function(i) nrow(b$data[[i]]), integer(1))
  tick <- b$data[[idx[which(n_rows == fx$n_sites)[1]]]]
  # a 3 bp GATC site is 0.4 percent of the 16 299 bp region: widened, and
  # anchored on its midpoint so the mark does not drift
  expect_gte(min(tick$xmax - tick$xmin), 0.004 * (16299 - 1) - 0.01)
})

test_that("show_bed = FALSE suppresses the BED ring", {
  fx <- gatc_fixtures()
  skip_if(is.null(fx), "chrM GATC test data not available")
  n <- function(p) sum(vapply(p$layers, function(l) inherits(l$geom, "GeomRect"),
                             logical(1)))
  p_on  <- plot_circos_bigwig(fx$bw, region = fx$region, bed_files = fx$bed)
  p_off <- plot_circos_bigwig(fx$bw, region = fx$region, bed_files = fx$bed, show_bed = FALSE)
  expect_equal(n(p_on), n(p_off) + 2L)   # band + one tick layer
})

test_that("BED colours and radial labels follow the supplied vectors", {
  fx <- gatc_fixtures()
  skip_if(is.null(fx), "chrM GATC test data not available")
  p <- plot_circos_bigwig(fx$bw, region = fx$region, bed_files = fx$bed,
                          bed_labels = "GATC sites", bed_colors = "red",
                          bed_ring_bg = NULL, bw_label_pos = "radial")
  b <- ggplot2::ggplot_build(p)
  idx <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomRect"), logical(1)))
  n_rows <- vapply(idx, function(i) nrow(b$data[[i]]), integer(1))
  # no band layer requested => the only rect with 35 rows is the tick layer
  tick <- b$data[[idx[which(n_rows == fx$n_sites)[1]]]]
  expect_equal(unique(tick$fill), "red")
  # the label is drawn in the ring's own colour
  txt <- Filter(function(l) inherits(l$geom, "GeomText") && is.null(l$mapping$colour),
                p$layers)
  expect_true(any(vapply(txt, function(l) identical(l$aes_params$colour, "red"),
                         logical(1))))
})

test_that("omitting bed_files leaves the ring stack unchanged (regression)", {
  fx <- gatc_fixtures()
  skip_if(is.null(fx), "chrM GATC test data not available")
  p <- plot_circos_bigwig(fx$bw, region = fx$region, gtf_file = fx$gtf)
  expect_s3_class(p, "ggplot")
  b <- ggplot2::ggplot_build(p)
  # the gene ring is the only rect ring, and it never dips below the innermost
  # signal ring's inner edge
  idx <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomRect"), logical(1)))
  ymin <- vapply(idx, function(i) min(b$data[[i]]$ymin, na.rm = TRUE), numeric(1))
  expect_true(all(ymin >= 2))
})

# ---- text never lands on a ring ----

# Radius units per mm for a plot built at `width` inches.
upm_of <- function(p, width = 8) 2 * ggplot2::ggplot_build(p)$layout$
  panel_params[[1]]$r.range[2] / (width * 25.4 - 12)

test_that("centre label stack spaces rows by font size", {
  fx <- chrm_fixtures()
  skip_if(is.null(fx), "chrM bigwig/GTF test data not available")
  # The rows used to be pitched by a fixed 0.6 cap, so a larger `base_size`
  # kept the same spacing and the names overlapped (gxh 26-9-14).
  centre <- function(base_size) {
    p <- plot_circos_bigwig(fx$files, region = fx$region, gtf_file = NULL,
      bw_labels = c("a", "b", "c", "d"), bw_label_pos = "center",
      show_ylim = FALSE, base_size = base_size)
    b <- ggplot2::ggplot_build(p)$data
    rows <- do.call(rbind, lapply(b, function(d) {
      if (!"label" %in% names(d)) return(NULL)
      hit <- as.character(d$label) %in% c("a", "b", "c", "d")
      if (!any(hit)) return(NULL)
      data.frame(y = d$y[hit], size = d$size[hit])
    }))
    rows <- rows[order(rows$y), ]
    list(pitch = unique(round(abs(diff(rows$y)), 6)), size = unique(rows$size),
         n = nrow(rows))
  }
  small <- centre(4)
  large <- centre(8)
  expect_equal(small$n, 4L)
  # four rows on one pitch each
  expect_length(small$pitch, 1L)
  expect_length(large$pitch, 1L)
  # the pitch must track the label size, not stay pinned at the old cap
  expect_equal(large$size / small$size, 2)
  expect_gt(large$pitch / small$pitch, 1.5)
})

# Text layers as (label, y, half height in radius units), plus the graph bands
# they must stay out of (ring backgrounds, gene ring, BED band).
text_rows <- function(p) {
  b <- ggplot2::ggplot_build(p)$data
  upm <- upm_of(p)
  rows <- do.call(rbind, lapply(b, function(d) {
    if (!"label" %in% names(d)) return(NULL)
    data.frame(label = as.character(d$label), y = d$y, size = d$size %||% 2.8)
  }))
  rows$half <- 0.5 * rows$size * 0.3528 * 1.6 * upm
  rows
}

graph_bands <- function(p) {
  b <- ggplot2::ggplot_build(p)$data
  do.call(rbind, lapply(b, function(d) {
    if (!all(c("ymin", "ymax", "xmin") %in% names(d))) return(NULL)
    data.frame(ymin = d$ymin, ymax = d$ymax)
  }))
}

test_that("radial labels and ylim text stay inside their free channel", {
  fx <- gatc_fixtures()
  skip_if(is.null(fx), "chrM GATC test data not available")
  p <- plot_circos_bigwig(fx$bw, region = fx$region, gtf_file = fx$gtf,
    bed_files = fx$bed, ylim = c(0, 1), back_color = TRUE,
    bw_label_pos = "radial")
  rows <- text_rows(p)
  bands <- graph_bands(p)
  hits <- vapply(seq_len(nrow(rows)), function(k) {
    any(bands$ymin < rows$y[k] + rows$half[k] &
          bands$ymax > rows$y[k] - rows$half[k])
  }, logical(1))
  expect_false(any(hits), info = paste(rows$label[hits], collapse = ", "))
  # the BED label sits in the channel between the BED ring and the signal stack
  bed_lab <- rows$y[rows$label == "mm10_chrM_GATC_locate"]
  expect_length(bed_lab, 1L)
  expect_gt(bed_lab, 1.65)
  expect_lt(bed_lab, 2.0)
})

test_that("no label lands on a ring across tight geometries", {
  fx <- gatc_fixtures()
  skip_if(is.null(fx), "chrM GATC test data not available")
  # ring_gap far below one text row, oversized text, and no ylim text: the
  # channels are widened, or the label is parked outside, but never on a ring
  grid <- list(
    list(ring_gap = 0.05),
    list(ring_gap = 0.05, ring_width = 0.4),
    list(ring_gap = 0.1, base_size = 16),
    list(ring_gap = 0.05, show_ylim = FALSE),
    # the ylim text is the only label in the other two modes
    list(bw_label_pos = "center"),
    list(bw_label_pos = "none", show_ylim = FALSE)
  )
  for (args in grid) {
    args$bw_label_pos <- args$bw_label_pos %||% "radial"
    p <- do.call(plot_circos_bigwig, c(list(bw_files = fx$bw,
      region = fx$region, gtf_file = fx$gtf, bed_files = fx$bed,
      ylim = c(0, 1), back_color = TRUE), args))
    rows <- text_rows(p)
    bands <- graph_bands(p)
    hits <- vapply(seq_len(nrow(rows)), function(k)
      any(bands$ymin < rows$y[k] + rows$half[k] &
            bands$ymax > rows$y[k] - rows$half[k]), logical(1))
    expect_false(any(hits),
      info = paste(args, collapse = ", "),
      label = paste0("labels on graphics: ", paste(rows$label[hits], collapse = ", ")))
  }
})

test_that("gene label leaders stop short of the gene name", {
  gm <- list(list(start = 100, end = 900, gene_name = "mt-Gene", id = "g",
                  exons = data.frame(start = 100, end = 900)))
  ring <- circos_gene_ring_layers(gm, 1, 1000, 5, 6)
  par <- function(l, nm) {
    v <- l$aes_params[[nm]]
    if (is.null(v)) v <- l$data[[nm]]
    as.numeric(v)
  }
  lab_y <- par(Filter(function(l) inherits(l$geom, "GeomText"), ring$layers)[[1]], "y")
  # half the glyph ink height at 2.8 pt (the line box is taller than the ink)
  half <- 0.5 * 2.8 * 0.3528 * (2 * 8 / (8 * 25.4 - 12))
  # leaders (as opposed to the intron connector at gy_mid = 5.5) end below the
  # lowest glyph, otherwise the tick strikes through the gene name
  for (l in Filter(function(l) inherits(l$geom, "GeomSegment"), ring$layers)) {
    if (par(l, "yend") > 5.5) expect_lt(par(l, "yend"), lab_y - half)
  }
})

# ---- show_ylim text and per-ring background shading ----

# Bracket labels (the ring y-range text) from the built plot.
range_labels <- function(p) {
  b <- ggplot2::ggplot_build(p)$data
  unlist(lapply(b, function(d) {
    if (!"label" %in% names(d)) return(NULL)
    lab <- as.character(d$label)
    lab[grepl("^\\[", lab)]
  }))
}

# Rect fills drawn at a given alpha (the background bands, not the bars).
band_fills <- function(p, alpha) {
  b <- ggplot2::ggplot_build(p)$data
  vapply(Filter(function(d)
    all(c("fill", "alpha", "ymin") %in% names(d)) &&
      isTRUE(all.equal(d$alpha[1], alpha)) && d$ymin[1] > 0, b),
    function(d) as.character(d$fill[1]), character(1))
}

test_that("show_ylim prints the ring's set window, not the data maximum", {
  fx <- chrm_fixtures()
  skip_if(is.null(fx), "chrM bigwig/GTF test data not available")
  mk <- function(...) plot_circos_bigwig(fx$files, region = fx$region,
                                        gtf_file = NULL, ...)
  # an authoritative window is printed as given, for every ring
  expect_equal(unique(range_labels(mk(ylim = c(0, 1)))), "[0-1]")
  # a length-1 cap is the window c(0, cap)
  expect_equal(unique(range_labels(mk(ylim = 0.5))), "[0-0.5]")
  # y_scale = "fixed" labels the shared global maximum
  fixed <- range_labels(mk(y_scale = "fixed"))
  expect_equal(length(unique(fixed)), 1L)
  # free rings keep [0-data max] with a lower bound of 0
  expect_true(all(grepl("^\\[0-", range_labels(mk()))))
})

test_that("a length-1 ylim caps the rings without lifting the data", {
  fx <- chrm_fixtures()
  skip_if(is.null(fx), "chrM bigwig/GTF test data not available")
  # regression: reading ylim's lower bound as a floor raised every bin to the
  # cap, flattening the ring into a solid band
  p <- plot_circos_bigwig(fx$files, region = fx$region, gtf_file = NULL,
                          ylim = 0.5, bw_colors = "grey30")
  bars <- Filter(function(l) inherits(l$geom, "GeomRect") && !is.null(l$data) &&
                   all(c("ymin", "ymax") %in% names(l$data)) && nrow(l$data) > 5,
                 p$layers)
  h <- bars[[1]]$data$ymax - bars[[1]]$data$ymin
  expect_gt(diff(range(h)), 0)
})

test_that("back_color shades one band per ring and follows the track colours", {
  fx <- chrm_fixtures()
  skip_if(is.null(fx), "chrM bigwig/GTF test data not available")
  cols <- c("#3B6FB6", "#D64550", "#3B6FB6", "#D64550")
  mk <- function(...) plot_circos_bigwig(fx$files, region = fx$region,
    gtf_file = NULL, bw_labels = c("a", "b", "c", "d"),
    bw_colors = cols, back_alpha = 0.2, ...)
  # TRUE = each ring in its own track colour (the plot_bigwig() per-track tint)
  expect_equal(band_fills(mk(back_color = TRUE), 0.2), cols)
  # a single colour still tints every ring
  expect_equal(unique(band_fills(mk(back_color = "pink"), 0.2)), "pink")
  # a vector is recycled across rings in display order ...
  expect_equal(band_fills(mk(back_color = c("red", "blue")), 0.2),
               c("red", "blue", "red", "blue"))
  # ... or matched by name, following bw_order
  p <- mk(back_color = c(a = "red", b = "blue", c = "green", d = "purple"),
          bw_order = c("c", "d", "a", "b"))
  expect_equal(band_fills(p, 0.2), c("green", "purple", "red", "blue"))
  # off by default, and FALSE stays off
  expect_length(band_fills(mk(), 0.2), 0L)
  expect_length(band_fills(mk(back_color = FALSE), 0.2), 0L)
})
