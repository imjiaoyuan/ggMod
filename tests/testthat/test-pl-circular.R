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
