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
  p <- plot_circos_bigwig(fx$files, fx$region,
    bw_labels = c("NC fwd", "NC rev", "Treat1 fwd", "Treat1 rev"),
    bw_colors = c("#3B6FB6", "#D64550", "#3B6FB6", "#D64550"),
    gtf_file = fx$gtf)
  expect_s3_class(p, "ggplot")
  expect_equal(attr(p, "width"), 8)
  expect_equal(attr(p, "height"), 8)
  # 4 signal layers + 4 baselines + gene ring layers + 4 radial labels
  n_with <- length(p$layers)
  p_nogene <- plot_circos_bigwig(fx$files, fx$region, gtf_file = NULL,
                                 show_genes = FALSE)
  expect_gt(n_with, length(p_nogene$layers))
})

test_that("plot_circos_bigwig supports variants without error", {
  fx <- chrm_fixtures()
  skip_if(is.null(fx), "chrM bigwig/GTF test data not available")
  for (args in list(
    list(label_position = "center"),
    list(label_position = "none"),
    list(circos_type = "line", y_scale = "fixed"),
    list(ring_gap = 0.9, ring_width = 2, inner_radius = 3),
    list(bw_colors = c("#3B6FB6", "#D64550")),   # recycled to 4 tracks
    list(gene_color = "#443983"),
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
  p1 <- plot_circos_bigwig(fx$files[1], fx$region)
  p2 <- plot_circos_bigwig(fx$files[1], fx$region,
                           inner_radius = 4, ring_width = 2)
  expect_gt(rl(p2)[2], rl(p1)[2])
})
