context("Gene model track (layer_gene_model)")

# Synthetic 2-transcript gene for deterministic render checks.
synth_gene <- function() {
  list(
    id = "G1", gene_id = "ENSG1", gene_name = "G1",
    start = 1000L, end = 2000L, strand = "+",
    exons = data.frame(start = c(1000L, 1500L, 1900L),
                       end   = c(1100L, 1600L, 2000L)),
    cds   = data.frame(start = c(1050L, 1500L),
                       end   = c(1100L, 1600L)),
    transcript_name = "G1-001",
    transcripts = list(
      list(transcript_id = "t1", transcript_name = "G1-001", strand = "+",
           start = 1000L, end = 2000L,
           exons = data.frame(start = c(1000L, 1500L, 1900L),
                              end   = c(1100L, 1600L, 2000L)),
           cds   = data.frame(start = c(1050L, 1500L),
                              end   = c(1100L, 1600L))),
      list(transcript_id = "t2", transcript_name = "G1-002", strand = "+",
           start = 1200L, end = 2000L,
           exons = data.frame(start = c(1200L, 1900L),
                              end   = c(1300L, 2000L)),
           cds   = data.frame(start = 1900L, end = 2000L))
    )
  )
}

test_that("layer_gene_model returns NULL for NULL input", {
  expect_null(layer_gene_model(NULL))
})

test_that("layer_gene_model expand draws more rows than collapse", {
  gm <- synth_gene()
  lexpand <- layer_gene_model(gm, y_position = 0, gene_height = 2,
                              transcript_style = "expand")
  lcollapse <- layer_gene_model(gm, y_position = 0, gene_height = 2,
                                transcript_style = "collapse")
  expect_type(lexpand, "list")
  expect_type(lcollapse, "list")
  # 2 transcripts => more layers than the 1 collapsed row
  expect_gt(length(lexpand), length(lcollapse))
})

test_that("layer_gene_model max_transcripts reduces rows", {
  gm <- synth_gene()
  lfull <- layer_gene_model(gm, y_position = 0, gene_height = 2,
                            transcript_style = "expand", max_transcripts = Inf)
  lcap  <- layer_gene_model(gm, y_position = 0, gene_height = 2,
                            transcript_style = "expand", max_transcripts = 1)
  expect_lt(length(lcap), length(lfull))
})

test_that("layer_gene_model default is expand", {
  gm <- synth_gene()
  ldefault <- layer_gene_model(gm, y_position = 0, gene_height = 2)
  lexpand  <- layer_gene_model(gm, y_position = 0, gene_height = 2,
                               transcript_style = "expand")
  expect_equal(length(ldefault), length(lexpand))
})

test_that("layer_gene_model renders without error (expand + collapse)", {
  gm <- synth_gene()
  for (style in c("expand", "collapse")) {
    ll <- layer_gene_model(gm, y_position = 0, gene_height = 2,
                           transcript_style = style,
                           view_start = 1000, view_end = 2000)
    p <- ggplot2::ggplot() + ll +
      ggplot2::coord_cartesian(xlim = c(1000, 2000), ylim = c(0, 3))
    expect_silent(ggplot2::ggsave(tempfile(fileext = ".pdf"), p,
                                  width = 5, height = 3))
  }
})

test_that("layer_gene_model handles multi-gene list (expand)", {
  g1 <- synth_gene()
  g2 <- synth_gene()
  g2$id <- "G2"; g2$gene_name <- "G2"; g2$start <- 3000L; g2$end <- 4000L
  ll <- layer_gene_model(list(g1, g2), y_position = 0, gene_height = 4,
                         transcript_style = "expand")
  expect_type(ll, "list")
  expect_gt(length(ll), 0)
})

# ---- clip_genes_to_view clips per-transcript exons in expand mode ----
test_that("clip_genes_to_view clips per-transcript exons", {
  gm <- synth_gene()
  # view window cuts the second transcript's first exon in half
  clipped <- clip_genes_to_view(list(gm), view_start = 1250L, view_end = 3000L)
  expect_length(clipped, 1L)
  for (tx in clipped[[1]]$transcripts) {
    expect_true(all(tx$exons$start >= 1250L))
    expect_true(all(tx$exons$end <= 3000L))
  }
})

# ---- real GTF integration (skip if absent) ----
ma_human_gtf <- function() {
  root <- "."
  if (!file.exists(file.path(root, "test"))) root <- "../.."
  p <- file.path(root, "test/human/gtf/Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz")
  if (file.exists(p)) p else NULL
}

test_that("layer_gene_model expand renders a real multi-transcript gene", {
  gtf <- ma_human_gtf()
  skip_if(is.null(gtf), "multi-transcript GTF not available")
  gm <- load_gtf_genes(gtf, "chr12", 6534512L, 6538374L, "GAPDH",
                       transcript_style = "expand")
  ll <- layer_gene_model(gm, y_position = 0, gene_height = 5,
                         transcript_style = "expand",
                         view_start = 6534512L, view_end = 6538374L)
  expect_type(ll, "list")
  expect_gt(length(ll), 2L)  # vectorised chevrons collapse ~800 annotate layers to a few geoms; visual output unchanged
  p <- ggplot2::ggplot() + ll +
    ggplot2::coord_cartesian(xlim = c(6534512, 6538374), ylim = c(0, 6))
  expect_silent(ggplot2::ggsave(tempfile(fileext = ".pdf"), p,
                                width = 8, height = 4))
})
