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

test_that("layer_gene_model default is collapse", {
  gm <- synth_gene()
  ldefault <- layer_gene_model(gm, y_position = 0, gene_height = 2)
  lcollapse <- layer_gene_model(gm, y_position = 0, gene_height = 2,
                                transcript_style = "collapse")
  expect_equal(length(ldefault), length(lcollapse))
})

test_that("transcript_show keeps only requested isoforms", {
  gm <- synth_gene()
  lall <- layer_gene_model(gm, y_position = 0, gene_height = 2,
                           transcript_style = "expand", gene_label = "none",
                           view_start = 1000, view_end = 2000)
  lone <- layer_gene_model(gm, y_position = 0, gene_height = 2,
                           transcript_style = "expand",
                           transcript_show = "G1-001", gene_label = "none",
                           view_start = 1000, view_end = 2000)
  expect_lt(length(lone), length(lall))
})

test_that("closed chevrons render non-degenerate polygons", {
  gm <- synth_gene()
  ll <- layer_gene_model(gm, y_position = 0, gene_height = 2,
                         transcript_style = "collapse", arrow_type = "closed",
                         gene_label = "none",
                         view_start = 1000, view_end = 2000)
  pols <- Filter(function(ly) inherits(ly$geom, "GeomPolygon"), ll)
  expect_gt(length(pols), 0L)
  # Each chevron group must have two distinct x positions (apex + wing base),
  # i.e. a real triangle rather than a zero-width vertical line.
  for (ly in pols) {
    d <- ly$data
    n_x <- tapply(d$x, d$.g, function(x) length(unique(x)))
    expect_true(all(n_x == 2L))
  }
})

test_that("exon_color_by maps values to palette colours", {
  gm <- synth_gene()
  ll <- layer_gene_model(gm, y_position = 0, gene_height = 2,
                         transcript_style = "collapse",
                         exon_color_by = "gene_name", gene_label = "none",
                         view_start = 1000, view_end = 2000)
  p <- ggplot2::ggplot() + ll +
    ggplot2::coord_cartesian(xlim = c(1000, 2000), ylim = c(0, 2))
  pb <- ggplot2::ggplot_build(p)
  fills <- character(0)
  for (d in pb$data) {
    if (is.data.frame(d) && "fill" %in% names(d) && nrow(d) > 0) {
      fills <- c(fills, unique(as.character(d$fill)))
    }
  }
  hex <- fills[grepl("^#[0-9A-Fa-f]{6}$", fills)]
  expect_gt(length(hex), 0L)
  expect_false("G1" %in% fills)   # raw value must not be used as a colour
})

test_that("exon_height controls CDS rectangle height", {
  gm <- synth_gene()
  tallest_rect <- function(eh) {
    ll <- layer_gene_model(gm, y_position = 0, gene_height = 2,
                           transcript_style = "collapse", exon_height = eh,
                           gene_label = "none",
                           view_start = 1000, view_end = 2000)
    p <- ggplot2::ggplot() + ll +
      ggplot2::coord_cartesian(xlim = c(1000, 2000), ylim = c(0, 2))
    pb <- ggplot2::ggplot_build(p)
    h <- 0
    for (d in pb$data) {
      if (is.data.frame(d) && all(c("ymin", "ymax") %in% names(d)) && nrow(d) > 0) {
        h <- max(h, max(d$ymax - d$ymin, na.rm = TRUE))
      }
    }
    h
  }
  expect_lt(tallest_rect(0.2), tallest_rect(0.6))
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

test_that("arrow_size scales open chevrons overall (height, not just stroke)", {
  gm <- synth_gene()
  seg_extent <- function(arrow_size) {
    ll <- layer_gene_model(gm, y_position = 0, gene_height = 2,
                           transcript_style = "collapse", gene_label = "none",
                           arrow_size = arrow_size,
                           view_start = 1000, view_end = 2000)
    segs <- Filter(function(ly) inherits(ly$geom, "GeomSegment"), ll)
    ext <- 0
    for (ly in segs) {
      if (is.data.frame(ly$data) && nrow(ly$data) > 0 &&
          all(c("y", "yend") %in% names(ly$data))) {
        ext <- max(ext, max(abs(ly$data$y - ly$data$yend), na.rm = TRUE))
      }
    }
    ext
  }
  # The backbone segment has |y - yend| = 0, so the max extent is the chevron
  # half-height; scale is linear in arrow_size (0.3 = the original baseline).
  expect_equal(seg_extent(1.5), 5 * seg_extent(0.3))
})

test_that("gene_label = 'none' suppresses isoform labels in expand mode", {
  gm <- synth_gene()
  texts_of <- function(gene_label) {
    ll <- layer_gene_model(gm, y_position = 0, gene_height = 2,
                           transcript_style = "expand", gene_label = gene_label,
                           view_start = 1000, view_end = 2000)
    Filter(function(ly) inherits(ly$geom, "GeomText"), ll)
  }
  expect_gt(length(texts_of("gene_name")), 0L)
  expect_length(texts_of("none"), 0L)
})

test_that("hairline exons are widened to stay visible", {
  # 21 bp exon in a 100 kb view would collapse to <1 px; the layer must
  # enforce a minimum visible width (26-9-5 review: Dazl/Boll hairlines)
  gm <- list(
    id = "Tiny", gene_id = "ENSG1", gene_name = "Tiny",
    start = 1L, end = 100000L, strand = "+",
    exons = data.frame(start = c(1L, 50000L, 99000L),
                       end   = c(100L, 50021L, 100000L)),
    cds   = data.frame(start = c(1L, 50000L, 99000L),
                       end   = c(100L, 50021L, 100000L)))
  layers <- layer_gene_model(gm, y_position = 0, gene_height = 1,
                             view_start = 1L, view_end = 100000L)
  rect_layer <- Filter(function(l) inherits(l$geom, "GeomRect"), layers)[[1]]
  widths <- rect_layer$data$end - rect_layer$data$start
  # the 21 bp mid-gene exon is widened to 0.25% of the view (250 bp);
  # edge exons clamp at the view boundary
  expect_gte(widths[2], 249)  # 250 up to float dust
  expect_lt(widths[2], 1000)   # but not absurdly wide
})
