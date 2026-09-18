# Tests for dorado duplex dx-tag filtering (duplex_keep + reader/plot params).

NC_BAM <- "../../test/mouse/dna_bam/Mouse_PTFE_NC_dorado_1.0.2_5mC_5hmC_6mA_model_align_mm10_sort_Agrp_gene.bam"
has_test_data <- file.exists(NC_BAM)

.mk_dx_chunk <- function(dx) {
  n <- length(dx)
  chunk <- list(
    qname = paste0("r", seq_len(n)),
    flag  = rep(0L, n),
    rname = rep("chr1", n),
    pos   = as.integer(1000L + seq_len(n) * 10L),
    cigar = rep("10M", n),
    seq   = rep("AAAAAAAAAA", n)
  )
  chunk$tag <- list(MM = rep("C+m?", n), ML = as.list(rep(200L, n)))
  if (!is.null(dx)) chunk$tag$dx <- dx
  chunk
}

test_that("duplex_keep selects dx == 1 reads for duplex mode", {
  chunk <- .mk_dx_chunk(c(1L, NA_integer_, -1L, 1L))
  expect_equal(duplex_keep(chunk, "duplex"), c(TRUE, FALSE, FALSE, TRUE))
})

test_that("duplex_keep keeps everything but dx == 1 for simplex mode", {
  chunk <- .mk_dx_chunk(c(1L, NA_integer_, -1L, 0L))
  expect_equal(duplex_keep(chunk, "simplex"), c(FALSE, TRUE, TRUE, TRUE))
})

test_that("duplex_keep keeps all reads when the tag is absent", {
  chunk <- .mk_dx_chunk(NULL)
  expect_true(all(duplex_keep(chunk, "duplex")))
  expect_true(all(duplex_keep(chunk, "simplex")))
})

test_that("duplex_keep validates mode", {
  chunk <- .mk_dx_chunk(c(1L, 0L))
  expect_error(duplex_keep(chunk, "both"), "duplex")
})

test_that("read_mod_bam duplex filtering follows the dx tag", {
  skip_if_not(has_test_data, "Test BAM files not available")
  # All 838 reads in this BAM carry dx:i:0 (dorado simplex)
  all_md <- read_mod_bam(NC_BAM, chroms = "chr8", max_reads = 500L,
                         mods = "5mC", verbose = FALSE)
  simp_md <- read_mod_bam(NC_BAM, chroms = "chr8", max_reads = 500L,
                          mods = "5mC", duplex = "simplex", verbose = FALSE)
  expect_equal(nrow(all_md), nrow(simp_md))  # dx == 0 stays in simplex mode
  dup_md <- read_mod_bam(NC_BAM, chroms = "chr8", max_reads = 500L,
                         mods = "5mC", duplex = "duplex", verbose = FALSE)
  expect_equal(nrow(dup_md), 0L)  # no dx == 1 reads exist
})

test_that("plot_locus accepts duplex parameter", {
  skip_if_not(has_test_data, "Test BAM files not available")
  p <- plot_locus(NC_BAM, region = "chr8:105535000-105650000", mods = "5mC",
                  show_gene_panel = FALSE, duplex = "simplex")
  expect_s3_class(p, "ggplot")
})

test_that("read_mod_bam rejects invalid duplex mode", {
  skip_if_not(has_test_data, "Test BAM files not available")
  expect_error(read_mod_bam(NC_BAM, chroms = "chr8", duplex = "both"),
               "duplex")
})
