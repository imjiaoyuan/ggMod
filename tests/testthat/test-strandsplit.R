# Tests for strand-split locus tracks (subset_scanbam_chunk +
# plot_locus(split_strand = TRUE)).

ATCC_BAM <- "../../test/human/dna_bam/MCF7_ATCC.modification_tags.caps_MM_ML.bam"
has_test_data <- file.exists(ATCC_BAM)

.mk_chunk <- function() {
  list(
    qname = c("r1", "r2", "r3"),
    flag  = c(0L, 16L, 4L),
    rname = rep("chr1", 3),
    pos   = c(100L, 200L, 300L),
    cigar = c("10M", "10M", "10M"),
    seq   = c("AAAAAAAAAA", "CCCCCCCCCC", "GGGGGGGGGG"),
    qual  = c("IIIIIIIIII", "IIIIIIIIII", "IIIIIIIIII"),
    mapq  = c(60L, 60L, 30L),
    tag = list(
      MM = c("C+m?", "C+m?", NA_character_),
      ML = list(200L, 200L, 200L),
      HP = c(1L, NA_integer_, 2L)
    )
  )
}

test_that("subset_scanbam_chunk subsets all fields including list tags", {
  chunk <- .mk_chunk()
  keep <- c(TRUE, FALSE, TRUE)
  sub <- subset_scanbam_chunk(chunk, keep)
  expect_equal(sub$qname, c("r1", "r3"))
  expect_equal(sub$flag, c(0L, 4L))
  expect_equal(sub$seq, c("AAAAAAAAAA", "GGGGGGGGGG"))
  expect_equal(sub$mapq, c(60L, 30L))
  expect_equal(sub$tag$MM, c("C+m?", NA_character_))
  expect_equal(sub$tag$ML, list(200L, 200L))
  expect_equal(sub$tag$HP, c(1L, 2L))
})

test_that("subset_scanbam_chunk returns the chunk unchanged on all-keep", {
  chunk <- .mk_chunk()
  sub <- subset_scanbam_chunk(chunk, rep(TRUE, 3))
  expect_identical(sub$qname, chunk$qname)
  expect_identical(sub$tag$ML, chunk$tag$ML)
})

test_that("subset_scanbam_chunk drops missing optional fields safely", {
  chunk <- list(qname = c("r1", "r2"), flag = c(0L, 16L), pos = c(1L, 2L),
                cigar = c("5M", "5M"), seq = c("AAAAA", "CCCCC"))
  sub <- subset_scanbam_chunk(chunk, c(FALSE, TRUE))
  expect_equal(sub$qname, "r2")
  expect_null(sub$tag)
  expect_null(sub$mapq)
})

test_that("plot_locus split_strand doubles samples and separates strands", {
  skip_if_not(has_test_data, "Test BAM files not available")

  csv_norm <- tempfile(fileext = ".csv")
  csv_split <- tempfile(fileext = ".csv")
  p_norm <- plot_locus(ATCC_BAM, region = "chr19:56172382-56187168",
    mods = "5mC", show_gene_panel = FALSE, meth_smooth_csv = csv_norm)
  p_split <- plot_locus(ATCC_BAM, region = "chr19:56172382-56187168",
    mods = "5mC", show_gene_panel = FALSE, split_strand = TRUE,
    meth_smooth_csv = csv_split)

  expect_s3_class(p_split, "ggplot")

  sm_norm <- read.csv(csv_norm)
  sm_split <- read.csv(csv_split)
  # one virtual sample per (sample, strand)
  expect_equal(length(unique(sm_split$sample)), 2L * length(unique(sm_norm$sample)))
  suffixes <- unique(gsub("^.*_", "", sm_split$sample))
  expect_setequal(suffixes, c("+", "-"))
  # both strands carry signal
  expect_gt(sum(!is.na(sm_split$meth_frac[grepl("_\\+$", sm_split$sample)])), 0)
  expect_gt(sum(!is.na(sm_split$meth_frac[grepl("_-$", sm_split$sample)])), 0)
  unlink(c(csv_norm, csv_split))
})

test_that("plot_locus without split_strand keeps single-strand samples", {
  skip_if_not(has_test_data, "Test BAM files not available")
  csv <- tempfile(fileext = ".csv")
  p <- plot_locus(ATCC_BAM, region = "chr19:56172382-56187168",
    mods = "5mC", show_gene_panel = FALSE, meth_smooth_csv = csv)
  expect_s3_class(p, "ggplot")
  sm <- read.csv(csv)
  expect_false(any(grepl("_[+-]$", sm$sample)))
  unlink(csv)
})
