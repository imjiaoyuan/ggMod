context("CT substitution BAM I/O")

test_that("read_ct_bam errors on non-existent file", {
  expect_error(
    read_ct_bam("/nonexistent/file.bam"),
    "BAM file not found"
  )
})

test_that("read_ct_bam accepts optional parameters", {
  expect_error(
    read_ct_bam("/nonexistent/file.bam", chroms = "chr1",
                max_reads = 100, meth_thresh = 0.7, can_thresh = 0.9,
                min_qual = 20, keep_ambiguous = TRUE, verbose = FALSE),
    "BAM file not found"
  )
})

test_that("parse_ct_bam_chunk handles empty chunk", {
  chunk <- list(
    qname = character(0), seq = character(0), qual = list(),
    cigar = character(0), pos = integer(0), flag = integer(0)
  )
  result <- parse_ct_bam_chunk(chunk, meth_thresh = 0.8,
                                can_thresh = 0.8, min_qual = 0)
  expect_s3_class(result, "data.frame")
  expect_equal(nrow(result), 0)
})
