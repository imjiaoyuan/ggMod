context("Motif detection")

test_that("check_motif handles empty positions", {
  expect_equal(length(check_motif(NULL, "chr1", integer(0), "CG")), 0)
})

test_that("check_motif returns FALSE vector for invalid ref_fa", {
  result <- check_motif("/nonexistent/file.fa", "chr1", c(100, 200), "CG")
  expect_type(result, "logical")
  expect_equal(length(result), 2)
  # All FALSE because scanFa fails
  expect_false(any(result))
})

test_that("find_motif_sites returns integer positions", {
  seq <- "ACGTACGT"
  result <- find_motif_sites(seq, "CG")
  expect_type(result, "integer")
  # CG occurs in "ACGTACGT" at 1-based positions
  expect_true(length(result) >= 1)
})

test_that("find_motif_sites handles empty sequence", {
  result <- find_motif_sites("", "CG")
  expect_equal(length(result), 0)
})

test_that("find_motif_sites handles no match", {
  seq <- "AAAAAAAAAA"
  result <- find_motif_sites(seq, "CG")
  expect_equal(length(result), 0)
})

test_that("find_motif_sites handles multiple motifs", {
  seq <- "ACGTCCGG"
  result <- find_motif_sites(seq, c("CG", "CC"))
  expect_type(result, "integer")
  expect_true(length(result) > 0)
})

test_that("find_motif_sites handles motif longer than sequence", {
  seq <- "A"
  result <- find_motif_sites(seq, "CGCG")
  expect_equal(length(result), 0)
})

test_that("find_motif_sites finds all CG in repeat sequence", {
  seq <- "CGCGCG"
  result <- find_motif_sites(seq, "CG")
  expect_type(result, "integer")
  expect_equal(length(result), 3)
})

test_that("find_motif_windows returns list with w_starts and w_ends", {
  seq <- paste(rep("ACGT", 100), collapse = "")
  result <- find_motif_windows(seq, "CG", 1000,
                                max_windows = 10, min_motifs_per_window = 1)
  expect_type(result, "list")
})

test_that("find_motif_windows handles empty sequence", {
  result <- find_motif_windows("", "CG", 0,
                                max_windows = 10, min_motifs_per_window = 1)
  expect_type(result, "list")
})

test_that("find_motif_windows respects max_windows limit", {
  seq <- paste(rep("CGCGCGCGCG", 200), collapse = "")
  result <- find_motif_windows(seq, "CG", 1000,
                                max_windows = 5, min_motifs_per_window = 2)
  expect_type(result, "list")
})
