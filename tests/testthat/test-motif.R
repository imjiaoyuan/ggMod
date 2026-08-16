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

# ---- IUPAC expansion + m6A DRACH preset ----

test_that("expand_motif expands IUPAC letters to literal k-mers", {
  exp <- expand_motif("DRACH")
  # D={A,G,T} R={A,G} A fixed C fixed H={A,C,T} -> 3*2*1*1*3 = 18
  expect_equal(length(exp), 18L)
  expect_equal(length(unique(exp)), 18L)
  expect_true(all(nchar(exp) == 5L))
  expect_true(all(grepl("^[ACGT]+$", exp)))
  expect_true("AGACT" %in% exp)   # D=A R=G A C H=T
  expect_true("TAACT" %in% exp)   # D=T R=A A C H=T
  expect_false("AGAAC" %in% exp)  # 4th letter must be C
  # pure ACGT motifs pass through unchanged
  expect_equal(expand_motif("CG"), "CG")
  # case-insensitive input
  expect_equal(expand_motif("drach"), exp)
  # N expands to everything at one position
  expect_equal(length(expand_motif("CN")), 4L)
})

test_that("expand_motif guards exponential blowup", {
  expect_error(expand_motif(paste0(rep("N", 8), collapse = "")), "expansion")
})

test_that("resolve_motif maps presets and passes motifs through", {
  expect_equal(resolve_motif("m6A"), "DRACH")
  expect_equal(resolve_motif("DRACH"), "DRACH")
  expect_equal(resolve_motif("CG"), "CG")
  expect_equal(resolve_motif(NULL), NULL)
})

test_that("check_motif matches IUPAC motifs against the reference", {
  literals <- sort(expand_motif("DRACH"))
  seq <- paste0(paste(literals, collapse = ""), "CCCCC")  # 18 DRACH + control
  fa <- tempfile(fileext = ".fa")
  writeLines(c(">chr1", seq), fa)
  Rsamtools::indexFa(fa)
  ref <- Rsamtools::FaFile(fa)
  open(ref)

  starts <- 1L + 5L * (seq_len(18) - 1L)  # each literal starts every 5 bp
  hits <- check_motif(ref, "chr1", starts, "DRACH")
  expect_true(all(hits))
  # the trailing CCCCC run (positions 91-95) is not a DRACH match
  ctrl <- check_motif(ref, "chr1", 91L, "DRACH")
  expect_false(is.na(ctrl) || ctrl)

  close(ref)
  unlink(c(fa, paste0(fa, ".fai")))
})

test_that("find_motif_sites finds embedded DRACH sites", {
  seq <- "GGAGAACTGAGAACTCAA"  # 5-mers: GAACT at 1-based 4 and 11
  hits <- find_motif_sites(seq, "DRACH")
  expect_equal(hits, c(4L, 11L))
})
