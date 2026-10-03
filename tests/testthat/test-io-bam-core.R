# Chunked-scan skeleton shared by the DNA/RNA/C-T BAM readers

DNA_BAM <- "../../test/human/dna_bam/MCF7_ATCC.modification_tags.caps_MM_ML.bam"
CT_BAM  <- "../../test/human/dna_bam/NA12878.EMSEQ.GAPDH.bam"

test_that("max_reads caps a region-restricted scan", {
  skip_if_not(file.exists(DNA_BAM), "human DNA BAM fixture not available")
  # A ScanBamParam carrying `which` makes Rsamtools ignore yieldSize and hand
  # back the whole range as one chunk, so the cap has to trim the chunk itself.
  # It used to be silently ignored: max_reads = 5 scanned all of chr19.
  res <- suppressMessages(
    read_mod_bam(DNA_BAM, chroms = "chr19", max_reads = 5, verbose = FALSE))
  expect_lte(length(unique(res$read_id)), 5L)
  expect_gt(nrow(res), 0)
})

test_that("max_reads caps an unrestricted whole-file scan", {
  skip_if_not(file.exists(DNA_BAM), "human DNA BAM fixture not available")
  res <- suppressMessages(read_mod_bam(DNA_BAM, max_reads = 5, verbose = FALSE))
  expect_lte(length(unique(res$read_id)), 5L)
})

test_that("max_reads caps the C/T and RNA readers too", {
  skip_if_not(file.exists(CT_BAM), "EM-seq BAM fixture not available")
  ct <- suppressMessages(
    read_ct_bam(CT_BAM, chroms = "chr12", max_reads = 10, verbose = FALSE))
  expect_lte(length(unique(ct$read_id)), 10L)

  rna_bam <- "../../test/human/rna_bam/HG002_barcode01_reads.bam"
  skip_if_not(file.exists(rna_bam), "RNA BAM fixture not available")
  rna <- suppressMessages(
    read_rna_bam(rna_bam, chroms = "chr19", max_reads = 5, verbose = FALSE))
  expect_lte(length(unique(rna$read_id)), 5L)
})

test_that("multi-BAM vectors stack with a sample column", {
  skip_if_not(file.exists(DNA_BAM), "human DNA BAM fixture not available")
  # the exact call pattern that used to die in if (!file.exists(bam_path))
  # with "the condition has length > 1"
  res <- suppressMessages(
    read_mod_bam(c(NC = DNA_BAM, Treat = DNA_BAM),
                 max_reads = 5, verbose = FALSE))
  expect_s3_class(res, "data.frame")
  expect_true("sample" %in% names(res))
  expect_setequal(levels(res$sample), c("NC", "Treat"))
  expect_equal(nrow(res[res$sample == "NC", ]), nrow(res[res$sample == "Treat", ]))
  # unnamed paths fall back to the basename sans extension
  res2 <- suppressMessages(
    read_mod_bam(rep(DNA_BAM, 2), max_reads = 5, verbose = FALSE))
  expect_setequal(levels(res2$sample),
                  c(tools::file_path_sans_ext(basename(DNA_BAM)),
                    paste0(tools::file_path_sans_ext(basename(DNA_BAM)), ".1")))
  # duplicated sample names error instead of silently merging
  expect_error(
    suppressMessages(read_mod_bam(c(A = DNA_BAM, A = DNA_BAM),
                                  verbose = FALSE)),
    "duplicate sample names")
})

test_that("sample_labels fills blank slots after explicit names", {
  skip_if_not(file.exists(DNA_BAM), "human DNA BAM fixture not available")
  # unnamed paths: labels become the sample names
  res <- suppressMessages(
    read_mod_bam(rep(DNA_BAM, 2), sample_labels = c("NC", "Treat"),
                 max_reads = 5, verbose = FALSE))
  expect_setequal(levels(res$sample), c("NC", "Treat"))
  # named paths win: labels only fill slots the named pass left blank
  res2 <- suppressMessages(
    read_mod_bam(c(NC = DNA_BAM, DNA_BAM), sample_labels = c("x", "Treat"),
                 max_reads = 5, verbose = FALSE))
  expect_setequal(levels(res2$sample), c("NC", "Treat"))
  # wrong length errors before any BAM is read
  expect_error(
    suppressMessages(read_mod_bam(rep(DNA_BAM, 2), sample_labels = "one",
                                  verbose = FALSE)),
    "sample_labels length")
})

test_that("missing file in a multi-BAM vector reports the path", {
  skip_if_not(file.exists(DNA_BAM), "human DNA BAM fixture not available")
  expect_error(
    suppressMessages(read_mod_bam(c(DNA_BAM, "/nope/missing.bam"),
                                  verbose = FALSE)),
    "missing.bam")
})
