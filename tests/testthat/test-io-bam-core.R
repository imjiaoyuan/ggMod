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

test_that("cigar_depth_at counts aligned blocks, not query spans", {
  # A read's depth must come from its CIGAR: POS + query length is not the
  # aligned span. N (intron) and I/S/H (query-only) paint nothing.
  cigars <- c("10M", "5M100N5M", "5S10M", "3M2D7M")
  starts <- c(100L, 200L, 300L, 400L)
  pos <- 100:410
  d <- cigar_depth_at(cigars, starts, pos, 100L, 410L)
  # plain block
  expect_equal(d[pos == 100], 1L)
  expect_equal(d[pos == 109], 1L)
  # spliced read: both exon blocks count, the intron does not
  expect_equal(d[pos == 200], 1L)
  expect_equal(d[pos == 204], 1L)
  expect_equal(d[pos == 250], 0L)   # intron interior
  expect_equal(d[pos == 304], 1L)   # soft-clipped read's block starts here
  expect_equal(d[pos == 305], 2L)   # + the spliced read's second exon
  expect_equal(d[pos == 309], 2L)
  expect_equal(d[pos == 310], 0L)
  # soft clip consumes query only: the aligned start is unchanged
  expect_equal(d[pos == 300], 1L)
  expect_equal(d[pos == 299], 0L)
  # deletion stays inside the covered span, like the drawn exon block
  expect_equal(d[pos == 403], 1L)
  expect_equal(d[pos == 410], 1L)
  # positions outside the window report 0 instead of indexing out of bounds
  expect_equal(cigar_depth_at(cigars, starts, c(99, 411), 100L, 410L),
               c(0L, 0L))
})

test_that("calculate_bam_coverage is CIGAR-aware for spliced RNA reads", {
  bam <- "../../test/human/rna_bam/HG002_barcode01_reads.bam"
  skip_if_not(file.exists(bam), "human RNA BAM fixture not available")
  win <- c(24791425L, 24795425L)
  sbp <- Rsamtools::ScanBamParam(
    what = c("pos", "cigar", "flag"),
    which = GenomicRanges::GRanges("chr2", IRanges::IRanges(win[1], win[2])))
  chunk <- Rsamtools::scanBam(bam, param = sbp)[[1]]
  keep <- !is.na(chunk$pos) & !is.na(chunk$cigar) & chunk$cigar != "*" &
    read_flag_keep("primary")[chunk$flag + 1L]
  starts <- chunk$pos[keep]
  cigars <- chunk$cigar[keep]
  skip_if(length(starts) == 0, "no reads in the fixture window")
  # Reference pileup: walk every CIGAR in R and count the aligned blocks (N and
  # I/S/H paint nothing - the same contract as the C helper).
  pos <- win[1]:win[2]
  d <- numeric(length(pos))
  for (i in seq_along(starts)) {
    ops <- parse_cigar(cigars[i])
    if (nrow(ops) == 0) next
    p <- starts[i]
    for (j in seq_len(nrow(ops))) {
      op <- ops$op[j]
      len <- ops$len[j]
      if (op %in% c("M", "=", "X", "D")) {
        lo <- max(p, win[1])
        hi <- min(p + len - 1L, win[2])
        if (hi >= lo) d[lo:hi - win[1] + 1L] <- d[lo:hi - win[1] + 1L] + 1
      }
      if (op %in% c("M", "=", "X", "D", "N")) p <- p + len
    }
  }
  got <- calculate_bam_coverage(bam, "chr2", win[1], win[2], positions = pos)
  expect_equal(got$pos, as.numeric(pos))
  expect_equal(got$count, d)
  expect_gt(sum(d), 0)
})
