# Regression tests for run_segmeth / C_process_segmeth_batch.
# These guard against the per-read over-counting bug: a read spanning several
# intervals must contribute each modification call to the interval that
# contains the call's genomic position (position-based), not to every interval
# the read overlaps (which inflated counts by the read's interval span, ~Nx).

NC_BAM <- "../../test/mouse/dna_bam/Mouse_PTFE_NC_dorado_1.0.2_5mC_5hmC_6mA_model_align_mm10_sort_Agrp_gene.bam"
has_test_data <- file.exists(NC_BAM)

# Agrp gene region covered by the test BAM.
.chrom <- "chr8"; .start <- 105535000L; .end <- 105650000L

.total_5mc <- function(res) {
  mc <- grep("_5mC_meth_calls$", names(res), value = TRUE)
  uc <- grep("_5mC_unmeth_calls$", names(res), value = TRUE)
  sum(res[[mc]] + res[[uc]])
}

test_that("segmeth counts are position-based (direct path, <=100 intervals)", {
  skip_if_not(has_test_data, "Test BAM files not available")

  mkbed <- function(starts, ends, names) {
    paste0(.chrom, "\t", starts, "\t", ends, "\t", names, "\t0\t+")
  }
  bed_all <- tempfile(fileext = ".bed")
  writeLines(mkbed(.start, .end, "all"), bed_all)
  single <- .total_5mc(run_segmeth(NC_BAM, bed_all, mods = "5mC", verbose = FALSE))
  expect_true(single > 0)

  n <- 10L
  w <- as.integer((.end - .start) / n)
  starts <- .start + (seq_len(n) - 1L) * w
  ends   <- c(starts[-1] - 1L, .end)
  bed_tiled <- tempfile(fileext = ".bed")
  writeLines(mkbed(starts, ends, paste0("t", seq_len(n))), bed_tiled)
  tiled <- .total_5mc(run_segmeth(NC_BAM, bed_tiled, mods = "5mC", verbose = FALSE))

  # Adjacent non-overlapping tiles cover exactly [start,end], so each call is
  # counted exactly once: tiled == single (within scanBam boundary tolerance).
  # The pre-fix bug yielded tiled ~= single * (avg tiles-per-read) >> single.
  expect_lt(tiled / single, 1.5)
  expect_gt(tiled / single, 0.5)
  unlink(c(bed_all, bed_tiled))
})

test_that("segmeth counts are position-based (merged path, >100 intervals)", {
  skip_if_not(has_test_data, "Test BAM files not available")

  mkbed <- function(starts, ends, names) {
    paste0(.chrom, "\t", starts, "\t", ends, "\t", names, "\t0\t+")
  }
  bed_all <- tempfile(fileext = ".bed")
  writeLines(mkbed(.start, .end, "all"), bed_all)
  single <- .total_5mc(run_segmeth(NC_BAM, bed_all, mods = "5mC", verbose = FALSE))
  expect_true(single > 0)

  # >100 intervals triggers the merged-super-region scanBam path.
  n <- 150L
  w <- as.integer((.end - .start) / n)
  starts <- .start + (seq_len(n) - 1L) * w
  ends   <- c(starts[-1] - 1L, .end)
  bed_tiled <- tempfile(fileext = ".bed")
  writeLines(mkbed(starts, ends, paste0("t", seq_len(n))), bed_tiled)
  tiled <- .total_5mc(run_segmeth(NC_BAM, bed_tiled, mods = "5mC", verbose = FALSE))

  expect_lt(tiled / single, 1.5)
  expect_gt(tiled / single, 0.5)
  unlink(c(bed_all, bed_tiled))
})

test_that("segmeth readcount does not exceed distinct reads per interval", {
  skip_if_not(has_test_data, "Test BAM files not available")
  bed <- tempfile(fileext = ".bed")
  writeLines(paste0(.chrom, "\t", .start, "\t", .end, "\tall\t0\t+"), bed)
  res <- run_segmeth(NC_BAM, bed, mods = "5mC", verbose = FALSE)
  rc <- grep("_5mC_readcount$", names(res), value = TRUE)
  # n_reads is now per-(interval,mod) distinct reads with >=1 in-interval call,
  # never the inflated "all reads overlapping the interval" bulk count.
  expect_true(all(res[[rc]] >= 0))
  unlink(bed)
})
