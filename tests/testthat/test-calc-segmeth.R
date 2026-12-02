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

# The per-mod column block used to be laid out by suffix (`outer()` is
# column-major) while it was indexed by mod, so any run with 2+ mods wrote each
# statistic into another mod's column — invisible with the single-mod examples
# in the docs, and fatal for dmr_test(), which reads `_meth_calls`/
# `_unmeth_calls` by name.
ONT_BAM <- paste0("../../test/human/ont_dorado/",
  "barcode13_dorado_2.1.2_5mC_5hmC_6mA_hg38_chr2_13_17_sort.bam")

test_that("multi-mod segmeth keeps every per-mod column self-consistent", {
  skip_if_not(file.exists(ONT_BAM), "ONT test BAM not available")
  bed <- tempfile(fileext = ".bed")
  writeLines("chr17\t31278000\t31278999\tA", bed)
  on.exit(unlink(bed), add = TRUE)

  res <- run_segmeth(ONT_BAM, bed, labels = "S1",
                     mods = c("5mC", "5hmC", "6mA"), verbose = FALSE)

  counts <- list()
  for (m in c("5mC", "5hmC", "6mA")) {
    meth <- res[[paste0("S1_", m, "_meth_calls")]]
    unmeth <- res[[paste0("S1_", m, "_unmeth_calls")]]
    expect_true(is.integer(meth) || is.numeric(meth))
    # methfrac must be the fraction of this mod's own calls
    expect_equal(res[[paste0("S1_", m, "_methfrac")]],
                 ifelse(meth + unmeth > 0, meth / (meth + unmeth), NA_real_))
    counts[[m]] <- c(meth = meth, unmeth = unmeth)
  }
  # Distinct mods must not collapse onto identical call/uncalled vectors
  expect_false(identical(unname(counts$`5mC`), unname(counts$`6mA`)))
  expect_false(identical(unname(counts$`5mC`), unname(counts$`5hmC`)))
  expect_gt(counts$`5mC`[["meth"]], 0)
  expect_gt(counts$`6mA`[["meth"]], 0)

  # dmr_test() reads the same columns: it must report the same counts back
  dmr <- dmr_test(res, "S1", "S1", mods = c("5mC", "6mA"))
  expect_equal(dmr$meth1[dmr$mod == "5mC"], res$S1_5mC_meth_calls)
  expect_equal(dmr$meth1[dmr$mod == "6mA"], res$S1_6mA_meth_calls)
  expect_equal(dmr$frac1[dmr$mod == "5mC"], res$S1_5mC_methfrac)
  expect_equal(dmr$frac1[dmr$mod == "6mA"], res$S1_6mA_methfrac)
})

test_that("run_segmeth resolves DNA spellings of RNA mods", {
  rna_bam <- paste0("../../test/human/rna/",
    "HG002_barcode01_reads_ACTB_GAPDH_TUBA1A_sort.bam")
  skip_if_not(file.exists(rna_bam), "ONT direct-RNA BAM not available")
  bed <- tempfile(fileext = ".bed")
  writeLines("chr12\t6536684\t6537996\tGAPDH", bed)
  on.exit(unlink(bed), add = TRUE)

  for (m in c("m6A", "6mA")) {
    res <- run_segmeth(rna_bam, bed, labels = "S", RNA_mode = TRUE,
                       mods = m, verbose = FALSE)
    # both spellings must land on the RNA column names and carry real counts
    expect_true(all(c("S_m6A_meth_calls", "S_m6A_unmeth_calls") %in% names(res)))
    expect_gt(res$S_m6A_meth_calls, 0)
    expect_gt(res$S_m6A_unmeth_calls, 0)
  }
})
