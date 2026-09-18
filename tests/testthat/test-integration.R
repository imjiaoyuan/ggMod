# Integration tests using the test BAM files.
# These tests require the test BAM data to exist.

NC_BAM <- "../../test/mouse/dna_bam/Mouse_PTFE_NC_dorado_1.0.2_5mC_5hmC_6mA_model_align_mm10_sort_Agrp_gene.bam"
PTFE_BAM <- "../../test/mouse/dna_bam/Mouse_PTFE_400_merge_dorado_1.0.2_5mC_5hmC_6mA_model_align_mm10_sort_Agrp_gene.bam"

has_test_data <- file.exists(NC_BAM) && file.exists(PTFE_BAM)

test_that("read_mod_bam extracts modification data", {
  skip_if_not(has_test_data, "Test BAM files not available")
  md <- read_mod_bam(NC_BAM, max_reads = 100, verbose = FALSE)
  expect_s3_class(md, "data.frame")
  expect_true(nrow(md) > 0)
  expect_true(all(c("read_id", "chr", "pos", "strand", "mod_name",
                    "probability", "call") %in% names(md)))
  expect_true("5mC" %in% md$mod_name)
})

test_that("read_mod_bam respects mods filter", {
  skip_if_not(has_test_data, "Test BAM files not available")
  md_5mc <- read_mod_bam(NC_BAM, max_reads = 100, mods = "5mC", verbose = FALSE)
  expect_true(nrow(md_5mc) > 0)
  expect_true(all(md_5mc$mod_name == "5mC"))
})

test_that("read_mod_bam classifies calls correctly", {
  skip_if_not(has_test_data, "Test BAM files not available")
  md <- read_mod_bam(NC_BAM, max_reads = 200, verbose = FALSE)
  expect_true(all(md$call %in% c("modified", "canonical")))
})

test_that("summarize_mod_positions aggregates correctly", {
  skip_if_not(has_test_data, "Test BAM files not available")
  md <- read_mod_bam(NC_BAM, max_reads = 100, verbose = FALSE)
  summary <- summarize_mod_positions(md)
  expect_s3_class(summary, "data.frame")
  expect_true(all(c("chr", "pos", "mod_name", "n_calls", "n_reads",
                    "mean_prob", "mod_fraction") %in% names(summary)))
})

test_that("summarize_mod_positions with binning", {
  skip_if_not(has_test_data, "Test BAM files not available")
  md <- read_mod_bam(NC_BAM, max_reads = 100, verbose = FALSE)
  summary <- summarize_mod_positions(md, bin_width = 1000)
  expect_true(nrow(summary) > 0)
})

test_that("plot_locus produces a ggplot object", {
  skip_if_not(has_test_data, "Test BAM files not available")
  p <- plot_locus(NC_BAM, region = "chr8:105535000-105570000",
                   mods = "5mC")
  expect_s3_class(p, "ggplot")
  expect_true(!is.null(attr(p, "width")))
  expect_true(!is.null(attr(p, "height")))
})

test_that("show_ambiguous renders in both modes", {
  skip_if_not(has_test_data, "Test BAM files not available")
  for (sa in c(TRUE, FALSE)) {
    p <- plot_locus(NC_BAM, region = "chr8:105535000-105570000",
                    mods = "5mC", show_ambiguous = sa)
    expect_s3_class(p, "ggplot")
  }
})

test_that("show_ambiguous leaves smoothed statistics unchanged", {
  skip_if_not(has_test_data, "Test BAM files not available")
  tmp <- c(tempfile(fileext = ".csv"), tempfile(fileext = ".csv"))
  on.exit(unlink(tmp), add = TRUE)
  for (i in 1:2) {
    plot_locus(NC_BAM, region = "chr8:105535000-105570000", mods = "5mC",
               show_ambiguous = i == 1, meth_smooth_csv = tmp[i])
  }
  expect_true(file.exists(tmp[1]) && file.exists(tmp[2]))
  expect_equal(read.csv(tmp[1]), read.csv(tmp[2]))
})

test_that("plot_locus handles two samples", {
  skip_if_not(has_test_data, "Test BAM files not available")
  p <- plot_locus(c(NC_BAM, PTFE_BAM),
                   region = "chr8:105535000-105650000",
                   mods = "5mC", bam_labels = c("NC", "PTFE"),
                   bam_colors = c("#1F77B4", "#FF7F0E"))
  expect_s3_class(p, "ggplot")
})

test_that("plot_scoredist produces a ggplot object", {
  skip_if_not(has_test_data, "Test BAM files not available")
  p <- plot_scoredist(NC_BAM, mods = "5mC", n_sample = 1000,
                       meth_thresh = 0.8, can_thresh = 0.8)
  expect_s3_class(p, "ggplot")
})

test_that("write_wgmeth produces output", {
  skip_if_not(has_test_data, "Test BAM files not available")
  tmp <- tempfile(fileext = ".tsv")
  result <- write_wgmeth(NC_BAM, mods = "5mC", window = 1000,
                          min_coverage = 1, output_path = tmp)
  expect_true(file.exists(tmp))
  expect_gt(file.info(tmp)$size, 0)
  unlink(tmp)
})

test_that("run_segmeth produces expected output", {
  skip_if_not(has_test_data, "Test BAM files not available")
  # Create temporary BED
  tmp_bed <- tempfile(fileext = ".bed")
  writeLines("chr8\t105535000\t105545000\tinterval_1\t0\t+", tmp_bed)

  result <- run_segmeth(NC_BAM, tmp_bed, mods = "5mC", verbose = FALSE)
  expect_s3_class(result, "data.frame")
  expect_true(nrow(result) > 0)
  expect_true("seg_chrom" %in% names(result))
  unlink(tmp_bed)
})

test_that("run_segmeth with DMR prediction", {
  skip_if_not(has_test_data, "Test BAM files not available")
  tmp_bed <- tempfile(fileext = ".bed")
  writeLines("chr8\t105535000\t105545000\tinterval_1\t0\t+", tmp_bed)

  result <- run_segmeth(NC_BAM, tmp_bed, mods = "5mC",
                         predict_dmr = TRUE, verbose = FALSE)
  expect_true(any(grepl("_dmr$", names(result))))
  unlink(tmp_bed)
})
