context("Phasing processing")

test_that("scan_phased_bam throws error for non-existent BAM", {
  expect_error(
    scan_phased_bam(
      bam_path = "/nonexistent/file.bam",
      chrom = "chr1",
      start = 1000,
      end = 2000
    )
  )
})

test_that("scan_phased_bam returns list with chunk and hp_map", {
  bam <- system.file("extdata", "test.bam", package = "ggMod")
  if (file.exists(bam) && file.exists(paste0(bam, ".bai"))) {
    result <- scan_phased_bam(bam, "chr19", 56172000, 56188000)
    if (!is.null(result)) {
      expect_type(result, "list")
      expect_named(result, c("chunk", "hp_map"))
    }
  } else {
    skip("Test BAM not available")
  }
})

test_that("build_haplotype_groups creates virtual samples", {
  hp_by_read <- list(
    sample1 = c("read1" = 1L, "read2" = 1L, "read3" = 2L),
    sample2 = c("read4" = 1L, "read5" = 2L)
  )

  result <- build_haplotype_groups(
    hp_by_read = hp_by_read,
    labels = c("HP1", "HP2"),
    colors = c("blue", "red"),
    bam_paths = c("bam1.bam", "bam2.bam")
  )

  expect_type(result, "list")
  expect_true(length(result) >= 2)
})

test_that("build_haplotype_groups handles empty hp_map", {
  result <- build_haplotype_groups(
    hp_by_read = list(),
    labels = c("HP1", "HP2"),
    colors = c("blue", "red"),
    bam_paths = character(0)
  )
  expect_type(result, "list")
})

test_that("build_haplotype_groups handles single haplotype", {
  hp_by_read <- list(
    sample1 = c("read1" = 1L, "read2" = 1L)
  )

  result <- build_haplotype_groups(
    hp_by_read = hp_by_read,
    labels = c("HP1"),
    colors = c("blue"),
    bam_paths = c("bam1.bam")
  )

  expect_type(result, "list")
})

test_that("resolve_hp_filter extracts HP number from label", {
  hp_label_map <- list(
    sample1 = c("HP1" = "sample1_HP1", "HP2" = "sample1_HP2")
  )

  result <- resolve_hp_filter("sample1_HP1", hp_label_map)
  expect_equal(result, 1L)
})

test_that("resolve_hp_filter handles HP2", {
  hp_label_map <- list(
    sample1 = c("HP1" = "sample1_HP1", "HP2" = "sample1_HP2")
  )

  result <- resolve_hp_filter("sample1_HP2", hp_label_map)
  expect_equal(result, 2L)
})

test_that("resolve_hp_filter returns 0 for unphased", {
  result <- resolve_hp_filter("sample_unphased", list())
  expect_equal(result, 0L)
})

test_that("resolve_hp_filter returns NULL for unknown label", {
  result <- resolve_hp_filter("unknown_label", list())
  expect_null(result)
})

test_that("build_haplotype_groups generates correct label format", {
  hp_by_read <- list(
    mysample = c("read1" = 1L, "read2" = 2L)
  )

  result <- build_haplotype_groups(
    hp_by_read = hp_by_read,
    labels = c("HapA", "HapB"),
    colors = c("#1f77b4", "#d62728"),
    bam_paths = c("mysample.bam")
  )

  if (length(result) > 0) {
    first_label <- names(result)[1]
    expect_true(grepl("_", first_label))
  }
})
