# plot_locus parameter behavior: highlight deprecation + multi-region highlights

NC_BAM <- "../../test/mouse/dna_bam/Mouse_PTFE_NC_dorado_1.0.2_5mC_5hmC_6mA_model_align_mm10_sort_Agrp_gene.bam"

has_test_data <- file.exists(NC_BAM)

test_that("deprecated highlight alias warns and still highlights", {
  skip_if_not(has_test_data, "Test BAM files not available")
  expect_warning(
    p <- plot_locus(NC_BAM, region = "chr8:105535000-105570000", mods = "5mC",
      highlight = "105540000-105545000"),
    "deprecated.*highlight_regions"
  )
  expect_s3_class(p, "ggplot")
})

test_that("highlight_regions accepts multiple regions in one vector", {
  skip_if_not(has_test_data, "Test BAM files not available")
  p <- plot_locus(NC_BAM, region = "chr8:105535000-105570000", mods = "5mC",
    highlight_regions = c("105540000-105545000", "105550000-105552000"))
  expect_s3_class(p, "ggplot")
})

test_that("highlight_regions accepts comma-separated and chr-prefixed tokens", {
  skip_if_not(has_test_data, "Test BAM files not available")
  p <- plot_locus(NC_BAM, region = "chr8:105535000-105570000", mods = "5mC",
    highlight_regions = "chr8:105540000-105545000,105550000-105552000")
  expect_s3_class(p, "ggplot")
  expect_warning(
    plot_locus(NC_BAM, region = "chr8:105535000-105570000", mods = "5mC",
      highlight_regions = "chr1:105540000-105545000"),
    "chromosome"
  )
})
