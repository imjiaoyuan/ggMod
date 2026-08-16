# Tests for CSI index support (assert_bam_index + end-to-end read).

NC_BAM <- "../../test/mouse/dna_bam/Mouse_PTFE_NC_dorado_1.0.2_5mC_5hmC_6mA_model_align_mm10_sort_Agrp_gene.bam"
has_test_data <- file.exists(NC_BAM) && nzchar(Sys.which("samtools"))

test_that("assert_bam_index accepts bai and csi indexes", {
  dir <- tempfile()
  dir.create(dir)
  bam <- file.path(dir, "x.bam")
  file.create(bam)

  # no index -> error
  expect_error(assert_bam_index(bam), "index")

  # .bam.csi only -> ok
  file.create(paste0(bam, ".csi"))
  expect_no_error(assert_bam_index(bam))

  # .bai takes precedence when both exist
  file.create(paste0(bam, ".bai"))
  expect_no_error(assert_bam_index(bam))

  unlink(dir, recursive = TRUE)
})

test_that("read_mod_bam works on a csi-indexed BAM", {
  skip_if_not(has_test_data, "Test BAM or samtools not available")
  dir <- tempfile()
  dir.create(dir)
  bam <- file.path(dir, "test.bam")
  file.copy(NC_BAM, bam)
  system2("samtools", c("index", "--csi", shQuote(bam)))

  via_csi <- read_mod_bam(bam, chroms = "chr8", max_reads = 500L,
                          mods = "5mC", verbose = FALSE)
  via_bai <- read_mod_bam(NC_BAM, chroms = "chr8", max_reads = 500L,
                          mods = "5mC", verbose = FALSE)
  expect_equal(nrow(via_csi), nrow(via_bai))
  expect_equal(via_csi, via_bai)

  unlink(dir, recursive = TRUE)
})
