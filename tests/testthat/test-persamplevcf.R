# Tests for per-sample VCF support (recycle_vcf_paths + plot_locus vcf_file
# vectorization).

NC_BAM <- "../../test/mouse/dna_bam/Mouse_PTFE_NC_dorado_1.0.2_5mC_5hmC_6mA_model_align_mm10_sort_Agrp_gene.bam"
has_test_data <- file.exists(NC_BAM)

test_that("recycle_vcf_paths recycles length-1 and validates length", {
  expect_equal(recycle_vcf_paths(c("a.vcf"), 3L), rep("a.vcf", 3L))
  expect_equal(recycle_vcf_paths(c("a.vcf", "b.vcf"), 2L), c("a.vcf", "b.vcf"))
  expect_error(recycle_vcf_paths(c("a.vcf", "b.vcf"), 3L), "n_samples")
  expect_error(recycle_vcf_paths(character(0), 2L), "vcf")
})

.mk_vcf <- function(pos) {
  f <- tempfile(fileext = ".vcf")
  lines <- c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    sprintf("chr8\t%d\tv%d\tA\tG\t100\tPASS\t.", pos, seq_along(pos))
  )
  writeLines(lines, f)
  f
}

test_that("plot_locus accepts one VCF per bam sample", {
  skip_if_not(has_test_data, "Test BAM files not available")
  v1 <- .mk_vcf(c(105540000L, 105545000L))
  v2 <- .mk_vcf(c(105550000L))
  expect_message(
    p <- plot_locus(c(NC_BAM, NC_BAM), region = "chr8:105535000-105650000",
      mods = "5mC", bam_labels = c("S1", "S2"), show_gene_panel = FALSE,
      vcf_file = c(v1, v2)),
    "VCF")
  expect_s3_class(p, "ggplot")
  unlink(c(v1, v2))
})

test_that("plot_locus rejects mismatched vcf_file length", {
  skip_if_not(has_test_data, "Test BAM files not available")
  v1 <- .mk_vcf(c(105540000L))
  expect_error(
    plot_locus(c(NC_BAM, NC_BAM), region = "chr8:105535000-105650000",
      mods = "5mC", bam_labels = c("S1", "S2"), show_gene_panel = FALSE,
      vcf_file = c(v1, v1, v1)),
    "n_samples")
  unlink(v1)
})

test_that("plot_locus single VCF still applies to all samples", {
  skip_if_not(has_test_data, "Test BAM files not available")
  v1 <- .mk_vcf(c(105540000L))
  expect_message(
    p <- plot_locus(c(NC_BAM, NC_BAM), region = "chr8:105535000-105650000",
      mods = "5mC", bam_labels = c("S1", "S2"), show_gene_panel = FALSE,
      vcf_file = v1),
    "VCF")
  expect_s3_class(p, "ggplot")
  unlink(v1)
})

test_that("splitvar with multiple VCFs errors clearly", {
  skip_if_not(has_test_data, "Test BAM files not available")
  v1 <- .mk_vcf(c(105540000L))
  v2 <- .mk_vcf(c(105540000L))
  expect_error(
    plot_locus(c(NC_BAM, NC_BAM), region = "chr8:105535000-105650000",
      mods = "5mC", bam_labels = c("S1", "S2"), show_gene_panel = FALSE,
      vcf_file = c(v1, v2), splitvar = "v1"),
    "single")
  unlink(c(v1, v2))
})
