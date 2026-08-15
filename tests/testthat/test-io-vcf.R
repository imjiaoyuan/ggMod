context("VCF I/O")

test_that("read_vcf_region throws error for non-existent file", {
  expect_error(
    read_vcf_region("/nonexistent/file.vcf.gz", "chr1", 1, 1000),
    "VCF file not found"
  )
})

test_that("read_vcf_region returns empty for region with no variants", {
  vcf <- system.file("extdata", "variants.vcf.gz", package = "ggMod")
  if (file.exists(vcf)) {
    result <- read_vcf_region(vcf, "chr1", 1, 1000)
    expect_s3_class(result, "data.frame")
  } else {
    skip("Test VCF not available")
  }
})

test_that("read_vcf_region returns correct columns", {
  vcf <- system.file("extdata", "variants.vcf.gz", package = "ggMod")
  if (file.exists(vcf)) {
    result <- read_vcf_region(vcf, "chr19", 56175000, 56176000)
    if (nrow(result) > 0) {
      expect_named(result, c("pos", "vid", "ref", "alt"))
      expect_type(result$pos, "integer")
      expect_type(result$vid, "character")
      expect_type(result$ref, "character")
      expect_type(result$alt, "character")
    }
  } else {
    skip("Test VCF not available")
  }
})

test_that("check_variant returns ref for match", {
  result <- check_variant(
    read_seq = "ACGTACGT",
    cigar = "8M",
    ref_start = 100,
    var_pos = 102,
    ref_base = "G",
    alt_base = "A"
  )
  expect_equal(result, "ref")
})

test_that("check_variant returns alt for alternate match", {
  result <- check_variant(
    read_seq = "ACGTACGT",
    cigar = "8M",
    ref_start = 100,
    var_pos = 102,
    ref_base = "A",
    alt_base = "G"
  )
  expect_equal(result, "alt")
})

test_that("check_variant returns NULL when read doesn't cover position", {
  result <- check_variant(
    read_seq = "ACGT",
    cigar = "4M",
    ref_start = 1,
    var_pos = 100,
    ref_base = "A",
    alt_base = "G"
  )
  expect_null(result)
})

test_that("check_variant handles indels in CIGAR", {
  result <- check_variant(
    read_seq = "ACGTACGT",
    cigar = "4M1I4M",
    ref_start = 100,
    var_pos = 102,
    ref_base = "G",
    alt_base = "A"
  )
  expect_equal(result, "ref")
})

test_that("get_variant_reads returns NULL for non-existent BAM", {
  expect_warning(
    result <- get_variant_reads(
      bam_path = "/nonexistent/file.bam",
      chrom = "chr1",
      start = 1000,
      end = 2000,
      variants = data.frame(pos = 1500, ref = "A", alt = "G")
    ),
    "Failed to scan BAM"
  )
  expect_null(result)
})

test_that("get_variant_reads returns named character vector", {
  bam <- system.file("extdata", "test.bam", package = "ggMod")
  if (file.exists(bam)) {
    variants <- data.frame(pos = 56175000, ref = "C", alt = "T")
    result <- get_variant_reads(bam, "chr19", 56174000, 56176000, variants)
    if (!is.null(result)) {
      expect_type(names(result), "character")
      expect_type(result, "character")
      expect_true(all(result %in% c("ref", "alt")))
    }
  } else {
    skip("Test BAM not available")
  }
})
