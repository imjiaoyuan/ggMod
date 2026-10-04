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
      # 9 columns since the SV support: pos/vid/ref/alt plus
      # type/svlen/end/gt/ps (27-11 PDF)
      expect_named(result, c("pos", "vid", "ref", "alt", "type",
                             "svlen", "end", "gt", "ps"))
      expect_type(result$pos, "integer")
      expect_type(result$vid, "character")
      expect_type(result$ref, "character")
      expect_type(result$alt, "character")
      expect_type(result$type, "character")
    }
  } else {
    skip("Test VCF not available")
  }
})

test_that("read_vcf_region parses SV records and filters by type", {
  # Synthetic sawfish-style SV VCF: DEL spanning the window, INS outside,
  # phased DEL with PS. SVs must overlap by [POS, END], not POS alone.
  sv <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.4",
    "##contig=<ID=chr19>",
    "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">",
    "##INFO=<ID=END,Number=1,Type=Integer,Description=\"SV end\">",
    "##INFO=<ID=SVLEN,Number=.,Type=Integer,Description=\"SV length\">",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE",
    "chr19\t56100000\tsawfishDEL\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=56200000;SVLEN=-100000\tGT:PS\t1|0:100",
    "chr19\t56300000\tsawfishINS\tN\t<INS>\t.\tPASS\tSVTYPE=INS;END=56300000;SVLEN=500\tGT\t0/1",
    "chr19\t56500000\tsawfishDUP\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP;END=56502000;SVLEN=2000\tGT:PS\t0|1:200"
  ), sv)
  on.exit(unlink(sv), add = TRUE)

  # DEL starts before the window but overlaps by END — must be kept
  hit <- read_vcf_region(sv, "chr19", 56150000, 56160000)
  expect_equal(nrow(hit), 1)
  expect_equal(hit$type, "DEL")
  expect_equal(hit$end, 56200000L)
  expect_equal(hit$svlen, -100000L)
  expect_equal(hit$gt, "1|0")
  # ps is character ("." when absent) — same convention as vid/ref/alt
  expect_equal(hit$ps, "100")

  # Type filter (case-insensitive), unknown types warn and fall back
  dup <- read_vcf_region(sv, "chr19", 56100000, 56600000,
                         variant_type = "dup")
  expect_equal(nrow(dup), 1)
  expect_equal(dup$type, "DUP")
  expect_warning(read_vcf_region(sv, "chr19", 56100000, 56600000,
                                 variant_type = "TRA"),
                 "not found in VCF")

  # SNV point filter: POS-only record outside the window is dropped even
  # though nothing else would keep it
  snv <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##contig=<ID=chr19>",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "chr19\t56100000\trs1\tC\tT\t.\tPASS\t."
  ), snv)
  on.exit(unlink(snv), add = TRUE)
  # Outside window → NULL (empty-result convention of the reader)
  out <- read_vcf_region(snv, "chr19", 56150000, 56160000)
  expect_true(is.null(out) || nrow(out) == 0)
  expect_equal(nrow(read_vcf_region(snv, "chr19", 56099000, 56101000)), 1)
  expect_equal(read_vcf_region(snv, "chr19", 56099000, 56101000)$type, "SNV")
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
