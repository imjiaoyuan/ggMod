# region/chroms restriction for the BAM readers (indexed scans)

DNA_BAM <- "../../test/human/dna_bam/MCF7_ATCC.modification_tags.caps_MM_ML.bam"

test_that("parse_region_bounds parses region strings", {
  skip_if_not_installed("Rsamtools")
  expect_null(parse_region_bounds(NULL))
  expect_null(parse_region_bounds(""))
  expect_identical(
    parse_region_bounds("chr17:43042295-43127364"),
    list(chr17 = c(43042295L, 43127364L)))
  # comma-separated in one string and vector input are equivalent
  expect_identical(
    parse_region_bounds("chr1:100-200,chr2:300-400"),
    parse_region_bounds(c("chr1:100-200", "chr2:300-400")))
  # thousands separators are stripped
  expect_identical(
    parse_region_bounds("chr17:43,042,295-43,127,364"),
    list(chr17 = c(43042295L, 43127364L)))
  # overlapping regions on one chromosome merge to bounding interval
  expect_identical(
    parse_region_bounds("chr1:100-200,chr1:150-300"),
    list(chr1 = c(100L, 300L)))
  expect_error(parse_region_bounds("chr19:x-y"), "Invalid region")
  expect_error(parse_region_bounds("chr19:55800000-55750000"), "start > end")
})

test_that("build_which_granges composes chroms with regions", {
  gr <- build_which_granges(c("chr19", "chr1"), NULL)
  expect_identical(sort(as.character(GenomicRanges::seqnames(gr))),
                   c("chr1", "chr19"))
  # region wins on its chromosome; plain chroms stay whole-chromosome
  gr2 <- build_which_granges("chr19", list(chr19 = c(100, 200)))
  expect_identical(as.character(GenomicRanges::seqnames(gr2)), "chr19")
  expect_identical(IRanges::start(gr2), 100L)
  expect_identical(IRanges::end(gr2), 200L)
  gr3 <- build_which_granges(c("chr19", "chr1"), list(chr19 = c(100, 200)))
  expect_identical(sort(as.character(GenomicRanges::seqnames(gr3))),
                   c("chr1", "chr19"))
  expect_null(build_which_granges(NULL, NULL))
})

bam <- DNA_BAM
skip_if_no_bam <- function() if (!file.exists(paste0(bam, ".bai"))) skip("no BAM fixture")

test_that("read_mod_bam restricts parsing to region", {
  skip_if_no_bam()
  full <- read_mod_bam(bam, verbose = FALSE)
  ch <- as.character(full$chr[1])
  win <- c(55750000, 55800000)
  reg <- read_mod_bam(bam, region = sprintf("%s:%d-%d", ch, win[1], win[2]),
                      verbose = FALSE)
  # BAM-index queries are read-granular: every returned read overlaps the
  # window, but a spanning read contributes calls from outside it (reads
  # cannot be split by the index). Assert overlap, not per-call containment.
  spans <- tapply(reg$pos, reg$read_id, range)
  expect_true(all(vapply(spans, function(r) r[1L] <= win[2L] && r[2L] >= win[1L], TRUE)))
  expect_true(nrow(reg) < nrow(full))
  # multi-region comma string spans both windows
  reg2 <- read_mod_bam(bam,
    region = sprintf("%s:55750000-55800000,%s:55900000-56000000", ch, ch),
    verbose = FALSE)
  expect_true(nrow(reg2) > nrow(reg))
  # chroms + region on the same chromosome: region bounds the scan
  reg3 <- read_mod_bam(bam, chroms = ch,
                       region = sprintf("%s:%d-%d", ch, win[1], win[2]),
                       verbose = FALSE)
  expect_identical(sort(reg$pos), sort(reg3$pos))
})

test_that("multi-chroms reads every chromosome (range-iteration fix)", {
  skip_if_no_bam()
  one <- read_mod_bam(bam, chroms = "chr19", verbose = FALSE)
  # same chromosome listed twice: both ranges contribute, set-equal to single
  two <- read_mod_bam(bam, chroms = c("chr19", "chr19"), verbose = FALSE)
  expect_true(setequal(two$pos, one$pos))
})

test_that("wgmeth accepts region", {
  skip_if_no_bam()
  out <- write_wgmeth(bam, chroms = "chr19",
    region = "chr19:55750000-55800000", output_path = tempfile(fileext = ".tsv"))
  expect_true(nrow(out) >= 0)
  expect_true(all(out$chr == "chr19"))
  # read-granular scan: a read overlapping the window edge can contribute
  # sites just outside it, so allow the read-span slack (~max read length)
  expect_true(all(out$start >= 55750000 - 1e5 & out$start <= 55800000 + 1e5))
})
