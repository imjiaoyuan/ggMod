context("BED I/O")

test_that("read_bed_annotations handles non-existent file", {
  expect_warning(
    read_bed_annotations("/nonexistent/file.bed"),
    "BED annotation file not found"
  )
})

test_that("read_bed_annotations parses standard BED3", {
  bed_file <- tempfile(fileext = ".bed")
  writeLines(c("chr1\t100\t200", "chr1\t300\t400"), bed_file)

  result <- read_bed_annotations(bed_file)
  expect_s3_class(result, "data.frame")
  expect_named(result, c("chrom", "start", "end", "label", "strand", "color"))

  unlink(bed_file)
})

test_that("read_bed_annotations parses BED6 with strands", {
  bed_file <- tempfile(fileext = ".bed")
  writeLines(c("chr1\t99\t200\tfeat1\t100\t+", "chr1\t299\t400\tfeat2\t50\t-"), bed_file)

  result <- read_bed_annotations(bed_file)
  expect_equal(nrow(result), 2)
  expect_equal(result$strand[1], "+")
  expect_equal(result$strand[2], "-")

  unlink(bed_file)
})

test_that("read_bed_annotations filters by chromosome", {
  bed_file <- tempfile(fileext = ".bed")
  writeLines(c("chr1\t99\t200", "chr2\t299\t400", "chr1\t499\t600"), bed_file)

  result <- read_bed_annotations(bed_file, chrom = "chr1")
  expect_equal(nrow(result), 2)
  expect_true(all(result$chrom == "chr1"))

  unlink(bed_file)
})

test_that("read_bed_annotations filters by region", {
  bed_file <- tempfile(fileext = ".bed")
  writeLines(c("chr1\t99\t200", "chr1\t299\t400", "chr1\t499\t600"), bed_file)

  result <- read_bed_annotations(bed_file, chrom = "chr1", region_start = 250, region_end = 550)
  expect_true(nrow(result) >= 1)
  # Check that returned intervals overlap the region
  for (i in seq_len(nrow(result))) {
    expect_true(result$end[i] >= 250 && result$start[i] <= 550)
  }

  unlink(bed_file)
})

test_that("pack_bed_annotations adds ypos and relative positions", {
  bed_data <- data.frame(
    chrom = "chr1",
    start = c(100, 150, 300, 400),
    end = c(200, 250, 350, 500),
    name = c("A", "B", "C", "D"),
    score = c(1, 2, 3, 4),
    strand = c("+", "+", "-", "-")
  )

  result <- pack_bed_annotations(bed_data, region_start = 100)
  expect_named(result, c("chrom", "start", "end", "name", "score", "strand", "ypos", "rel_start", "rel_end"))

  expect_equal(result$rel_start[1], 0)
  expect_true(result$ypos[1] < result$ypos[2])
})

test_that("pack_bed_annotations handles empty input", {
  bed_data <- data.frame(
    chrom = character(0), start = integer(0), end = integer(0),
    name = character(0), score = integer(0), strand = character(0)
  )

  result <- pack_bed_annotations(bed_data, region_start = 0)
  expect_equal(nrow(result), 0)
})

test_that("pack_bed_annotations packs non-overlapping intervals in same row", {
  bed_data <- data.frame(
    chrom = "chr1",
    start = c(100, 300, 500),
    end = c(150, 350, 550),
    name = c("A", "B", "C"),
    score = c(1, 2, 3),
    strand = c("+", "+", "+")
  )

  result <- pack_bed_annotations(bed_data, region_start = 100)
  expect_equal(sum(result$ypos), 0)
})

test_that("pack_bed_annotations packs overlapping intervals in different rows", {
  bed_data <- data.frame(
    chrom = "chr1",
    start = c(100, 120, 300),
    end = c(200, 220, 400),
    name = c("A", "B", "C"),
    score = c(1, 2, 3),
    strand = c("+", "+", "+")
  )

  result <- pack_bed_annotations(bed_data, region_start = 100)
  expect_true(result$ypos[1] < result$ypos[2])
})
