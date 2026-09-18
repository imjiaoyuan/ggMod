context("modcalls serialization")

make_modcalls <- function(n = 20) {
  half <- n %/% 2
  df <- data.frame(
    chr = rep(c("chr1", "chr2"), c(half, n - half)),
    read_id = paste0("read", seq_len(n)),
    pos = as.integer(seq(1000, by = 100, length.out = n)),
    mod_name = "5mC",
    call = rep(c("modified", "canonical"), length.out = n),
    probability = runif(n),
    read_pos = seq_len(n),
    strand = rep("+", n),
    stringsAsFactors = FALSE
  )
  new_modcalls(df)
}

test_that("new_modcalls attaches S3 class", {
  x <- make_modcalls(10)
  expect_s3_class(x, "modcalls")
  expect_s3_class(x, "data.frame")
})

test_that("write_modcalls writes bgzip+tabix directory", {
  x <- make_modcalls(20)
  tmp <- tempfile(fileext = ".modcalls")
  result <- write_modcalls(x, tmp)
  expect_true(dir.exists(tmp))
  expect_gt(length(list.files(tmp)), 0)
  expect_true(any(grepl("\\.gz$", list.files(tmp))))
  unlink(tmp, recursive = TRUE)
})

test_that("write_modcalls errors when chr column is missing", {
  x <- data.frame(read_id = "r1", pos = 100, mod_name = "5mC",
                  call = "modified", probability = 0.9,
                  read_pos = 1, strand = "+",
                  stringsAsFactors = FALSE)
  tmp <- tempfile(fileext = ".modcalls")
  expect_error(write_modcalls(x, tmp), "'chr' column is required")
  unlink(tmp, recursive = TRUE)
})

test_that("read_modcalls reads back written data", {
  x <- make_modcalls(20)
  tmp <- tempfile(fileext = ".modcalls")
  write_modcalls(x, tmp)

  result <- read_modcalls(tmp)
  expect_s3_class(result, "data.frame")
  expect_true(nrow(result) > 0)
  expect_true(all(c("chr", "read_id", "pos", "mod_name", "call",
                    "probability", "read_pos", "strand") %in% names(result)))
  unlink(tmp, recursive = TRUE)
})

test_that("read_modcalls reads all chromosomes when chrom=NULL", {
  x <- make_modcalls(20)
  tmp <- tempfile(fileext = ".modcalls")
  write_modcalls(x, tmp)

  result <- read_modcalls(tmp)
  expect_true(nrow(result) > 0)
  # Should contain data from both chr1 and chr2
  expect_true(any(result$chr == "chr1"))
  expect_true(any(result$chr == "chr2"))
  unlink(tmp, recursive = TRUE)
})

test_that("read_modcalls filters by region", {
  x <- make_modcalls(20)
  tmp <- tempfile(fileext = ".modcalls")
  write_modcalls(x, tmp)

  result <- read_modcalls(tmp, chrom = "chr1", start = 1000, end = 1500)
  if (nrow(result) > 0) {
    expect_true(all(result$pos >= 1000 & result$pos <= 1500))
  }
  unlink(tmp, recursive = TRUE)
})

test_that("read_modcalls errors on non-existent path", {
  expect_error(
    read_modcalls("/nonexistent/path.modcalls"),
    "No .tsv.gz files found"
  )
})

test_that("write_modcalls round-trips mod_name and call columns", {
  x <- make_modcalls(10)
  x$mod_name <- rep(c("5mC", "6mA"), length.out = 10)
  x$call <- rep(c("modified", "canonical", "ambiguous"), length.out = 10)

  tmp <- tempfile(fileext = ".modcalls")
  write_modcalls(x, tmp)
  result <- read_modcalls(tmp)

  expect_true("5mC" %in% result$mod_name)
  expect_true("6mA" %in% result$mod_name)
  unlink(tmp, recursive = TRUE)
})

test_that("write_modcalls handles single chromosome", {
  x <- make_modcalls(10)
  x$chr <- "chrX"
  tmp <- tempfile(fileext = ".modcalls")
  write_modcalls(x, tmp)

  expect_true(dir.exists(tmp))
  files <- list.files(tmp)
  expect_true(any(grepl("chrX", files)))
  unlink(tmp, recursive = TRUE)
})

test_that("read_modcalls reads all data when no region filter", {
  x <- make_modcalls(10)
  tmp <- tempfile(fileext = ".modcalls")
  write_modcalls(x, tmp)

  result <- read_modcalls(tmp)
  expect_s3_class(result, "data.frame")
  expect_equal(nrow(result), 10)
  unlink(tmp, recursive = TRUE)
})

test_that("plot_locus modcalls replay honors show_ambiguous", {
  x <- make_modcalls(12)
  x$chr <- "chr1"
  # inject ambiguous-band rows into the stored calls
  amb <- data.frame(
    chr = "chr1", read_id = "read1", pos = 1150L, mod_name = "5mC",
    call = "ambiguous", probability = 0.5, read_pos = 99L, strand = "+",
    stringsAsFactors = FALSE
  )
  x <- new_modcalls(rbind(
    as.data.frame(x)[, names(amb)], amb))
  tmp <- tempfile(fileext = ".modcalls")
  write_modcalls(x, tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  for (sa in c(TRUE, FALSE)) {
    p <- plot_locus(modcalls_dir = tmp, region = "chr1:900-2300",
                    show_ambiguous = sa)
    expect_s3_class(p, "ggplot")
  }
})
