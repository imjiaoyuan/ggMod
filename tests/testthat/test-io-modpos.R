context("modpos serialization")

make_modpos <- function(n = 20) {
  half <- n %/% 2
  df <- data.frame(
    chr = rep(c("chr1", "chr2"), c(half, n - half)),
    pos = as.integer(seq(1000, by = 100, length.out = n)),
    mod_name = "5mC",
    n_modified = as.integer(round(runif(n, 5, 50))),
    n_canonical = as.integer(round(runif(n, 5, 50))),
    stringsAsFactors = FALSE
  )
  df$n_total <- df$n_modified + df$n_canonical
  df$meth_frac <- df$n_modified / df$n_total
  new_modpos(df)
}

test_that("new_modpos attaches S3 class", {
  x <- make_modpos(10)
  expect_s3_class(x, "modpos")
  expect_s3_class(x, "data.frame")
})

test_that("write_modpos writes bgzip+tabix directory", {
  x <- make_modpos(20)
  tmp <- tempfile(fileext = ".modpos")
  result <- write_modpos(x, tmp)
  expect_true(dir.exists(tmp))
  expect_gt(length(list.files(tmp)), 0)
  expect_true(any(grepl("\\.gz$", list.files(tmp))))
  unlink(tmp, recursive = TRUE)
})

test_that("write_modpos handles data with missing chr gracefully", {
  x <- make_modpos(10)
  x$chr <- NULL
  tmp <- tempfile(fileext = ".modpos")
  # unique(NULL) -> NULL, loop is no-op, directory is created empty
  result <- write_modpos(x, tmp)
  expect_true(dir.exists(tmp))
  unlink(tmp, recursive = TRUE)
})

test_that("read_modpos reads back written data", {
  x <- make_modpos(20)
  tmp <- tempfile(fileext = ".modpos")
  write_modpos(x, tmp)

  result <- read_modpos(tmp)
  expect_s3_class(result, "data.frame")
  expect_true(nrow(result) > 0)
  expect_true(all(c("chr", "pos", "mod_name", "n_modified", "n_canonical",
                    "n_total", "meth_frac") %in% names(result)))
  unlink(tmp, recursive = TRUE)
})

test_that("read_modpos reads all chromosomes when chrom=NULL", {
  x <- make_modpos(20)
  tmp <- tempfile(fileext = ".modpos")
  write_modpos(x, tmp)

  result <- read_modpos(tmp)
  expect_true(nrow(result) > 0)
  expect_true(any(result$chr == "chr1"))
  expect_true(any(result$chr == "chr2"))
  unlink(tmp, recursive = TRUE)
})

test_that("read_modpos errors on non-existent path", {
  expect_error(
    read_modpos("/nonexistent/path.modpos"),
    "No .tsv.gz files found"
  )
})

test_that("write_modpos round-trips multiple mod_names", {
  x <- make_modpos(10)
  x$mod_name <- rep(c("5mC", "6mA"), length.out = 10)

  tmp <- tempfile(fileext = ".modpos")
  write_modpos(x, tmp)
  result <- read_modpos(tmp)

  expect_true("5mC" %in% result$mod_name)
  expect_true("6mA" %in% result$mod_name)
  unlink(tmp, recursive = TRUE)
})

test_that("write_modpos handles single chromosome", {
  x <- make_modpos(10)
  x$chr <- "chrX"
  tmp <- tempfile(fileext = ".modpos")
  write_modpos(x, tmp)

  files <- list.files(tmp)
  expect_true(any(grepl("chrX", files)))
  unlink(tmp, recursive = TRUE)
})
