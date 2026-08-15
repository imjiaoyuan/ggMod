context("Layer API")

# Helper: minimal mod data for layer testing
make_mod_data <- function() {
  data.frame(
    read_id = paste0("read", 1:10),
    chr = rep("chr1", 10),
    pos = seq(100, 1000, by = 100),
    call = rep(c("modified", "canonical"), 5),
    mod_name = "5mC",
    probability = runif(10, 0, 1),
    strand = rep("+", 10),
    stringsAsFactors = FALSE
  )
}

test_that("prepare_per_read_data returns list with reads and mods", {
  mod_data <- make_mod_data()
  result <- prepare_per_read_data(mod_data, "chr1", 90, 1010)
  expect_type(result, "list")
  expect_named(result, c("reads", "mods", "n_reads", "n_rows"))
})

test_that("create_frequency_data returns frequency data", {
  mod_data <- make_mod_data()
  result <- create_frequency_data(mod_data, start = 90, end = 1010)
  expect_s3_class(result, "data.frame")
})

test_that("create_frequency_data handles empty input", {
  mod_data <- make_mod_data()[0, ]
  result <- create_frequency_data(mod_data, start = 90, end = 1010)
  expect_s3_class(result, "data.frame")
})

test_that("custom_mod_plot returns a ggplot object", {
  mod_data <- make_mod_data()
  p <- custom_mod_plot(mod_data, "chr1", 90, 1010)
  expect_s3_class(p, "ggplot")
})

test_that("layer_mod_marks returns a list of layers", {
  data <- data.frame(
    pos = c(100, 150),
    mod_name = c("5mC", "5mC"),
    yplot = c(1, 1),
    stringsAsFactors = FALSE
  )
  result <- layer_mod_marks(data)
  expect_type(result, "list")
})

test_that("layer_read_segments returns a ggplot layer", {
  data <- data.frame(
    start = 100,
    end = 200,
    yplot = 1,
    strand = "+",
    stringsAsFactors = FALSE
  )
  result <- layer_read_segments(data)
  expect_true(inherits(result, "Layer") || inherits(result, "environment"))
})
