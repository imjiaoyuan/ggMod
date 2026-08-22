context("Plotting - track read layers")

test_that("pack_reads returns ypos for non-overlapping reads", {
  read_df <- data.frame(
    id = c("read1", "read2", "read3"),
    start = c(100, 300, 500),
    end = c(200, 400, 600)
  )

  result <- pack_reads(read_df)
  expect_true(all(result$ypos == 0))
})

test_that("pack_reads separates overlapping reads", {
  read_df <- data.frame(
    id = c("read1", "read2", "read3"),
    start = c(100, 150, 300),
    end = c(200, 250, 400)
  )

  result <- pack_reads(read_df)
  expect_gt(max(result$ypos), 0)
  expect_true(result$ypos[1] < result$ypos[2])
})

test_that("pack_reads handles empty input", {
  result <- pack_reads(data.frame(
    id = character(0),
    start = integer(0),
    end = integer(0)
  ))
  expect_equal(nrow(result), 0)
})

test_that("prepare_per_read_data returns list with reads and mods", {
  mod_data <- data.frame(
    read_id = "read1",
    chr = "chr1",
    pos = 100,
    call = "modified",
    mod_name = "5mC",
    probability = 0.9,
    strand = "+"
  )

  result <- prepare_per_read_data(mod_data, "chr1", 90, 110)
  expect_type(result, "list")
  expect_named(result, c("reads", "mods", "n_reads", "n_rows"))
})

test_that("layer_mod_marks returns list of layers", {
  data <- data.frame(
    pos = c(100, 150),
    mod_name = c("5mC", "5mC"),
    yplot = c(1, 1)
  )

  result <- layer_mod_marks(data)
  expect_type(result, "list")
})

test_that("layer_mod_marks draws ambiguous marks only when asked", {
  data <- data.frame(
    pos = c(100, 150, 200),
    mod_name = c("5mC", "5mC", "5mC"),
    call = c("modified", "canonical", "ambiguous"),
    sample = "s1",
    yplot = c(1, 1, 1)
  )

  on <- layer_mod_marks(data)
  expect_length(on, 3)
  off <- layer_mod_marks(data, show_ambiguous = FALSE)
  expect_length(off, 2)
  # no ambiguous rows -> third layer never appears
  none <- layer_mod_marks(data[data$call != "ambiguous", ])
  expect_length(none, 2)
})

test_that("layer_read_segments returns ggplot layer", {
  data <- data.frame(
    start = 100,
    end = 200,
    yplot = 1,
    strand = "+"
  )

  result <- layer_read_segments(data)
  # Layer objects are ggproto, which inherits from environment
  expect_true(inherits(result, "Layer") || inherits(result, "environment"))
})
