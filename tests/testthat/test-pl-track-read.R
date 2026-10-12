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

test_that("read_flag_keep resolves SAM FLAG classes", {
  keep <- read_flag_keep("primary")
  expect_true(keep[0 + 1])        # 0x0 plain primary
  expect_true(keep[0x10 + 1])     # reverse is still primary
  expect_false(keep[0x100 + 1])   # secondary
  expect_false(keep[0x400 + 1])   # duplicate
  expect_false(keep[0x800 + 1])   # supplementary
  expect_true(keep[0x200 + 1])    # QC-fail alone stays primary
  expect_false(read_flag_keep("primary")[0x500 + 1])  # dup+secondary

  all_classes <- read_flag_keep(c("primary", "duplicate", "secondary", "supplementary"))
  expect_true(all(all_classes))
  expect_true(read_flag_keep(c("primary", "duplicate"))[0x400 + 1])
  expect_false(read_flag_keep(c("primary", "duplicate"))[0x100 + 1])
})

test_that("pack_fragments merges mate records onto one row", {
  reads <- data.frame(
    id = c("pair1", "pair1", "single1"),
    start = c(100, 200, 400),
    end = c(300, 450, 500)
  )

  merged <- pack_fragments(reads, merge = TRUE)
  # The pair is one fragment spanning 100..450, overlapping single1 (400..500),
  # so the fragment occupies two rows and both pair1 records share one of them
  expect_identical(merged$ypos[1], merged$ypos[2])
  expect_false(merged$ypos[1] == merged$ypos[3])
  expect_identical(attr(merged, "n_reads"), 2L)
  expect_identical(attr(merged, "n_rows"), 2L)

  unmerged <- pack_fragments(reads, merge = FALSE)
  # Without merging the overlapping pair records pack onto distinct rows
  expect_false(unmerged$ypos[1] == unmerged$ypos[2])
  expect_identical(attr(unmerged, "n_reads"), 3L)
})

test_that("pack_fragments handles empty input", {
  empty <- pack_fragments(data.frame(
    id = character(0), start = integer(0), end = integer(0)
  ))
  expect_equal(nrow(empty), 0)
  expect_identical(attr(empty, "n_rows"), 0L)
})
