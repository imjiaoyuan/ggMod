context("Call classification and read filtering")

test_that("classify_calls classifies by dual thresholds", {
  x <- data.frame(probability = c(0.9, 0.05, 0.5, 0.8, 0.19, 0.6))
  result <- classify_calls(x, meth_thresh = 0.8, can_thresh = 0.8)

  expect_equal(result$call[1], "modified")   # 0.9 >= 0.8
  expect_equal(result$call[2], "canonical")  # 0.05 <= 0.2
  expect_equal(result$call[3], "ambiguous")  # 0.5 in between
  expect_equal(result$call[4], "modified")   # 0.8 >= 0.8
  expect_equal(result$call[5], "canonical")  # 0.19 <= 0.2
  expect_equal(result$call[6], "ambiguous")  # 0.6 in between
})

test_that("classify_calls handles empty input", {
  x <- data.frame(probability = numeric(0))
  result <- classify_calls(x)
  expect_equal(nrow(result), 0)
})

test_that("classify_calls handles single value", {
  result <- classify_calls(data.frame(probability = 0.95),
                           meth_thresh = 0.8, can_thresh = 0.8)
  expect_equal(result$call, "modified")

  result <- classify_calls(data.frame(probability = 0.05),
                           meth_thresh = 0.8, can_thresh = 0.8)
  expect_equal(result$call, "canonical")

  result <- classify_calls(data.frame(probability = 0.5),
                           meth_thresh = 0.8, can_thresh = 0.8)
  expect_equal(result$call, "ambiguous")
})

test_that("classify_calls respects custom thresholds", {
  x <- data.frame(probability = c(0.7, 0.3, 0.4))
  # meth_thresh=0.6, can_thresh=0.9 -> canonical threshold = 1-0.9 = 0.1
  result <- classify_calls(x, meth_thresh = 0.6, can_thresh = 0.9)
  expect_equal(result$call[1], "modified")   # 0.7 >= 0.6
  expect_equal(result$call[2], "ambiguous")  # 0.3 > 0.1 and < 0.6
  expect_equal(result$call[3], "ambiguous")  # 0.4 > 0.1 and < 0.6
})

test_that("classify_calls handles NA values", {
  x <- data.frame(probability = c(0.9, NA, 0.1))
  result <- classify_calls(x)
  expect_equal(nrow(result), 3)
})

test_that("classify_calls handles boundary values", {
  x <- data.frame(probability = c(0.8000001, 0.1999999))
  result <- classify_calls(x, meth_thresh = 0.8, can_thresh = 0.8)
  expect_equal(result$call[1], "modified")
  expect_equal(result$call[2], "canonical")
})

test_that("classify_calls with can_thresh=1.0 (min-prob mode)", {
  x <- data.frame(probability = c(0.5, 0.2, 0.8, 0.3))
  result <- classify_calls(x, meth_thresh = 0.5, can_thresh = 1.0)
  # canonical threshold = 0, so nothing is canonical
  expect_false(any(result$call == "canonical"))
  expect_equal(result$call[1], "modified")  # 0.5 >= 0.5
  expect_equal(result$call[3], "modified")  # 0.8 >= 0.5
})

# ── filter_by_read ──

make_read_mods <- function() {
  data.frame(
    id = rep(paste0("r", 1:4), each = 5),
    chr = "chr1",
    pos = 1:20,
    call = rep(c("modified", "canonical", "modified", "modified", "canonical"), 4),
    mod_name = "5mC",
    probability = runif(20),
    read_pos = 1:20,
    strand = "+",
    stringsAsFactors = FALSE
  )
}

test_that("filter_by_read filters by min_calls", {
  x <- make_read_mods()
  result <- filter_by_read(x, min_calls = 3)
  # Each read has 5 total calls >= min_calls=3, all should pass
  expect_true(all(c("r1", "r2", "r3", "r4") %in% result$id))
})

test_that("filter_by_read filters by min_frac", {
  x <- make_read_mods()
  # Make r4 have only canonical calls
  x$call[x$id == "r4"] <- "canonical"
  result <- filter_by_read(x, min_frac = 0.6)
  # r4 has 0 modified / 5 total = 0.0 < 0.6, filtered out
  expect_false("r4" %in% result$id)
})

test_that("filter_by_read filters by max_frac", {
  x <- make_read_mods()
  # r4: all modified
  x$call[x$id == "r4"] <- "modified"
  result <- filter_by_read(x, max_frac = 0.9)
  # r4 has 5/5 = 1.0 > 0.9 modified → filtered out
  expect_false("r4" %in% result$id)
})

test_that("filter_by_read handles NULL thresholds (no filtering)", {
  x <- make_read_mods()
  result <- filter_by_read(x)
  expect_equal(nrow(result), nrow(x))
})

test_that("filter_by_read handles empty input", {
  x <- make_read_mods()[0, ]
  result <- filter_by_read(x, min_calls = 5)
  expect_equal(nrow(result), 0)
})

test_that("filter_by_read handles single read", {
  x <- make_read_mods()
  x <- x[x$id == "r1", ]
  result <- filter_by_read(x, min_calls = 2)
  expect_equal(nrow(result), nrow(x))
})
