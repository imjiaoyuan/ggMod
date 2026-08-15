context("Threshold estimation")

test_that("auto_threshold works with density method", {
  set.seed(42)

  bimodal_probs <- c(rbeta(200, 2, 5), rbeta(200, 8, 2))
  result <- auto_threshold(bimodal_probs, method = "density")

  expect_type(result, "list")
  expect_named(result, c("meth_thresh", "can_thresh"))
  expect_gt(result$meth_thresh, 0.5)
  expect_gt(result$can_thresh, 0.5)
  expect_gt(result$meth_thresh, 1 - result$can_thresh)
})

test_that("auto_threshold works with quantile method", {
  set.seed(42)

  bimodal_probs <- c(rbeta(200, 2, 5), rbeta(200, 8, 2))
  result <- auto_threshold(bimodal_probs, method = "quantile")

  expect_type(result, "list")
  expect_named(result, c("meth_thresh", "can_thresh"))
  expect_gt(result$meth_thresh, 0.5)
  expect_gt(result$can_thresh, 0.5)
})

test_that("auto_threshold handles data frame input", {
  set.seed(42)
  df <- data.frame(
    probability = c(rbeta(100, 2, 5), rbeta(100, 8, 2)),
    other = 1:200
  )

  result <- auto_threshold(df)
  expect_type(result, "list")
  expect_named(result, c("meth_thresh", "can_thresh"))
})

test_that("auto_threshold handles small samples", {
  result <- auto_threshold(c(0.1, 0.5, 0.9))
  expect_equal(result$meth_thresh, 0.8)
  expect_equal(result$can_thresh, 0.8)
})

test_that("auto_threshold handles NA values", {
  set.seed(42)
  probs <- c(NA, NA, rbeta(100, 2, 5), rbeta(100, 8, 2), NA)

  result <- auto_threshold(probs)
  expect_type(result, "list")
  expect_named(result, c("meth_thresh", "can_thresh"))
})

test_that("auto_threshold respects min_sep constraint", {
  set.seed(42)
  probs <- c(rbeta(100, 2, 5), rbeta(100, 8, 2))

  result <- auto_threshold(probs, min_sep = 0.5)
  expect_gte(result$meth_thresh - (1 - result$can_thresh), 0.5)
})

test_that("auto_threshold handles edge cases", {
  result <- auto_threshold(c(0.1, 0.2, 0.3, 0.4))
  expect_type(result, "list")

  result <- auto_threshold(c(0.6, 0.7, 0.8, 0.9))
  expect_type(result, "list")
})

test_that("auto_threshold clamps values to valid range", {
  set.seed(42)
  extreme_probs <- c(rep(0.01, 100), rep(0.99, 100))

  result <- auto_threshold(extreme_probs)
  expect_gte(result$meth_thresh, 0.5)
  expect_lte(result$meth_thresh, 0.99)
  expect_gte(result$can_thresh, 0.5)
  expect_lte(result$can_thresh, 0.99)
})
