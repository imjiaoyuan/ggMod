test_that("generate_window creates correct window types", {
  w_flat <- generate_window(10, "flat")
  expect_equal(length(w_flat), 10)
  expect_equal(w_flat, rep(0.1, 10))  # normalized to sum to 1

  w_hanning <- generate_window(10, "hanning")
  expect_equal(sum(w_hanning), 1.0, tolerance = 1e-10)
  expect_true(w_hanning[5] > w_hanning[1])  # center > edge

  w_hamming <- generate_window(10, "hamming")
  expect_equal(sum(w_hamming), 1.0, tolerance = 1e-10)
})

test_that("count smoothing matches the per-read site-rank algorithm", {
  positions <- c(101L, 111L, 131L, 181L, 201L, 301L, 501L, 511L, 701L, 901L)
  n_mod <- c(0L, 0L, 1L, 7L, 9L, 8L, 2L, 1L, 0L, 0L)
  counts <- data.frame(genomic_pos = positions, n_modified = n_mod,
    n_total = 10L, sample = "s1", mod_name = "5mC")
  calls <- data.frame(sample = "s1", mod_space = rep(seq_along(positions), each = 10L),
    call_code = unlist(lapply(n_mod, function(k) c(rep(1L, k), rep(-1L, 10L - k)))))
  for (step in c(1L, 2L)) {
    for (kernel in c("hanning", "flat", "hamming")) {
      expected <- slide_window(calls, "s1", width = 2L, step = 1L,
                               loc_col = "mod_space")
      expected <- smooth_np(as.numeric(expected), 4L, kernel)
      expected <- expected[seq.int(1L, length(expected), by = step)]
      actual <- smooth_position_counts(counts, 4L, step, kernel)
      expect_equal(actual$meth_frac, expected)
      expect_equal(actual$genomic_pos, positions[seq.int(1L, 10L, by = step)])
    }
  }
  expect_false(isTRUE(all.equal(smooth_position_counts(counts, 4L, window = "flat")$meth_frac,
    smooth_position_counts(counts, 4L, window = "hanning")$meth_frac)))
  # Input order and separate rows for the same position cannot change weights.
  halves <- rbind(transform(counts, n_modified = n_modified / 2, n_total = 5),
                  transform(counts, n_modified = n_modified / 2, n_total = 5))
  expect_equal(smooth_position_counts(halves[nrow(halves):1L, ], 4L),
               smooth_position_counts(counts, 4L))
})

test_that("genomic bins sum counts and respect one-based boundaries", {
  counts <- data.frame(genomic_pos = c(1L, 10L, 11L, 20L),
    n_modified = c(1L, 0L, 9L, 0L), n_total = c(1L, 9L, 9L, 1L),
    sample = "s1", mod_name = "5mC")
  # A one-site neighbourhood includes both bins, so the result is 10 / 20.
  actual <- smooth_position_counts(counts, 1L, bin_size = 10L)
  expect_equal(actual$genomic_pos, c(5L, 15L))
  expect_equal(actual$meth_frac, c(0.5, 0.5))
})

test_that("generate_window normalizes to sum 1", {
  for (wtype in c("flat", "hanning", "hamming", "bartlett", "blackman")) {
    w <- generate_window(10, wtype)
    expect_equal(sum(w), 1.0, tolerance = 1e-10)
  }
})

test_that("smooth_np produces same-length output", {
  x <- c(0.2, 0.3, 0.8, 0.5, 0.4, 0.3, 0.7, 0.6, 0.4, 0.5)
  result <- smooth_np(x, window_len = 4, window = "hanning")
  expect_equal(length(result), length(x))
})

test_that("smooth_np returns input unchanged for short data", {
  x <- c(0.5, 0.6)
  result <- smooth_np(x, window_len = 4, window = "hanning")
  expect_equal(result, x)
})

test_that("smooth_np forced even window", {
  x <- runif(20)
  result <- smooth_np(x, window_len = 5, window = "flat")
  expect_equal(length(result), length(x))
})

test_that("auto_smooth_window_size returns even integer", {
  w <- auto_smooth_window_size(100)
  expect_true(w %% 2 == 0)
  expect_true(w >= 2)
})

test_that("auto_smooth_window_size follows the auto-scale rule", {
  # round(0.0167 * sites + 18), forced even
  # its --smoothwindowsize with, in mod-space SITES and with no correction for
  # how far apart the sites sit in bp (a density rescale collapsed the window
  # to 2 on a dense CpG track, i.e. no convolution at all).
  expect_equal(auto_smooth_window_size(100), 20)
  expect_equal(auto_smooth_window_size(1584), 44)
  expect_equal(auto_smooth_window_size(50464), 862)
})

test_that("slide_window computes methylation fractions", {
  meth_table <- data.frame(
    orig_loc = c(1, 1, 2, 2, 3, 3, 4, 4),
    call_code = c(1, -1, 1, 1, -1, -1, 1, -1),
    sample = rep("test", 8),
    stringsAsFactors = FALSE
  )
  result <- slide_window(meth_table, "test", width = 4, step = 1)
  expect_type(result, "double")
  expect_true(length(result) > 0)
})

test_that("extract_coverage samples depth at given positions", {
  reads <- data.frame(start = c(100, 120, 200), end = c(150, 260, 210))
  cov <- extract_coverage(reads, 100, 300, positions = c(110, 130, 205))
  expect_equal(cov$pos, c(110, 130, 205))
  expect_equal(cov$count, c(1, 2, 2))
})

test_that("mask_meth_frac masks low-coverage positions", {
  data <- c(5, 3, 20, 15, 2)
  result <- mask_meth_frac(data, cutoff = 10)
  expect_true(is.na(result[1]))
  expect_true(is.na(result[2]))
  expect_equal(result[3], 20)
  expect_equal(result[4], 15)
  expect_true(is.na(result[5]))
})
