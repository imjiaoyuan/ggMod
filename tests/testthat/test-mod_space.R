test_that("to_mod_space dense-ranks positions", {
  positions <- c(100, 150, 200, 150, 100, 300)
  result <- to_mod_space(positions)
  expect_equal(result, c(1, 2, 3, 2, 1, 4))
})

test_that("to_mod_space handles empty input", {
  result <- to_mod_space(numeric(0))
  expect_equal(length(result), 0)
})

test_that("to_mod_space handles single position", {
  result <- to_mod_space(100)
  expect_equal(result, 1)
})

test_that("to_mod_space handles all same positions", {
  result <- to_mod_space(c(50, 50, 50, 50))
  expect_equal(result, c(1, 1, 1, 1))
})

test_that("to_mod_space handles unsorted input", {
  positions <- c(300, 100, 200, 100, 400)
  result <- to_mod_space(positions)
  expect_equal(length(result), 5)
  expect_equal(result[2], 1)  # 100 is smallest -> rank 1
  expect_equal(result[4], 1)  # 100 again
  expect_equal(result[5], 4)  # 400 is largest -> rank 4
})

test_that("build_mod_space_map creates mapping table", {
  positions <- c(100, 200, 300)
  result <- build_mod_space_map(positions)
  expect_equal(nrow(result), 3)
  expect_equal(result$genomic_pos, c(100, 200, 300))
  expect_equal(result$mod_space_pos, 1:3)
})

test_that("build_mod_space_map handles empty input", {
  result <- build_mod_space_map(numeric(0))
  expect_equal(nrow(result), 0)
})

test_that("build_mod_space_map handles single position", {
  result <- build_mod_space_map(50)
  expect_equal(nrow(result), 1)
  expect_equal(result$genomic_pos, 50)
  expect_equal(result$mod_space_pos, 1)
})

test_that("mod_to_genomic maps back correctly", {
  mod_map <- build_mod_space_map(c(100, 200, 300))
  expect_equal(mod_to_genomic(2, mod_map), 200)
  expect_true(is.na(mod_to_genomic(99, mod_map)))
})

test_that("mod_to_genomic handles single-row map", {
  mod_map <- build_mod_space_map(100)
  expect_equal(mod_to_genomic(1, mod_map), 100)
  expect_true(is.na(mod_to_genomic(2, mod_map)))
  expect_true(is.na(mod_to_genomic(0, mod_map)))
})

test_that("mod_to_genomic vectorizes correctly", {
  mod_map <- build_mod_space_map(c(100, 200, 300))
  result <- mod_to_genomic(c(1, 3), mod_map)
  expect_equal(result, c(100, 300))
})

test_that("build_mod_space_link_data creates link panel data", {
  mod_map <- build_mod_space_map(c(100, 200, 300))
  link <- build_mod_space_link_data(mod_map, 50, 350)
  expect_true("x" %in% names(link))
  expect_true("xend" %in% names(link))
  expect_equal(link$x, mod_map$genomic_pos)
  expect_equal(link$xend, mod_map$genomic_pos)
})

test_that("build_mod_space_link_data handles edge positions", {
  mod_map <- build_mod_space_map(c(100, 200))
  link <- build_mod_space_link_data(mod_map, 100, 200)
  expect_equal(nrow(link), 2)
})

test_that("auto_mod_space calculates spacing", {
  mod_map <- build_mod_space_map(seq(100, 1000, by = 100))
  spacing <- auto_mod_space(mod_map)
  expect_type(spacing, "integer")
  expect_true(spacing >= 1)
})

test_that("auto_mod_space handles small map", {
  mod_map <- build_mod_space_map(c(100, 200))
  spacing <- auto_mod_space(mod_map)
  expect_type(spacing, "integer")
  expect_true(spacing >= 1)
})

test_that("subsample_mod_space reduces data points", {
  mod_map <- build_mod_space_map(seq(100, 2000, by = 50))
  result <- subsample_mod_space(mod_map, spacing = 5)
  expect_true(nrow(result) <= nrow(mod_map))
})

test_that("subsample_mod_space with spacing=1 returns all", {
  mod_map <- build_mod_space_map(c(100, 200, 300))
  result <- subsample_mod_space(mod_map, spacing = 1)
  expect_equal(nrow(result), 3)
})

test_that("subsample_mod_space handles empty map", {
  mod_map <- build_mod_space_map(numeric(0))
  result <- subsample_mod_space(mod_map, spacing = 5)
  expect_equal(nrow(result), 0)
})

test_that("mod_frame_x maps ranks linearly onto the drawn frame", {
  expect_equal(mod_frame_x(c(1, 2, 3, 4), 4, 1000, 1400),
               c(1100, 1200, 1300, 1400))
  expect_equal(mod_frame_x(2, 4, 0, 40), 20)
  expect_equal(mod_frame_x(numeric(0), 4, 0, 10), numeric(0))
  expect_equal(length(mod_frame_x(1:3, NA_real_, 0, 10)), 0)
  expect_equal(length(mod_frame_x(1:3, 0, 0, 10)), 0)
})

test_that("mod-link fan bottoms use the frame, not the smooth-data extent", {
  mod_map <- data.frame(genomic_pos = c(1000, 1100, 1300, 1400),
                        mod_space_pos = 1:4)
  ld <- ggMod:::build_locus_link_data(mod_map, TRUE, 2, 1, 0.1, 1000, 1400)
  # top edge stays genomic (it docks with the reads panel)
  expect_equal(ld$x_top, c(1000, 1100, 1300, 1400))
  # bottom edge is the rank map onto the DRAWN frame: the panels below the fan
  # are plotted with the same map, so a connector lands on its curve point
  expect_equal(ld$x_bot, mod_frame_x(1:4, 4, 1000, 1400))
  expect_equal(ld$x_bot, c(1100, 1200, 1300, 1400))
  expect_equal(unique(ld$yt), 3.1)
  expect_equal(unique(ld$yb), 1.9)
  # a different window must move the bottom edge with it (the old code mapped
  # into the smooth data's own extent and shifted the whole fan)
  ld2 <- ggMod:::build_locus_link_data(mod_map, TRUE, 2, 1, 0.1, 1000, 2000)
  expect_equal(ld2$x_bot, mod_frame_x(1:4, 4, 1000, 2000))
  expect_false(isTRUE(all.equal(ld$x_bot, ld2$x_bot)))
  # no map / fan off = no links
  expect_equal(nrow(ggMod:::build_locus_link_data(mod_map, FALSE, 2, 1, 0.1, 1000, 1400)), 0)
  expect_equal(nrow(ggMod:::build_locus_link_data(NULL, TRUE, 2, 1, 0.1, 1000, 1400)), 0)
})
