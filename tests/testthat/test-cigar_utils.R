test_that("parse_cigar parses simple CIGAR", {
  result <- parse_cigar("100M")
  expect_equal(nrow(result), 1)
  expect_equal(result$op, "M")
  expect_equal(result$len, 100)
})

test_that("parse_cigar parses complex CIGAR", {
  result <- parse_cigar("50M2I48M")
  expect_equal(nrow(result), 3)
  expect_equal(result$op, c("M", "I", "M"))
  expect_equal(result$len, c(50, 2, 48))
})

test_that("parse_cigar handles empty CIGAR", {
  result <- parse_cigar("*")
  expect_equal(nrow(result), 0)
})

test_that("read_to_ref_map maps read positions to reference", {
  ref_map <- read_to_ref_map("5M2I3M", 100, 10)
  expect_equal(length(ref_map), 10)

  # Positions 1-5: 100,101,102,103,104
  expect_equal(ref_map[1:5], 100:104)
  # Positions 6-7: NA (insertion)
  expect_true(all(is.na(ref_map[6:7])))
  # Positions 8-10: 105,106,107
  expect_equal(ref_map[8:10], 105:107)
})

test_that("read_to_ref_map handles deletions", {
  ref_map <- read_to_ref_map("3M2D2M", 50, 5)
  expect_equal(ref_map[1:3], 50:52)
  # Deletion: positions 53-54 consumed in ref but not in read
  expect_equal(ref_map[4:5], 55:56)
})

test_that("read_to_ref_map handles soft-clipping", {
  ref_map <- read_to_ref_map("2S3M1S", 200, 6)
  # Soft-clipped bases don't consume reference
  expect_true(is.na(ref_map[1]))
  expect_true(is.na(ref_map[2]))
  expect_equal(ref_map[3:5], 200:202)
  expect_true(is.na(ref_map[6]))
})
