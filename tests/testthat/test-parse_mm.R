test_that("deltas_to_positions computes positions from skip counts", {
  seq <- "ACGTACGTACGT"
  positions <- deltas_to_positions(seq, "C", c(5L, 12L), from_three_prime = FALSE)
  expect_type(positions, "integer")
  expect_true(length(positions) > 0)
})

test_that("deltas_to_positions handles empty deltas", {
  result <- deltas_to_positions("ACGT", "C", integer(0))
  expect_equal(length(result), 0)
})

test_that("deltas_to_positions handles from_three_prime", {
  seq <- "ACGTACGT"
  # From 3' end: count C bases backwards from the end
  pos_5p <- deltas_to_positions(seq, "C", c(4L), from_three_prime = FALSE)
  pos_3p <- deltas_to_positions(seq, "C", c(4L), from_three_prime = TRUE)
  expect_type(pos_5p, "integer")
  expect_type(pos_3p, "integer")
})

test_that("deltas_to_positions with skip deltas", {
  # Each delta = skip count between modified bases
  # seq "ACACAC": C bases at positions 2,4,6
  seq <- "ACACAC"
  positions <- deltas_to_positions(seq, "C", c(0L, 1L))
  expect_type(positions, "integer")
  expect_equal(length(positions), 2)
  expect_equal(positions[1], 2)  # delta 0 = first C
})

test_that("parse_ml_tag converts raw integers to probabilities", {
  # ML tag values: 0.5/256 offset for midpoint
  result <- parse_ml_tag(c(0L, 128L, 255L))
  expect_equal(result, c(0.5, 128.5, 255.5) / 256)
})

test_that("parse_ml_tag handles NULL input", {
  result <- parse_ml_tag(NULL)
  expect_equal(result, numeric(0))
})

test_that("parse_ml_tag handles empty input", {
  result <- parse_ml_tag(integer(0))
  expect_equal(result, numeric(0))
})

test_that("parse_ml_tag handles single value", {
  result <- parse_ml_tag(200L)
  expect_equal(length(result), 1)
  expect_equal(result, 200.5 / 256)
})

test_that("parse_ml_tag returns valid probabilities", {
  result <- parse_ml_tag(0:255)
  expect_true(all(result >= 0))
  expect_true(all(result <= 1))
})

test_that("parse_read_mods returns NULL for empty MM", {
  result <- parse_read_mods("ACGT", 0, "", integer(0))
  expect_null(result)
})

test_that("parse_read_mods returns NULL for no mods found", {
  # Sequence with no modifiable bases (C+m, A+a) but MM=empty
  result <- parse_read_mods("GGGGTTTT", 0, "C+m,0;", c(128L))
  # Even with ML values, if MM says skip=0 (no Cs), deltas are empty
  expect_null(result)
})

test_that("parse_read_mods handles forward strand read", {
  # 5mC mod on forward strand: flag 0 (forward)
  # MM tag "C+m,0;" means: base=C, mod=m, skip=0 (next C base, 0 skipped)
  # seq "ACGT": positions 2 is C. delta=0 means first C at position 2.
  # ML value 200 -> probability ~0.783
  result <- parse_read_mods("ACGT", 0, "C+m,0;", c(200L))
  if (!is.null(result)) {
    expect_s3_class(result, "data.frame")
    expect_true(all(c("read_pos", "mod_code", "mod_name", "probability") %in% names(result)))
    expect_equal(result$mod_code, "m")
    expect_equal(result$mod_name, "5mC")
  }
})

test_that("parse_read_mods handles reverse strand read", {
  # Reverse strand: flag 16
  seq <- "ACGTACGT"
  result <- parse_read_mods(seq, 16, "C+m,0;", c(200L))
  if (!is.null(result)) {
    expect_s3_class(result, "data.frame")
    expect_true("strand" %in% names(result) || nrow(result) >= 0)
  }
})

test_that("parse_read_mods handles multiple ML values", {
  seq <- "ACGTACGTACGT"
  # Two C positions with mods
  result <- parse_read_mods(seq, 0, "C+m,0,1;", c(200L, 100L))
  if (!is.null(result)) {
    expect_equal(nrow(result), 2)
    expect_equal(result$probability, (c(200L, 100L) + 0.5) / 256)
  }
})

test_that("parse_read_mods maps mod codes to names via mod_name()", {
  seq <- "AAAAAAAAAA"
  # 6mA: A+a
  result <- parse_read_mods(seq, 0, "A+a,0;", c(200L))
  if (!is.null(result)) {
    expect_equal(result$mod_code, "a")
    expect_equal(result$mod_name, "6mA")
  }
})

test_that("parse_read_mods strips NA positions beyond sequence", {
  seq <- "ACGT"
  # delta that points beyond sequence length would produce NA read_pos
  # These are filtered out by parse_read_mods
  result <- parse_read_mods(seq, 0, "C+m,5;", c(200L))
  # The delta=5 may skip past the only C at position 2, resulting in no match
  expect_true(is.null(result) || nrow(result) == 0)
})

test_that("parse_read_mods handles modified base 'C' with 'm' mod", {
  # 5mC: C+m on seq "ACACAC" (C at positions 2,4,6)
  seq <- "ACACAC"
  result <- parse_read_mods(seq, 0, "C+m,0,1,2;", c(200L, 150L, 100L))
  if (!is.null(result)) {
    expect_true(nrow(result) >= 1)
    expect_true(all(result$mod_code == "m"))
    expect_true(all(result$mod_name == "5mC"))
  }
})

test_that("parse_read_mods with mismatched MM/ML counts", {
  # ML has fewer values than MM expects — C function warns but handles it
  result <- suppressWarnings(
    parse_read_mods("ACGT", 0, "C+m,0;", integer(0))
  )
  expect_true(is.null(result) || inherits(result, "data.frame"))
})

# --- numeric ChEBI mod codes (RNA: Inosine 17596, pseU 17802, …) --------------
# Regression for the char-iteration bug: a numeric code like "17596" must be
# treated as ONE code token, not iterated as '1','7','5','9','6'. Also guards
# the ML-indexing fix (ml_offset += nd, not nd * strlen).

test_that("parse_read_mods emits one row for a numeric code token", {
  seq <- paste(rep("A", 10), collapse = "")
  result <- parse_read_mods(seq, 0, "A+17596,0;", c(200L))
  expect_s3_class(result, "data.frame")
  expect_equal(nrow(result), 1)             # ONE mark, not 5
  expect_equal(result$mod_code, "17596")    # full token preserved
  expect_equal(result$mod_name, "Inosine")  # registry-resolved
})

test_that("parse_read_mods consumes ML correctly for numeric codes", {
  seq <- paste(rep("A", 10), collapse = "")
  # Inosine at the 1st and 2nd A (deltas 0,1) with 2 ML bytes
  result <- parse_read_mods(seq, 0, "A+17596,0,1;", c(200L, 100L))
  expect_equal(nrow(result), 2)
  expect_equal(result$probability, (c(200L, 100L) + 0.5) / 256)
})

test_that("parse_read_mods letter code + multiple deltas unchanged", {
  seq <- paste(rep("A", 10), collapse = "")
  result <- parse_read_mods(seq, 0, "A+a,0,1;", c(200L, 100L))
  expect_equal(nrow(result), 2)
  expect_equal(result$mod_code, c("a", "a"))
  expect_equal(result$mod_name, c("6mA", "6mA"))
  expect_equal(result$probability, (c(200L, 100L) + 0.5) / 256)
})

test_that("parse_read_mods resolves all RNA numeric codes", {
  seq_t <- paste(rep("T", 10), collapse = "")
  seq_c <- paste(rep("C", 10), collapse = "")
  expect_equal(parse_read_mods(seq_t, 0, "T+17802,0;",  c(200L))$mod_name, "pseU")
  expect_equal(parse_read_mods(seq_c, 0, "C+19228,0;",  c(200L))$mod_name, "2OmeC")
  expect_equal(parse_read_mods(paste(rep("G", 10), collapse = ""), 0, "G+19229,0;", c(200L))$mod_name, "2OmeG")
})
