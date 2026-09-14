test_that("mod_name converts codes to full names", {
  expect_equal(mod_name("m"), "5mC")
  expect_equal(mod_name("h"), "5hmC")
  expect_equal(mod_name("a"), "6mA")
  expect_equal(mod_name("o"), "8oxoG")
  expect_equal(mod_name("n"), "Xao")
})

test_that("mod_base returns correct canonical base", {
  expect_equal(mod_base("m"), "C")
  expect_equal(mod_base("a"), "A")
  expect_equal(mod_base("o"), "G")
  expect_equal(mod_base("g"), "T")
})

test_that("mod_color returns hex colors", {
  expect_equal(mod_color("5mC"), "#E69F00")
  expect_equal(mod_color("6mA"), "#E41A1C")
  expect_match(mod_color("unknown"), "^#[0-9A-Fa-f]{6}$")
})

test_that("pack_reads assigns non-overlapping y-positions", {
  reads <- data.frame(
    start = c(100, 200, 150, 300),
    end   = c(180, 280, 230, 400),
    stringsAsFactors = FALSE
  )
  packed <- pack_reads(reads)

  expect_equal(nrow(packed), 4)
  expect_true("ypos" %in% names(packed))

  # reads that overlap should have different ypos
  # After sorting: (100,180), (150,230), (200,280), (300,400)
  # Overlaps: (150,230) and (200,280)
  expect_true(packed$ypos[2] != packed$ypos[3])
})

test_that("pack_reads handles empty input", {
  packed <- pack_reads(data.frame(start = numeric(0), end = numeric(0)))
  expect_equal(nrow(packed), 0)
})


test_that("clean_chrom removes chr prefix", {
  expect_equal(clean_chrom("chr8"), "8")
  expect_equal(clean_chrom("chrX"), "X")
  expect_equal(clean_chrom("8"), "8")
})

test_that("check_motif handles empty input", {
  # Empty positions returns empty logical
  expect_equal(length(check_motif(NULL, "chr1", integer(0), "CG")), 0)
})

test_that("query_gene_coords stops without GTF", {
  # A mistyped gtf path must surface, not return NULL gracefully
  expect_error(
    query_gene_coords("NONEXISTENT", gtf_file = "/nonexistent/path.gtf"),
    "GTF file not found"
  )
})

test_that("pack_reads_cpp returns correct ypos assignment", {
  reads <- data.frame(
    start = c(100, 200, 150, 300),
    end   = c(180, 280, 230, 400),
    stringsAsFactors = FALSE
  )
  ypos <- pack_reads_cpp(reads$start, reads$end)

  expect_equal(length(ypos), 4)
  expect_true(all(ypos >= 0))
})

test_that("pack_reads_cpp handles empty input", {
  ypos <- pack_reads_cpp(numeric(0), numeric(0))
  expect_equal(length(ypos), 0)
})

test_that("slide_window_cover_cpp returns smoothed coverage", {
  locs <- c(1, 2, 3, 4, 5)
  covers <- c(10, 20, 30, 40, 50)
  result <- slide_window_cover_cpp(locs, covers, 1, 5, 2, 1)

  expect_true(is.numeric(result))
  expect_true(all(result >= 0 | is.na(result)))
})

test_that("slide_window_cover_cpp handles empty input", {
  result <- slide_window_cover_cpp(numeric(0), numeric(0), 0, 0, 2, 1)
  expect_true(is.numeric(result))
})

test_that("to_mod_space_cpp returns dense rank indices", {
  positions <- c(100, 200, 100, 300, 200)
  result <- to_mod_space_cpp(positions)
  expect_equal(length(result), 5)
  expect_true(all(result >= 1))
  # Unique positions: 100, 200, 300 -> indices 1, 2, 3
  expect_equal(result[1], result[3])  # both 100
  expect_equal(result[2], result[5])  # both 200
})

test_that("to_mod_space_cpp handles empty input", {
  result <- to_mod_space_cpp(numeric(0))
  expect_equal(length(result), 0)
})

test_that("classify_calls_cpp classifies by thresholds", {
  prob <- c(0.9, 0.1, 0.5, 0.8)
  result <- classify_calls_cpp(prob, 0.8, 0.8)
  expect_equal(length(result), 4)
  expect_equal(result[1], "modified")   # 0.9 >= 0.8
  expect_equal(result[2], "canonical") # 0.1 <= 0.2
  expect_equal(result[3], "ambiguous")  # 0.5 in between
  expect_equal(result[4], "modified")   # 0.8 >= 0.8
})

test_that("build_mod_space_map_cpp returns correct mapping", {
  positions <- c(100, 200, 300, 100)
  result <- build_mod_space_map_cpp(positions)
  expect_equal(length(result), 2)
  expect_equal(result[[1]], c(100, 200, 300))
  expect_equal(result[[2]], c(1L, 2L, 3L))
})
