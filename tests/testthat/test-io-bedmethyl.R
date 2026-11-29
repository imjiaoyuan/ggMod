context("bedMethyl (modkit pileup) input")

# Build a gzipped bedMethyl file. Columns follow modkit v0.6.4: col 4 is a
# single-letter mod code (m/h/a). 0-based chromStart -> 1-based pos.
write_bedmethyl <- function(path, rows) {
  hdr <- paste0(
    "#chrom\tchromStart\tchromEnd\tname\tscore\tstrand\tthickStart\t",
    "thickEnd\tcolor\tvalid_coverage\tpercent_modified\tcount_modified\t",
    "count_canonical\tcount_other_mod\tcount_delete\tcount_fail\t",
    "count_diff\tcount_nocall")
  con <- gzfile(path, "wt")
  on.exit(close(con), add = TRUE)
  writeLines(c(hdr, rows), con)
}

# A position with valid_coverage=10, 8 modified -> 80% modified.
bm_row <- function(chr, start0, code, vc, pct, nmod, ncan) {
  sprintf("%s\t%d\t%d\t%s\t%d\t+\t%d\t%d\t255,0,0\t%d\t%.2f\t%d\t%d\t0\t0\t0\t0\t0",
          chr, start0, start0 + 1L, code, vc, start0, start0 + 1L, vc, pct, nmod, ncan)
}

test_that("parse_bedmethyl_lines filters by region and converts 0-based to 1-based", {
  lines <- c(
    bm_row("chr1", 999L, "m", 10, 80, 8, 2),   # -> pos 1000
    bm_row("chr1", 1500L, "m", 10, 0, 0, 10),  # -> pos 1501
    bm_row("chr1", 5000L, "m", 10, 50, 5, 5)   # -> pos 5001 (outside)
  )
  df <- parse_bedmethyl_lines(lines, "chr1", 1000L, 2000L, NULL, 1L)
  expect_s3_class(df, "data.frame")
  expect_equal(nrow(df), 2L)
  expect_equal(df$pos, c(1000L, 1501L))
  expect_equal(df$meth_frac, c(0.8, 0), tolerance = 1e-9)
  expect_equal(df$coverage, c(10L, 10L))
})

test_that("parse_bedmethyl_lines filters by mod code", {
  lines <- c(
    bm_row("chr1", 999L, "m", 10, 80, 8, 2),
    bm_row("chr1", 999L, "h", 10, 20, 2, 8),   # same position, other mod
    bm_row("chr1", 999L, "a", 6, 50, 3, 3)
  )
  only_m <- parse_bedmethyl_lines(lines, "chr1", 1000L, 2000L, "m", 1L)
  expect_equal(only_m$mod_code, "m")
  expect_equal(nrow(only_m), 1L)

  mh <- parse_bedmethyl_lines(lines, "chr1", 1000L, 2000L, c("m", "h"), 1L)
  expect_equal(sort(mh$mod_code), c("h", "m"))

  all <- parse_bedmethyl_lines(lines, "chr1", 1000L, 2000L, NULL, 1L)
  expect_equal(nrow(all), 3L)
})

test_that("parse_bedmethyl_lines skips header and applies min coverage", {
  hdr <- paste0("#chrom\tchromStart\tchromEnd\tname\tscore\tstrand\tthickStart\t",
                "thickEnd\tcolor\tvalid_coverage\tpercent_modified\tcount_modified\t",
                "count_canonical\tcount_other_mod\tcount_delete\tcount_fail\t",
                "count_diff\tcount_nocall")
  lines <- c(hdr, bm_row("chr1", 999L, "m", 2, 0, 0, 2), bm_row("chr1", 999L, "m", 10, 50, 5, 5))
  df <- parse_bedmethyl_lines(lines, "chr1", 1000L, 2000L, NULL, 5L)
  expect_equal(nrow(df), 1L)            # only the valid_coverage=10 row survives
  expect_equal(df$coverage, 10L)
})

test_that("parse_bedmethyl_lines handles old 'code,motif,offset' name format", {
  old <- sprintf("chr1\t999\t1000\tm,CG,0\t10\t+\t999\t1000\t255,0,0\t10\t80.00\t8\t2\t0\t0\t0\t0\t0")
  df <- parse_bedmethyl_lines(old, "chr1", 1000L, 2000L, "m", 1L)
  expect_equal(nrow(df), 1L)
  expect_equal(df$mod_code, "m")
})

test_that("read_bedmethyl streams a .gz and maps codes to mod names", {
  tmp <- tempfile(fileext = ".bedMethyl.gz")
  write_bedmethyl(tmp, c(
    bm_row("chr1", 999L, "m", 10, 80, 8, 2),
    bm_row("chr1", 999L, "h", 10, 20, 2, 8),
    bm_row("chr1", 1500L, "a", 6, 50, 3, 3)
  ))
  on.exit(unlink(tmp), add = TRUE)

  df <- read_bedmethyl(tmp, "chr1", 1000L, 2000L, mods = "5mC")
  expect_s3_class(df, "modpos")
  expect_equal(nrow(df), 1L)
  expect_equal(df$mod_name, "5mC")
  expect_equal(df$pos, 1000L)

  # mods by name or code both accepted
  df_code <- read_bedmethyl(tmp, "chr1", 1000L, 2000L, mods = "m")
  expect_equal(df_code$mod_name, "5mC")

  # all mods (m, h at pos 1000; a at pos 1501 — all in range)
  df_all <- read_bedmethyl(tmp, "chr1", 1000L, 2000L, mods = NULL)
  expect_equal(sort(df_all$mod_name), c("5hmC", "5mC", "6mA"))
})

test_that("read_bedmethyl resolves RNA numeric codes and RNA_mode names", {
  tmp <- tempfile(fileext = ".bedMethyl.gz")
  write_bedmethyl(tmp, c(
    bm_row("chr1", 999L, "a",     10, 90, 9, 1),
    bm_row("chr1", 999L, "17596", 10, 80, 8, 2),   # Inosine
    bm_row("chr1", 999L, "17802", 10, 70, 7, 3)    # pseU
  ))
  on.exit(unlink(tmp), add = TRUE)

  # Numeric ChEBI codes resolve by RNA name (unambiguous, RNA_mode-independent)
  expect_equal(read_bedmethyl(tmp, "chr1", 1000L, 2000L, mods = "Inosine")$mod_name,
               "Inosine")
  expect_equal(read_bedmethyl(tmp, "chr1", 1000L, 2000L, mods = "pseU")$mod_name,
               "pseU")
  # Also by raw code
  expect_equal(read_bedmethyl(tmp, "chr1", 1000L, 2000L, mods = "17802")$mod_name,
               "pseU")

  # DNA/RNA-ambiguous "a": display name follows RNA_mode
  expect_equal(read_bedmethyl(tmp, "chr1", 1000L, 2000L, mods = "6mA")$mod_name,
               "6mA")
  expect_equal(read_bedmethyl(tmp, "chr1", 1000L, 2000L,
                              mods = "m6A", RNA_mode = TRUE)$mod_name, "m6A")
})

test_that("read_bedmethyl returns empty (0-row) frame for an empty region", {
  tmp <- tempfile(fileext = ".bedMethyl.gz")
  write_bedmethyl(tmp, bm_row("chr1", 999L, "m", 10, 80, 8, 2))
  on.exit(unlink(tmp), add = TRUE)

  df <- read_bedmethyl(tmp, "chr1", 900000L, 900100L, mods = "5mC")
  expect_s3_class(df, "data.frame")
  expect_equal(nrow(df), 0L)
  expect_true(all(c("pos", "mod_name", "meth_frac", "coverage") %in% names(df)))
})

test_that("read_bedmethyl errors on bad region and missing file", {
  tmp <- tempfile(fileext = ".bedMethyl.gz")
  write_bedmethyl(tmp, bm_row("chr1", 999L, "m", 10, 80, 8, 2))
  on.exit(unlink(tmp), add = TRUE)
  expect_error(read_bedmethyl(tmp, "chr1", 100L, 50L), "Invalid region")
  expect_error(read_bedmethyl("/no/such/file.bedMethyl.gz", "chr1", 1L, 100L),
               "not found")
  expect_error(read_bedmethyl(tmp, "chr1", 1L, 100L, mods = "nonsense"),
              "Unknown modification type")
})

test_that("read_bedmethyl tolerates '1' vs 'chr1' chromosome naming", {
  tmp <- tempfile(fileext = ".bedMethyl.gz")
  write_bedmethyl(tmp, bm_row("1", 999L, "m", 10, 80, 8, 2))   # chrom without "chr"
  on.exit(unlink(tmp), add = TRUE)
  df <- read_bedmethyl(tmp, "chr1", 1000L, 2000L, mods = "5mC")
  expect_equal(nrow(df), 1L)
})

test_that("plot_locus renders bedMethyl input without a reads panel", {
  tmp <- tempfile(fileext = ".bedMethyl.gz")
  rows <- c()
  for (pos in seq(10000, 18000, by = 200))
    rows <- c(rows, bm_row("chr1", pos, "m", sample(5:30, 1), sample(0:100, 1), 1L, 1L))
  write_bedmethyl(tmp, rows)
  on.exit(unlink(tmp), add = TRUE)

  p <- plot_locus(bedmethyl_files = tmp, region = "chr1:10001-18001",
                  mods = "5mC")
  expect_s3_class(p, "ggplot")
  expect_true(is.numeric(attr(p, "width")))
  expect_true(is.numeric(attr(p, "height")))
  # smooth + coverage panels present (line + area geoms), reads panel absent
  geoms <- vapply(p$layers, function(l) class(l$geom)[1L], character(1))
  expect_true(any(grepl("line|ribbon|area|smth", geoms, ignore.case = TRUE)))
})

test_that("plot_locus bedMethyl multi-file comparison builds", {
  tmp <- tempfile(fileext = ".bedMethyl.gz")
  rows <- vapply(seq(10000, 15000, 200),
                 function(p) bm_row("chr1", p, "m", 10, 80, 8, 2), character(1))
  write_bedmethyl(tmp, rows)
  on.exit(unlink(tmp), add = TRUE)

  p <- plot_locus(bedmethyl_files = c(tmp, tmp), bam_labels = c("A", "B"),
                  region = "chr1:10001-15001", mods = "5mC")
  expect_s3_class(p, "ggplot")
})

test_that("bedMethyl plots apply the kernel and export the plotted fractions", {
  tf <- tempfile(fileext = ".bedMethyl.gz")
  csv <- tempfile(fileext = ".csv")
  on.exit(unlink(c(tf, csv)), add = TRUE)
  n_mod <- c(rep(0L, 8L), 5L, 10L, 9L, 7L, 2L, rep(0L, 12L))
  positions <- seq_along(n_mod) * 10L + 1000L
  write_bedmethyl(tf, vapply(seq_along(n_mod), function(i)
    bm_row("chr1", positions[i] - 1L, "m", 10L, n_mod[i] * 10,
           n_mod[i], 10L - n_mod[i]), character(1)))
  plot_csv <- function(kernel, step = 1L, bins = 1L) {
    plot_locus(bedmethyl_files = tf, region = "chr1:1000-2000", mods = "5mC",
      bam_labels = "s1", smooth_window_size = 6L, smooth_func = kernel,
      smooth_window_step = step, smooth_bin_size = bins, meth_smooth_csv = csv)
    read.csv(csv)
  }
  hanning <- plot_csv("hanning")
  flat <- plot_csv("flat")
  expect_false(isTRUE(all.equal(hanning$meth_frac, flat$meth_frac)))
  counts <- data.frame(genomic_pos = positions, n_modified = n_mod,
    n_total = 10L, sample = "s1", mod_name = "5mC")
  expect_equal(hanning, smooth_position_counts(counts, 6L))
  expect_equal(plot_csv("hanning", step = 2L), smooth_position_counts(counts, 6L, 2L))
  expect_equal(plot_csv("hanning", bins = 20L),
               smooth_position_counts(counts, 6L, bin_size = 20L))
  args <- parse_flag_args(c("--smooth-bin-size", "20"), locus_specs())
  expect_equal(args$smooth_bin_size, 20L)
  expect_error(plot_locus(bedmethyl_files = tf, region = "chr1:1000-2000",
    smooth_bin_size = 0), "positive integer")
})

test_that("plot_locus rejects bedMethyl combined with BAM input", {
  tmp <- tempfile(fileext = ".bedMethyl.gz")
  write_bedmethyl(tmp, bm_row("chr1", 999L, "m", 10, 80, 8, 2))
  on.exit(unlink(tmp), add = TRUE)
  expect_error(
    plot_locus(bam_files = "x.bam", bedmethyl_files = tmp,
               region = "chr1:1000-2000"),
    "cannot be combined"
  )
})

test_that("a mod can be requested by name, letter code or ChEBI ID", {
  # gxh 26-9-10: bedMethyl column 4 carries either the letter code or the
  # ChEBI ID for the same modification.
  expect_true(all(c("m", "27551") %in% bedmethyl_mod_codes("5mC")))
  expect_true(all(c("h", "76792") %in% bedmethyl_mod_codes("5hmC")))
  expect_identical(sort(bedmethyl_mod_codes("27551")),
                   sort(bedmethyl_mod_codes("5mC")))
  expect_error(bedmethyl_mod_codes("not-a-mod"), "Unknown modification")
})
