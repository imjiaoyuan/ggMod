context("modkit extract calls input")

# Build a gzipped modkit extract calls file. Columns follow modkit v0.6.4;
# positions are 0-based, alignment_end is half-open (max ref_position ==
# alignment_end - 1, verified against real data).
EXTRACT_HEADER <- paste(
  "read_id", "forward_read_position", "ref_position", "chrom", "mod_strand",
  "ref_strand", "ref_mod_strand", "fw_soft_clipped_start",
  "fw_soft_clipped_end", "alignment_start", "alignment_end", "read_length",
  "call_prob", "call_code", "base_qual", "ref_kmer", "query_kmer",
  "canonical_base", "modified_primary_base", "fail", "inferred",
  "within_alignment", "flag",
  sep = "\t")

ex_row <- function(read_id, ref_pos, code, prob, can_base,
                   chrom = "chr1", strand = "+", aln = c(999L, 2000L)) {
  paste(read_id, 2L, ref_pos, chrom, "+", strand, "+", 0L, 0L,
        aln[1L], aln[2L], 23779L, prob, code, 15L, ".", "ATAAT",
        can_base, "A", "false", "false", "true", 0L, sep = "\t")
}

write_extract <- function(path, rows, header = EXTRACT_HEADER) {
  con <- gzfile(path, "wt")
  on.exit(close(con), add = TRUE)
  writeLines(c(header, rows), con)
}

ex_col_idx <- function() extract_col_idx(EXTRACT_HEADER)

test_that("extract_col_idx resolves columns by name in any order", {
  idx <- ex_col_idx()
  expect_length(idx, 11L)
  expect_equal(as.integer(idx["read_id"]), 0L)

  # Reordered + extra columns still resolve by name (modkit renames/reorders
  # across versions — the reason parsing is name-based).
  hdr2 <- paste("extra_col", EXTRACT_HEADER, "trailing", sep = "\t")
  idx2 <- extract_col_idx(hdr2)
  expect_equal(unname(idx2["read_id"]), 1L)

  expect_error(extract_col_idx("a\tb\tc"), "missing column")
})

test_that("parse_extract_calls_lines filters region/codes/bases, 0-based pos", {
  lines <- c(
    ex_row("r1", 999L, "m", 0.9, "C"),   # -> pos 1000, modified 5mC
    ex_row("r1", 1499L, "-", 0.95, "C"), # -> pos 1500, canonical (C)
    ex_row("r1", 1499L, "-", 0.95, "A"), # -> pos 1500, canonical (A)
    ex_row("r2", 5000L, "h", 0.9, "C"),  # outside region
    ex_row("r2", -1L,   "m", 0.9, "C"),  # unaligned -> dropped
    ex_row("r2", 1200L, "a", 0.85, "A")  # -> pos 1201, 6mA
  )
  df <- parse_extract_calls_lines(lines, ex_col_idx(), "chr1", 1000L, 2000L,
                                  NULL, NULL)
  expect_equal(df$pos, c(1000L, 1500L, 1500L, 1201L))
  expect_equal(df$call_code, c("m", "-", "-", "a"))
  expect_equal(df$aln_start, rep(1000L, 4L))  # alignment_start + 1
  expect_equal(df$aln_end, rep(2000L, 4L))    # half-open end doubles as 1-based

  # mod_codes filters code rows only; "-" rows are governed by canon_bases
  # (independent filters — pass both to restrict jointly)
  only_m <- parse_extract_calls_lines(lines, ex_col_idx(), "chr1", 1000L,
                                      2000L, "m", NULL)
  expect_equal(only_m$call_code[only_m$call_code != "-"], "m")
  expect_equal(sum(only_m$call_code == "-"), 2L)

  # canonical "-" rows filter on canonical_base; code rows are untouched
  # unless mod_codes is given (the filters are independent)
  c_only <- parse_extract_calls_lines(lines, ex_col_idx(), "chr1", 1000L,
                                      2000L, NULL, "A")
  dash_kept <- c_only$call_code == "-"
  expect_equal(c_only$canonical_base[dash_kept], "A")
  expect_true(all(c_only$call_code[!dash_kept] %in% c("m", "a")))

  # chrom matching is chr-prefix flexible both directions
  df2 <- parse_extract_calls_lines(lines, ex_col_idx(), "1", 1000L, 2000L,
                                   NULL, NULL)
  expect_equal(nrow(df2), 4L)
})

test_that("read_modkit_extract builds reads/meth with BAM-path semantics", {
  tf <- file.path(tempdir(), "mini_extract.txt.gz")
  write_extract(tf, c(
    ex_row("r1", 999L, "m", 0.9, "C"),
    ex_row("r1", 1499L, "-", 0.95, "C"),
    ex_row("r2", 1200L, "h", 0.5, "C"),   # ambiguous band at 0.8/0.8
    ex_row("r3", 1300L, "-", 0.6, "C"),   # ambiguous canonical
    ex_row("r4", 1400L, "a", 0.99, "A")
  ))
  on.exit(unlink(tf), add = TRUE)
  clear_extract_cache()

  x <- read_modkit_extract(tf, "chr1", 1000L, 2000L)
  expect_equal(x$n_reads, 4L)
  expect_equal(x$reads$id, c("r1", "r2", "r3", "r4"))
  expect_true(all(x$reads$start == 1000L & x$reads$end == 2000L))

  # Canonical C supports each C modification's denominator independently.
  expect_setequal(as.character(x$meth$call[x$meth$id == "r1"]),
                  c("modified", "canonical"))
  # ambiguous band (h 0.5, canonical C 0.6) is dropped, mirroring BAM
  expect_equal(as.character(x$meth$call[x$meth$id == "r2"]), character(0))
  expect_equal(as.character(x$meth$call[x$meth$id == "r3"]), character(0))
  expect_equal(as.character(x$meth$call[x$meth$id == "r4"]), "modified")
  expect_equal(x$reads$n_mods[x$reads$id == "r1"], 4L)
})

test_that("read_modkit_extract keep_ambiguous keeps the band rows", {
  tf <- file.path(tempdir(), "mini_extract_amb.txt.gz")
  write_extract(tf, c(
    ex_row("r1", 999L, "m", 0.9, "C"),
    ex_row("r1", 1499L, "-", 0.95, "C"),
    ex_row("r2", 1200L, "h", 0.5, "C"),   # ambiguous band at 0.8/0.8
    ex_row("r3", 1300L, "-", 0.6, "C"),   # ambiguous canonical
    ex_row("r4", 1400L, "a", 0.99, "A")
  ))
  on.exit(unlink(tf), add = TRUE)
  clear_extract_cache()

  x <- read_modkit_extract(tf, "chr1", 1000L, 2000L, keep_ambiguous = TRUE)
  # r2's band row survives as an explicit ambiguous call with resolved name
  expect_equal(as.character(x$meth$call[x$meth$id == "r2"]), "ambiguous")
  expect_equal(as.character(x$meth$mod_name[x$meth$id == "r2"]), "5hmC")
  # dash rows below can_thresh are dropped in both modes, never ambiguous
  expect_equal(as.character(x$meth$call[x$meth$id == "r3"]), character(0))
  # unambiguous rows unchanged
  expect_setequal(as.character(x$meth$call[x$meth$id == "r1"]),
                  c("modified", "canonical"))
  expect_equal(as.character(x$meth$call[x$meth$id == "r4"]), "modified")
})

test_that("extract canonical probabilities survive per-mod reclassification", {
  tf <- tempfile(fileext = ".txt.gz")
  on.exit(unlink(tf), add = TRUE)
  write_extract(tf, c(
    ex_row("r1", 1000L, "a", 0.9, "A"),
    ex_row("r1", 1100L, "-", 0.99, "A"),
    ex_row("r1", 1200L, "m", 0.9, "C"),
    ex_row("r1", 1300L, "-", 0.95, "C"),
    ex_row("r1", 1400L, "h", 0.9, "C")
  ))
  x <- read_modkit_extract(tf, "chr1", 1000L, 2000L, cache = FALSE)
  expect_equal(x$meth$probability[x$meth$call == "canonical"],
               c(0.01, 0.05, 0.1, 0.1, 0.05))
  thresholds <- c("6mA" = 0.8, "5hmC" = 0.8, "5mC" = 0.8)
  recoded <- recode_calls_by_mod(x$meth, thresholds, thresholds, FALSE)
  expect_equal(recoded$call, x$meth$call)

  # Exercise plot_locus's reader and finalizer together, including smooth
  # aggregates. Equal named thresholds must agree with scalar thresholds.
  plot_counts <- function(mt, ct) {
    messages <- character()
    p <- withCallingHandlers(
      plot_locus(extract_files = tf, region = "chr1:1000-2000",
        mods = names(thresholds), meth_thresh = mt, can_thresh = ct,
        show_canonical = FALSE, show_gene_panel = FALSE),
      message = function(m) {
        messages <<- c(messages, conditionMessage(m))
        invokeRestart("muffleMessage")
      })
    expect_s3_class(p, "ggplot")
    messages <- unlist(strsplit(messages, "\n", fixed = TRUE))
    messages[grepl("modified marks", messages, fixed = TRUE)]
  }
  scalar <- plot_counts(0.8, 0.8)
  expect_length(scalar, 3L)
  expect_equal(plot_counts(thresholds, thresholds), scalar)

  # A stricter C threshold must not discard an A canonical row accepted by
  # its own threshold during the initial broad read.
  strict_c <- c("6mA" = 0.8, "5hmC" = 0.99, "5mC" = 0.99)
  counts <- plot_counts(thresholds, strict_c)
  expect_true(any(grepl("1 6mA canonical marks", counts, fixed = TRUE)))
  expect_true(any(grepl("0 5mC canonical marks", counts, fixed = TRUE)))
})

test_that("canonical and competing rows support every matching mod independently", {
  tf <- file.path(tempdir(), "mini_extract2.txt.gz")
  write_extract(tf, c(
    ex_row("r1", 999L, "m", 0.9, "C"),
    ex_row("r1", 1200L, "h", 0.9, "C"),
    ex_row("r1", 1499L, "-", 0.99, "C"),
    ex_row("r2", 1000L, "a", 0.9, "A"),
    ex_row("r2", 1300L, "-", 0.99, "A")   # canonical A -> 6mA only
  ))
  on.exit(unlink(tf), add = TRUE)
  clear_extract_cache()

  x <- read_modkit_extract(tf, "chr1", 1000L, 2000L)
  can <- x$meth[x$meth$call == "canonical", ]
  expect_setequal(can$mod_name[can$pos == 1500L], c("5mC", "5hmC"))
  expect_equal(can$mod_name[can$pos == 1301L], "6mA")

  # mods filter restricts both the code rows and the canonical expansion
  y <- read_modkit_extract(tf, "chr1", 1000L, 2000L, mods = "5mC")
  cany <- y$meth[y$meth$call == "canonical" & y$meth$pos == 1500L, ]
  expect_equal(cany$mod_name, "5mC")
  expect_false("6mA" %in% y$meth$mod_name)
  subset <- x$meth[x$meth$mod_name == "5mC", ]
  rownames(subset) <- NULL
  expect_equal(y$meth, subset)
  expect_true(any(can$pos == 1000L & can$mod_name == "5hmC"))
  expect_true(any(can$pos == 1201L & can$mod_name == "5mC"))
  expect_false(anyDuplicated(x$meth[, c("id", "pos", "mod_name")]) > 0L)
})

test_that("mods with no winning calls retain their negative evidence", {
  tf <- tempfile(fileext = ".txt.gz")
  on.exit(unlink(tf), add = TRUE)
  write_extract(tf, c(ex_row("r1", 1000L, "m", 0.95, "C"),
                      ex_row("r1", 1100L, "-", 0.99, "C")))
  x <- read_modkit_extract(tf, "chr1", 1000L, 2000L, mods = "5hmC", cache = FALSE)
  expect_equal(x$meth$mod_name, rep("5hmC", 2L))
  expect_true(all(x$meth$call == "canonical"))
  expect_equal(x$meth$probability, c(0.05, 0.01))
  y <- read_modkit_extract(tf, "chr1", 1000L, 2000L, mods = c("5hmC", "5mC"),
    meth_thresh = c("5hmC" = 0.01, "5mC" = 0.8),
    can_thresh = c("5hmC" = 0.8, "5mC" = 0.8), cache = FALSE)
  expect_true(all(y$meth$call[y$meth$mod_name == "5hmC"] == "canonical"))
  expect_message(plot_locus(extract_files = tf, region = "chr1:1000-2000",
    mods = c("5hmC", "5mC"), meth_thresh = c("5hmC" = 0.01, "5mC" = 0.8),
    can_thresh = c("5hmC" = 0.8, "5mC" = 0.8)),
    "0 5hmC modified marks, 2 5hmC canonical marks")
})

test_that("extract ChEBI aliases share the same modification denominator", {
  tf <- tempfile(fileext = ".txt.gz")
  on.exit(unlink(tf), add = TRUE)
  write_extract(tf, c(ex_row("r1", 1000L, "27551", 0.95, "C"),
                      ex_row("r1", 1100L, "m", 0.95, "C"),
                      ex_row("r1", 1200L, "-", 0.99, "C")))
  x <- read_modkit_extract(tf, "chr1", 1000L, 2000L, mods = "5mC", cache = FALSE)
  expect_equal(x$meth$call, c("modified", "modified", "canonical"))
  expect_true(all(x$meth$mod_code == "m"))
})

test_that("scan_extract_file streams from disk and matches the line parser", {
  tf <- file.path(tempdir(), "mini_extract3.txt.gz")
  # Deliberately reordered header: the C scanner must resolve by name too.
  hdr <- paste("junk", EXTRACT_HEADER, sep = "\t")
  mk <- function(...) paste("junkval", ex_row(...), sep = "\t")
  write_extract(tf, c(
    mk("r1", 999L, "m", 0.9, "C"),
    mk("r1", 1499L, "-", 0.95, "C"),
    mk("r2", 1200L, "a", 0.85, "A"),
    mk("r2", 9000L, "m", 0.9, "C")   # past region
  ), header = hdr)
  on.exit(unlink(tf), add = TRUE)

  a <- scan_extract_file(tf, EXTRACT_FIELDS, "chr1", 1000L, 2000L, NULL, NULL)
  b <- parse_extract_calls_lines(
    c(mk("r1", 999L, "m", 0.9, "C"), mk("r1", 1499L, "-", 0.95, "C"),
      mk("r2", 1200L, "a", 0.85, "A")),
    extract_col_idx(hdr), "chr1", 1000L, 2000L, NULL, NULL)
  expect_equal(a$pos, b$pos)
  expect_equal(a$call_code, b$call_code)
  expect_equal(a$call_prob, b$call_prob)
})

test_that("extract scans retain later region rows in out-of-order blocks", {
  tf <- tempfile(fileext = ".txt.gz")
  on.exit(unlink(tf), add = TRUE)
  rows <- c(
    ex_row("past", 9000L, "m", 0.9, "C", aln = c(8999L, 10000L)),
    ex_row("inside1", 1200L, "m", 0.9, "C"),
    ex_row("past2", 8000L, "m", 0.9, "C", aln = c(7999L, 9000L)),
    ex_row("other", 1300L, "m", 0.9, "C", chrom = "chr2"),
    ex_row("inside2", 1400L, "m", 0.9, "C", chrom = "1")
  )
  write_extract(tf, rows)
  expected <- parse_extract_calls_lines(rows, ex_col_idx(), "chr1", 1000L,
                                        2000L, NULL, NULL)
  scanned <- scan_extract_file(tf, EXTRACT_FIELDS, "chr1", 1000L, 2000L,
                               NULL, NULL)
  expect_equal(scanned, expected)
  x <- read_modkit_extract(tf, "chr1", 1000L, 2000L, mods = "5mC", cache = FALSE)
  expect_equal(x$n_reads, 2L)
  expect_equal(x$meth$id, c("inside1", "inside2"))
  expect_equal(x$meth$pos, c(1201L, 1401L))
})

test_that("read_modkit_extract caches per file+region and clears", {
  tf <- file.path(tempdir(), "mini_extract4.txt.gz")
  write_extract(tf, ex_row("r1", 999L, "m", 0.9, "C"))
  on.exit(unlink(tf), add = TRUE)
  clear_extract_cache()

  x1 <- read_modkit_extract(tf, "chr1", 1000L, 2000L)
  expect_true(exists(paste(tf, "chr1", 1000L, 2000L, sep = "\t"),
                     envir = extract_cache))
  x2 <- read_modkit_extract(tf, "chr1", 1000L, 2000L, mods = "5mC")
  expect_equal(x1$n_reads, x2$n_reads)
  clear_extract_cache()
  expect_length(ls(extract_cache), 0L)

  # empty region -> valid empty structure
  e <- read_modkit_extract(tf, "chr1", 5000L, 6000L)
  expect_equal(e$n_reads, 0L)
  expect_equal(nrow(e$reads), 0L)
  expect_equal(nrow(e$meth), 0L)
  expect_error(read_modkit_extract("nope.gz", "chr1", 1L, 2L), "not found")
})

test_that("plot_locus extract input: alone and paired with bedMethyl", {
  skip_if_not_installed("ggplot2")
  tf <- file.path(tempdir(), "mini_extract5.txt.gz")
  write_extract(tf, c(
    ex_row("r1", 999L, "m", 0.9, "C"),
    ex_row("r1", 1499L, "-", 0.95, "C"),
    ex_row("r2", 1000L, "m", 0.9, "C"),
    ex_row("r2", 1250L, "h", 0.9, "C"),
    ex_row("r2", 1600L, "-", 0.95, "C")
  ))
  on.exit(unlink(tf), add = TRUE)
  clear_extract_cache()

  p <- plot_locus(extract_files = tf, region = "chr1:1000-2000",
                  mods = "5mC", bam_labels = "s1")
  expect_s3_class(p, "ggplot")

  # conflict with BAM-level sources
  expect_error(plot_locus(extract_files = tf, bam_files = tf,
                          region = "chr1:1000-2000"),
               "cannot be combined")

  # paired lengths must match
  bm <- file.path(tempdir(), "mini.bedmethyl.gz")
  hdr <- paste0("#chrom\tchromStart\tchromEnd\tname\tscore\tstrand\t",
                "thickStart\tthickEnd\tcolor\tvalid_coverage\t",
                "percent_modified\tcount_modified\tcount_canonical\t",
                "count_other_mod\tcount_delete\tcount_fail\tcount_diff\t",
                "count_nocall")
  con <- gzfile(bm, "wt"); writeLines(c(hdr,
    "chr1\t999\t1000\tm\t10\t+\t999\t1000\t255,0,0\t10\t80.00\t8\t2\t0\t0\t0\t0\t0"),
    con); close(con)
  on.exit(unlink(bm), add = TRUE)
  expect_error(plot_locus(bedmethyl_files = c(bm, bm, bm),
                          extract_files = c(tf, tf), region = "chr1:1000-2000"),
               "length 1 or match")
  # single extract file recycles across both bedMethyl samples
  p2 <- plot_locus(bedmethyl_files = c(bm, bm), extract_files = tf,
                   region = "chr1:1000-2000", mods = "5mC")
  expect_s3_class(p2, "ggplot")

  # multi-mod paired: mod-lane expansion renames labels to mod names — the
  # bedMethyl smooth track must be remapped too or its lines silently vanish
  p3 <- plot_locus(bedmethyl_files = bm, extract_files = tf,
                   region = "chr1:1000-2000", mods = c("5mC", "5hmC"))
  n_lines <- sum(vapply(p3$layers, function(l) inherits(l$geom, "GeomLine"),
                        logical(1)))
  expect_gte(n_lines, 1L)
})

test_that("CLI parses --extractCalls and rejects conflicting inputs", {
  specs <- locus_specs()
  expect_true(any(vapply(specs, function(s) identical(s$dest, "extract_files"),
                         logical(1))))

  opt <- parse_flag_args(
    c("--extractCalls", "a.txt.gz,b.txt.gz", "--mods", "5mC"), specs)
  expect_equal(opt$extract_files, c("a.txt.gz", "b.txt.gz"))

  # the region must precede the first flag (positional-prefix scan)
  expect_error(
    parse_locus_args(c("chr1:1000-2000", "--extractCalls", "a.txt.gz",
                       "--bams", "x.bam")),
    "cannot be combined")
  expect_error(
    parse_locus_args(c("chr1:1000-2000")),
    "No input provided")
})

# End-to-end semantics gate on real modkit output: the per-position fraction
# derived from extract calls must track the pileup percent_modified (the two
# modkit commands summarise the same BAM).
test_that("extract-derived fractions match pileup percent_modified", {
  ex <- "../../test/mouse/modkit_extract_calls/Mouse_NC_dorado_5mC_5hmC_6mA_model_interest_genes_modkit_extract_calls_txt.gz"
  bm <- "../../test/mouse/modkit_pileup/Mouse_NC_dorado_5mC_5hmC_6mA_model_interest_genes_modkit_pileup_bedMethyl.gz"
  skip_if(!file.exists(ex) || !file.exists(bm))
  clear_extract_cache(); clear_bedmethyl_cache()

  meth <- read_modkit_extract(ex, "chr16", 23885000L, 23890000L,
                              mods = "5mC")$meth
  bed <- read_bedmethyl(bm, "chr16", 23885000L, 23890000L, mods = "5mC")
  keep <- meth$call != "ambiguous"
  agg <- table(meth$pos[keep], meth$call[keep])
  frac <- agg[, "modified"] / (agg[, "modified"] + agg[, "canonical"])
  pos <- as.integer(rownames(agg))
  pu <- bed$meth_frac[match(pos, bed$pos)]
  ok <- !is.na(pu)
  expect_gt(sum(ok), 500L)
  # read_modkit_extract drops implicit-canonical rows (MM tag "." placeholders)
  # so its per-position fraction is over real calls only, while modkit pileup
  # keeps implicit canonical in the denominator - hence a level shift but a
  # still-strong correlation (the modified calls agree exactly).
  expect_gt(cor(frac[ok], pu[ok]), 0.90)
  expect_lt(mean(abs(frac[ok] - pu[ok])), 0.15)
})
