context("AG substitution BAM I/O")

test_that("read_ag_bam errors on non-existent file", {
  expect_error(
    read_ag_bam("/nonexistent/file.bam"),
    "BAM file not found"
  )
})

test_that("read_ag_bam accepts optional parameters", {
  expect_error(
    read_ag_bam("/nonexistent/file.bam", chroms = "chrM", region = "chrM:1-100",
                max_reads = 100, meth_thresh = 0.7, can_thresh = 0.9,
                min_qual = 20, keep_ambiguous = TRUE, verbose = FALSE),
    "BAM file not found"
  )
})

test_that("parse_ag_bam_chunk handles empty chunk", {
  chunk <- list(
    qname = character(0), seq = character(0), qual = list(),
    cigar = character(0), pos = integer(0), flag = integer(0)
  )
  result <- parse_ag_bam_chunk(chunk, meth_thresh = 0.8,
                               can_thresh = 0.8, min_qual = 0)
  expect_s3_class(result, "data.frame")
  expect_equal(nrow(result), 0)
})

# --- A/G calls on reference adenines (MD tag against the CIGAR) ---

# The synthetic reads below all align to a run of reference A (forward) or
# reference T (reverse). The MD string supplies the reference base; the query
# base gives the state.
make_ag_chunk <- function(seqs, mds, starts = rep(1L, length(seqs)),
                          cigars = paste0(nchar(seqs), "M"),
                          flags = rep(0L, length(seqs))) {
  quals <- lapply(nchar(seqs), function(L) as.raw(rep(40L, L)))
  list(
    qname = paste0("read", seq_along(seqs)),
    seq   = seqs, qual = quals, cigar = cigars,
    pos   = starts, flag = flags,
    tag   = list(MD = mds)
  )
}

test_that("forward molecules call 6mA on the reference adenines", {
  # 4M over ref AAAA. Read AAAA (MD "4"): every adenine is unconverted -> 6mA.
  # Read GAGA (MD "0A0A0A0A"): the G-position adenines converted -> canonical.
  # The BAM flag says nothing about the substitution strand, so both are "+".
  chunk <- make_ag_chunk(
    seqs  = c("AAAA", "GAGA"),
    mds   = c("4", "0A0A0A0A"),
    flags = c(0L, 16L)
  )
  res <- parse_ag_bam_chunk(chunk)
  expect_equal(nrow(res), 8)
  expect_true(all(res$mod_name == "6mA"))
  expect_true(all(res$mod_code == "a"))
  expect_true(all(res$strand == "+"))
  expect_equal(res$call[res$id == "read1"], rep("modified", 4))
  expect_equal(res$call[res$id == "read2"], c("canonical", "modified",
                                              "canonical", "modified"))
  expect_equal(res$read_pos[res$id == "read2"], c(1L, 2L, 3L, 4L))
})

test_that("reverse molecules call on their own reference T thymines", {
  # 4M over ref TTTT. Read TCTT (MD "0T0T0T0T"): the C-position thymines
  # converted (bottom-strand cytosine unmethylated) -> canonical, strand "-".
  # Two conversions out of four make the read the minor (reverse) class.
  chunk <- make_ag_chunk(seqs = "TCTT", mds = "0T0T0T0T")
  res <- parse_ag_bam_chunk(chunk)
  expect_equal(nrow(res), 4)
  expect_true(all(res$strand == "-"))
  expect_equal(res$call, c("modified", "canonical", "modified", "modified"))
  expect_equal(res$read_pos, 1:4)
})

test_that("the substitution direction is decided per read", {
  # One file, two molecules: a forward A->G read and a reverse T->C read must
  # each be scored on their own base, even though both carry flag 0.
  chunk <- make_ag_chunk(
    seqs = c("AAAA", "TCTT"),
    mds  = c("4", "0T0T0T0T")
  )
  res <- parse_ag_bam_chunk(chunk)
  expect_equal(res$strand[res$id == "read1"], rep("+", 4))
  expect_equal(res$strand[res$id == "read2"], rep("-", 4))
})

test_that("AG calls skip reads without an MD tag", {
  chunk <- make_ag_chunk(seqs = "AAAA", mds = NA_character_)
  expect_equal(nrow(parse_ag_bam_chunk(chunk)), 0)  # per-read NA: no warning
  no_md <- make_ag_chunk(seqs = "AAAA", mds = "4")
  no_md$tag <- list()
  expect_warning(res <- parse_ag_bam_chunk(no_md), "no MD tag")
  expect_equal(nrow(res), 0)
})

test_that("AG calls respect an indel after the adenine", {
  # ref A A A A, read deletes one A (2M1D1M): the deletion shifts the reference
  # coordinate so the surviving adenines still map to their true positions.
  chunk <- make_ag_chunk(seqs = "AAA", mds = "2^A1", cigars = "2M1D1M")
  res <- parse_ag_bam_chunk(chunk)
  expect_equal(res$pos, c(1L, 2L, 4L))
})

test_that("AG calls honour the base-quality filter", {
  chunk <- make_ag_chunk(seqs = "AAAA", mds = "4")
  chunk$qual <- list(as.raw(c(40L, 5L, 40L, 40L)))
  res <- parse_ag_bam_chunk(chunk, min_qual = 20)
  expect_equal(res$read_pos, c(1L, 3L, 4L))
})
