context("CT substitution BAM I/O")

test_that("read_ct_bam errors on non-existent file", {
  expect_error(
    read_ct_bam("/nonexistent/file.bam"),
    "BAM file not found"
  )
})

test_that("read_ct_bam accepts optional parameters", {
  expect_error(
    read_ct_bam("/nonexistent/file.bam", chroms = "chr1",
                max_reads = 100, meth_thresh = 0.7, can_thresh = 0.9,
                min_qual = 20, keep_ambiguous = TRUE, verbose = FALSE),
    "BAM file not found"
  )
})

test_that("parse_ct_bam_chunk handles empty chunk", {
  chunk <- list(
    qname = character(0), seq = character(0), qual = list(),
    cigar = character(0), pos = integer(0), flag = integer(0)
  )
  result <- parse_ct_bam_chunk(chunk, meth_thresh = 0.8,
                                can_thresh = 0.8, min_qual = 0)
  expect_s3_class(result, "data.frame")
  expect_equal(nrow(result), 0)
})

# --- reference-based CpG identification (mirrors  bs_parse_mm) ---

# Fixed reference used by the synthetic chunks below:
#   chr1:100-104 = T A C G C  -> the only CpG is the C at 102 (G at 103).
make_ct_chunk <- function(seqs, mds, starts = rep(100L, length(seqs)),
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

test_that("CT calls are restricted to reference CpG dinucleotides", {
  # perfect-match read: C at the CpG -> modified
  # T at the CpG (MD \"2C2\", i.e. the reference there is C) -> canonical
  # G at the CpG (SNP/error, MD \"2C2\") -> not a bisulfite signal, skipped
  chunk <- make_ct_chunk(
    seqs  = c("TACGC", "TATGC", "TAGGC"),
    mds   = c("5", "2C2", "2C2"),
    flags = c(0L, 0L, 16L)
  )
  res <- parse_ct_bam_chunk(chunk)
  expect_equal(nrow(res), 2)
  expect_setequal(res$pos, c(102L, 102L))          # only the true CpG C
  expect_setequal(res$call, c("modified", "canonical"))
  expect_equal(res$probability[res$call == "modified"], 1, tolerance = 1e-3)
  expect_lt(res$probability[res$call == "canonical"], 0.01)
  expect_equal(res$read_pos[res$call == "modified"], 3L)
})

test_that("a read C followed by G is not a call unless the reference is a CpG", {
  # ref T G C G C: the read starts C-G, but the reference has T there, so the
  # old reference-free rule would have made a spurious call at 100
  chunk <- make_ct_chunk(seqs = "CGCGC", mds = "0T4")
  res <- parse_ct_bam_chunk(chunk)
  expect_equal(nrow(res), 1)
  expect_equal(res$pos, 102L)
})

test_that("CT calls skip reads without an MD tag", {
  chunk <- make_ct_chunk(seqs = "TACGC", mds = NA_character_)
  expect_equal(nrow(parse_ct_bam_chunk(chunk)), 0)  # per-read NA: no warning
  no_md <- make_ct_chunk(seqs = "TACGC", mds = "5")
  no_md$tag <- list()
  expect_warning(res <- parse_ct_bam_chunk(no_md), "no MD tag")
  expect_equal(nrow(res), 0)
})

test_that("CT calls respect an indel between the C and the G", {
  # ref T A C G C, read deletes the G (3M1D2M: T A C + C): the C has no
  # reference G immediately 3' of it, so it is not a CpG
  chunk <- make_ct_chunk(seqs = "TACC", mds = "3^G1", cigars = "3M1D2M")
  expect_equal(nrow(parse_ct_bam_chunk(chunk)), 0)
})

CT_BAM <- "../../test/human/dna_bam/NA12878.EMSEQ.GAPDH.bam"

# Independent R decoding of CIGAR + MD into reference bases, used to verify the
# C implementation: a 1-based reference position -> reference base map.
ref_bases_from_md <- function(cigar, md, seq, ref_start) {
  sq <- strsplit(seq, "")[[1]]
  ops <- unlist(regmatches(cigar, gregexpr("[0-9]+[MIDNSHP=X]", cigar)))
  len <- as.integer(sub("[MIDNSHP=X]$", "", ops))
  op <- sub("^[0-9]+", "", ops)
  ch <- strsplit(md, "")[[1]]
  md_i <- 1L; run <- 0L; q <- 0L; r <- ref_start
  out_r <- integer(0); out_b <- character(0)

  next_ref <- function(query_base) {          # lazy MD run consumption
    repeat {
      if (run > 0L) { run <<- run - 1L; return(query_base) }
      if (md_i > length(ch)) return(query_base)
      d <- grepl("[0-9]", ch[md_i])
      if (d) {
        j <- md_i
        while (j <= length(ch) && grepl("[0-9]", ch[j])) j <- j + 1L
        run <<- as.integer(paste(ch[md_i:(j - 1L)], collapse = ""))
        md_i <<- j
      } else if (ch[md_i] == "^") {
        md_i <<- md_i + 1L
        while (md_i <= length(ch) && grepl("[A-Za-z]", ch[md_i])) md_i <<- md_i + 1L
      } else {
        md_i <<- md_i + 1L
        return(toupper(ch[md_i - 1L]))
      }
    }
  }

  for (k in seq_along(op)) {
    if (op[k] %in% c("M", "=", "X")) {
      for (j in seq_len(len[k])) {
        out_r <- c(out_r, r + j - 1L)
        out_b <- c(out_b, next_ref(toupper(sq[q + j])))
      }
      q <- q + len[k]; r <- r + len[k]
    } else if (op[k] == "I" || op[k] == "S") { q <- q + len[k] }
    else if (op[k] %in% c("D", "N")) {
      while (md_i <= length(ch) && ch[md_i] == "^") md_i <- md_i + len[k] + 1L
      r <- r + len[k]
    }
  }
  stats::setNames(out_b, as.character(out_r))
}

test_that("read_ct_bam calls sit on reference CpG dinucleotides", {
  skip_if_not(file.exists(CT_BAM), "test/human DNA BAM not available")
  d <- read_ct_bam(CT_BAM, chroms = "chr12", max_reads = 2000, verbose = FALSE)
  skip_if(nrow(d) == 0, "no CT calls")
  expect_true(all(d$pos > 0))
  expect_true(all(d$strand %in% c("+", "-")))

  ch <- Rsamtools::scanBam(CT_BAM, param = Rsamtools::ScanBamParam(
    what = c("qname", "flag", "pos", "cigar", "seq"), tag = "MD",
    which = GenomicRanges::GRanges("chr12", IRanges::IRanges(6517169, 6555718))
  ))[[1]]
  # A qname can have two alignment records (pair mates, opposite strands), so
  # match on read name *and* strand.
  key <- paste(as.character(ch$qname),
               ifelse(bitwAnd(ch$flag, 0x10L) != 0L, "-", "+"))
  first <- match(paste(d$read_id, d$strand), key)
  ok <- !is.na(first) & !is.na(ch$tag$MD[first])
  calls <- d[ok, ]; first <- first[ok]
  at_cpg <- vapply(seq_len(nrow(calls)), function(k) {
    i <- first[k]
    rb <- ref_bases_from_md(as.character(ch$cigar[i]), ch$tag$MD[i],
                            as.character(ch$seq[i]), ch$pos[i])
    p <- as.character(calls$pos[k])
    if (!(p %in% names(rb))) return(FALSE)
    idx <- match(p, names(rb))
    idx < length(rb) && rb[idx] == "C" && rb[idx + 1L] == "G"
  }, logical(1))
  expect_gt(mean(at_cpg), 0.99)
})
