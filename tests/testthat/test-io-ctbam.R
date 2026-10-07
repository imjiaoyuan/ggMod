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

# --- reference-based CpG identification (MD tag against the CIGAR) ---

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
  # G at the CpG (SNP/error, MD \"2C2\") -> not a bisulfite signal, skipped.
  # The reverse-flag read carries no conversion either way, so it is read as
  # top-strand (the flag says nothing about bisulfite strand).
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
  expect_true(all(res$strand == "+"))
})

test_that("bottom-strand molecules are called on their own CpG cytosine", {
  # ref T A C G C: a molecule whose conversions run G -> A carries the
  # bottom-strand cytosine paired with the reference G at 103. Reading A there
  # means that cytosine is unmethylated, so the call is canonical and lands on
  # 103 (strand "-") — not on the reference C at 102, which this molecule never
  # converts.
  chunk <- make_ct_chunk(seqs = "TACAC", mds = "3G1")
  res <- parse_ct_bam_chunk(chunk)
  expect_equal(nrow(res), 1)
  expect_equal(res$pos, 103L)
  expect_equal(res$strand, "-")
  expect_equal(res$call, "canonical")
  expect_equal(res$read_pos, 4L)

  # The same molecule read G at 103 (methylated bottom-strand cytosine) has no
  # conversion at all, so it is indistinguishable from a top-strand read: the
  # call is modified either way, only its coordinate follows the tie-break.
  res_m <- parse_ct_bam_chunk(make_ct_chunk(seqs = "TACGC", mds = "5"))
  expect_equal(res_m$call, "modified")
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

test_that("read_ct_bam calls sit on a reference CpG cytosine", {
  skip_if_not(file.exists(CT_BAM), "test/human DNA BAM not available")
  d <- read_ct_bam(CT_BAM, chroms = "chr12", max_reads = 2000, verbose = FALSE)
  skip_if(nrow(d) == 0, "no CT calls")
  expect_true(all(d$pos > 0))
  expect_true(all(d$strand %in% c("+", "-")))

  ch <- Rsamtools::scanBam(CT_BAM, param = Rsamtools::ScanBamParam(
    what = c("qname", "flag", "pos", "cigar", "seq"), tag = "MD",
    which = GenomicRanges::GRanges("chr12", IRanges::IRanges(6517169, 6555718))
  ))[[1]]
  # A qname usually has two alignment records (pair mates); a call is valid when
  # one of them puts a CpG cytosine at that position — the reference C of the
  # dinucleotide for a "+" call, the complementary G's position for "-".
  cands <- split(seq_along(ch$qname), as.character(ch$qname))
  at_cpg <- vapply(seq_len(nrow(d)), function(k) {
    idxs <- cands[[as.character(d$read_id[k])]]
    if (is.null(idxs)) return(FALSE)
    p <- d$pos[k]; st <- d$strand[k]
    any(vapply(idxs, function(i) {
      if (is.na(ch$tag$MD[i])) return(FALSE)
      rb <- ref_bases_from_md(as.character(ch$cigar[i]), ch$tag$MD[i],
                              as.character(ch$seq[i]), ch$pos[i])
      j <- match(as.character(p), names(rb))
      if (is.na(j)) return(FALSE)
      rp <- as.integer(names(rb))
      if (st == "+")
        j < length(rb) && rp[j + 1L] == p + 1L && rb[j] == "C" && rb[j + 1L] == "G"
      else
        j > 1L && rp[j - 1L] == p - 1L && rb[j] == "G" && rb[j - 1L] == "C"
    }, logical(1)))
  }, logical(1))
  expect_gt(mean(at_cpg), 0.99)
})
