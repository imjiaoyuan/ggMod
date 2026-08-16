# Tests for the two-sample Kolmogorov-Smirnov test (ks_test_meth / C_ks_test).
# The statistic must match stats::ks.test exactly; the p-value uses the
# asymptotic Kolmogorov distribution and is compared against
# stats::ks.test(..., exact = FALSE).

test_that("ks_test_meth statistic matches stats::ks.test", {
  set.seed(1)
  for (nm in list(c(10L, 13L), c(50L, 80L), c(7L, 200L), c(301L, 299L))) {
    x <- runif(nm[1])
    y <- runif(nm[2])
    res <- ks_test_meth(x, y)
    expect_equal(res$statistic, unname(stats::ks.test(x, y)$statistic))
    expect_equal(res$n1, nm[1])
    expect_equal(res$n2, nm[2])
  }
})

test_that("ks_test_meth handles ties like stats::ks.test", {
  x <- c(0.1, 0.2, 0.2, 0.5, 0.9)
  y <- c(0.2, 0.4, 0.4, 0.4, 0.6)
  res <- ks_test_meth(x, y)
  expect_equal(res$statistic, unname(stats::ks.test(x, y)$statistic))
})

test_that("ks_test_meth asymptotic p matches ks.test(exact = FALSE)", {
  set.seed(2)
  x <- runif(200)
  y <- runif(300)
  res <- ks_test_meth(x, y)
  # assign first: testthat's quosure capture mishandles inline unname($p.value)
  ref <- stats::ks.test(x, y, exact = FALSE)
  expect_equal(res$pvalue, unname(ref$p.value))
  # shifted distributions are detected
  expect_lt(ks_test_meth(x, y + 0.3)$pvalue, 1e-10)
})

test_that("ks_test_meth drops NA and reports empty inputs", {
  res <- ks_test_meth(c(0.1, NA, 0.4), c(0.2, 0.8))
  expect_equal(res$n1, 2L)
  expect_equal(res$n2, 2L)
  expect_false(is.na(res$statistic))
  empty <- ks_test_meth(numeric(0), c(0.2, 0.8))
  expect_true(is.na(empty$statistic))
  expect_true(is.na(empty$pvalue))
})

test_that("ks_test_meth identical distributions give D=0, p=1", {
  res <- ks_test_meth(c(0.1, 0.5, 0.7), c(0.1, 0.5, 0.7))
  expect_equal(res$statistic, 0)
  expect_equal(res$pvalue, 1)
})

test_that("ks_test_segmeth runs per mod on methfrac columns", {
  seg <- data.frame(
    seg_id = c("chr1:1-100", "chr1:101-200"),
    seg_chrom = "chr1", seg_start = c(1L, 101L), seg_end = c(100L, 200L),
    seg_name = c("s1", "s2"), seg_strand = "+",
    A_5mC_methfrac = c(0.9, 0.8),
    B_5mC_methfrac = c(0.1, 0.5),
    A_5hmC_methfrac = c(0.5, NA),
    B_5hmC_methfrac = c(0.5, 0.6),
    stringsAsFactors = FALSE
  )
  res <- ks_test_segmeth(seg, "A", "B")
  expect_s3_class(res, "data.frame")
  expect_setequal(res$mod, c("5mC", "5hmC"))
  mc <- res[res$mod == "5mC", ]
  expect_equal(mc$n1, 2L)
  expect_gt(mc$statistic, 0.5)
  hm <- res[res$mod == "5hmC", ]
  expect_equal(hm$n1, 1L)  # NA frac dropped
})

test_that("ks_test_segmeth validates sample names", {
  seg <- data.frame(A_5mC_methfrac = 0.5, B_5mC_methfrac = 0.5,
                    stringsAsFactors = FALSE)
  expect_error(ks_test_segmeth(seg, "A", "X"), "sample")
})

# ---- summarize_read_mods (per-read modification summary) ----

.mk_mod_data <- function() {
  # r1: 5mC 3 mod + 1 can; 5hmC 0 mod + 2 can
  # r2: 5mC 1 mod + 0 can + 1 ambiguous
  # r3: 5mC 0 mod + 2 can
  data.frame(
    read_id  = c("r1", "r1", "r1", "r1", "r1", "r1",
                 "r2", "r2", "r3", "r3"),
    mod_name = c("5mC", "5mC", "5mC", "5mC", "5hmC", "5hmC",
                 "5mC", "5mC", "5mC", "5mC"),
    call     = c("modified", "modified", "modified", "canonical",
                 "canonical", "canonical",
                 "modified", "ambiguous", "canonical", "canonical"),
    stringsAsFactors = FALSE
  )
}

test_that("summarize_read_mods counts per read x mod", {
  res <- summarize_read_mods(.mk_mod_data())
  expect_setequal(names(res), c("reads", "summary"))
  rd <- res$reads
  expect_equal(nrow(rd), 4L)  # (r1,5mC) (r1,5hmC) (r2,5mC) (r3,5mC)
  r1c <- rd[rd$read_id == "r1" & rd$mod == "5mC", ]
  expect_equal(r1c$n_modified, 3L)
  expect_equal(r1c$n_canonical, 1L)
  expect_equal(r1c$n_ambiguous, 0L)
  expect_equal(r1c$meth_frac, 0.75)
  r2c <- rd[rd$read_id == "r2" & rd$mod == "5mC", ]
  expect_equal(r2c$n_ambiguous, 1L)
  expect_equal(r2c$meth_frac, 1)  # ambiguous excluded from the denominator
})

test_that("summarize_read_mods aggregates per mod", {
  res <- summarize_read_mods(.mk_mod_data())
  sm <- res$summary
  mc <- sm[sm$mod == "5mC", ]
  hm <- sm[sm$mod == "5hmC", ]
  expect_equal(mc$n_reads, 3L)
  expect_equal(mc$reads_with_mod, 2L)
  expect_equal(mc$frac_reads_with_mod, 2 / 3)
  expect_equal(mc$mean_calls_per_read, 8 / 3)
  expect_equal(hm$n_reads, 1L)
  expect_equal(hm$reads_with_mod, 0L)
  expect_equal(hm$frac_reads_with_mod, 0)
})

test_that("summarize_read_mods groups by sample column when present", {
  md <- .mk_mod_data()
  md$sample <- ifelse(grepl("^r[12]", md$read_id), "S1", "S2")
  res <- summarize_read_mods(md)
  expect_true("sample" %in% names(res$reads))
  expect_true("sample" %in% names(res$summary))
  s1 <- res$summary[res$summary$sample == "S1", ]
  s2 <- res$summary[res$summary$sample == "S2", ]
  expect_equal(s1$n_reads[s1$mod == "5mC"], 2L)
  expect_equal(s2$n_reads[s2$mod == "5mC"], 1L)
})

test_that("summarize_read_mods writes TSV and handles empty input", {
  f <- tempfile(fileext = ".tsv")
  res <- summarize_read_mods(.mk_mod_data(), file = f)
  expect_true(file.exists(f))
  expect_equal(nrow(read.delim(f)), 4L)
  unlink(f)
  empty <- summarize_read_mods(data.frame(
    read_id = character(), mod_name = character(), call = character(),
    stringsAsFactors = FALSE))
  expect_equal(nrow(empty$reads), 0L)
  expect_equal(nrow(empty$summary), 0L)
})

# ---- methylation_entropy (per-window pattern entropy) ----

.mk_entropy_data <- function() {
  # two sites (pos 100, 200); r1=(mod,mod) r2=(mod,can) r3=(can,can) r4=(mod,can)
  data.frame(
    read_id = c("r1","r1","r2","r2","r3","r3","r4","r4"),
    chr = "chr1", pos = c(100L,200L,100L,200L,100L,200L,100L,200L),
    strand = "+", mod_code = "m", mod_name = "5mC",
    probability = 0.9, read_pos = 1L,
    call = c("modified","modified",
             "modified","canonical",
             "canonical","canonical",
             "modified","canonical"),
    stringsAsFactors = FALSE
  )
}

test_that("methylation_entropy matches hand-computed patterns (k=2)", {
  res <- methylation_entropy(.mk_entropy_data(), k = 2)
  expect_equal(nrow(res), 1L)  # one window over the two sites
  # patterns: 11 x1, 10 x2, 00 x1 -> H = 1.5 bits
  expect_equal(res$n_reads, 4L)
  expect_equal(res$entropy, 1.5)
  expect_equal(res$entropy_norm, 1.5)  # H / (k - 1)
  expect_equal(res$pos, 100L)
})

test_that("methylation_entropy skips partial and ambiguous reads", {
  md <- .mk_entropy_data()
  # r5 covers only the first site; r6 is ambiguous at the second site
  md <- rbind(md, data.frame(
    read_id = c("r5","r6","r6"), chr = "chr1",
    pos = c(100L,100L,200L), strand = "+", mod_code = "m", mod_name = "5mC",
    probability = 0.9, read_pos = 1L,
    call = c("modified","modified","ambiguous"), stringsAsFactors = FALSE))
  res <- methylation_entropy(md, k = 2)
  expect_equal(res$n_reads, 4L)  # r5 and r6 excluded
  expect_equal(res$entropy, 1.5)
})

.ref_entropy <- function(d, k) {
  sites <- sort(unique(d$pos))
  do.call(rbind, lapply(seq_len(max(length(sites) - k + 1, 0)), function(i) {
    ws <- sites[i:(i + k - 1)]
    w <- d[d$pos %in% ws, ]
    pats <- vapply(split(w$call, w$read_id), function(cc) {
      if (length(cc) != k) return(NA_character_)
      paste(as.integer(cc == "modified"), collapse = "")
    }, character(1))
    pats <- pats[!is.na(pats)]
    nr <- length(pats)
    H <- if (nr == 0) NA_real_ else {
      probs <- table(pats) / nr
      -sum(probs * log2(probs))
    }
    data.frame(pos = sites[i], n_reads = nr, entropy = H)
  }))
}

test_that("methylation_entropy equals a pure-R reference on random data", {
  set.seed(7)
  n_sites <- 12L
  sites <- sort(sample(1000L:1100L, n_sites))
  rows <- do.call(rbind, lapply(seq_len(10), function(r) {
    keep <- sort(sample(seq_len(n_sites), sample(3:6, 1)))
    data.frame(read_id = paste0("r", r), pos = sites[keep],
      call = sample(c("modified", "canonical", "canonical"),
                    length(keep), replace = TRUE), stringsAsFactors = FALSE)
  }))
  for (k in 2:4) {
    got <- methylation_entropy(rows, k = k)
    ref <- .ref_entropy(rows, k)
    expect_equal(got$pos, ref$pos)
    expect_equal(got$n_reads, ref$n_reads)
    expect_equal(got$entropy, ref$entropy)
    expect_equal(got$entropy_norm, ref$entropy / (k - 1))
  }
})

test_that("methylation_entropy k=1 and by_strand edges", {
  res <- methylation_entropy(.mk_entropy_data(), k = 1)
  expect_true(all(is.na(res$entropy_norm)))  # undefined for k = 1
  expect_equal(nrow(res), 2L)

  md <- .mk_entropy_data()
  md$strand <- ifelse(md$read_id %in% c("r1", "r2"), "+", "-")
  split_res <- methylation_entropy(md, k = 2, by_strand = TRUE)
  expect_true("strand" %in% names(split_res))
  expect_equal(nrow(split_res), 2L)  # one window per strand
  expect_equal(split_res$n_reads, c(2L, 2L))
})
