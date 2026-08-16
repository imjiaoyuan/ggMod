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
