# Tests for two-sample DMR significance testing (dmr_test / C_fisher_test_batch).
# Pure-numeric tests compare against stats::fisher.test; the run_segmeth
# integration test needs test/ data and skips when absent.
# Internal wrapper fisher_test_batch_cpp requires devtools::load_all().

NC_BAM <- "../../test/mouse/dna_bam/Mouse_PTFE_NC_dorado_1.0.2_5mC_5hmC_6mA_model_align_mm10_sort_Agrp_gene.bam"
has_test_data <- file.exists(NC_BAM)

test_that("fisher_test_batch_cpp matches stats::fisher.test", {
  tabs <- list(
    c(90L, 10L, 10L, 90L),
    c(5L, 5L, 5L, 5L),
    c(0L, 10L, 10L, 0L),
    c(12L, 3L, 7L, 8L),
    c(100L, 900L, 900L, 100L),
    c(1L, 0L, 0L, 1L),
    c(43L, 17L, 21L, 29L)
  )
  a  <- vapply(tabs, function(x) x[1], integer(1))
  b  <- vapply(tabs, function(x) x[2], integer(1))
  cc <- vapply(tabs, function(x) x[3], integer(1))
  d  <- vapply(tabs, function(x) x[4], integer(1))
  res <- fisher_test_batch_cpp(a, b, cc, d)
  expect_type(res$log2or, "double")
  expect_type(res$pvalue, "double")
  for (i in seq_along(tabs)) {
    ft <- stats::fisher.test(matrix(tabs[[i]], nrow = 2, byrow = TRUE))
    expect_equal(res$pvalue[i], ft$p.value)
  }
})

test_that("fisher_test_batch_cpp log2or uses Haldane-Anscombe correction", {
  res <- fisher_test_batch_cpp(90L, 10L, 10L, 90L)
  expect_equal(res$log2or[1], log2((90.5 * 90.5) / (10.5 * 10.5)))
  # zero cells stay finite
  res0 <- fisher_test_batch_cpp(0L, 10L, 10L, 0L)
  expect_true(is.finite(res0$log2or[1]))
})

test_that("fisher_test_batch_cpp returns NA for all-zero tables", {
  res <- fisher_test_batch_cpp(0L, 0L, 0L, 0L)
  expect_true(is.na(res$pvalue[1]))
  expect_true(is.na(res$log2or[1]))
})

test_that("fisher_test_batch_cpp handles NA counts", {
  res <- fisher_test_batch_cpp(c(10L, NA_integer_), c(5L, 5L),
                               c(5L, 5L), c(10L, 10L))
  expect_false(is.na(res$pvalue[1]))
  expect_true(is.na(res$pvalue[2]))
})

# parse_segmeth_cols() detects samples via _methfrac columns, as run_segmeth writes
.mk_pair_seg <- function() {
  df <- data.frame(
    seg_id = c("chr1:1-100", "chr1:101-200", "chr1:201-300"),
    seg_chrom = "chr1",
    seg_start = c(1L, 101L, 201L),
    seg_end = c(100L, 200L, 300L),
    seg_name = paste0("s", 1:3),
    seg_strand = "+",
    A_5mC_meth_calls   = c(90L, 50L, 5L),  A_5mC_unmeth_calls   = c(10L, 50L, 95L),
    B_5mC_meth_calls   = c(10L, 50L, 95L), B_5mC_unmeth_calls   = c(90L, 50L, 5L),
    A_5hmC_meth_calls  = c(50L, 50L, 50L), A_5hmC_unmeth_calls  = c(50L, 50L, 50L),
    B_5hmC_meth_calls  = c(52L, 50L, 48L), B_5hmC_unmeth_calls  = c(48L, 50L, 52L),
    stringsAsFactors = FALSE
  )
  for (s in c("A", "B")) for (m in c("5mC", "5hmC")) {
    meth <- df[[paste0(s, "_", m, "_meth_calls")]]
    unmeth <- df[[paste0(s, "_", m, "_unmeth_calls")]]
    df[[paste0(s, "_", m, "_methfrac")]] <-
      ifelse(meth + unmeth > 0, meth / (meth + unmeth), NA_real_)
  }
  df
}

test_that("dmr_test computes per-mod p-values and effect sizes", {
  res <- dmr_test(.mk_pair_seg(), "A", "B")
  expect_true(all(c("mod", "log2or", "pvalue", "padj", "significant")
                  %in% names(res)))
  mc <- res[res$mod == "5mC", ]
  hm <- res[res$mod == "5hmC", ]
  # strong 5mC difference in intervals 1 and 3, none in interval 2
  expect_true(mc$significant[1])
  expect_true(mc$significant[3])
  expect_false(mc$significant[2])
  expect_gt(mc$log2or[1], 0)
  expect_lt(mc$log2or[3], 0)
  expect_equal(mc$pvalue[2], 1)
  # 5hmC is ~50/50 in both samples: never significant (h vs m independence)
  expect_false(any(hm$significant))
  expect_gt(min(hm$pvalue), 0.05)
})

test_that("dmr_test BH-adjusts within each mod", {
  res <- dmr_test(.mk_pair_seg(), "A", "B")
  for (m in unique(res$mod)) {
    sub <- res[res$mod == m, ]
    ok <- !is.na(sub$pvalue)
    expect_equal(sub$padj[ok], stats::p.adjust(sub$pvalue[ok], method = "BH"))
  }
})

test_that("dmr_test min_calls filters low-coverage intervals", {
  seg <- .mk_pair_seg()
  seg$A_5mC_meth_calls[1] <- 0L
  seg$A_5mC_unmeth_calls[1] <- 0L
  res <- dmr_test(seg, "A", "B", min_calls = 1L)
  i <- res$mod == "5mC" & res$seg_name == "s1"
  expect_true(is.na(res$pvalue[i]))
  expect_false(res$significant[i])
})

test_that("dmr_test validates sample names", {
  expect_error(dmr_test(.mk_pair_seg(), "A", "C"), "sample")
  expect_error(dmr_test(.mk_pair_seg(), "C", "A"), "sample")
})

test_that("dmr_test reports log2frac, group and sample attributes", {
  res <- dmr_test(.mk_pair_seg(), exper = "A", control = "B")
  # column order: log2frac right after diff_frac, group last
  expect_identical(tail(names(res), 1), "group")
  expect_true(which(names(res) == "log2frac") ==
                which(names(res) == "diff_frac") + 1L)
  expect_identical(attr(res, "sample1"), "A")
  expect_identical(attr(res, "sample2"), "B")

  mc <- res[res$mod == "5mC", ]
  # interval 1: A 0.9 vs B 0.1 -> up; interval 3: down; interval 2: ns
  expect_identical(mc$group, c("up", "ns", "down"))
  expect_equal(mc$log2frac[1], log2(0.9 / 0.1), tolerance = 1e-6)
  expect_identical(sign(mc$log2frac), sign(mc$log2or))

  # untestable intervals (below min_calls) stay NA in group, FALSE in sig
  seg <- .mk_pair_seg()
  seg$A_5mC_meth_calls[1] <- 0L
  seg$A_5mC_unmeth_calls[1] <- 0L
  res2 <- dmr_test(seg, "A", "B", min_calls = 1L)
  i <- res2$mod == "5mC" & res2$seg_name == "s1"
  expect_true(is.na(res2$group[i]))
  expect_false(res2$significant[i])
  # pval_cutoff honours its argument
  res3 <- dmr_test(.mk_pair_seg(), "A", "B", pval_cutoff = 0)
  expect_false(any(res3$significant))
  expect_true(all(res3$group[res3$mod == "5mC"] %in% "ns"))
  # gate columns are selectable: raw p, log2or, and a tighter cutoff
  res4 <- dmr_test(.mk_pair_seg(), "A", "B", pval_col = "pvalue")
  mc4 <- res4[res4$mod == "5mC", ]
  expect_identical(mc4$group, c("up", "ns", "down"))
  res5 <- dmr_test(.mk_pair_seg(), "A", "B", logfc_col = "log2or")
  expect_identical(res5$group[res5$mod == "5mC"], c("up", "ns", "down"))
  res6 <- dmr_test(.mk_pair_seg(), "A", "B", logfc_cutoff = 10)
  expect_false(any(res6$significant[res6$mod == "5mC"]))
  # the removed deprecated names now fail loudly: min_effect has no formal
  # left (unused argument), while padj partial-matches padj_method and a
  # numeric method trips match.arg inside p.adjust - the exact wording
  # differs by failure path and R version, so match either
  expect_error(
    dmr_test(.mk_pair_seg(), "A", "B", padj = 0, min_effect = 10),
    "unused argument|'arg' should be one of")
})

test_that("run_segmeth pairwise_test appends dmr columns", {
  skip_if_not(has_test_data, "Test BAM files not available")
  bed <- tempfile(fileext = ".bed")
  writeLines(c(
    "chr8\t105535000\t105565000\tt1\t0\t+",
    "chr8\t105565000\t105595000\tt2\t0\t+"
  ), bed)
  res <- run_segmeth(c(NC_BAM, NC_BAM), bed, labels = c("S1", "S2"),
                     mods = "5mC", pairwise_test = TRUE, verbose = FALSE)
  expect_true("dmr_5mC_pvalue" %in% names(res))
  expect_true("dmr_5mC_log2or" %in% names(res))
  expect_true("dmr_5mC_sig" %in% names(res))
  # identical samples: symmetric tables give p = 1, never significant
  expect_true(all(res$dmr_5mC_pvalue[!is.na(res$dmr_5mC_pvalue)] >= 0.99))
  expect_true(!any(res$dmr_5mC_sig %in% "Y"))
  unlink(bed)
})

test_that("plot_meth_scatter draws control on x and exper on y", {
  skip_if_not_installed("ggplot2")
  p <- plot_meth_scatter(.mk_pair_seg(), exper = "A", control = "B")
  expect_s3_class(p, "ggplot")
  expect_equal(p$labels$x, "Methylation - B")
  expect_equal(p$labels$y, "Methylation - A")
})
