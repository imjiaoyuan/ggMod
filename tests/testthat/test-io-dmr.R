# Tests for modkit dmr ingestion (read_modkit_dmr / read_modkit_segments /
# parse_modkit_dmr_cols) and the DMR plots (plot_dmr_volcano /
# plot_annotation_bar) on synthetic fixtures — self-contained, no test/ data.
#
# Fixtures mirror the real modkit dmr schemas:
#   - regions mode (documented 14 columns), headerless and --header variants
#   - single-site mode (map_pvalue columns appended past column 14)
#   - multi mode sample column naming
#   - --segment HMM BED

mk_dmr_regions <- function(path, header = TRUE, samples = FALSE) {
  # 3 regions, "h:12,m:45"-style multi-code counts; region 1 hyper in sample B,
  # region 3 hyper in sample A, region 2 flat. Columns follow the real modkit
  # dmr regions schema (18 cols, effect_size + cohen triplet at the tail):
  # totals and pct_modified are SCALARS (pooled over mods), only counts and
  # mod_percentages carry per-code commas. `samples = TRUE` uses the
  # `sampleA_a_counts` spelling (multi pairwise output); the default is the
  # documented bare `a_counts` header.
  pfx <- if (samples) c("sampleA_a_", "sampleB_b_") else c("a_", "b_")
  lines <- c(
    "chr1\t999\t2000\tisland1\t42.7\t+\th:12,m:45\t57\th:80,m:90\t100\t21.1,57.7\t80.0,94.7\t0.211\t0.8\t-0.589\t1.1\t0.8\t1.3",
    "chr1\t4999\t6000\tisland2\t1.1\t-\th:50,m:50\t50\th:50,m:50\t50\t50.0,50.0\t50.0,50.0\t0.5\t0.5\t0.0\t0.02\t-0.1\t0.1",
    "chr2\t99\t500\tisland3\t38.2\t+\th:5,m:2\t95\th:70,m:88\t100\t5.3,2.0\t70.0,88.0\t0.053\t0.7\t0.647\t-1.2\t-1.4\t-1.0"
  )
  if (header) {
    lines <- c(paste(c(
      "chrom", "start", "end", "name", "score", "strand",
      paste0(pfx[1], "counts"), paste0(pfx[1], "total"),
      paste0(pfx[2], "counts"), paste0(pfx[2], "total"),
      paste0(pfx[1], "mod_percentages"), paste0(pfx[2], "mod_percentages"),
      paste0(pfx[1], "pct_modified"), paste0(pfx[2], "pct_modified"),
      "effect_size", "cohen_h", "cohen_h_low", "cohen_h_high"
    ), collapse = "\t"), lines)
  }
  writeLines(lines, path)
  path
}

mk_dmr_sites <- function(path) {
  # single-site mode: the same 14 base columns plus the site-only tail
  # (map_pvalue then effect_size), the cohen triplet right-shifted to the end
  lines <- c(
    paste(c(
      "chrom", "start", "end", "name", "score", "strand",
      "a_counts", "a_total", "b_counts", "b_total",
      "a_mod_percentages", "b_mod_percentages",
      "a_pct_modified", "b_pct_modified",
      "map_pvalue", "effect_size", "cohen_h", "cohen_h_low", "cohen_h_high"
    ), collapse = "\t"),
    paste(c("chr1", "999", "1000", ".", "21.3", "+",
            "90", "100", "10", "100", "90.0", "10.0", "0.9", "0.1",
            "1e-30", "0.8", "1.1", "0.9", "1.3"), collapse = "\t"),
    paste(c("chr1", "2999", "3000", ".", "0.4", "+",
            "50", "100", "51", "100", "50.0", "51.0", "0.5", "0.51",
            "0.94", "-0.01", "0.02", "-0.1", "0.1"), collapse = "\t"),
    paste(c("chr2", "99", "100", ".", "19.8", "-",
            "5", "100", "95", "100", "5.0", "95.0", "0.05", "0.95",
            "1e-12", "-0.9", "-1.2", "-1.4", "-1.0"), collapse = "\t")
  )
  writeLines(lines, path)
  path
}

mk_segments <- function(path) {
  # Official 16-col segments schema: chrom start end state score n_sites
  # a_counts b_counts a_percentages b_percentages a_frac b_frac effect_size
  # cohen_h cohen_h_low cohen_h_high
  writeLines(c(
    "chr1\t999\t5000\tsame\t0.5\t39\t120\t120\t10,90\t10,90\t0.9\t0.9\t0.0\t0.01\t-0.01\t0.01",
    "chr1\t5999\t12000\tdifferent\t51.2\t61\t150\t150\t12,88\t9,91\t0.12\t0.88\t0.76\t1.4\t1.1\t1.7",
    "chr2\t99\t800\tdifferent\t44.9\t70\t80\t80\t5,95\t5,95\t0.05\t0.95\t-0.9\t-1.5\t-1.8\t-1.2"
  ), path)
  path
}

# --- parse_modkit_dmr_cols ----------------------------------------------------

test_that("parse_modkit_dmr_cols splits sample names from the right", {
  cc <- parse_modkit_dmr_cols(c(
    "tumor_sample_a_counts", "tumor_sample_a_total",
    "tumor_sample_a_pct_modified", "normal_b_pct_modified",
    "cohen_h", "cohen_h_low", "chrom", "score"))
  expect_true(all(c("tumor_sample", "normal") %in% cc$sample))
  a_row <- cc[cc$col == "tumor_sample_a_pct_modified", ]
  expect_equal(a_row$sample, "tumor_sample")
  expect_equal(a_row$side, "a")
  expect_equal(a_row$metric, "pct_modified")
  low_row <- cc[cc$col == "cohen_h_low", ]
  expect_equal(low_row$metric, "cohen_h_low")
  # plain genomic columns and unrecognised ones are omitted
  expect_false("chrom" %in% cc$col)
  expect_false("score" %in% cc$col)
})

# --- read_modkit_dmr: regions mode --------------------------------------------

test_that("read_modkit_dmr parses regions mode with per-mod expansion", {
  p <- mk_dmr_regions(file.path(tempdir(), "dmr_regions.tsv.gz"))
  res <- read_modkit_dmr(p)
  # 3 regions x 2 mods (h,m)
  expect_equal(nrow(res), 6L)
  expect_setequal(unique(res$mod), c("h", "m"))
  # 0-based -> 1-based (per-mod expansion gives 2 rows per region)
  i1 <- res$region_id == "island1" & res$mod == "h"
  expect_equal(res$start[i1], 1000L)
  expect_equal(res$end[i1], 2000L)
  # counts split per mod; totals are scalars (pooled over mods)
  i <- res$region_id == "island1" & res$mod == "h"
  expect_equal(res$counts1[i], 12)
  expect_equal(res$total1[i], 57)
  expect_equal(round(res$frac1[i], 3), 0.211)
  i3 <- res$region_id == "island3" & res$mod == "m"
  expect_equal(res$frac1[i3], 0.02)
  expect_equal(res$frac2[i3], 0.88)
  expect_equal(res$diff_frac[i3], 0.02 - 0.88)
  # bare generic header -> empty-string sample names, still a resolvable pair
  expect_equal(attr(res, "sample1"), "")
  expect_equal(attr(res, "sample2"), "")
  # the named-variant fixture resolves actual sample names
  p2 <- mk_dmr_regions(file.path(tempdir(), "dmr_named.tsv.gz"), samples = TRUE)
  res2 <- read_modkit_dmr(p2)
  expect_equal(attr(res2, "sample1"), "sampleA")
  expect_equal(attr(res2, "sample2"), "sampleB")
  # effect-size columns lift onto the expanded rows
  expect_equal(res$effect_size[res$region_id == "island3"][1], 0.647)
  expect_equal(res$cohen_h_low[res$region_id == "island1" & res$mod == "m"], 0.8)
  unlink(p); unlink(p2)
})

test_that("read_modkit_dmr accepts headerless output", {
  p <- mk_dmr_regions(file.path(tempdir(), "dmr_nohdr.tsv"), header = FALSE)
  res <- read_modkit_dmr(p)
  expect_equal(nrow(res), 6L)
  expect_setequal(unique(res$mod), c("h", "m"))
  expect_equal(res$frac1[res$region_id == "island2" & res$mod == "h"], 0.5)
  expect_setequal(unique(res$effect_size), c(0, -0.589, 0.647))
  unlink(p)
})

test_that("read_modkit_dmr mods filter resolves names to codes", {
  p <- mk_dmr_regions(file.path(tempdir(), "dmr_mods.tsv.gz"))
  res <- read_modkit_dmr(p, mods = "5hmC")
  expect_equal(nrow(res), 3L)
  expect_true(all(res$mod == "h"))
  res_m <- read_modkit_dmr(p, mods = "h")
  expect_equal(nrow(res_m), 3L)
  expect_error(read_modkit_dmr(p, mods = "nope"), "unknown modification")
  unlink(p)
})

test_that("read_modkit_dmr significance uses the score ranking cut", {
  p <- mk_dmr_regions(file.path(tempdir(), "dmr_sig.tsv.gz"))
  res <- read_modkit_dmr(p)
  # islands 1 (B-up, |eff| ~0.25+) and 3 (A-up) have score > 1.96; island 2 not
  sig_ids <- unique(res$region_id[res$significant])
  expect_setequal(sig_ids, c("island1", "island3"))
  # island1: frac1=0.211 < frac2=0.8 -> negative direction (B hyper)
  expect_equal(sign(res$diff_frac[res$region_id == "island1" & res$mod == "h"]), -1)
  unlink(p)
})

# --- read_modkit_dmr: single-site mode ----------------------------------------

test_that("read_modkit_dmr maps site columns and BH-adjusts", {
  p <- mk_dmr_sites(file.path(tempdir(), "dmr_sites.tsv.gz"))
  res <- read_modkit_dmr(p)
  expect_true(all(c("map_pvalue", "padj") %in% names(res)))
  # p-values come back in file order; two tiny + one null
  expect_equal(sort(res$map_pvalue)[1], 1e-30)
  sig <- res[res$significant, ]
  # the two small-p sites are significant (legacy single-code counts -> mod "any")
  expect_equal(nrow(sig), 2L)
  expect_true(all(abs(sig$diff_frac) >= 0.1))
  # site coordinates: 0-based BED start 999 -> 1-based 1000
  expect_equal(res$start[res$map_pvalue == 1e-30], 1000L)
  unlink(p)
})

# --- read_modkit_segments -----------------------------------------------------

test_that("read_modkit_segments parses the HMM BED", {
  p <- mk_segments(file.path(tempdir(), "dmr_segments.tsv.gz"))
  seg <- read_modkit_segments(p)
  expect_equal(nrow(seg), 3L)
  expect_equal(seg$start[1], 1000L)
  expect_equal(seg$state, c("same", "different", "different"))
  expect_equal(seg$is_dmr, c(FALSE, TRUE, TRUE))
  expect_equal(round(seg$diff_frac[2], 2), -0.76)
  unlink(p)
})

# --- regions-file auto-detection -----------------------------------------------

test_that("read_regions_file detects modkit dmr files", {
  # bare generic header routes through the dmr reader (4-col projection)
  p <- mk_dmr_regions(file.path(tempdir(), "dmr_auto.tsv.gz"))
  df <- read_regions_file(p)
  expect_equal(names(df), c("region_id", "chrom", "start", "end"))
  expect_setequal(df$region_id, c("island1", "island2", "island3"))
  expect_equal(df$start[df$region_id == "island3"], 100L)
  # the sample-prefixed variant sniffs and routes the same way
  p2 <- mk_dmr_regions(file.path(tempdir(), "dmr_auto2.tsv.gz"), samples = TRUE)
  df2 <- read_regions_file(p2)
  expect_setequal(df2$region_id, c("island1", "island2", "island3"))
  unlink(p); unlink(p2)
})

test_that("coerce_regions accepts read_modkit_dmr output", {
  p <- mk_dmr_regions(file.path(tempdir(), "dmr_coerce.tsv.gz"))
  res <- read_modkit_dmr(p)
  regs <- coerce_regions(res)
  expect_equal(nrow(regs), 3L)  # deduped across mods
  expect_setequal(regs$region_id, c("island1", "island2", "island3"))
  unlink(p)
})

# --- plots ----------------------------------------------------------------------

test_that("plot_dmr_volcano renders dmr_test and modkit tables", {
  skip_if_not_installed("ggplot2")
  p <- mk_dmr_regions(file.path(tempdir(), "dmr_vol.tsv.gz"))
  res <- read_modkit_dmr(p)
  v <- plot_dmr_volcano(res, logfc_cutoff = 0.1)
  expect_s3_class(v, "ggplot")
  expect_true(is.finite(attr(v, "width")))

  # dmr_test table (log2or + padj path)
  seg <- data.frame(
    seg_id = paste0("s", 1:4), seg_chrom = "chr1",
    seg_start = 1:4 * 100L, seg_end = 1:4 * 100L + 99L,
    seg_name = paste0("s", 1:4), seg_strand = "+",
    A_5mC_meth_calls = c(90L, 80L, 10L, 5L),
    A_5mC_unmeth_calls = c(10L, 20L, 90L, 95L),
    B_5mC_meth_calls = c(10L, 78L, 90L, 6L),
    B_5mC_unmeth_calls = c(90L, 22L, 10L, 94L))
  for (s in c("A", "B")) {
    meth <- seg[[paste0(s, "_5mC_meth_calls")]]
    unmeth <- seg[[paste0(s, "_5mC_unmeth_calls")]]
    seg[[paste0(s, "_5mC_methfrac")]] <- meth / (meth + unmeth)
  }
  dt <- dmr_test(seg, "A", "B")
  v2 <- plot_dmr_volcano(dt)
  expect_s3_class(v2, "ggplot")
  # significant directions labelled Up/Down exist in the built data
  expect_true(all(c("Up", "Down") %in% v2$data$direction[v2$data$direction != "ns"] |
                    v2$data$direction == "ns"))
  # mod filter on dmr_test long table
  v3 <- plot_dmr_volcano(dt, mods = "5mC")
  expect_equal(unique(v3$data$mod), "5mC")
  unlink(p)
})

test_that("plot_dmr_volcano renders segments tables flat", {
  skip_if_not_installed("ggplot2")
  p <- mk_segments(file.path(tempdir(), "dmr_volseg.tsv.gz"))
  seg <- read_modkit_segments(p)
  v <- plot_dmr_volcano(seg)
  expect_s3_class(v, "ggplot")
  expect_true(all(v$data$direction == "point"))
  unlink(p)
})

test_that("plot_dmr_volcano ns cloud stays drawn and hex colours bind", {
  skip_if_not_installed("ggplot2")
  seg <- data.frame(
    seg_id = paste0("s", 1:6), seg_chrom = "chr1",
    seg_start = 1:6 * 100L, seg_end = 1:6 * 100L + 99L,
    seg_name = paste0("s", 1:6), seg_strand = "+",
    A_5mC_meth_calls = c(90L, 80L, 50L, 50L, 10L, 5L),
    A_5mC_unmeth_calls = c(10L, 20L, 50L, 50L, 90L, 95L),
    B_5mC_meth_calls = c(10L, 78L, 50L, 50L, 50L, 50L),
    B_5mC_unmeth_calls = c(90L, 22L, 50L, 50L, 50L, 50L))
  for (s in c("A", "B")) {
    meth <- seg[[paste0(s, "_5mC_meth_calls")]]
    unmeth <- seg[[paste0(s, "_5mC_unmeth_calls")]]
    seg[[paste0(s, "_5mC_methfrac")]] <- meth / (meth + unmeth)
  }
  dt <- dmr_test(seg, exper = "A", control = "B")
  # default bg_padj = NULL draws every point, including the ns cloud
  v <- plot_dmr_volcano(dt, title = "DMR Volcano")
  expect_equal(nrow(v$data), nrow(dt))
  expect_true("ns" %in% v$data$direction)
  # dmr_label flags the matching seg rows
  v_lab <- plot_dmr_volcano(dt, dmr_label = "s1")
  expect_equal(sum(v_lab$data$forced), 1L)
  # hex vector binds Up/Down/ns positionally; legend shows all three classes
  v2 <- plot_dmr_volcano(dt, colors = c("#E64B35FF", "#4DBBD5FF", "#3C5488FF"))
  expect_s3_class(v2, "ggplot")
  expect_setequal(unique(v2$data$color_key), c("Up", "Down", "ns"))
  # resolve_colors itself: positional + named hex, palette passthrough
  rc <- resolve_colors(c("#E64B35FF", "#4DBBD5FF", "#3C5488FF"),
                       c("Up", "Down", "ns"))
  expect_identical(unname(rc), c("#E64B35FF", "#4DBBD5FF", "#3C5488FF"))
  rc2 <- resolve_colors(c(up = "#E64B35FF", ns = "#3C5488FF"),
                        c("Up", "Down", "ns"))
  expect_identical(unname(rc2), c("#E64B35FF", NA_character_, "#3C5488FF"))
  expect_identical(unname(resolve_colors("Set1", c("a", "b"))),
                   unname(palette_colors("Set1", 2)))
  # deprecated names redirect with a warning and keep working
  expect_warning(v3 <- plot_dmr_volcano(dt, palette = "Set1", label_max = 12),
                 "deprecated")
  expect_s3_class(v3, "ggplot")
  # the new gate-column names redirect too (x_col/padj_cutoff era)
  expect_warning(v4 <- plot_dmr_volcano(dt, x_col = "log2frac",
                                        padj_cutoff = 0.05),
                 "deprecated")
  expect_s3_class(v4, "ggplot")
  # logfc_col = "log2or" selects the odds-ratio column explicitly
  v5 <- plot_dmr_volcano(dt, logfc_col = "log2or")
  expect_s3_class(v5, "ggplot")
  # explicit uniform point_alpha drops the per-class alpha scale
  v6 <- suppressWarnings(plot_dmr_volcano(dt, point_alpha = 0.5,
                                          min_effect = 1))
  expect_s3_class(v6, "ggplot")
})

test_that("plot_dmr_heatmap groups up/down with exper/control columns", {
  skip_if_not_installed("ggplot2")
  seg <- data.frame(
    seg_id = paste0("s", 1:4), seg_chrom = "chr1",
    seg_start = 1:4 * 100L, seg_end = 1:4 * 100L + 99L,
    seg_name = paste0("s", 1:4), seg_strand = "+",
    A_5mC_meth_calls = c(90L, 80L, 10L, 5L),
    A_5mC_unmeth_calls = c(10L, 20L, 90L, 95L),
    B_5mC_meth_calls = c(10L, 78L, 90L, 6L),
    B_5mC_unmeth_calls = c(90L, 22L, 10L, 94L))
  for (s in c("A", "B")) {
    meth <- seg[[paste0(s, "_5mC_meth_calls")]]
    unmeth <- seg[[paste0(s, "_5mC_unmeth_calls")]]
    seg[[paste0(s, "_5mC_methfrac")]] <- meth / (meth + unmeth)
  }
  dt <- dmr_test(seg, exper = "A", control = "B")
  h <- plot_dmr_heatmap(dt, mod = "5mC")
  expect_s3_class(h, "ggplot")
  # two tiles per kept region, rows ordered up block first by effect desc
  kept <- dt[!is.na(dt$group) & dt$group %in% c("up", "down"), ]
  expect_equal(nrow(h$data), 2L * nrow(kept))
  expect_true(all(levels(h$data$group) %in% c("up", "down")))
  h2 <- plot_dmr_heatmap(dt, mod = "5mC", group_show = "up")
  expect_true(all(h2$data$group == "up"))
  # scale = "row" (default) z-scores each row to +/- sqrt(2)/2 with 2 columns;
  # scale = "none" keeps raw fractions inside meth_range
  hr <- plot_dmr_heatmap(dt, mod = "5mC", scale = "row")
  expect_equal(max(abs(hr$data$value), na.rm = TRUE), sqrt(2) / 2,
               tolerance = 1e-6)
  hn <- plot_dmr_heatmap(dt, mod = "5mC", scale = "none")
  expect_true(max(hn$data$value, na.rm = TRUE) <= 1)
  expect_error(plot_dmr_heatmap(dt, meth_colors = c("#000000", "#FFFFFF")),
               "three colours")
  # dmr_labels picks rows by seg_name/seg_id (kept rows here: s1 up, s3 down;
  # s2/s4 are ns); unmatched entries warn
  expect_s3_class(plot_dmr_heatmap(dt, mod = "5mC", dmr_labels = "s1"),
                  "ggplot")
  expect_warning(hw <- plot_dmr_heatmap(dt, mod = "5mC",
                                        dmr_labels = c("s1", "zz")),
                 "match no row")
  expect_s3_class(hw, "ggplot")
  expect_warning(hx <- plot_dmr_heatmap(dt, mod = "5mC", dmr_labels = "zz"),
                 "no entry matches")
  expect_s3_class(hx, "ggplot")
  # a picked row keeps its label; the other rows label blank
  hp <- plot_dmr_heatmap(dt, mod = "5mC", dmr_labels = "s1")
  ys <- Filter(function(s) "y" %in% s$aesthetics, hp$scales$scales)[[1]]
  lab <- ys$labels(as.character(seq_len(nrow(hp$data) / 2L)))
  expect_identical(unname(lab)[1], "s1")
  expect_true(all(is.na(unname(lab)[-1])))
})

test_that("plot_annotation_bar summarises and draws", {
  skip_if_not_installed("ggplot2")
  annotated <- data.frame(
    feature = c("Promoter", "Intron", "Intron", "Distal Intergenic"),
    cpg_context = c("island", "shore", "sea", "sea"),
    stringsAsFactors = FALSE)
  s <- summarize_region_features(annotated)
  expect_setequal(s$category, c("feature", "cpg_context"))
  b <- plot_annotation_bar(s)
  expect_s3_class(b, "ggplot")
  # accepts an annotated table directly
  b2 <- plot_annotation_bar(annotated)
  expect_s3_class(b2, "ggplot")
})
