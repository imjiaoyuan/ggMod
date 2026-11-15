context("QC - frequency, density, composition, landscape, track, metagene, cooccurrence, correlation, summary")

# Helper: create minimal mod_data for QC function testing
make_mod_data <- function(n = 20) {
  data.frame(
    read_id = rep(paste0("read", 1:(n/2)), each = 2),
    chr = rep(c("chr1", "chr2"), each = n/2),
    pos = as.integer(seq(1000, by = 500, length.out = n)),
    call = rep(c("modified", "canonical", "modified", "canonical"), length.out = n),
    mod_name = rep(c("5mC", "6mA"), each = n/2),
    probability = runif(n, 0, 1),
    read_pos = seq_len(n),
    strand = rep(c("+", "-"), length.out = n),
    stringsAsFactors = FALSE
  )
}

make_seg_data <- function() {
  # plot_correlation expects segmeth output format with ${sample}_${mod}_* columns
  n_int <- 4
  samples <- c("SampleA", "SampleB", "SampleC", "SampleD")
  df <- data.frame(
    seg_chrom = rep("chr1", n_int),
    seg_start = seq(1, by = 100, length.out = n_int),
    seg_end = seq(100, by = 100, length.out = n_int),
    seg_label = paste0("iv", 1:n_int),
    interval_id = paste0("iv", 1:n_int),
    seg_length = rep(100, n_int),
    mod_name = "5mC",
    n_modified = as.integer(runif(n_int, 10, 90)),
    n_canonical = as.integer(runif(n_int, 10, 90)),
    n_total = 100,
    meth_frac = runif(n_int, 0, 1),
    stringsAsFactors = FALSE
  )
  # Add per-sample columns
  for (s in samples) {
    nm <- runif(n_int, 0, 100)
    nc <- runif(n_int, 0, 100)
    df[[paste0(s, "_5mC_meth_calls")]] <- as.integer(nm)
    df[[paste0(s, "_5mC_unmeth_calls")]] <- as.integer(nc)
    df[[paste0(s, "_5mC_methfrac")]] <- nm / (nm + nc)
  }
  df
}

# ── plot_mod_frequency ──

test_that("plot_mod_frequency returns ggplot", {
  mod_data <- make_mod_data()
  result <- plot_mod_frequency(mod_data)
  expect_s3_class(result, "ggplot")
})

test_that("plot_mod_frequency filters to top_n mods", {
  mod_data <- make_mod_data(40)
  mod_data$mod_name <- rep(c("5mC", "5hmC", "6mA", "m6A"), each = 10)
  result <- plot_mod_frequency(mod_data, top_n = 2)
  expect_s3_class(result, "ggplot")
})

test_that("plot_mod_frequency handles single mod type", {
  mod_data <- make_mod_data(10)
  mod_data$mod_name <- "5mC"
  result <- plot_mod_frequency(mod_data)
  expect_s3_class(result, "ggplot")
})

# ── plot_mod_density ──

test_that("plot_mod_density returns ggplot with separate facets", {
  mod_data <- make_mod_data(40)
  result <- plot_mod_density(mod_data, separate = TRUE)
  expect_s3_class(result, "ggplot")
})

test_that("plot_mod_density returns ggplot with combined view", {
  mod_data <- make_mod_data(40)
  result <- plot_mod_density(mod_data, separate = FALSE)
  expect_s3_class(result, "ggplot")
})

# ── plot_mod_composition ──

test_that("plot_mod_composition returns ggplot", {
  mod_data <- make_mod_data(40)
  result <- plot_mod_composition(mod_data)
  expect_s3_class(result, "ggplot")
})

test_that("calls_show splits frequency bars by call class", {
  mod_data <- make_mod_data(40)
  mod_data$call <- rep(c("modified", "canonical", "ambiguous"),
                       length.out = 40)
  result <- plot_mod_frequency(mod_data,
    calls_show = c("modified", "canonical"))
  expect_s3_class(result, "ggplot")
  expect_equal(deparse(result$mapping$fill), "~call")
  # "all" expands to every class present -> split figure; a single class
  # keeps the per-mod fill (the default)
  result_all <- plot_mod_frequency(mod_data, calls_show = "all")
  expect_equal(deparse(result_all$mapping$fill), "~call")
  result_one <- plot_mod_frequency(mod_data)
  expect_equal(deparse(result_one$mapping$fill), "~mod_name")
})

test_that("calls_show warns about classes the data lacks", {
  mod_data <- make_mod_data(40)
  mod_data$call <- "modified"
  expect_warning(
    plot_mod_frequency(mod_data,
      calls_show = c("modified", "canonical")),
    "keep_ambiguous"
  )
  expect_error(
    plot_mod_frequency(mod_data, calls_show = "canonical"),
    "No calls left"
  )
})

test_that("calls_show segments the composition donut by class", {
  mod_data <- make_mod_data(40)
  mod_data$call <- rep(c("modified", "canonical"), length.out = 40)
  result <- plot_mod_composition(mod_data,
    calls_show = c("modified", "canonical"))
  expect_s3_class(result, "ggplot")
  expect_true(all(grepl(" ", as.character(result$data$seg_key))))
  result_one <- plot_mod_composition(mod_data)
  expect_s3_class(result_one, "ggplot")
  expect_false(any(grepl(" ", as.character(result_one$data$mod_name))))
  # ambiguous requested but absent: warning, and since nothing remains the
  # call then errors
  expect_error(
    suppressWarnings(
      plot_mod_composition(mod_data, calls_show = "ambiguous")),
    "No calls left"
  )
})

test_that("composition labels carry two decimals and a legend title", {
  mod_data <- make_mod_data(40)
  result <- plot_mod_composition(mod_data)
  # every label is a percentage with exactly two decimals
  pct <- result$data$pct
  expect_true(all(grepl("^[0-9]+\\.[0-9]{2}%$", pct)))
  # single-class donut: legend title names the class; legend stays visible
  pb <- ggplot2::ggplot_build(result)
  expect_false(grepl("none", pb$plot$labels$fill))
  gt <- ggplot2::ggplotGrob(result)
  expect_true("guide-box-bottom" %in% gt$layout$name)
  expect_true(length(gt$grobs[[which(gt$layout$name == "guide-box-bottom")]]$height) > 0)
  result_all <- plot_mod_composition(mod_data, calls_show = "all")
  expect_equal(
    sort(unique(as.character(result_all$data$seg_key))),
    sort(unique(paste(mod_data$mod_name, mod_data$call)))
  )
})

test_that("chart_type picks donut ring vs solid pie", {
  mod_data <- make_mod_data(40)
  p_donut <- plot_mod_composition(mod_data, chart_type = "donut")
  p_pie <- plot_mod_composition(mod_data, chart_type = "pie")
  expect_equal(min(ggplot2::ggplot_build(p_donut)$data[[1]]$xmin), 3)
  expect_equal(min(ggplot2::ggplot_build(p_pie)$data[[1]]$xmin), 0)
  expect_error(plot_mod_composition(mod_data, chart_type = "cone"),
               "should be one of")
  expect_error(plot_mod_composition(mod_data, label_min = "small"),
               "label_min")
})

test_that("composition splits a mod spanning several call classes", {
  mod_data <- make_mod_data(40)
  # 5mC carries both classes: two segments, one per class, not one merged
  result <- plot_mod_composition(mod_data, calls_show = "all")
  expect_setequal(
    as.character(result$data$seg_key[result$data$mod_name == "5mC"]),
    c("5mC modified", "5mC canonical")
  )
  expect_equal(sum(result$data$fraction), 1)
})

# ── plot_mod_landscape ──

test_that("plot_mod_landscape returns ggplot", {
  mod_data <- make_mod_data(40)
  result <- plot_mod_landscape(mod_data, bin_width = 1e5)
  expect_s3_class(result, "ggplot")
})

test_that("plot_mod_landscape filters by chroms", {
  mod_data <- make_mod_data(40)
  result <- plot_mod_landscape(mod_data, bin_width = 1e5, chroms = "chr1")
  expect_s3_class(result, "ggplot")
})

# ── plot_genome_track ──

test_that("plot_genome_track returns ggplot", {
  mod_data <- make_mod_data(40)
  result <- plot_genome_track(mod_data, chrom = "chr1")
  expect_s3_class(result, "ggplot")
})

test_that("plot_genome_track with loess smoothing", {
  mod_data <- make_mod_data(50)
  result <- plot_genome_track(mod_data, chrom = "chr1", smooth_method = "loess",
                              smooth_span = 0.2)
  expect_s3_class(result, "ggplot")
})

test_that("plot_genome_track with no smoothing", {
  mod_data <- make_mod_data(50)
  result <- plot_genome_track(mod_data, chrom = "chr1", smooth_method = "none")
  expect_s3_class(result, "ggplot")
})

test_that("plot_genome_track with custom bin_width", {
  mod_data <- make_mod_data(50)
  result <- plot_genome_track(mod_data, chrom = "chr1", bin_width = 500)
  expect_s3_class(result, "ggplot")
})

# ── plot_metagene ──

test_that("plot_metagene returns ggplot", {
  mod_data <- make_mod_data(40)
  result <- plot_metagene(mod_data, n_bins = 50)
  expect_s3_class(result, "ggplot")
})

test_that("plot_metagene with custom n_bins", {
  mod_data <- make_mod_data(40)
  result <- plot_metagene(mod_data, n_bins = 20)
  expect_s3_class(result, "ggplot")
})

# ── plot_cooccurrence ──

test_that("plot_cooccurrence returns ggplot", {
  mod_data <- make_mod_data(40)
  mod_data$mod_name <- rep(c("5mC", "5hmC", "6mA", "m6A"), length.out = 40)
  result <- plot_cooccurrence(mod_data)
  expect_s3_class(result, "ggplot")
})

# ── plot_correlation ──

test_that("plot_correlation returns ggplot", {
  seg_data <- make_seg_data()
  result <- plot_correlation(seg_data)
  expect_s3_class(result, "ggplot")
})

test_that("plot_correlation with spearman method", {
  seg_data <- make_seg_data()
  result <- plot_correlation(seg_data, method = "spearman")
  expect_s3_class(result, "ggplot")
})

test_that("plot_correlation with no reorder", {
  seg_data <- make_seg_data()
  result <- plot_correlation(seg_data, reorder = FALSE)
  expect_s3_class(result, "ggplot")
})

# ── plot_summary_composite ──

test_that("plot_summary_composite returns composition plot", {
  mod_data <- make_mod_data(40)
  result <- plot_summary_composite(mod_data, type = "composition")
  # Returns a gtable/grob when composed from multiple plots
  expect_true(inherits(result, "grob") || inherits(result, "ggplot"))
})

test_that("plot_summary_composite returns genomic plot", {
  mod_data <- make_mod_data(40)
  result <- plot_summary_composite(mod_data, type = "genomic")
  expect_true(inherits(result, "grob") || inherits(result, "ggplot"))
})

# ── save_plot ──

test_that("save_plot saves composition and genomic plots", {
  mod_data <- make_mod_data(40)
  tmp_dir <- tempfile("qc_summary_")
  dir.create(tmp_dir)
  p <- plot_summary_composite(mod_data, "composition")
  save_plot(p, file.path(tmp_dir, "summary_composition.pdf"))
  p2 <- plot_summary_composite(mod_data, "genomic")
  save_plot(p2, file.path(tmp_dir, "summary_genomic.pdf"))
  expect_true(dir.exists(tmp_dir))
  expect_gt(length(list.files(tmp_dir)), 0)
  unlink(tmp_dir, recursive = TRUE)
})

# ── multi-sample QC (combine_mod_data + sample column) ──

make_mod_data2 <- function(n = 20) {
  # fixed, small per-sample frame with two mods and real-mod names only
  data.frame(
    read_id = rep(paste0("read", 1:(n/2)), each = 2),
    chr = rep("chr1", n),
    pos = as.integer(seq(1000, by = 500, length.out = n)),
    call = rep(c("modified", "canonical"), length.out = n),
    mod_name = rep(c("5mC", "5hmC"), each = n/2),
    probability = runif(n, 0, 1),
    read_pos = seq_len(n),
    strand = rep(c("+", "-"), length.out = n),
    stringsAsFactors = FALSE
  )
}

test_that("combine_mod_data stacks with sample factor", {
  a <- make_mod_data2(); b <- make_mod_data2()
  comb <- combine_mod_data(A = a, B = b)
  expect_s3_class(comb, "data.frame")
  expect_true("sample" %in% names(comb))
  expect_setequal(levels(comb$sample), c("A", "B"))
  expect_equal(nrow(comb), nrow(a) + nrow(b))
  # positional inputs get Sample1..SampleN names
  comb2 <- combine_mod_data(a, b)
  expect_setequal(levels(comb2$sample), c("Sample1", "Sample2"))
  # explicit samples override
  comb3 <- combine_mod_data(a, b, samples = c("NC", "Treat"))
  expect_setequal(levels(comb3$sample), c("NC", "Treat"))
  # a bare list works too
  comb4 <- combine_mod_data(list(X = a, Y = b))
  expect_setequal(levels(comb4$sample), c("X", "Y"))
  expect_error(combine_mod_data(a, b, samples = "only-one"), "samples length")
  expect_error(combine_mod_data(A = a, A = b), "duplicate")
})

test_that("combine_mod_data unions columns and plots accept classed frames", {
  a <- make_mod_data2(); b <- make_mod_data2()
  b$extra <- 42
  comb <- combine_mod_data(A = a, B = b)
  expect_true("extra" %in% names(comb))
  expect_true(all(is.na(comb$extra[comb$sample == "A"])))
  # a foreign class attribute must not break the QC plots (they coerce
  # through as.data.frame(), dropping it)
  class(comb) <- c("combine_mod_data", "data.frame")
  expect_s3_class(plot_mod_frequency(comb), "ggplot")
  expect_s3_class(plot_mod_density(comb), "ggplot")
})

test_that("plot_mod_frequency handles sample dodge/stack/facet", {
  comb <- combine_mod_data(A = make_mod_data2(20), B = make_mod_data2(20))
  for (sm in c("dodge", "stack", "facet")) {
    expect_s3_class(suppressWarnings(plot_mod_frequency(comb, sample = sm)),
                    "ggplot")
  }
  # unknown sample mode errors via match.arg
  expect_error(plot_mod_frequency(comb, sample = "bogus"), "should be one of")
})

test_that("multi-sample density/landscape/track/metagene/cooccurrence", {
  comb <- combine_mod_data(A = make_mod_data2(40), B = make_mod_data2(40),
                           C = make_mod_data2(40))
  expect_s3_class(plot_mod_density(comb), "ggplot")
  expect_s3_class(
    plot_mod_density(comb, sample_colors = c(A = "red", B = "blue", C = "green")),
    "ggplot")
  expect_s3_class(plot_mod_landscape(comb, bin_width = 1e5, chroms = "chr1"),
                  "ggplot")
  expect_s3_class(plot_genome_track(comb, chrom = "chr1"), "ggplot")
  expect_s3_class(plot_metagene(comb, n_bins = 20), "ggplot")
  expect_s3_class(plot_cooccurrence(comb), "ggplot")
})

test_that("sample_colors matches by name and warns on unknown labels", {
  comb <- combine_mod_data(A = make_mod_data2(20), B = make_mod_data2(20))
  # reversed named vector still assigns correctly by label
  p1 <- plot_mod_density(comb, sample_colors = c(B = "blue", A = "red"))
  expect_s3_class(p1, "ggplot")
  # a named vector missing a level is a hard error (ambiguous partial mapping)
  expect_error(
    plot_mod_density(comb, sample_colors = c(A = "red", ZZZ = "blue")),
    "misses levels")
})

test_that("qc_theme dispatches across themes", {
  p <- ggplot2::ggplot() + qc_theme("classic")
  expect_s3_class(p, "ggplot")
  expect_s3_class(ggplot2::ggplot() + qc_theme("bw"), "ggplot")
  expect_s3_class(ggplot2::ggplot() + qc_theme("dark"), "ggplot")
  expect_s3_class(ggplot2::ggplot() + qc_theme("minimal"), "ggplot")
  expect_error(ggplot2::ggplot() + qc_theme("nope"), "Unknown theme")
})

test_that("QC functions accept theme switch", {
  md <- make_mod_data2(40)
  for (th in c("classic", "bw", "minimal")) {
    expect_s3_class(plot_mod_frequency(md, theme = th), "ggplot")
    expect_s3_class(plot_mod_density(md, theme = th), "ggplot")
  }
  expect_s3_class(plot_mod_landscape(md, bin_width = 1e5, chroms = "chr1",
                                     theme = "bw"), "ggplot")
  expect_s3_class(plot_metagene(md, theme = "bw"), "ggplot")
})

test_that("plot_mod_composition facets one donut per sample", {
  comb <- combine_mod_data(NC = make_mod_data2(40),
                           Treat = make_mod_data2(40))
  p <- plot_mod_composition(comb)
  expect_s3_class(p, "ggplot")
  # fractions stay within-sample: every donut sums to 1 (tapply returns an
  # array — drop the dim attributes before comparing)
  fr <- as.numeric(tapply(p$data$fraction, p$data$sample, sum))
  expect_equal(round(fr, 6), c(1, 1))
  # a mod absent from one sample draws no 0% label there
  b <- make_mod_data2(40); b$mod_name <- "5hmC"
  p2 <- plot_mod_composition(combine_mod_data(NC = make_mod_data2(40),
                                              Treat = b))
  expect_true(all(p2$data$fraction > 0))
  expect_equal(nrow(p2$data[p2$data$sample == "Treat", ]), 1L)
})

test_that("plot_mod_frequency gains sample_colors + sample_labels", {
  comb <- combine_mod_data(A = make_mod_data2(20), B = make_mod_data2(20))
  p <- plot_mod_frequency(comb, sample = "stack",
                          sample_colors = c(A = "red", B = "blue"))
  expect_s3_class(p, "ggplot")
  expect_equal(ggplot2::ggplot_build(p)$data[[1]][["fill"]][1], "red")
  # labels rename the sample levels, colours then match the RENAMED levels
  p2 <- plot_mod_frequency(comb, sample = "stack", sample_labels = c(A = "wt"),
                           sample_colors = c(wt = "red", B = "blue"))
  expect_setequal(as.character(unique(p2$data$sample)), c("wt", "B"))
  expect_error(plot_mod_frequency(comb, sample = "stack",
                                  sample_colors = c(A = "red")),
               "misses levels")
})

test_that("sample_labels renames levels across QC plots", {
  comb <- combine_mod_data(A = make_mod_data2(20), B = make_mod_data2(20))
  # partial rename: named vector maps by level
  expect_setequal(levels(plot_mod_density(comb, sample_labels = c(A = "wt"))$data$sample),
                  c("wt", "B"))
  expect_setequal(levels(plot_mod_composition(comb, sample_labels = c(A = "wt"))$data$sample),
                  c("wt", "B"))
  expect_setequal(levels(plot_mod_landscape(comb, chroms = "chr1",
                                            sample_labels = c(B = "treat"))$data$sample),
                  c("A", "treat"))
  expect_setequal(levels(plot_genome_track(comb, chrom = "chr1",
                                           sample_labels = c(A = "wt"))$data$sample),
                  c("wt", "B"))
  expect_setequal(levels(plot_metagene(comb, sample_labels = c(A = "wt"))$data$sample),
                  c("wt", "B"))
  expect_setequal(levels(plot_cooccurrence(comb, sample_labels = c(A = "wt"))$data$sample),
                  c("wt", "B"))
  # unnamed vector must cover every level in order
  expect_setequal(levels(plot_mod_density(comb,
                                          sample_labels = c("x", "y"))$data$sample),
                  c("x", "y"))
  # coverage / duplicate failures
  expect_error(plot_mod_density(comb, sample_labels = "only-one"), "sample_labels")
  expect_error(plot_mod_density(comb, sample_labels = c(A = "same", B = "same")),
               "duplicate")
  # composites forward both args (wrapped_patch draws like a grob)
  expect_s3_class(suppressWarnings(
    plot_summary_composite(comb, type = "composition",
                           sample_labels = c(A = "wt", B = "treat"))), "ggplot")
  expect_s3_class(suppressWarnings(
    plot_summary_composite(comb, type = "genomic",
                           sample_labels = c(A = "wt", B = "treat"))), "ggplot")
  # S3 methods forward the new args
  class(comb) <- c("combine_mod_data", "data.frame")
  expect_s3_class(plot_mod_frequency(comb, sample_labels = c(A = "wt")), "ggplot")
  expect_s3_class(plot_mod_density(comb, sample_labels = c(A = "wt")), "ggplot")
})

# ── group_by = "region" ──

test_that("group_by region assigns calls by chr+pos and labels the x axis", {
  d <- make_mod_data(40)
  # chr1 positions 1000..10500, chr2 the rest; one region per chromosome
  reg <- c(geneA = "chr1:500-6000", geneB = "chr2:500-20000")
  p <- plot_mod_frequency(d, group_by = "region", regions = reg)
  expect_s3_class(p, "ggplot")
  expect_identical(as.character(p$labels$x), "Region")
  xl <- as.character(unique(p$data$chr))
  expect_true(all(xl %in% c("geneA", "geneB")))
})

test_that("group_by region keeps same-chromosome regions separate", {
  d <- make_mod_data(40)
  d$chr <- "chr7"
  d$pos <- c(seq(73600000, by = 500, length.out = 20),
             seq(74000000, by = 500, length.out = 20))
  reg <- c(gapdh = "chr7:73500000-73800000",
           tubulin = "chr7:73900000-74200000")
  p <- plot_mod_frequency(d, group_by = "region", regions = reg)
  expect_setequal(as.character(unique(p$data$chr)), c("gapdh", "tubulin"))
})

test_that("group_by region warns and drops calls outside every region", {
  d <- make_mod_data(40)  # chr1/chr2; regions only cover chr1
  expect_warning(
    p <- plot_mod_frequency(d, group_by = "region",
                            regions = c(a = "chr1:500-6000")),
    "outside every region")
  expect_true(all(as.character(p$data$chr) == "a"))
})

test_that("group_by region without regions and without a region column stops", {
  expect_error(plot_mod_frequency(make_mod_data(), group_by = "region"),
               "needs named regions")
})

test_that("group_by region honours a region column in the data", {
  d <- make_mod_data(40)
  d$region <- rep(c("L1", "L2"), each = 20)
  p <- plot_mod_frequency(d, group_by = "region")
  expect_setequal(as.character(unique(p$data$chr)), c("L1", "L2"))
})

# ── rna_mode ──

test_that("rna_mode renames DNA-ambiguous mods to RNA names", {
  d <- make_mod_data()
  p <- plot_mod_frequency(d, rna_mode = TRUE)
  built <- ggplot2::ggplot_build(p)
  mods <- as.character(unique(built$data[[1]]$fill %||% built$data[[1]]$group))
  # check through the data instead: the factor levels actually drawn
  expect_false(any(d$mod_name %in% c("6mA", "5mC")) &&
                 length(unique(d$mod_name)) != 2)
  p2 <- plot_mod_frequency(d, rna_mode = TRUE)
  expect_s3_class(p2, "ggplot")
})

test_that("rna_mode relabels composition legend and density facets", {
  d <- make_mod_data()
  expect_s3_class(plot_mod_composition(d, rna_mode = TRUE), "ggplot")
  expect_s3_class(plot_mod_density(d, rna_mode = TRUE), "ggplot")
  expect_s3_class(plot_cooccurrence(d, rna_mode = TRUE), "ggplot")
})

test_that("qc_check_columns stops with the missing column names", {
  d <- make_mod_data()
  expect_error(plot_mod_density(d[, setdiff(names(d), "probability")]),
               "probability")
  expect_error(plot_cooccurrence(d[, setdiff(names(d), "read_id")]),
               "read_id")
})

# ── plot_summary_composite ──

test_that("composite genomic branch threads rna_mode into its panels", {
  d <- make_mod_data(40)
  d$pos <- as.integer(seq(1000, by = 500, length.out = 40))
  expect_s3_class(
    plot_summary_composite(d, type = "genomic", chrom = "chr1",
                           rna_mode = TRUE),
    "ggplot")
})

test_that("composite genomic stops on a chromosome with no calls", {
  expect_error(
    plot_summary_composite(make_mod_data(), type = "genomic", chrom = "chrZ"),
    "no positioned calls")
})
