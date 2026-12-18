context("CLI flag parsing")

test_that("flag_spec creates a flag specification", {
  spec <- flag_spec("--bams", "bam_files",
                    type = "str_list",
                    help = "BAM files to process")
  expect_type(spec, "list")
  expect_equal(spec$dest, "bam_files")
  expect_equal(spec$type, "str_list")
  expect_true("--bams" %in% spec$flags)
})

test_that("flag_spec handles flag type (boolean)", {
  spec <- flag_spec("--verbose", "verbose",
                    type = "flag",
                    default = FALSE,
                    help = "Enable verbose output")
  expect_equal(spec$default, FALSE)
})

test_that("flag_spec handles neg_flag type", {
  spec <- flag_spec("--no-canonical", "show_canonical",
                    type = "neg_flag",
                    default = TRUE,
                    help = "Hide canonical marks")
  expect_equal(spec$type, "neg_flag")
})

test_that("flag_spec handles numeric type with validation range", {
  spec <- flag_spec("--min-prob", "meth_thresh",
                    type = "num",
                    default = 0.8,
                    validate = c(0, 1),
                    help = "Minimum probability threshold")
  expect_equal(length(spec$validate), 2)
  expect_equal(spec$validate, c(0, 1))
})

test_that("flag_spec handles int type", {
  spec <- flag_spec("--threads", "n_threads",
                    type = "int",
                    default = 1L,
                    help = "Number of threads")
  expect_equal(spec$default, 1L)
})

test_that("flag_spec handles str_list type", {
  spec <- flag_spec("--mods", "mods",
                    type = "str_list",
                    help = "Modification types")
  expect_equal(spec$type, "str_list")
})

test_that("flag_spec handles character vector validation", {
  spec <- flag_spec("--smooth-func", "smooth_func",
                    type = "str",
                    default = "hanning",
                    validate = c("hanning", "hamming", "flat"),
                    help = "Smoothing window function")
  expect_type(spec$validate, "character")
})

test_that("parse_flag_args parses string arguments", {
  specs <- list(
    flag_spec("--bams", "bam_files", type = "str_list",
              help = "BAM files"),
    flag_spec("--mods", "mods", type = "str_list",
              help = "Modification types")
  )
  result <- parse_flag_args(c("--bams", "a.bam,b.bam", "--mods", "5mC"), specs)
  expect_type(result, "list")
  expect_equal(result$bam_files, c("a.bam", "b.bam"))
  expect_equal(result$mods, "5mC")
})

test_that("parse_flag_args handles flag type", {
  specs <- list(
    flag_spec("--verbose", "verbose", type = "flag", default = FALSE,
              help = "Verbose output")
  )
  result <- parse_flag_args(c("--verbose"), specs)
  expect_true(result$verbose)

  result2 <- parse_flag_args(character(0), specs)
  expect_false(result2$verbose)
})

test_that("parse_flag_args handles neg_flag type", {
  specs <- list(
    flag_spec("--no-canonical", "show_canonical", type = "neg_flag",
              default = TRUE, help = "Hide canonical")
  )
  result <- parse_flag_args(c("--no-canonical"), specs)
  expect_false(result$show_canonical)
})

test_that("parse_flag_args handles numeric arguments", {
  specs <- list(
    flag_spec("--min-prob", "meth_thresh", type = "num", default = 0.8,
              help = "Min probability")
  )
  result <- parse_flag_args(c("--min-prob", "0.7"), specs)
  expect_equal(result$meth_thresh, 0.7)
})

test_that("parse_flag_args handles named numeric lists (per-mod thresholds)", {
  specs <- list(
    flag_spec("--meth-thresh", "meth_thresh", type = "named_num_list",
              default = 0.8, help = "Thresholds")
  )
  named <- parse_flag_args(c("--meth-thresh", "5mC=0.8,6mA=0.3"), specs)
  expect_equal(named$meth_thresh, c("5mC" = 0.8, "6mA" = 0.3))
  plain <- parse_flag_args(c("--meth-thresh", "0.9"), specs)
  expect_equal(plain$meth_thresh, 0.9)
  expect_error(parse_flag_args(c("--meth-thresh", "5mC=x"), specs),
               "NAME=VALUE")
})

test_that("parse_flag_args handles integer arguments", {
  specs <- list(
    flag_spec("--threads", "n_threads", type = "int", default = 1L,
              help = "Threads")
  )
  result <- parse_flag_args(c("--threads", "4"), specs)
  expect_equal(result$n_threads, 4L)
})

test_that("parse_flag_args uses defaults when flags not provided", {
  specs <- list(
    flag_spec("--bams", "bam_files", type = "str_list",
              help = "BAM files"),
    flag_spec("--mods", "mods", type = "str_list", default = "5mC",
              help = "Mod types"),
    flag_spec("--min-prob", "meth_thresh", type = "num", default = 0.85,
              help = "Min prob")
  )
  result <- parse_flag_args(c("--bams", "test.bam"), specs)
  expect_equal(result$bam_files, "test.bam")
  expect_equal(result$mods, "5mC")
  expect_equal(result$meth_thresh, 0.85)
})

test_that("parse_flag_args errors on unknown flags", {
  specs <- list(
    flag_spec("--bams", "bam_files", type = "str_list", help = "BAM files")
  )
  expect_error(
    parse_flag_args(c("--unknown-flag", "value"), specs),
    "Unknown flag"
  )
})

test_that("parse_flag_args handles num_list type", {
  specs <- list(
    flag_spec("--thresholds", "thresholds", type = "num_list",
              help = "Threshold values")
  )
  result <- parse_flag_args(c("--thresholds", "0.5,0.8"), specs)
  expect_equal(result$thresholds, c(0.5, 0.8))
})

test_that("gene-track styling flags map to plot function parameters", {
  bw <- bigwig_specs()
  dest_in <- function(specs, dest)
    any(vapply(specs, function(s) identical(s$dest, dest), logical(1)))
  new_dests <- c("exon_height", "exon_color", "exon_color_by",
                 "exon_color_palette", "intron_width", "intron_color",
                 "intron_linetype", "arrow_size", "arrow_color", "arrow_type",
                 "arrow_height_ratio", "utr_height_ratio")
  for (dest in new_dests) {
    expect_true(dest_in(bw, dest), info = paste("bigwig missing", dest))
    expect_true(dest %in% names(formals(ggMod::plot_bigwig)),
                info = paste("plot_bigwig missing", dest))
  }
  expect_true(dest_in(locus_specs(), "arrow_height_ratio"))
  expect_true("arrow_height_ratio" %in% names(formals(ggMod::plot_locus)))
})

test_that("link and heatmap flags map to plot_bigwig parameters", {
  bw <- bigwig_specs()
  dest_in <- function(specs, dest)
    any(vapply(specs, function(s) identical(s$dest, dest), logical(1)))
  dests <- c("link_files", "link_labels", "link_colors", "link_color_col",
             "link_palette", "link_linewidth", "link_linetype",
             "link_arc_height", "link_space",
             "ht_matrix", "ht_color", "ht_color_range", "ht_scale", "ht_pos")
  for (dest in dests) {
    expect_true(dest_in(bw, dest), info = paste("bigwig missing", dest))
    expect_true(dest %in% names(formals(ggMod::plot_bigwig)),
                info = paste("plot_bigwig missing", dest))
  }
  # --links parses as a comma-split file list
  opt <- parse_flag_args(c("--links", "a.bed5,b.bed5"), bigwig_specs())
  expect_equal(opt$link_files, c("a.bed5", "b.bed5"))
  # --ht-color-range parses negative values as a num_list
  opt <- parse_flag_args(c("--ht-color-range", "-2,0,2"), bigwig_specs())
  expect_equal(opt$ht_color_range, c(-2, 0, 2))
})

test_that("locus specs expose ambiguous/exon-filter flags matching plot_locus", {
  sp <- Filter(function(x) !is.null(x$dest), locus_specs())
  dests <- vapply(sp, function(x) x$dest, character(1))
  new_dests <- c("show_ambiguous", "Exon_filter", "ambig_shape",
                 "ambig_color", "ambig_size", "ambig_alpha")
  expect_true(all(new_dests %in% dests))
  # defaults: FALSE / TRUE / #999999 / NULL / 0.5 (26-9-10: ambiguous off by default)
  expect_equal(sp[[which(dests == "show_ambiguous")[1]]]$default, FALSE)
  expect_equal(sp[[which(dests == "Exon_filter")]]$default, TRUE)
  expect_equal(sp[[which(dests == "ambig_shape")]]$default, NULL)
  expect_equal(sp[[which(dests == "ambig_color")]]$default, "#999999")
  expect_equal(sp[[which(dests == "ambig_size")]]$default, NULL)
  expect_equal(sp[[which(dests == "ambig_alpha")]]$default, 0.5)
  # dests must be real plot_locus params (do.call contract)
  expect_true(all(new_dests %in% names(formals(ggMod::plot_locus))))
})

test_that("parse_flag_args handles the ambiguous flag pair", {
  specs <- list(
    flag_spec("--ambiguous", "show_ambiguous", type = "flag", default = TRUE,
              help = "Keep ambiguous"),
    flag_spec("--no-ambiguous", "show_ambiguous", type = "neg_flag",
              default = TRUE, help = "Drop ambiguous")
  )
  expect_true(parse_flag_args(character(0), specs)$show_ambiguous)
  expect_false(parse_flag_args(c("--no-ambiguous"), specs)$show_ambiguous)
  expect_true(parse_flag_args(c("--ambiguous"), specs)$show_ambiguous)
})

# --- annotate / enrich / metagene subcommands ---------------------------------

mk_cli_annot_fixture <- function() {
  gtf <- file.path(tempdir(), "cli_annot.gtf")
  g <- function(feat, s, e, strand, gid, gname) {
    paste0("chr1\tsrc\t", feat, "\t", s, "\t", e, "\t.\t", strand, "\t.\t",
           'gene_id "', gid, '"; transcript_id "T1"; gene_name "', gname,
           '"; gene_biotype "protein_coding";')
  }
  writeLines(c(
    g("gene", 1000, 5000, "+", "G1", "GeneA"),
    g("transcript", 1000, 5000, "+", "G1", "GeneA"),
    g("exon", 1000, 5000, "+", "G1", "GeneA"),
    g("CDS", 1500, 4500, "+", "G1", "GeneA")
  ), gtf)
  bed <- file.path(tempdir(), "cli_dmr.bed")
  writeLines(c("chr1\t499\t600\tdmr1", "chr1\t3599\t3700\tdmr2"), bed)
  list(gtf = gtf, bed = bed)
}

test_that("annotate/enrich/metagene specs map flags to function parameters", {
  a_dests <- vapply(annotate_specs(), function(s) s$dest, character(1))
  expect_true(all(c("gtf_file", "cpg_file", "tss_up", "shore", "output") %in% a_dests))

  e_dests <- vapply(enrich_specs(), function(s) s$dest, character(1))
  expect_true(all(c("gtf_file", "background", "go", "kegg", "great", "ai",
                    "ai_provider", "topn") %in% e_dests))

  m_dests <- vapply(metagene_specs(), function(s) s$dest, character(1))
  expect_true(all(c("labels", "chrom", "n_bins", "flank_bins", "max_rows") %in% m_dests))
})

test_that("parse_annotate_args validates required flags and defaults", {
  fx <- mk_cli_annot_fixture()
  expect_error(parse_annotate_args(fx$bed), "--gtf")
  parsed <- parse_annotate_args(c(fx$bed, "--gtf", fx$gtf))
  expect_identical(parsed$regions_file, fx$bed)
  expect_identical(parsed$dedupe, TRUE)   # --no-dedup absent
  expect_true(grepl("annotate_cli_dmr\\.tsv$", parsed$output))
  parsed2 <- parse_annotate_args(c(fx$bed, "--gtf", fx$gtf, "--no-dedup",
                                   "--tss-up", "500"))
  expect_identical(parsed2$dedupe, FALSE)
  expect_identical(parsed2$tss_up, 500L)
})

test_that("parse_metagene_args labels and dir validation", {
  d <- tempdir()
  expect_error(parse_metagene_args(c("/nonexistent/dir", "--gtf", "x.gtf")),
               "modcalls")
  parsed <- parse_metagene_args(c(d, "--chrom", "chr8", "--no-cluster"))
  expect_identical(names(parsed$modcalls_dirs), basename(d))
  expect_identical(parsed$cluster_rows, FALSE)
  expect_error(parse_metagene_args(c(d, "--labels", "a,b")), "one label per")
})

test_that("ggMod_cli annotate runs end-to-end on synthetic files", {
  fx <- mk_cli_annot_fixture()
  out <- file.path(tempdir(), "cli_annot_out.tsv")
  ggMod_cli(c("annotate", fx$bed, "--gtf", fx$gtf, "--output", out))
  res <- utils::read.delim(out, stringsAsFactors = FALSE)
  expect_identical(nrow(res), 2L)
  expect_true("GeneA" %in% res$gene_name)
  expect_identical(res$feature[1], "Promoter")
})

test_that("ggMod_cli enrich annotates and enriches from a regions BED", {
  fx <- mk_cli_annot_fixture()
  # background = the same windows split so the universe is a superset
  bg <- file.path(tempdir(), "cli_bg.bed")
  writeLines(c("chr1\t499\t600\tdmr1", "chr1\t3599\t3700\tdmr2",
               "chr1\t5999\t6100\tbg3"), bg)
  stem <- file.path(tempdir(), "cli_enrich_out")
  ggMod_cli(c("enrich", fx$bed, "--gtf", fx$gtf, "--background", bg,
              "--output", stem))
  expect_true(file.exists(paste0(stem, "_feature_enrichment.tsv")))
  expect_true(file.exists(paste0(stem, "_gene_targets.tsv")))
  te <- utils::read.delim(paste0(stem, "_feature_enrichment.tsv"),
                          stringsAsFactors = FALSE)
  expect_true(all(c("pvalue", "padj", "fold_enrichment") %in% names(te)))
})

test_that("ggMod_cli enrich --ai without a key fails cleanly after the tables", {
  fx <- mk_cli_annot_fixture()
  # hide both env keys and a real user ai.conf (ggmod_ai_setup)
  withr::local_envvar(c(GG_MOD_AI_API_KEY = "", ANTHROPIC_API_KEY = "",
                        OPENAI_API_KEY = "",
                        GG_MOD_AI_CONFIG = tempfile(fileext = ".conf")))
  stem <- file.path(tempdir(), "cli_enrich_ai")
  expect_error(
    ggMod_cli(c("enrich", fx$bed, "--gtf", fx$gtf, "--ai", "--output", stem)),
    "GG_MOD_AI_API_KEY")
  # tables written before the AI step still exist
  expect_true(file.exists(paste0(stem, "_gene_targets.tsv")))
})

test_that("parse_ylim_flag handles global and per-track forms", {
  # global 'min,max' stays numeric
  expect_equal(parse_ylim_flag(c("0", "100")), c(0, 100))
  expect_equal(parse_ylim_flag(c("-0.05", "0.6")), c(-0.05, 0.6))
  expect_null(parse_ylim_flag(NULL))
  # per-track 'label:min-max' entries become a named list
  out <- parse_ylim_flag(c("TU_RNA_TU:0-10", "TU_Pacbio_TU:0-100"))
  expect_type(out, "list")
  expect_equal(out$TU_RNA_TU, c(0, 10))
  expect_equal(out$TU_Pacbio_TU, c(0, 100))
  # negative bounds parse
  out <- parse_ylim_flag(c("A:-5-5"))
  expect_equal(out$A, c(-5, 5))
  # mixed forms and malformed entries are hard errors
  expect_error(parse_ylim_flag(c("A:0-10", "5")), "not both")
  expect_error(parse_ylim_flag(c("A:0")), "label:min-max")
  expect_error(parse_ylim_flag(c("x", "y")), "min,max")
})

test_that("bigwig --ylim parses through to the params list", {
  opt <- parse_flag_args(c("--ylim", "0,100"), bigwig_specs())
  expect_equal(parse_ylim_flag(opt$ylim), c(0, 100))
  opt <- parse_flag_args(c("--ylim", "RS2:0-10,RS8:0-100"), bigwig_specs())
  expect_equal(parse_ylim_flag(opt$ylim)$RS8, c(0, 100))
})
