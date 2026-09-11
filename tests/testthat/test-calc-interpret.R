# AI interpretation module: prompt assembly and config resolution are tested
# offline; the network call only runs behind an explicit opt-in gate.

test_that("ai_config resolves explicit args over env vars and defaults", {
  cfg <- ai_config(provider = "anthropic", api_key = "k",
                   base_url = "https://example.com/", model = "m1")
  expect_identical(cfg$provider, "anthropic")
  expect_identical(cfg$api_key, "k")
  expect_identical(cfg$base_url, "https://example.com")  # trailing / stripped
  expect_identical(cfg$model, "m1")

  # defaults: provider anthropic, claude model, official base
  Sys.setenv(GG_MOD_AI_API_KEY = "envkey")
  on.exit(Sys.unsetenv("GG_MOD_AI_API_KEY"), add = TRUE)
  cfg2 <- ai_config(api_key = "explicit")   # explicit beats env
  expect_identical(cfg2$api_key, "explicit")
  cfg3 <- ai_config()
  expect_identical(cfg3$api_key, "envkey")
  expect_identical(cfg3$model, "claude-opus-5")
  expect_identical(cfg3$base_url, "https://api.anthropic.com")

  # openai provider reads OPENAI_API_KEY fallback and defaults to gpt-4o
  # (GG_MOD_AI_API_KEY is unset first: it would win for any provider)
  Sys.unsetenv("GG_MOD_AI_API_KEY")
  Sys.setenv(OPENAI_API_KEY = "oai")
  on.exit(Sys.unsetenv("OPENAI_API_KEY"), add = TRUE)
  cfg4 <- ai_config(provider = "openai")
  expect_identical(cfg4$api_key, "oai")
  expect_identical(cfg4$model, "gpt-4o")

  # missing key stops with the env var names
  Sys.setenv(GG_MOD_AI_API_KEY = "")
  expect_error(ai_config(), "GG_MOD_AI_API_KEY")
})

test_that("build_interpretation_prompt assembles capped blocks offline", {
  annotated <- data.frame(
    feature = rep(c("Promoter", "Exon"), c(6L, 4L)),
    cpg_context = c(rep("Island", 5L), rep("Open Sea", 5L)),
    stringsAsFactors = FALSE)
  enr <- data.frame(
    category = "feature", term = c("Promoter", "Exon"),
    count_query = c(6L, 4L), total_query = 10L,
    count_bg = c(10L, 90L), total_bg = 100L,
    expected = c(1, 9), fold_enrichment = c(6, 0.44),
    log2_fold_enrichment = c(2.58, -1.18),
    pvalue = c(1e-4, 0.9), padj = c(2e-4, 0.9),
    stringsAsFactors = FALSE)
  ga <- list(targets = data.frame(
    gene_id = c("G1", "G2"), gene_name = c("GeneA", "GeneB"),
    chrom = c("chr1", "chr1"), n_regions = c(5L, 2L),
    dist_min_tss = c(-1200, 8000), dist_mean_tss = c(-500, 9000),
    stringsAsFactors = FALSE))
  dmr <- data.frame(
    seg_chrom = c("chr1"), seg_start = c(1000L), seg_end = c(2000L),
    diff_frac = c(-0.45), pvalue = c(1e-5), padj = c(2e-5),
    significant = c("Y"), stringsAsFactors = FALSE)

  p <- build_interpretation_prompt(
    annotated = annotated, feature_enrichment = enr, gene_assignment = ga,
    dmr_table = dmr, extra_context = "hypothalamus single-cell data")
  expect_type(p, "character")
  # every requested block is present
  for (frag in c("Region annotation summary", "Feature enrichment",
                 "DMR-linked genes", "DMR table digest", "GeneA",
                 "hypothalamus single-cell data")) {
    expect_true(grepl(frag, p, fixed = TRUE), info = frag)
  }

  # empty inputs render "none" instead of failing
  p2 <- build_interpretation_prompt(go_results = NULL)
  expect_true(grepl("GO enrichment", p2, fixed = TRUE))
  expect_true(grepl("- none", p2, fixed = TRUE))

  # hard cap: a giant extra_context truncates with a note
  big <- paste(rep_len("lorem ipsum dolor sit amet ", 4000L), collapse = "")
  p3 <- build_interpretation_prompt(extra_context = big)
  expect_true(nchar(p3) <= 15100L)
  expect_true(grepl("truncated", p3, fixed = TRUE))
})

test_that("ai client detection reports a usable client or a clear error", {
  # httr2/httr/curl are optional Suggests probed at runtime, so a client-less
  # machine is still a valid outcome: only then must the failure carry the
  # install hint rather than something opaque.
  cl <- tryCatch(.need_ai_client(), error = function(e) e)
  if (inherits(cl, "error")) {
    expect_match(conditionMessage(cl), "HTTP client", fixed = TRUE)
    expect_match(conditionMessage(cl), "install.packages", fixed = TRUE)
  } else {
    expect_true(cl %in% c("httr2", "httr", "curl"))
  }
})

test_that("interpret_enrichment requires at least one table", {
  expect_error(interpret_enrichment(), "nothing to interpret")
})

# Live network smoke: opt-in only (needs a key AND GG_MOD_AI_TEST=1)
test_that("ai_complete live smoke (opt-in)", {
  skip_if_not(identical(Sys.getenv("GG_MOD_AI_TEST"), "1"))
  skip_if_missing_key <- function() {
    if (!nzchar(Sys.getenv("GG_MOD_AI_API_KEY")) &&
        !nzchar(Sys.getenv("ANTHROPIC_API_KEY"))) skip("no API key")
  }
  skip_if_missing_key()
  res <- ai_complete("Reply with exactly the word: ok", max_tokens = 64L)
  expect_type(res$content, "character")
  expect_true(nzchar(res$content))
})
