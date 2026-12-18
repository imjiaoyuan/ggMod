# AI interpretation module: prompt assembly and config resolution are tested
# offline; the network call only runs behind an explicit opt-in gate.

test_that("ai_config resolves explicit args over env vars and defaults", {
  # keep a real user ai.conf (ggmod_ai_setup) out of the resolution test
  withr::local_envvar(GG_MOD_AI_CONFIG = tempfile(fileext = ".conf"))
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
  expect_identical(cfg3$model, "claude-sonnet-4-5")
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

  # a custom base URL (DeepSeek, proxy, ...) has no default model
  Sys.unsetenv(c("GG_MOD_AI_MODEL", "GG_MOD_AI_BASE_URL"))
  expect_error(ai_config(api_key = "k", base_url = "https://api.deepseek.com"),
               "explicit model")
  cfg5 <- ai_config(api_key = "k", base_url = "https://api.deepseek.com",
                    model = "deepseek-chat")
  expect_identical(cfg5$model, "deepseek-chat")
  expect_identical(cfg5$base_url, "https://api.deepseek.com")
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

test_that("interpretation_missing_sections flags omitted headings", {
  full <- paste(
    "# Overview", "x", "## Genomic-feature distribution", "x",
    "## Pathway findings", "x", "## Top candidate genes", "x",
    "## Caveats", "x", "## Suggested follow-up analyses", "x", sep = "\n")
  expect_identical(interpretation_missing_sections(full), character(0))
  partial <- "### 1. Overview\nx\n## Caveats\ny"
  miss <- interpretation_missing_sections(partial)
  expect_false("Overview" %in% miss)
  expect_false("Caveats" %in% miss)
  expect_true("Pathway findings" %in% miss)
})

test_that("interpret_enrichment warns when the model omits required sections", {
  testthat::local_mocked_bindings(
    ai_complete = function(...) list(content = "# Overview\nonly overview",
                                     usage = NULL, model = "m"),
    .package = "ggMod")
  expect_warning(
    out <- interpret_enrichment(annotated = data.frame(feature = "Promoter")),
    "omitted requested section")
  expect_s3_class(out, "ggMod_interpretation")
  expect_true("Pathway findings" %in% attr(out, "missing_sections"))
})

# Offline provider/client compatibility via a localhost mock HTTP server ------

test_that("ai_complete speaks Anthropic and OpenAI protocols on every client", {
  available <- c("httr2", "httr", "curl")
  available <- available[vapply(available, function(p) {
    if (p == "httr2") requireNamespace("httr2", quietly = TRUE)
    else requireNamespace(p, quietly = TRUE) &&
         requireNamespace("jsonlite", quietly = TRUE)
  }, logical(1))]
  skip_if(!length(available), "no optional HTTP client installed")
  withr::local_options(ggMod.ai_backoff = 0)
  for (cl in available) {
    srv_a <- mock_ai_server(list(list(body = mock_anthropic_body("alpha ok"))))
    on.exit(srv_a$stop(), add = TRUE)
    withr::local_options(ggMod.ai_client = cl)
    res_a <- ai_complete("hello", system_prompt = "sys",
                         provider = "anthropic", api_key = "ak",
                         base_url = srv_a$url, model = "claude-test",
                         timeout_sec = 20, max_retries = 0)
    expect_identical(res_a$content, "alpha ok", info = cl)
    expect_identical(res_a$provider, "anthropic")
    reqs <- srv_a$requests()
    expect_match(reqs[[1]]$request_line, "POST /v1/messages")
    hdrs <- tolower(reqs[[1]]$headers)
    expect_true(any(grepl("^x-api-key: ak", hdrs)), info = cl)
    expect_true(any(grepl("^anthropic-version:", hdrs)))
    body <- jsonlite::fromJSON(reqs[[1]]$body, simplifyVector = FALSE)
    expect_identical(body$model, "claude-test")
    expect_identical(body$system, "sys")

    srv_o <- mock_ai_server(list(list(body = mock_openai_body("oai ok"))))
    on.exit(srv_o$stop(), add = TRUE)
    res_o <- ai_complete("hello", system_prompt = "sys",
                         provider = "openai", api_key = "ok",
                         base_url = srv_o$url, model = "gpt-test",
                         timeout_sec = 20, max_retries = 0)
    expect_identical(res_o$content, "oai ok", info = cl)
    reqs_o <- srv_o$requests()
    expect_match(reqs_o[[1]]$request_line, "POST /chat/completions")
    hdrs_o <- tolower(reqs_o[[1]]$headers)
    expect_true(any(grepl("^authorization: bearer ok", hdrs_o)), info = cl)
    body_o <- jsonlite::fromJSON(reqs_o[[1]]$body, simplifyVector = FALSE)
    expect_identical(body_o$messages[[1]]$role, "system")
    expect_identical(body_o$messages[[2]]$content, "hello")
    srv_a$stop(); srv_o$stop()
  }
})

test_that("ai_complete retries transient HTTP failures and reports 404 hints", {
  skip_if_not(requireNamespace("httr2", quietly = TRUE))
  withr::local_options(ggMod.ai_backoff = 0, ggMod.ai_client = "httr2")

  srv <- mock_ai_server(list(
    list(status = 503L, body = "busy"),
    list(status = 200L, body = mock_openai_body("recovered"))))
  on.exit(srv$stop(), add = TRUE)
  res <- ai_complete("hi", provider = "openai", api_key = "k",
                     base_url = srv$url, model = "m", max_retries = 2)
  expect_identical(res$content, "recovered")
  expect_length(srv$requests(), 2L)

  srv404 <- mock_ai_server(list(list(status = 404L, body = "{}")))
  on.exit(srv404$stop(), add = TRUE)
  expect_error(ai_complete("hi", provider = "anthropic", api_key = "k",
                           base_url = srv404$url, model = "bad-model",
                           max_retries = 0),
               "GG_MOD_AI_MODEL")
  srv404$stop()
})

test_that("ai_complete streams SSE deltas for both protocols", {
  skip_if_not(requireNamespace("httr2", quietly = TRUE))
  withr::local_options(ggMod.ai_backoff = 0, ggMod.ai_client = "httr2")
  anthropic_sse <- paste(
    'event: message_start', 'data: {"type":"message_start"}', '',
    'event: content_block_delta',
    'data: {"type":"content_block_delta","index":0,"delta":{"type":"text_delta","text":"Hel"}}', '',
    'event: content_block_delta',
    'data: {"type":"content_block_delta","index":0,"delta":{"type":"text_delta","text":"lo"}}', '',
    'event: message_stop', 'data: {"type":"message_stop"}', '', sep = "\n")
  srv_a <- mock_ai_server(list(list(content_type = "text/event-stream",
                                    body = anthropic_sse)))
  on.exit(srv_a$stop(), add = TRUE)
  res_a <- ai_complete("hi", provider = "anthropic", api_key = "k",
                       base_url = srv_a$url, model = "m", stream = TRUE,
                       max_retries = 0)
  expect_identical(res_a$content, "Hello")
  body_a <- jsonlite::fromJSON(srv_a$requests()[[1]]$body, simplifyVector = FALSE)
  expect_true(isTRUE(body_a$stream))

  openai_sse <- paste(
    'data: {"choices":[{"delta":{"content":"Wor"}}]}', '',
    'data: {"choices":[{"delta":{"content":"ld"}}]}', '',
    'data: [DONE]', '', sep = "\n")
  srv_o <- mock_ai_server(list(list(content_type = "text/event-stream",
                                    body = openai_sse)))
  on.exit(srv_o$stop(), add = TRUE)
  res_o <- ai_complete("hi", provider = "openai", api_key = "k",
                       base_url = srv_o$url, model = "m", stream = TRUE,
                       max_retries = 0)
  expect_identical(res_o$content, "World")
  srv_a$stop(); srv_o$stop()
})

test_that("stream = TRUE fails loudly without httr2", {
  withr::local_options(ggMod.ai_client = "curl")
  skip_if_not(requireNamespace("curl", quietly = TRUE) &&
                requireNamespace("jsonlite", quietly = TRUE))
  srv <- mock_ai_server(list(list(body = mock_openai_body("unused"))))
  on.exit(srv$stop(), add = TRUE)
  expect_error(ai_complete("hi", provider = "openai", api_key = "k",
                           base_url = srv$url, model = "m", stream = TRUE,
                           max_retries = 0),
               "httr2")
  srv$stop()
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
