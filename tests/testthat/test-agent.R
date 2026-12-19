# ggMod agent: config file, meta tools and the tool-call loop (offline).

agent_test_env <- function(config = tempfile(fileext = ".conf"),
                           env = parent.frame()) {
  # .local_envir must point at the test environment: the default is
  # local_envvar()'s own caller, which would restore the vars on return
  withr::local_envvar(c(
    GG_MOD_AI_CONFIG = config,
    GG_MOD_AI_API_KEY = NA, GG_MOD_AI_BASE_URL = NA, GG_MOD_AI_MODEL = NA,
    GG_MOD_AI_PROVIDER = NA, OPENAI_API_KEY = NA, ANTHROPIC_API_KEY = NA),
    .local_envir = env)
}

test_that("ggmod_ai_setup writes the config file ai_config() reads", {
  agent_test_env()
  path <- tempfile("ai-", fileext = ".conf")
  withr::local_envvar(GG_MOD_AI_CONFIG = path)

  expect_error(ggmod_ai_setup(api_key = ""), "api_key")
  expect_error(ggmod_ai_setup(api_key = "k", provider = "nope"), "provider")
  ggmod_ai_setup(api_key = "ck", base_url = "https://api.deepseek.com/v1/",
                 model = "deepseek-chat")
  expect_true(file.exists(path))
  if (.Platform$OS.type != "windows")
    expect_identical(as.character(file.info(path)$mode), "600")

  cfg <- ai_config(provider_default = "openai")
  expect_identical(cfg$provider, "openai")
  expect_identical(cfg$api_key, "ck")
  expect_identical(cfg$base_url, "https://api.deepseek.com/v1")  # trailing / stripped
  expect_identical(cfg$model, "deepseek-chat")

  # explicit argument and environment variable still beat the file
  expect_identical(ai_config(api_key = "explicit")$api_key, "explicit")
  withr::local_envvar(GG_MOD_AI_API_KEY = "fromenv")
  expect_identical(ai_config(api_key = NULL)$api_key, "fromenv")
})

test_that("a missing config file leaves ai_config() on its defaults", {
  agent_test_env()
  expect_error(ai_config(), "GG_MOD_AI_API_KEY")
  expect_identical(ai_config(api_key = "k", provider_default = "openai")$provider, "openai")
  expect_identical(ai_config(api_key = "k", provider_default = "openai")$model, "gpt-4o")
})

# plot_bed() measures label widths with graphics::strwidth(), which opens the
# default device in a non-interactive session; close what a call opened so the
# leftover device cannot leak into later test files.
close_new_devices <- function(n) {
  while (length(dev.list()) > n) grDevices::dev.off()
}

test_that("agent meta tools expose the allow-list and execute through mcp_api_call", {
  session <- .agent_new_session(tempfile("agent-out-"))
  expect_true(dir.exists(session$dir))

  catalogue <- .agent_run_meta_tool("ggmod_catalog", list(), session)
  expect_false(catalogue$error)
  expect_match(catalogue$text, "plot_locus")

  plots <- .agent_run_meta_tool("ggmod_catalog", list(role = "plot"), session)
  expect_match(plots$text, "## plot")
  expect_false(grepl("read_mod_bam", plots$text, fixed = TRUE))
  expect_true(.agent_run_meta_tool("ggmod_catalog", list(role = "zzz"), session)$error)

  help_res <- .agent_run_meta_tool("ggmod_help",
    list(functions = list("plot_locus")), session)
  expect_false(help_res$error)
  expect_match(help_res$text, "- bam_files = NULL", fixed = TRUE)
  expect_match(help_res$text, "- region = NULL", fixed = TRUE)
  expect_match(help_res$text, "- mods = NULL", fixed = TRUE)
  expect_true(.agent_run_meta_tool("ggmod_help",
    list(functions = list("no_such_fn")), session)$error)

  ok <- .agent_run_meta_tool("ggmod_call", list(`function` = "ks_test_meth",
    args = list(x = c(0.1, 0.2, 0.3), y = c(0.8, 0.9, 0.7))), session)
  expect_false(ok$error)
  expect_match(ok$text, "ks_test_meth completed; object handle: obj-")
  expect_match(ok$text, "members: statistic, pvalue")

  # a plotting call returns the saved PNG path as an artifact
  bed <- tempfile(fileext = ".bed")
  writeLines(c("chr1\t100\t200", "chr1\t300\t350"), bed)
  n_dev <- length(dev.list())
  plot_res <- .agent_run_meta_tool("ggmod_call", list(`function` = "plot_bed",
    args = list(bed_files = bed, region = "chr1:1-1000")), session)
  close_new_devices(n_dev)
  expect_false(plot_res$error)
  expect_length(plot_res$artifacts, 1L)
  expect_true(file.exists(plot_res$artifacts[[1]]$path))
  expect_match(plot_res$artifacts[[1]]$path, "\\.png$")

  # unknown function, unknown argument, missing file and unknown tool all come
  # back as error text the model can read and correct
  bad_fn <- .agent_run_meta_tool("ggmod_call", list(`function` = "no_such_fn"), session)
  expect_true(bad_fn$error)
  expect_match(bad_fn$text, "not an available ggMod function")
  bad_arg <- .agent_run_meta_tool("ggmod_call",
    list(`function` = "plot_bed", args = list(bogus = 1)), session)
  expect_true(bad_arg$error)
  expect_match(bad_arg$text, "unknown argument")
  missing <- .agent_run_meta_tool("ggmod_call",
    list(`function` = "read_mod_bam", args = list(bam_path = tempfile(fileext = ".bam"))),
    session)
  expect_true(missing$error)
  expect_match(missing$text, "not found")
  bad_tool <- .agent_run_meta_tool("write_file", list(), session)
  expect_true(bad_tool$error)
  expect_match(bad_tool$text, "unknown tool")
})

test_that("agent defaults leave display caps and optional panels unset", {
  session <- .agent_new_session(tempfile("agent-out-"))
  catalogue <- .agent_run_meta_tool("ggmod_catalog", list(role = "plot"), session)
  locus_line <- grep("^- plot_locus:", strsplit(catalogue$text, "\n")[[1]], value = TRUE)
  expect_length(locus_line, 1L)
  expect_false(grepl("max_reads", locus_line, fixed = TRUE))
  expect_false(grepl("freq", locus_line, ignore.case = TRUE))

  prompt <- .agent_system_prompt(character(), session$dir)
  expect_match(prompt, "never pass max_reads")
  expect_match(prompt, "Show_mod_freq")

  # MCP schemas and handlers must not force a read cap or the frequency panel
  api_props <- mcp_api_schema("plot_locus")$properties
  expect_null(api_props$max_reads$maximum)
  expect_null(api_props$Show_mod_freq$default)
  tool_props <- mcp_tool_plot_locus()$inputSchema$properties
  expect_null(tool_props$max_reads$maximum)
  expect_null(tool_props$Show_mod_freq$default)
  expect_false("max_reads" %in% names(mcp_limits()))
})

test_that("agent inventory lists given files and finds inputs by type", {
  session <- .agent_new_session(tempfile("agent-out-"))
  bam <- tempfile(fileext = ".bam")
  file.create(bam)
  inv <- .agent_inventory(c(bam, tempfile(fileext = ".bw")), session)
  expect_match(inv[1], "^bam  ")
  expect_match(inv[2], "^missing  ")

  dir <- tempfile("find-")
  dir.create(dir)
  bw <- file.path(dir, "sample.bigWig")
  file.create(bw)
  found <- .agent_run_meta_tool("ggmod_find",
    list(directory = dir, types = list("bigwig")), session)
  expect_false(found$error)
  expect_match(found$text, basename(bw), fixed = TRUE)
})

test_that("ggmod_agent drives the tool loop over an OpenAI-compatible endpoint", {
  skip_if_not(requireNamespace("httr2", quietly = TRUE))
  withr::local_options(ggMod.ai_backoff = 0, ggMod.ai_client = "httr2")
  agent_test_env()

  bed <- tempfile(fileext = ".bed")
  writeLines(c("chr1\t100\t200", "chr1\t300\t350"), bed)
  tool_call <- list(list(id = "call_1", type = "function",
    `function` = list(name = "ggmod_catalog", arguments = "{}")))
  plot_call <- list(list(id = "call_2", type = "function",
    `function` = list(name = "ggmod_call", arguments = as.character(jsonlite::toJSON(
      list(`function` = "plot_bed",
           args = list(bed_files = bed, region = "chr1:1-1000")),
      auto_unbox = TRUE)))))
  tool_body <- function(tcs) as.character(jsonlite::toJSON(list(
    choices = list(list(
      message = list(role = "assistant", content = "", tool_calls = tcs),
      finish_reason = "tool_calls")),
    usage = list(prompt_tokens = 10L, completion_tokens = 5L)), auto_unbox = TRUE))
  srv <- mock_ai_server(list(
    list(body = tool_body(tool_call)),
    list(body = tool_body(plot_call)),
    list(body = as.character(mock_openai_body("all done")))))
  on.exit(srv$stop(), add = TRUE)

  n_dev <- length(dev.list())
  res <- ggmod_agent("list the available ggMod functions",
                     files = character(), output_dir = tempfile("agent-out-"),
                     api_key = "k", base_url = srv$url, model = "m-test",
                     max_steps = 5L, timeout_sec = 20, verbose = TRUE)
  close_new_devices(n_dev)
  expect_true(res$ok)
  expect_identical(res$answer, "all done")
  expect_identical(res$steps, 3L)
  expect_length(res$transcript, 2L)
  expect_identical(res$transcript[[1]]$tool, "ggmod_catalog")
  expect_true(res$transcript[[1]]$ok)
  expect_match(res$transcript[[1]]$text, "plot_locus")
  expect_identical(res$transcript[[2]]$tool, "ggmod_call")
  expect_true(res$transcript[[2]]$ok)
  expect_length(res$artifacts, 1L)
  expect_true(file.exists(res$artifacts[[1]]$path))

  reqs <- srv$requests()
  expect_length(reqs, 3L)
  expect_match(reqs[[1]]$request_line, "POST /chat/completions")
  body_req1 <- jsonlite::fromJSON(reqs[[1]]$body, simplifyVector = FALSE)
  expect_identical(body_req1$model, "m-test")
  expect_setequal(vapply(body_req1$tools, function(t) t$`function`$name, ""),
                  c("ggmod_catalog", "ggmod_help", "ggmod_call", "ggmod_find"))
  expect_identical(body_req1$messages[[1]]$role, "system")
  expect_identical(body_req1$messages[[2]]$content,
                   "list the available ggMod functions")

  body_req2 <- jsonlite::fromJSON(reqs[[2]]$body, simplifyVector = FALSE)
  expect_identical(vapply(body_req2$messages, function(m) m$role, ""),
                   c("system", "user", "assistant", "tool"))
  expect_identical(body_req2$messages[[4]]$tool_call_id, "call_1")
  expect_match(body_req2$messages[[4]]$content, "plot_locus")

  expect_output(print(res), "ggMod agent result")
})

test_that("ggmod_agent stops on a non-OpenAI provider", {
  agent_test_env()
  withr::local_envvar(GG_MOD_AI_PROVIDER = "anthropic")
  expect_error(ggmod_agent("plot something", api_key = "k", verbose = FALSE),
               "OpenAI-compatible")
})

test_that("plot calls stay headless and do not open a graphics device", {
  n0 <- length(dev.list())
  skip_if(n0 > 0L, "a graphics device is already open in this session")
  session <- .agent_new_session(tempfile("agent-out-"))
  bed <- tempfile(fileext = ".bed")
  writeLines("chr1\t100\t200", bed)
  res <- .agent_run_meta_tool("ggmod_call", list(`function` = "plot_bed",
    args = list(bed_files = bed, region = "chr1:1-1000")), session)
  expect_false(res$error)
  expect_identical(length(dev.list()), n0)
})

test_that("ggmod_agent resumes a run so a follow-up tweak keeps context and handles", {
  skip_if_not(requireNamespace("httr2", quietly = TRUE))
  withr::local_options(ggMod.ai_backoff = 0, ggMod.ai_client = "httr2")
  agent_test_env()
  out <- tempfile("agent-out-")
  bed <- tempfile(fileext = ".bed")
  writeLines("chr1\t100\t200", bed)
  tool_body <- function(name, args) {
    tc <- list(id = "c1", type = "function",
      `function` = list(name = name,
        arguments = as.character(jsonlite::toJSON(args, auto_unbox = TRUE))))
    body <- list(choices = list(list(
      message = list(role = "assistant", content = "", tool_calls = list(tc)),
      finish_reason = "tool_calls")),
      usage = list(prompt_tokens = 1L, completion_tokens = 1L))
    as.character(jsonlite::toJSON(body, auto_unbox = TRUE))
  }

  srv1 <- mock_ai_server(list(
    list(body = tool_body("ggmod_call",
      list(`function` = "plot_bed",
           args = list(bed_files = bed, region = "chr1:1-1000")))),
    list(body = as.character(mock_openai_body("figure ready")))))
  on.exit(srv1$stop(), add = TRUE)
  n_dev <- length(dev.list())
  res1 <- ggmod_agent("draw the bed track", files = character(), output_dir = out,
                      api_key = "k", base_url = srv1$url, model = "m",
                      max_steps = 4L, timeout_sec = 20, verbose = FALSE)
  close_new_devices(n_dev)
  expect_true(res1$ok)
  expect_identical(res1$steps, 2L)
  expect_length(res1$artifacts, 1L)
  handle <- sub(".*object handle: (obj-[0-9a-f]+).*", "\\1", res1$transcript[[1]]$text)
  expect_match(handle, "^obj-")

  pdf_path <- file.path(out, "track.pdf")
  srv2 <- mock_ai_server(list(
    list(body = tool_body("ggmod_call",
      list(`function` = "save_plot",
           args = list(plot = list(`$handle` = handle), output = pdf_path)))),
    list(body = as.character(mock_openai_body("saved as pdf")))))
  on.exit(srv2$stop(), add = TRUE)
  res2 <- ggmod_agent("export the same figure as PDF", resume = res1,
                      api_key = "k", base_url = srv2$url, model = "m",
                      max_steps = 4L, timeout_sec = 20, verbose = FALSE)
  expect_true(res2$ok)
  expect_identical(res2$answer, "saved as pdf")
  expect_identical(res2$steps, 4L)
  expect_identical(res2$output_dir, res1$output_dir)
  expect_length(res2$transcript, 2L)
  expect_true(res2$transcript[[2]]$ok)
  expect_true(file.exists(pdf_path))
  expect_identical(vapply(res2$artifacts, function(a) tools::file_ext(a$path), ""),
                   c("png", "pdf"))
  reqs <- srv2$requests()
  body_req <- jsonlite::fromJSON(reqs[[1]]$body, simplifyVector = FALSE)
  expect_identical(length(body_req$messages), length(res1$messages) + 1L)
  last_msg <- body_req$messages[[length(body_req$messages)]]
  expect_identical(last_msg$role, "user")
  expect_identical(last_msg$content, "export the same figure as PDF")

  expect_error(ggmod_agent("x", resume = list()), "resume")
  expect_error(ggmod_agent("x", resume = res1, output_dir = tempfile("other-"),
                           api_key = "k", base_url = srv2$url, model = "m",
                           verbose = FALSE),
               "output_dir cannot change when resuming")
})
