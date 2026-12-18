# End-to-end pipe tests: spawn the real server via Rscript against the
# INSTALLED package, speak framed JSON-RPC over the pipe, parse responses.
# This mirrors what an MCP client does and is the only test that exercises
# run_mcp_server() itself. Skips when the installed package is older than
# the source (no run_mcp_server exported).

mcp_pipe_skip <- function() {
  out <- system2("Rscript", c("-e",
    shQuote("cat(requireNamespace('ggMod', quietly = TRUE) && exists('run_mcp_server', where = asNamespace('ggMod')))")),
    stdout = TRUE)
  if (!isTRUE(trimws(out) == "TRUE")) skip("installed ggMod lacks run_mcp_server(); R CMD INSTALL first")
}

mcp_frame <- function(obj) {
  if (identical(obj$method, "tools/call") && length(obj$params$arguments) == 0L)
    obj$params$arguments <- setNames(list(), character())
  body <- jsonlite::toJSON(obj, auto_unbox = TRUE)
  sprintf("Content-Length: %d\r\n\r\n%s", nchar(body, type = "bytes"), body)
}

# Launch the server, feed a framed request stream, collect one framed
# response per request. Returns list(responses = list-of-parsed, stderr = chr)
mcp_pipe_roundtrip <- function(requests, env = character()) {
  input <- paste(vapply(requests, mcp_frame, ""), collapse = "")
  tmp_err <- tempfile(); tmp_out <- tempfile(); tmp_in <- tempfile()
  writeBin(charToRaw(input), tmp_in)
  # Portable spawn. system2 builds the child command itself (no shell on
  # Windows, one on unix); the -e expression carries parens, so unix sh
  # needs it quoted while Windows CreateProcess must not receive single
  # quotes (it does not strip them). env= is deliberately NOT used: on
  # Windows it builds a fresh environment block that has broken PATH
  # inheritance; withr_env sets the vars in THIS process and the child
  # inherits the full environment instead.
  expr_arg <- if (.Platform$OS.type == "windows")
    paste0('"', "ggMod::run_mcp_server()", '"') else shQuote("ggMod::run_mcp_server()")
  env <- c(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep), env)
  res <- withr_env(env, suppressWarnings(system2(
    file.path(R.home("bin"), "Rscript"),
    c("--vanilla", "-e", expr_arg),
    stdin = tmp_in, stdout = tmp_out, stderr = tmp_err)))
  out_raw <- if (file.exists(tmp_out) && file.size(tmp_out) > 0)
    readBin(tmp_out, "raw", file.size(tmp_out)) else raw(0)
  err_txt <- if (file.exists(tmp_err))
    paste(readLines(tmp_err, warn = FALSE), collapse = "\n") else ""
  # parse every Content-Length framed response from the stdout bytes.
  # The child's stdout redirection may run in text mode on Windows, where
  # \n becomes \r\n (and our own \r\n becomes \r\r\n); accept either
  # terminator and either header EOL so both platforms parse.
  txt <- rawToChar(out_raw)
  # Content-Length counts UTF-8 bytes, not R characters. Help descriptions
  # contain symbols and Chinese text, so keep offsets in bytes throughout.
  Encoding(txt) <- "bytes"
  responses <- list()
  pos <- 1
  while (pos <= nchar(txt, type = "bytes")) {
    rest <- substr(txt, pos, nchar(txt, type = "bytes"))
    m <- regexpr("\r\n\r\n|\r\r\n\r\r\n|\n\n", rest, useBytes = TRUE)
    if (m == -1L) break
    hdr <- substr(rest, 1L, m - 1L)
    len <- as.integer(sub(".*Content-Length:[ ]*", "", hdr))
    body_start <- pos + m + attr(m, "match.length") - 1L
    body <- substr(txt, body_start, body_start + len - 1L)
    Encoding(body) <- "UTF-8"
    responses[[length(responses) + 1L]] <-
      jsonlite::fromJSON(body, simplifyVector = FALSE)
    pos <- body_start + len
  }
  list(responses = responses, stderr = err_txt, status = res,
       stdout_txt = txt)
}

# Diagnostics helper: when a pipe test gets zero responses, surface WHY -
# the child stderr is the only place the spawn failure is visible
mcp_pipe_assert_responses <- function(rt, n = 1L) {
  if (length(rt$responses) < n)
    stop("mcp pipe produced ", length(rt$responses), " responses (expected >= ",
         n, "); child status = ", rt$status,
         "; child stderr:\n", rt$stderr)
  invisible(TRUE)
}

withr_env <- function(env, expr) {
  if (length(env) == 0L) return(eval(expr))
  old <- as.list(Sys.getenv())
  do.call(Sys.setenv, as.list(env))
  # restore exactly: previously-set vars get their old value back,
  # newly-set vars are UNSET (Sys.unsetenv) - else they leak into later tests
  on.exit({
    restore <- intersect(names(old), names(env))
    if (length(restore)) do.call(Sys.setenv, old[restore])
    fresh <- setdiff(names(env), names(old))
    # Sys.unsetenv() takes a character vector; one argument per name is an
    # error as soon as a test sets more than one previously-unset var
    if (length(fresh)) Sys.unsetenv(fresh)
  }, add = TRUE)
  eval(expr)
}

test_that("server handshakes, lists tools and answers ping over the pipe", {
  skip_on_cran()
  mcp_pipe_skip()
  rt <- mcp_pipe_roundtrip(list(
    list(jsonrpc = "2.0", id = 1, method = "initialize", params = list(
      protocolVersion = "2025-06-18", capabilities = list(),
      clientInfo = list(name = "test", version = "0"))),
    list(jsonrpc = "2.0", method = "notifications/initialized"),
    list(jsonrpc = "2.0", id = 2, method = "ping"),
    list(jsonrpc = "2.0", id = 3, method = "tools/list"),
    list(jsonrpc = "2.0", id = 4, method = "ping")))
  expect_equal(rt$status, 0L)
  mcp_pipe_assert_responses(rt, 4L)
  expect_equal(rt$responses[[1]]$result$protocolVersion, MCP_PROTOCOL_VERSION)
  expect_equal(rt$responses[[1]]$result$serverInfo$name, "ggMod")
  expect_null(rt$responses[[2]]$error)
  expect_gte(length(rt$responses[[3]]$result$tools), 15L)
  expect_equal(rt$responses[[4]]$id, 4)
  # stdout carries ONLY framed JSON-RPC: every response starts with a header
  expect_match(rt$stdout_txt, "^Content-Length: ")
  expect_false(grepl("ggmod-mcp", rt$stdout_txt, fixed = TRUE))  # logs on stderr
  expect_match(rt$stderr, "ggMod MCP server starting")
})

test_that("tools/call runs capabilities offline and errors are in-band", {
  skip_on_cran()
  mcp_pipe_skip()
  rt <- mcp_pipe_roundtrip(list(
    list(jsonrpc = "2.0", id = 1, method = "tools/call", params = list(
      name = "ggmod_capabilities", arguments = setNames(list(), character()))),
    list(jsonrpc = "2.0", id = 2, method = "tools/call", params = list(
      name = "ggmod_nope", arguments = setNames(list(), character())))))
  mcp_pipe_assert_responses(rt, 2L)
  ok <- rt$responses[[1]]$result
  expect_false(isTRUE(ok$isError))
  expect_equal(ok$structuredContent$kind, "summary")
  expect_gte(length(ok$structuredContent$metadata$tools), 15L)
  err <- rt$responses[[2]]$result
  expect_true(isTRUE(err$isError))
  expect_equal(err$structuredContent$code, "UNKNOWN_TOOL")
  # server exited cleanly (EOF) after answering everything
  expect_equal(rt$status, 0L)
})

test_that("GG_MOD_MCP_ROOTS rejects out-of-root inputs through the pipe", {
  skip_on_cran()
  mcp_pipe_skip()
  root <- file.path(tempdir(), "mcp-pipe-roots")
  dir.create(root, showWarnings = FALSE, recursive = TRUE)
  outside <- tempfile(fileext = ".bam")
  writeLines("x", outside)
  rt <- mcp_pipe_roundtrip(list(
    list(jsonrpc = "2.0", id = 1, method = "tools/call", params = list(
      name = "ggmod_inspect_inputs", arguments = list(files = outside)))),
    env = c(GG_MOD_MCP_ROOTS = root))
  mcp_pipe_assert_responses(rt)
  res <- rt$responses[[1]]$result
  expect_true(isTRUE(res$isError))
  expect_equal(res$structuredContent$code, "ACCESS_DENIED")
})

test_that("plan tool works fully offline over the pipe", {
  skip_on_cran()
  mcp_pipe_skip()
  art_dir <- file.path(tempdir(), "mcp-pipe-plan")
  unlink(art_dir, recursive = TRUE)
  reqs <- list(list(jsonrpc = "2.0", id = 1, method = "tools/call", params = list(
      name = "ggmod_plan_analysis",
      arguments = list(goal = "compare two samples", ai = FALSE))))
  rt <- mcp_pipe_roundtrip(reqs, env = c(GG_MOD_MCP_ARTIFACT_DIR = art_dir))
  mcp_pipe_assert_responses(rt)
  res <- rt$responses[[1]]$result
  expect_false(isTRUE(res$isError))
  expect_equal(res$structuredContent$kind, "plan")
  expect_equal(res$structuredContent$metadata$source, "heuristic")
  art <- res$structuredContent$artifacts[[1]]
  expect_true(file.exists(art$path))
})

test_that("plot tools against real fixtures produce PNG artifacts", {
  skip_on_cran()
  mcp_pipe_skip()
  bam <- "../../test/human/pacbio/m84009_250920_065744_s3.120Gb.GRCh38.haplotagged_sort_chr19.bam"
  bw <- "../../test/mouse/bigwig/GSE242515_H3K4me3.RS2.merged.ext150.bigWig"
  if (!file.exists(bam) || !file.exists(bw)) skip("test/ fixtures absent")
  art_dir <- file.path(tempdir(), "mcp-pipe-artifacts")
  unlink(art_dir, recursive = TRUE)
  rt <- mcp_pipe_roundtrip(list(
    list(jsonrpc = "2.0", id = 1, method = "tools/call", params = list(
      name = "ggmod_plot_locus",
      arguments = list(region = "chr19:56779437-56871371",
                       bams = bam, mods = "5mC", max_reads = 500))),
    # bigwig was previously only used for the skip guard; actually call it
    list(jsonrpc = "2.0", id = 2, method = "tools/call", params = list(
      name = "ggmod_plot_bigwig",
      arguments = list(region = "chr8:85000000-86000000",
                       bw_files = bw)))),
    env = c(GG_MOD_MCP_ARTIFACT_DIR = art_dir))
  mcp_pipe_assert_responses(rt, 2L)
  res <- rt$responses[[1]]$result
  expect_false(isTRUE(res$isError), info = paste(rt$stderr, collapse = "\n"))
  expect_equal(res$structuredContent$kind, "plot")
  png_path <- res$structuredContent$artifacts[[1]]$path
  expect_true(file.exists(png_path))
  expect_gt(file.size(png_path), 1000)
  # PNG inline embedding present for small figures
  expect_true(any(vapply(res$content, function(c) identical(c$type, "image"),
                         logical(1))))
  res2 <- rt$responses[[2]]$result
  expect_false(isTRUE(res2$isError), info = paste(rt$stderr, collapse = "\n"))
  expect_equal(res2$structuredContent$kind, "plot")
  expect_equal(res2$structuredContent$metadata$n_tracks, 1L)
  bw_png <- res2$structuredContent$artifacts[[1]]$path
  expect_true(file.exists(bw_png))
  expect_gt(file.size(bw_png), 1000)
})

test_that("inspect_inputs answers end-to-end over the pipe", {
  skip_on_cran()
  mcp_pipe_skip()
  bam <- "../../test/human/pacbio/m84009_250920_065744_s3.120Gb.GRCh38.haplotagged_sort_chr19.bam"
  if (!file.exists(bam)) skip("test/ fixtures absent")
  rt <- mcp_pipe_roundtrip(list(
    list(jsonrpc = "2.0", id = 1, method = "tools/call", params = list(
      name = "ggmod_inspect_inputs",
      arguments = list(files = c(bam, "/does/not/exist.bam"))))))
  mcp_pipe_assert_responses(rt)
  res <- rt$responses[[1]]$result
  expect_false(isTRUE(res$isError))
  m <- res$structuredContent
  expect_equal(m$kind, "summary")
  expect_equal(length(m$metadata$files), 2L)
  expect_true(isTRUE(m$metadata$files[[1]]$exists))
  expect_equal(m$metadata$files[[1]]$type, "bam")
  expect_false(isTRUE(m$metadata$files[[2]]$exists))
})

test_that("annotate -> enrich chain over the pipe with real fixtures", {
  skip_on_cran()
  mcp_pipe_skip()
  bed_q <- "../../test/mouse/bed/GSE242515_H3K4me3_RS2_peaks.bed"
  bed_bg <- "../../test/mouse/bed/GSE242515_H3K4me3_RS4_peaks.bed"
  gtf <- "../../test/mouse/gtf/mm10_ensembl_full.gtf.bgz.gz"
  if (!all(file.exists(c(bed_q, bed_bg, gtf)))) skip("test/ fixtures absent")
  # Bound the integration fixture while retaining real peaks and annotation.
  subset_bed <- function(path) {
    out <- tempfile(fileext = ".bed")
    writeLines(readLines(path, n = 128L, warn = FALSE), out)
    out
  }
  bed_q <- subset_bed(bed_q)
  bed_bg <- subset_bed(bed_bg)
  art_dir <- file.path(tempdir(), "mcp-pipe-annot")
  unlink(art_dir, recursive = TRUE)
  rt <- mcp_pipe_roundtrip(list(
    list(jsonrpc = "2.0", id = 1, method = "tools/call", params = list(
      name = "ggmod_annotate_regions",
      arguments = list(regions_bed = bed_q, gtf_file = gtf,
                       background_bed = bed_bg)))),
    env = c(GG_MOD_MCP_ARTIFACT_DIR = art_dir))
  mcp_pipe_assert_responses(rt)
  ann <- rt$responses[[1]]$result
  expect_false(isTRUE(ann$isError), info = paste(rt$stderr, collapse = "\n"))
  expect_equal(ann$structuredContent$kind, "table")
  expect_gt(ann$structuredContent$metadata$n_regions, 100L)
  q_tsv <- ann$structuredContent$artifacts[[1]]$path
  bg_tsv <- ann$structuredContent$artifacts[[2]]$path
  expect_true(file.exists(q_tsv)); expect_true(file.exists(bg_tsv))
  # enrich consumed in a second roundtrip (fresh process, same artifact dir)
  rt2 <- mcp_pipe_roundtrip(list(
    list(jsonrpc = "2.0", id = 3, method = "tools/call", params = list(
      name = "ggmod_enrich_features",
      arguments = list(query_tsv = q_tsv, background_tsv = bg_tsv)))),
    env = c(GG_MOD_MCP_ARTIFACT_DIR = art_dir))
  mcp_pipe_assert_responses(rt2)
  enr <- rt2$responses[[1]]$result
  expect_false(isTRUE(enr$isError), info = paste(rt2$stderr, collapse = "\n"))
  expect_equal(enr$structuredContent$kind, "table")
  expect_gt(length(enr$structuredContent$artifacts), 0L)
  expect_true(file.exists(enr$structuredContent$artifacts[[1]]$path))
})

test_that("metagene, qc and save_plot over the pipe", {
  skip_on_cran()
  mcp_pipe_skip()
  bam <- "../../test/human/pacbio/m84009_250920_065744_s3.120Gb.GRCh38.haplotagged_sort_chr19.bam"
  if (!file.exists(bam)) skip("test/ fixtures absent")
  art_dir <- file.path(tempdir(), "mcp-pipe-mcq")
  unlink(art_dir, recursive = TRUE)
  env <- c(GG_MOD_MCP_ARTIFACT_DIR = art_dir)
  # read -> metagene chain: first cache calls as .modcalls, then heatmap it
  rt <- mcp_pipe_roundtrip(list(
    list(jsonrpc = "2.0", id = 1, method = "tools/call", params = list(
      name = "ggmod_read_modifications",
      arguments = list(bam = bam, region = "chr19:56779437-56871371",
                       mods = "5mC", max_reads = 300)))), c(GG_MOD_MCP_ARTIFACT_DIR = art_dir))
  mcp_pipe_assert_responses(rt)
  rd <- rt$responses[[1]]$result
  expect_false(isTRUE(rd$isError), info = paste(rt$stderr, collapse = "\n"))
  mc_dir <- rd$structuredContent$artifacts[[1]]$path
  expect_true(dir.exists(mc_dir))
  # missing required gtf_file: must fail cleanly with INVALID_INPUT
  rt2 <- mcp_pipe_roundtrip(list(
    list(jsonrpc = "2.0", id = 2, method = "tools/call", params = list(
      name = "ggmod_plot_metagene",
      arguments = list(modcalls_dirs = mc_dir, chrom = "chr19")))), env)
  mcp_pipe_assert_responses(rt2)
  mg <- rt2$responses[[1]]$result
  expect_true(isTRUE(mg$isError))
  expect_equal(mg$structuredContent$code, "INVALID_INPUT")
  # with the GTF it draws a real heatmap
  hgtf <- "../../test/human/gtf/Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz"
  if (!file.exists(hgtf)) skip("human GTF fixture absent")
  rt2b <- mcp_pipe_roundtrip(list(
    list(jsonrpc = "2.0", id = 2, method = "tools/call", params = list(
      name = "ggmod_plot_metagene",
      arguments = list(modcalls_dirs = mc_dir, gtf_file = hgtf,
                       chrom = "chr19", max_rows = 200)))), env)
  mcp_pipe_assert_responses(rt2b)
  mg2 <- rt2b$responses[[1]]$result
  expect_false(isTRUE(mg2$isError), info = paste(rt2b$stderr, collapse = "\n"))
  expect_equal(mg2$structuredContent$kind, "plot")
  mg_png <- mg2$structuredContent$artifacts[[1]]$path
  expect_true(file.exists(mg_png))
  expect_gt(file.size(mg_png), 1000)
  # qc composite from a small BAM region scan
  rt3 <- mcp_pipe_roundtrip(list(
    list(jsonrpc = "2.0", id = 3, method = "tools/call", params = list(
      name = "ggmod_plot_qc",
      arguments = list(bam = bam, region = "chr19:56779437-56871371",
                       type = "composition", max_reads = 300)))), env)
  mcp_pipe_assert_responses(rt3)
  qc <- rt3$responses[[1]]$result
  expect_false(isTRUE(qc$isError), info = paste(rt3$stderr, collapse = "\n"))
  expect_equal(qc$structuredContent$kind, "plot")
  qc_png <- qc$structuredContent$artifacts[[1]]$path
  expect_true(file.exists(qc_png))
  expect_gt(file.size(qc_png), 1000)
  # save_plot copies the qc artifact to a user path (same format)
  dest <- file.path(art_dir, "saved", "qc-copy.png")
  rt4 <- mcp_pipe_roundtrip(list(
    list(jsonrpc = "2.0", id = 4, method = "tools/call", params = list(
      name = "ggmod_save_plot",
      arguments = list(artifact_path = qc_png, output_path = dest)))), env)
  mcp_pipe_assert_responses(rt4)
  sv <- rt4$responses[[1]]$result
  expect_false(isTRUE(sv$isError), info = paste(rt4$stderr, collapse = "\n"))
  expect_true(file.exists(dest))
  expect_equal(file.size(dest), file.size(qc_png))
  # arbitrary paths are rejected as handles
  rt5 <- mcp_pipe_roundtrip(list(
    list(jsonrpc = "2.0", id = 5, method = "tools/call", params = list(
      name = "ggmod_save_plot",
      arguments = list(artifact_path = bam, output_path = dest)))), env)
  mcp_pipe_assert_responses(rt5)
  expect_true(isTRUE(rt5$responses[[1]]$result$isError))
})

test_that("interpret tool fails with a diagnostic error over the pipe without a key", {
  skip_on_cran()
  mcp_pipe_skip()
  env <- c(GG_MOD_AI_API_KEY = "", ANTHROPIC_API_KEY = "", OPENAI_API_KEY = "",
           GG_MOD_AI_CONFIG = tempfile(fileext = ".conf"),
           GG_MOD_MCP_ARTIFACT_DIR = tempfile())
  # a real annotated table, so the failure is the missing key and not the
  # argument validation in front of it
  tsv <- file.path(tempdir(), "mcp-pipe-interpret-ann.tsv")
  utils::write.table(data.frame(region = "chr1:100-200", feature = "Promoter",
                                gene = "GeneA", distance = 10L),
                     tsv, sep = "\t", quote = FALSE, row.names = FALSE)
  rt <- mcp_pipe_roundtrip(list(
    list(jsonrpc = "2.0", id = 1, method = "tools/call", params = list(
      name = "ggmod_interpret_enrichment",
      arguments = list(annotated_tsv = tsv)))), env)
  mcp_pipe_assert_responses(rt)
  res <- rt$responses[[1]]$result
  expect_true(isTRUE(res$isError))
  expect_match(res$structuredContent$message, "no AI API key")
  # the server survives: a follow-up capabilities call works in the same pipe
  rt2 <- mcp_pipe_roundtrip(list(
    list(jsonrpc = "2.0", id = 2, method = "tools/call", params = list(
      name = "ggmod_capabilities", arguments = setNames(list(), character())))), env)
  mcp_pipe_assert_responses(rt2)
  expect_false(isTRUE(rt2$responses[[1]]$result$isError))
})
