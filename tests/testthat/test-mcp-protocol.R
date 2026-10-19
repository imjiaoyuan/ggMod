# MCP protocol + validation unit tests. The framing/loop internals are
# exercised through the public helpers (no live process needed); the true
# pipe-level behavior is covered by test-mcp-pipe.R against the installed
# package.

# lightweight session bound to a throwaway dir (never the real server's)
mcp_test_session <- function() {
  d <- file.path(tempdir(), paste0("mcp-test-session-", Sys.getpid()))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  list(dir = d, initialized = FALSE, counter = 0L)
}

test_that("mcp_read_frame parses single and multiple framed messages", {
  mk <- function(obj) {
    body <- jsonlite::toJSON(obj, auto_unbox = TRUE)
    sprintf("Content-Length: %d\r\n\r\n%s", nchar(body, type = "bytes"), body)
  }
  f1 <- mk(list(jsonrpc = "2.0", id = 1, method = "ping"))
  f2 <- mk(list(jsonrpc = "2.0", method = "notifications/initialized"))
  # a real binary file connection: same readChar path as the server's stdin
  tmp <- tempfile()
  writeBin(charToRaw(paste0(f1, f2)), tmp)
  con <- file(tmp, open = "rb")
  on.exit(close(con), add = TRUE)
  m1 <- mcp_read_frame(con)
  m2 <- mcp_read_frame(con)
  expect_equal(m1$method, "ping")
  expect_equal(m1$id, 1)
  expect_equal(m2$method, "notifications/initialized")
  expect_null(m2$id)
  expect_null(mcp_read_frame(con))  # clean EOF
})

test_that("mcp_read_frame rejects missing Content-Length and oversize bodies", {
  tmp <- tempfile()
  writeBin(charToRaw("X-Foo: bar\r\n\r\n{}"), tmp)
  con <- file(tmp, open = "rb")
  on.exit(close(con), add = TRUE)
  expect_error(mcp_read_frame(con), "Content-Length")
  # declared body larger than the cap fails before reading
  tmp2 <- tempfile()
  writeBin(charToRaw(sprintf("Content-Length: %d\r\n\r\n", MCP_MAX_BODY_BYTES + 1L)), tmp2)
  con2 <- file(tmp2, open = "rb")
  on.exit(close(con2), add = TRUE)
  expect_error(mcp_read_frame(con2), "exceeds")
})

test_that("mcp_is_request distinguishes requests from notifications", {
  expect_true(mcp_is_request(list(method = "ping", id = 1)))
  expect_false(mcp_is_request(list(method = "notifications/initialized")))
  expect_false(mcp_is_request(list(id = 1)))  # no method
})

test_that("initialize advertises protocol version, tools capability, server info", {
  session <- mcp_test_session()
  out <- mcp_dispatch_request(
    list(jsonrpc = "2.0", id = 1, method = "initialize", params = list()), session)
  expect_equal(out$result$protocolVersion, MCP_PROTOCOL_VERSION)
  expect_equal(out$result$serverInfo$name, "ggMod")
  expect_true(is.character(out$result$serverInfo$version))
  expect_true(is.list(out$result$capabilities$tools))
  expect_match(out$result$instructions, "ggmod_inspect_inputs")
})

test_that("tools/list returns schema-complete tool definitions", {
  session <- mcp_test_session()
  out <- mcp_dispatch_request(list(jsonrpc = "2.0", id = 2, method = "tools/list"),
                              session)
  tools <- out$result$tools
  expect_gte(length(tools), 12L)
  for (t in tools) {
    expect_true(all(c("name", "description", "inputSchema") %in% names(t)))
    expect_equal(t$inputSchema$type, "object")
    expect_true(is.list(t$inputSchema$properties))
  }
  # every definition JSON-serialises cleanly (schema must survive the wire)
  js <- jsonlite::toJSON(tools, auto_unbox = TRUE)
  expect_gte(nchar(js), 1000L)
})

test_that("unknown method gets -32601 and unknown tool gets isError", {
  session <- mcp_test_session()
  out <- mcp_dispatch_request(list(jsonrpc = "2.0", id = 3, method = "no/such"),
                              session)
  expect_equal(out$error$code, MCP_ERRORS$method_not_found)
  out2 <- mcp_dispatch_request(
    list(jsonrpc = "2.0", id = 4, method = "tools/call",
         params = list(name = "ggmod_nope", arguments = list())), session)
  expect_true(out2$result$isError)
  expect_equal(out2$result$structuredContent$code, "UNKNOWN_TOOL")
})

test_that("tool errors carry structured codes and never kill dispatch", {
  session <- mcp_test_session()
  # missing required region
  out <- mcp_dispatch_request(
    list(jsonrpc = "2.0", id = 5, method = "tools/call",
         params = list(name = "ggmod_plot_locus", arguments = list())), session)
  expect_true(isTRUE(out$result$isError) || identical(out$result$isError, TRUE))
  code <- if (isTRUE(out$result$isError)) out$result$structuredContent$code else NULL
  expect_equal(code, "INVALID_INPUT")
  # bad region string
  out2 <- mcp_dispatch_request(
    list(jsonrpc = "2.0", id = 6, method = "tools/call",
         params = list(name = "ggmod_plot_locus",
                       arguments = list(region = "chr1:foo-bar", bams = "/nope.bam"))),
         session)
  expect_true(isTRUE(out2$result$isError))
  expect_equal(out2$result$structuredContent$code, "INVALID_INPUT")
  # server still answers a subsequent ping
  ok <- mcp_dispatch_request(list(jsonrpc = "2.0", id = 7, method = "ping"), session)
  expect_null(ok$error)
})

test_that("capabilities tool reports tools, limits and path policy", {
  session <- mcp_test_session()
  out <- mcp_call_tool("ggmod_capabilities", list(), session)
  expect_false(out$isError)
  m <- out$structuredContent
  expect_equal(m$kind, "summary")
  expect_true("ggmod_plot_locus" %in% unlist(m$metadata$tools))
  expect_gte(as.numeric(m$metadata$limits$max_region_span), 1e6L)
})

test_that("path policy: roots constrain inputs and outputs", {
  root <- file.path(tempdir(), "mcp-roots")
  dir.create(file.path(root, "data"), recursive = TRUE, showWarnings = FALSE)
  keep <- file.path(root, "data", "ok.txt")
  writeLines("x", keep)
  outside <- tempfile()
  writeLines("x", outside)
  Sys.setenv(GG_MOD_MCP_ROOTS = root)
  on.exit(Sys.unsetenv("GG_MOD_MCP_ROOTS"), add = TRUE)
  # inside: resolves
  expect_equal(mcp_check_input_path(keep), mcp_realpath(keep))
  # outside: denied
  expect_error(mcp_check_input_path(outside), "outside the allowed roots")
  expect_error(mcp_check_output_path(file.path(tempdir(), "elsewhere", "o.png")),
               "outside the allowed roots")
  # URL and shell metacharacters rejected outright
  expect_error(mcp_check_input_path("https://evil/x.bam"), "not accepted")
  expect_error(mcp_check_input_path("/tmp/a;rm.bam"), "not accepted")
})

test_that("path policy: unset roots allow ordinary local paths", {
  Sys.unsetenv("GG_MOD_MCP_ROOTS")
  f <- tempfile()
  writeLines("x", f)
  expect_equal(mcp_check_input_path(f), mcp_realpath(f))
  expect_error(mcp_check_input_path(tempfile()), "not found")
})

test_that("region validation enforces format, span and coordinate sanity", {
  good <- mcp_arg_region(list(region = "chr19:1000-2000"), "region")
  expect_equal(good$chrom, "chr19")
  expect_equal(good$start, 1000L)
  expect_equal(good$span, 1001L)
  expect_error(mcp_arg_region(list(region = "chr19"), "region"), "chr:start-end")
  expect_error(mcp_arg_region(list(region = "chr19:2000-1000"), "region"), "end")
  expect_error(mcp_arg_region(list(region = "chr19:0-10"), "region"), "start")
  big <- sprintf("chr1:1-%d", mcp_limits()$max_region_span + 1L)
  expect_error(mcp_arg_region(list(region = big), "region"), "exceeds")
})

test_that("coercion helpers reject wrong types and ranges", {
  expect_error(mcp_arg_str(list(), "x"), "missing required")
  expect_error(mcp_arg_num_opt(list(x = "abc"), "x"), "must be a number")
  expect_error(mcp_arg_num_opt(list(x = 5), "x", min = 0, max = 1), "must be in")
  expect_null(mcp_arg_str_vec(list(x = NULL), "x"))
  expect_error(mcp_arg_enum_opt(list(x = "zzz"), "x", c("a", "b")), "must be one of")
  expect_false(isTRUE(mcp_arg_bool_opt(list(x = "false"), "x")))
  expect_true(isTRUE(mcp_arg_bool_opt(list(x = TRUE), "x")))
})

test_that("mcp_arg_mods canonicalises and rejects unknown names", {
  mods <- mcp_arg_mods(list(mods = c("m", "5mC")))
  expect_true("5mC" %in% mods)
  expect_error(mcp_arg_mods(list(mods = "nonsense")), "unknown modification")
})

test_that("manifest builders produce bounded previews and artifacts", {
  session <- mcp_test_session()
  df <- data.frame(a = 1:500, b = letters[1:500], stringsAsFactors = FALSE)
  art <- mcp_save_table_artifact(session, df, "tab", "test table", max_rows = 10)
  expect_true(file.exists(art$entry$path))
  expect_equal(art$n_rows, 500L)
  expect_equal(art$preview_rows, 10L)
  expect_equal(length(art$preview$rows), 10L)
  # giant tables are cell-capped
  big <- data.frame(matrix(1:100000, ncol = 4))
  bart <- mcp_save_table_artifact(session, big, "big", "big table")
  expect_true(bart$truncated)
  txt <- mcp_save_text_artifact(session, strrep("x", 100), "note", "txt", "n")
  expect_true(file.exists(txt$entry$path))
  expect_equal(txt$inline, strrep("x", 100))
})

test_that("artifact session dirs are created under tmp by default and honored when overridden", {
  s <- mcp_test_session()
  expect_true(dir.exists(s$dir))
  custom <- file.path(tempdir(), "mcp-custom-art")
  Sys.setenv(GG_MOD_MCP_ARTIFACT_DIR = custom)
  on.exit(Sys.unsetenv("GG_MOD_MCP_ARTIFACT_DIR"), add = TRUE)
  s2 <- mcp_new_session()
  expect_equal(mcp_realpath(s2$dir), mcp_realpath(custom))
})

test_that("inspect_inputs flags missing files without throwing", {
  session <- mcp_test_session()
  f <- tempfile(fileext = ".txt")
  writeLines("x", f)
  out <- mcp_call_tool("ggmod_inspect_inputs",
                       list(files = c(f, "/does/not/exist.bam")), session)
  expect_false(out$isError)
  m <- out$structuredContent
  expect_equal(length(m$metadata$files), 2L)
  expect_true(m$metadata$files[[1]]$exists)
  expect_false(m$metadata$files[[2]]$exists)
  expect_match(m$data, "1/2")
})

test_that("plan_analysis tool runs offline and writes plan + script artifacts", {
  skip_on_cran()
  session <- mcp_test_session()
  f1 <- tempfile(fileext = ".bam"); writeLines("x", f1)
  f2 <- tempfile(fileext = ".bw"); writeLines("x", f2)
  out <- mcp_call_tool("ggmod_plan_analysis", list(
    goal = "compare modification levels between two samples",
    inventory = c(paste0(f1, ":dna_bam"), paste0(f2, ":bigwig")),
    samples = c("KO", "WT"), ai = FALSE), session)
  expect_false(out$isError)
  m <- out$structuredContent
  expect_equal(m$kind, "plan")
  expect_equal(m$metadata$source, "heuristic")
  expect_gte(m$metadata$n_steps, 1L)
  expect_true(file.exists(m$artifacts[[1]]$path))
  # plan markdown inlined as text content and the script section present
  expect_true(any(vapply(out$content, function(c) identical(c$type, "text"),
                        logical(1))))
  expect_true(any(vapply(out$content, function(c)
    grepl("runnable script|ggMod::", c$text, ignore.case = TRUE), logical(1))))
})

test_that("frame writer emits exactly one Content-Length header per message", {
  tmp <- tempfile()
  mcp_write_frame_to(list(jsonrpc = "2.0", id = 1, result = list(ok = TRUE)), tmp)
  txt <- readChar(tmp, file.size(tmp), useBytes = TRUE)
  hdr <- grep("Content-Length:", strsplit(txt, "\r\n")[[1]], value = TRUE)
  expect_equal(length(hdr), 1L)
  expect_match(txt, '"ok":true')
})
