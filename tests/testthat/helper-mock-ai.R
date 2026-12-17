# Minimal localhost HTTP mock for exercising the AI HTTP paths offline.
# Spawns an Rscript process that answers a fixed queue of responses one per
# connection, records every request (method/path/headers/body) to an RDS log
# and exits after serving the queue or an idle timeout.

mock_ai_port <- function() {
  for (i in seq_len(30)) {
    port <- sample(20000:45000, 1L)
    ok <- tryCatch({
      srv <- serverSocket(port)
      close(srv)
      TRUE
    }, error = function(e) FALSE)
    if (ok) return(port)
  }
  stop("could not find a free localhost port for the mock AI server")
}

mock_ai_server <- function(responses) {
  port <- mock_ai_port()
  dir <- tempfile("mock-ai-")
  dir.create(dir)
  resp_file <- file.path(dir, "responses.rds")
  log_file <- file.path(dir, "requests.rds")
  ready_file <- file.path(dir, "ready")
  script <- file.path(dir, "server.R")
  saveRDS(responses, resp_file)
  saveRDS(list(), log_file)
  writeLines(c(
    "args <- commandArgs(trailingOnly = TRUE)",
    "port <- as.integer(args[1])",
    "resp_file <- args[2]",
    "log_file <- args[3]",
    "resps <- readRDS(resp_file)",
    "reqs <- list()",
    "saveRDS(reqs, log_file)",
    "srv <- serverSocket(port)",
    "on.exit(close(srv), add = TRUE)",
    "writeLines('ready', args[4])",
    "for (i in seq_len(length(resps))) {",
    "  con <- tryCatch(socketAccept(srv, blocking = TRUE, open = 'a+b', timeout = 20),",
    "                  error = function(e) NULL)",
    "  if (is.null(con)) break",
    "  first <- readLines(con, n = 1L, warn = FALSE)",
    "  if (!length(first)) { close(con); next }",
    "  headers <- character(0)",
    "  repeat {",
    "    ln <- readLines(con, n = 1L, warn = FALSE)",
    "    if (!length(ln) || identical(ln, '')) break",
    "    headers <- c(headers, ln)",
    "  }",
    "  cl <- grep('^content-length:', headers, ignore.case = TRUE, value = TRUE)",
    "  body <- ''",
    "  if (length(cl)) {",
    "    n <- as.integer(trimws(sub('^[^:]*:', '', cl[1])))",
    "    if (!is.na(n) && n > 0) body <- readChar(con, n, useBytes = TRUE)",
    "  }",
    "  reqs[[length(reqs) + 1L]] <- list(request_line = first,",
    "    headers = headers, body = body)",
    "  saveRDS(reqs, log_file)",
    "  r <- resps[[i]]",
    "  status <- r$status %||% 200L",
    "  ctype <- r$content_type %||% 'application/json'",
    "  payload <- charToRaw(enc2utf8(r$body %||% ''))",
    "  status_text <- switch(as.character(status), `200` = 'OK', `401` = 'Unauthorized',",
    "    `404` = 'Not Found', `429` = 'Too Many Requests', `500` = 'Internal Server Error',",
    "    `503` = 'Service Unavailable', 'OK')",
    "  hdr <- paste0('HTTP/1.1 ', status, ' ', status_text, '\\r\\n',",
    "    'Content-Type: ', ctype, '\\r\\n',",
    "    'Content-Length: ', length(payload), '\\r\\n',",
    "    'Connection: close\\r\\n\\r\\n')",
    "  writeBin(c(charToRaw(hdr), payload), con)",
    "  close(con)",
    "}",
    "invisible(NULL)"
  ), script)
  rscript <- file.path(R.home("bin"), "Rscript")
  system2(rscript, c("--vanilla", shQuote(script), port, shQuote(resp_file),
                     shQuote(log_file), shQuote(ready_file)), wait = FALSE,
          stdout = file.path(dir, "stdout.log"), stderr = file.path(dir, "stderr.log"))
  for (i in 1:100) {
    if (file.exists(ready_file)) break
    Sys.sleep(0.05)
  }
  if (!file.exists(ready_file))
    stop("mock AI server failed to start: ",
         paste(tryCatch(readLines(file.path(dir, "stderr.log"), warn = FALSE),
                        error = function(e) ""), collapse = " "))
  list2env(list(port = port, dir = dir, log = log_file,
                url = paste0("http://127.0.0.1:", port),
                requests = function() {
                  for (i in 1:100) {
                    x <- readRDS(log_file)
                    if (length(x)) return(x)
                    Sys.sleep(0.05)
                  }
                  readRDS(log_file)
                },
                stop = function() {
                  unlink(dir, recursive = TRUE, force = TRUE)
                }), parent = emptyenv())
}

mock_anthropic_body <- function(text) {
  jsonlite::toJSON(list(content = list(list(type = "text", text = text)),
                        usage = list(input_tokens = 10L, output_tokens = 5L)),
                   auto_unbox = TRUE)
}

mock_openai_body <- function(text) {
  jsonlite::toJSON(list(choices = list(list(message = list(
    role = "assistant", content = text))),
    usage = list(prompt_tokens = 10L, completion_tokens = 5L)),
    auto_unbox = TRUE)
}
