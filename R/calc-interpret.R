# AI interpretation of enrichment results ---------------------------------------

# Single-shot LLM interpretation over the Anthropic Messages API or any
# OpenAI-compatible /v1/chat/completions endpoint. No hard dependencies: the
# HTTP clients are optional Suggests probed at runtime in priority order
# (httr2, then httr + jsonlite, then curl + jsonlite), and the call stops with
# a manual install hint when none is present.


#' Resolve AI endpoint configuration
#'
#' Resolution order: explicit argument > environment variable > config file
#' (see \code{\link{ggmod_ai_setup}}) > default.
#' Environment variables: \code{GG_MOD_AI_PROVIDER} (\code{"anthropic"} or
#' \code{"openai"}), \code{GG_MOD_AI_API_KEY} (the provider-native
#' \code{ANTHROPIC_API_KEY} / \code{OPENAI_API_KEY} work as fallbacks),
#' \code{GG_MOD_AI_BASE_URL} (for proxies / alternative OpenAI-compatible
#' services), \code{GG_MOD_AI_MODEL}. \code{GG_MOD_AI_CONFIG} overrides the
#' config-file location.
#'
#' @param provider_default Provider used when neither argument, environment nor
#'   config file names one; \code{ggmod_agent()} passes \code{"openai"}.
#' @return list(provider, api_key, base_url, model); stops with the env var
#'   names when no API key resolves.
#' @keywords internal
ai_config <- function(provider = NULL, api_key = NULL, base_url = NULL,
                      model = NULL, provider_default = "anthropic") {
  conf <- ai_config_read()
  first <- function(...) {
    for (v in list(...)) {
      if (!is.null(v) && length(v) == 1L && !is.na(v) && nzchar(v)) return(as.character(v))
    }
    ""
  }
  provider <- tolower(first(provider, Sys.getenv("GG_MOD_AI_PROVIDER", unset = ""),
                            conf$provider, provider_default))
  provider <- match.arg(provider, c("anthropic", "openai"))
  # Official endpoints and known-good default model aliases per provider.
  # A custom GG_MOD_AI_BASE_URL (proxy / DeepSeek / any OpenAI-compatible
  # service) has no safe default model, so it requires an explicit
  # GG_MOD_AI_MODEL instead of sending a foreign model name.
  spec <- switch(provider,
    anthropic = list(base_url = "https://api.anthropic.com",
                     model    = "claude-sonnet-4-5"),
    openai    = list(base_url = "https://api.openai.com/v1",
                     model    = "gpt-4o"))

  key <- first(api_key, Sys.getenv("GG_MOD_AI_API_KEY", unset = ""),
               Sys.getenv(if (provider == "anthropic") "ANTHROPIC_API_KEY" else "OPENAI_API_KEY",
                          unset = ""),
               conf$api_key)
  if (!nzchar(key)) {
    stop("no AI API key found - set GG_MOD_AI_API_KEY (or ",
         if (provider == "anthropic") "ANTHROPIC_API_KEY" else "OPENAI_API_KEY",
         "), pass api_key = directly, or run ggmod_ai_setup(api_key = ...)",
         call. = FALSE)
  }

  base <- first(base_url, Sys.getenv("GG_MOD_AI_BASE_URL", unset = ""),
                conf$base_url, spec$base_url)
  base <- sub("/+$", "", base)

  model <- first(model, Sys.getenv("GG_MOD_AI_MODEL", unset = ""), conf$model)
  if (!nzchar(model)) {
    if (!identical(base, spec$base_url)) {
      stop("custom GG_MOD_AI_BASE_URL (", base, ") needs an explicit model - ",
           "set GG_MOD_AI_MODEL (e.g. deepseek-chat) or run ggmod_ai_setup()",
           call. = FALSE)
    }
    model <- spec$model
  }
  list(provider = provider, api_key = key, base_url = base, model = model)
}

# User-level credential file: key = value lines written by ggmod_ai_setup().
# Machine-specific settings do not belong in the package or the working
# directory, and .Rprofile is an arbitrary-code file every R session sources.
ai_config_file <- function() {
  env <- Sys.getenv("GG_MOD_AI_CONFIG", unset = "")
  if (nzchar(env)) return(path.expand(env))
  file.path(tools::R_user_dir("ggMod", which = "config"), "ai.conf")
}

ai_config_read <- function(path = ai_config_file()) {
  if (!file.exists(path)) return(list())
  lines <- tryCatch(readLines(path, warn = FALSE), error = function(e) character())
  out <- list()
  for (ln in lines) {
    ln <- trimws(ln)
    if (!nzchar(ln) || startsWith(ln, "#")) next
    pos <- regexpr("=", ln, fixed = TRUE)
    if (pos < 1L) next
    key <- tolower(trimws(substr(ln, 1L, pos - 1L)))
    val <- gsub("^\"|\"$", "", trimws(substr(ln, pos + 1L, nchar(ln))))
    if (nzchar(val)) out[[key]] <- val
  }
  out
}

#' Store the AI endpoint credentials in the user config file
#'
#' Writes \code{provider} / \code{api_key} / \code{base_url} / \code{model} to
#' \code{GG_MOD_AI_CONFIG} (default
#' \code{tools::R_user_dir("ggMod", "config")/ai.conf}, permissions 0600), which
#' \code{\link{ai_config}()} reads as the lowest-priority source - so every AI
#' entry point (\code{\link{ggmod_agent}}, \code{\link{ai_complete}},
#' \code{\link{interpret_enrichment}}, \code{\link{plan_analysis}}) picks the
#' values up without arguments or environment variables. Explicit arguments and
#' environment variables still win. Calling it again replaces the file.
#'
#' @param api_key API key (required, non-empty).
#' @param base_url OpenAI-compatible endpoint, e.g.
#'   \code{"https://api.deepseek.com/v1"}; \code{NULL} keeps the provider
#'   default.
#' @param model Model name, e.g. \code{"deepseek-chat"}; required for a custom
#'   \code{base_url}.
#' @param provider \code{"openai"} (default; any OpenAI-compatible endpoint) or
#'   \code{"anthropic"}.
#' @param path Config-file location; defaults to the user config path.
#' @return The config-file path, invisibly.
#' @examples
#' \dontrun{
#'   ggmod_ai_setup(api_key = "sk-...", base_url = "https://api.deepseek.com/v1",
#'                  model = "deepseek-chat")
#'   ggmod_agent("plot the 5mC locus at chr17:31278000-31338000")
#' }
#' @export
ggmod_ai_setup <- function(api_key,
                           base_url = NULL,
                           model    = NULL,
                           provider = "openai",
                           path     = ai_config_file()) {
  if (!is.character(api_key) || length(api_key) != 1L || is.na(api_key) ||
      !nzchar(trimws(api_key)))
    stop("api_key must be a non-empty string", call. = FALSE)
  provider <- tolower(provider)
  if (!provider %in% c("openai", "anthropic"))
    stop("provider must be \"openai\" or \"anthropic\"", call. = FALSE)
  dir <- dirname(path)
  if (!dir.exists(dir) && !dir.create(dir, recursive = TRUE, showWarnings = FALSE))
    stop("cannot create config directory: ", dir, call. = FALSE)
  lines <- c("# ggMod AI credentials (written by ggmod_ai_setup)",
             paste0("provider=", provider),
             paste0("api_key=", trimws(api_key)))
  if (!is.null(base_url) && nzchar(base_url)) lines <- c(lines, paste0("base_url=", trimws(base_url)))
  if (!is.null(model) && nzchar(model)) lines <- c(lines, paste0("model=", trimws(model)))
  writeLines(enc2utf8(lines), path, useBytes = TRUE)
  try(Sys.chmod(path, mode = "0600"), silent = TRUE)
  invisible(path)
}

#' Detect an available HTTP client (priority: httr2 > httr > curl, + jsonlite)
#' @keywords internal
.need_ai_client <- function() {
  forced <- getOption("ggMod.ai_client", Sys.getenv("GG_MOD_AI_CLIENT", ""))
  forced <- tolower(as.character(forced)[1] %||% "")
  if (!is.na(forced) && nzchar(forced)) {
    if (!forced %in% c("httr2", "httr", "curl"))
      stop("unknown AI HTTP client '", forced,
           "' - use httr2, httr or curl", call. = FALSE)
    ok <- if (forced == "httr2") requireNamespace("httr2", quietly = TRUE)
          else requireNamespace(forced, quietly = TRUE) &&
               requireNamespace("jsonlite", quietly = TRUE)
    if (!ok)
      stop("AI HTTP client '", forced, "' is not installed", call. = FALSE)
    return(forced)
  }
  if (requireNamespace("httr2", quietly = TRUE)) return("httr2")
  if (requireNamespace("httr", quietly = TRUE) &&
      requireNamespace("jsonlite", quietly = TRUE)) return("httr")
  if (requireNamespace("curl", quietly = TRUE) &&
      requireNamespace("jsonlite", quietly = TRUE)) return("curl")
  stop("AI interpretation needs an HTTP client already installed on this ",
       "system: httr2 (or httr + jsonlite, or curl + jsonlite).\n",
       "none is installed by default (all are optional Suggests); ",
       "e.g. install.packages(\"httr2\")", call. = FALSE)
}

# HTTP request without retries; returns status, raw body text and headers.
.ai_post_once <- function(client, url, headers, body, timeout_sec) {
  if (client == "httr2") {
    req <- httr2::request(url) |>
      httr2::req_headers(!!!headers) |>
      httr2::req_body_json(body) |>
      httr2::req_timeout(timeout_sec) |>
      httr2::req_error(is_error = function(resp) FALSE)
    resp <- httr2::req_perform(req)
    list(status = httr2::resp_status(resp),
         raw = httr2::resp_body_string(resp),
         headers = httr2::resp_headers(resp))
  } else if (client == "httr") {
    resp <- httr::POST(url, httr::add_headers(.headers = headers),
                       body = body, encode = "json",
                       httr::timeout(timeout_sec))
    list(status = httr::status_code(resp),
         raw = httr::content(resp, as = "text", encoding = "UTF-8"),
         headers = httr::headers(resp))
  } else {
    h <- curl::new_handle()
    curl::handle_setheaders(h, .list = as.list(headers))
    curl::handle_setopt(h, post = TRUE,
      postfields = jsonlite::toJSON(body, auto_unbox = TRUE))
    resp <- curl::curl_fetch_memory(url, handle = h)
    list(status = resp$status_code, raw = rawToChar(resp$content),
         headers = resp$headers)
  }
}

.ai_header <- function(headers, name) {
  if (is.null(headers)) return(NULL)
  nms <- tolower(names(headers))
  i <- match(tolower(name), nms)
  if (is.na(i)) return(NULL)
  val <- unlist(headers[[i]], use.names = FALSE)
  if (length(val)) val[[1]] else NULL
}

# SSE state for streaming completions (Anthropic Messages + OpenAI chunks).
.ai_sse_state <- function(provider) {
  state <- new.env(parent = emptyenv())
  state$provider <- provider
  state$rawbuf <- raw(0)
  state$text <- character(0)
  state$usage <- NULL
  state$error <- NULL
  state$done <- FALSE
  state
}

.ai_sse_line <- function(state, line) {
  line <- sub("\r$", "", line)
  if (!nzchar(line) || startsWith(line, ":")) return(invisible(NULL))
  if (!startsWith(line, "data:")) return(invisible(NULL))
  payload <- trimws(sub("^data:", "", line))
  if (identical(payload, "[DONE]")) {
    state$done <- TRUE
    return(invisible(NULL))
  }
  obj <- tryCatch(jsonlite::fromJSON(payload, simplifyVector = FALSE),
                  error = function(e) NULL)
  if (is.null(obj)) return(invisible(NULL))
  if (!is.null(obj$error)) {
    msg <- obj$error$message %||% paste(unlist(obj$error), collapse = " ")
    state$error <- as.character(msg)[1]
    return(invisible(NULL))
  }
  if (state$provider == "anthropic") {
    if (!is.null(obj$delta$text))
      state$text <- c(state$text, as.character(obj$delta$text))
    if (!is.null(obj$usage)) state$usage <- obj$usage
  } else {
    ch <- obj$choices[[1]]$delta$content
    if (is.character(ch) && length(ch) && nzchar(ch))
      state$text <- c(state$text, ch)
    if (!is.null(obj$usage)) state$usage <- obj$usage
  }
  invisible(NULL)
}

# Feed one raw chunk into the SSE state; lines are split at the byte level so
# a multi-byte UTF-8 glyph split across chunks is not corrupted.
.ai_sse_feed <- function(state, chunk) {
  if (!is.raw(chunk)) chunk <- charToRaw(paste0(chunk, collapse = ""))
  buf <- c(state$rawbuf, chunk)
  nl <- which(buf == as.raw(0x0a))
  if (!length(nl)) {
    state$rawbuf <- buf
    return(invisible(NULL))
  }
  cut <- max(nl)
  text <- rawToChar(buf[seq_len(cut)], multiple = FALSE)
  state$rawbuf <- if (cut < length(buf)) buf[(cut + 1L):length(buf)] else raw(0)
  lines <- strsplit(text, "\n", fixed = TRUE, useBytes = TRUE)[[1]]
  for (ln in lines) .ai_sse_line(state, ln)
  invisible(NULL)
}

.ai_post_stream <- function(client, cfg, url, headers, body, timeout_sec) {
  if (!identical(client, "httr2"))
    stop("stream = TRUE requires the httr2 package (installed client: ",
         client, ")", call. = FALSE)
  state <- .ai_sse_state(cfg$provider)
  req <- httr2::request(url) |>
    httr2::req_headers(!!!headers) |>
    httr2::req_body_json(body) |>
    httr2::req_timeout(timeout_sec) |>
    httr2::req_error(is_error = function(resp) FALSE)
  resp <- httr2::req_perform_stream(req, function(chunk) {
    .ai_sse_feed(state, chunk)
    TRUE
  }, buffer_kb = 1)
  if (length(state$rawbuf))
    .ai_sse_feed(state, as.raw(0x0a))
  list(status = httr2::resp_status(resp), raw = "",
       headers = httr2::resp_headers(resp), state = state)
}

.ai_request_body <- function(cfg, prompt, system_prompt, max_tokens, stream) {
  base <- cfg$base_url
  if (cfg$provider == "anthropic") {
    url <- paste0(base, "/v1/messages")
    headers <- c("x-api-key" = cfg$api_key,
                 "anthropic-version" = "2023-06-01",
                 "content-type" = "application/json")
    body <- list(model = cfg$model, max_tokens = as.integer(max_tokens),
                 messages = list(list(role = "user", content = prompt)))
    if (!is.null(system_prompt) && nzchar(system_prompt))
      body$system <- system_prompt
  } else {
    url <- paste0(base, "/chat/completions")
    headers <- c(Authorization = paste("Bearer", cfg$api_key),
                 "content-type" = "application/json")
    msgs <- list(list(role = "user", content = prompt))
    if (!is.null(system_prompt) && nzchar(system_prompt))
      msgs <- c(list(list(role = "system", content = system_prompt)), msgs)
    body <- list(model = cfg$model, max_tokens = as.integer(max_tokens),
                 messages = msgs)
  }
  if (isTRUE(stream)) body$stream <- TRUE
  list(url = url, headers = headers, body = body)
}

#' One completion call over either protocol
#'
#' @param prompt User prompt.
#' @param system_prompt Optional system prompt.
#' @param provider,api_key,base_url,model Overrides; environment variables
#'   \code{GG_MOD_AI_PROVIDER} / \code{GG_MOD_AI_API_KEY} /
#'   \code{GG_MOD_AI_BASE_URL} / \code{GG_MOD_AI_MODEL} supply the rest (see
#'   \code{\link{interpret_enrichment}} for the full resolution rules and
#'   provider examples). A custom \code{base_url} requires an explicit model.
#' @param max_tokens Response token cap.
#' @param timeout_sec Request timeout.
#' @param max_retries Retries for transient failures (network errors, HTTP
#'   408/409/429 and 5xx) with exponential backoff (0.5 s, 1 s, 2 s, capped
#'   at 8 s; override the base with \code{options(ggMod.ai_backoff =)}).
#' @param stream Stream the response over SSE (requires the httr2 client);
#'   text deltas are accumulated and returned in \code{content}.
#' @return list(content, usage, model, provider).
#' @export
ai_complete <- function(prompt,
                        system_prompt = NULL,
                        provider      = NULL,
                        api_key       = NULL,
                        base_url      = NULL,
                        model         = NULL,
                        max_tokens    = 4096L,
                        timeout_sec   = 180,
                        max_retries   = 3L,
                        stream        = FALSE) {
  cfg <- ai_config(provider, api_key, base_url, model)
  client <- .need_ai_client()
  max_retries <- suppressWarnings(as.integer(max_retries)[1])
  if (is.na(max_retries) || max_retries < 0L) max_retries <- 0L
  if (isTRUE(stream) && client != "httr2")
    stop("stream = TRUE requires the httr2 package (installed client: ",
         client, ")", call. = FALSE)
  request <- .ai_request_body(cfg, prompt, system_prompt, max_tokens, stream)
  backoff <- suppressWarnings(as.numeric(getOption("ggMod.ai_backoff", 0.5))[1])
  if (!is.finite(backoff) || backoff < 0) backoff <- 0

  attempt <- 0L
  repeat {
    res <- tryCatch({
      if (isTRUE(stream))
        .ai_post_stream(client, cfg, request$url, request$headers,
                        request$body, timeout_sec)
      else
        .ai_post_once(client, request$url, request$headers, request$body,
                      timeout_sec)
    }, error = function(e) structure(list(error = conditionMessage(e)),
                                     class = "ai_network_error"))
    transient <- inherits(res, "ai_network_error") ||
      res$status %in% c(408L, 409L, 429L) || res$status >= 500L
    if (!transient || attempt >= max_retries) break
    wait <- min(backoff * 2^attempt, 8)
    if (wait > 0) Sys.sleep(wait)
    attempt <- attempt + 1L
  }

  if (inherits(res, "ai_network_error")) {
    stop("AI request failed after ", attempt + 1L, " attempt(s): ", res$error,
         call. = FALSE)
  }
  if (res$status >= 300L) {
    hint <- if (res$status %in% c(401L, 403L)) " - check the API key / provider"
            else if (res$status == 404L)
              paste0(" - check GG_MOD_AI_MODEL (", cfg$model,
                     ") and GG_MOD_AI_BASE_URL")
            else if (res$status == 429L) " - rate limited; retry later"
            else ""
    detail <- substr(res$raw, 1L, 300L)
    stop("AI request returned HTTP ", res$status, hint,
         if (nzchar(detail)) paste0(": ", detail) else "", call. = FALSE)
  }

  if (isTRUE(stream)) {
    state <- res$state
    if (!is.null(state$error))
      stop("AI stream error: ", state$error, call. = FALSE)
    content <- paste0(state$text, collapse = "")
    usage <- state$usage
  } else {
    out <- jsonlite::fromJSON(res$raw, simplifyVector = FALSE)
    content <- if (cfg$provider == "anthropic") {
      txt <- vapply(out$content, function(b) {
        if (identical(b$type, "text")) b$text else ""
      }, character(1))
      paste(txt, collapse = "")
    } else {
      out$choices[[1]]$message$content
    }
    usage <- out$usage
  }
  if (is.null(content) || !nzchar(content)) {
    stop("AI response carried no text (model '", cfg$model, "')", call. = FALSE)
  }
  list(content = content, usage = usage, model = cfg$model,
       provider = cfg$provider)
}

#' Assemble the interpretation prompt from analysis results
#'
#' Pure string building (offline-testable). Blocks are capped row-wise and the
#' whole prompt is hard-capped at \code{max_chars} characters.
#' @keywords internal
build_interpretation_prompt <- function(annotated          = NULL,
                                        feature_enrichment = NULL,
                                        gene_assignment    = NULL,
                                        go_results         = NULL,
                                        kegg_results       = NULL,
                                        great_results      = NULL,
                                        dmr_table          = NULL,
                                        top_n              = 15L,
                                        extra_context      = NULL,
                                        max_chars          = 15000L) {
  lines <- c(
    "Interpret the following methylation/RNA-modification analysis results.",
    "", "## Region annotation summary")
  if (!is.null(annotated) && nrow(annotated) > 0L) {
    smry <- summarize_region_features(annotated)
    for (cc in unique(smry$category)) {
      s <- smry[smry$category == cc, , drop = FALSE]
      lines <- c(lines, paste0("-", cc, ": ",
        paste0(s$term, " ", s$n, " (", s$percent, "%)", collapse = "; ")))
    }
    lines <- c(lines, paste0("- total regions annotated: ", nrow(annotated)))
  } else {
    lines <- c(lines, "- not provided")
  }

  add_enrich <- function(label, tab) {
    lines <<- c(lines, "", paste0("## ", label))
    if (is.null(tab) || nrow(tab) == 0L) {
      lines <<- c(lines, "- none")
      return(invisible(NULL))
    }
    # native enrich_features and clusterProfiler tables both carry term-ish +
    # pvalue/padj columns; pick what exists
    term_col <- intersect(names(tab), c("term", "Description", "description"))[1]
    padj_col <- intersect(names(tab), c("padj", "p.adjust", "FoldFDR"))[1]
    fold_col <- intersect(names(tab), c("fold_enrichment", "FoldEnrichment"))[1]
    cnt_col  <- intersect(names(tab), c("count_query", "Count", "gene_count"))[1]
    tab <- tab[order(tab[[padj_col %||% "pvalue"]]), , drop = FALSE]
    tab <- head(tab, top_n)
    for (i in seq_len(nrow(tab))) {
      bits <- tab[[term_col %||% "ID"]][i]
      if (!is.na(fold_col)) bits <- paste0(bits, ", fold=", round(tab[[fold_col]][i], 2))
      if (!is.na(cnt_col))  bits <- paste0(bits, ", n=", tab[[cnt_col]][i])
      if (!is.na(padj_col)) bits <- paste0(bits, ", padj=", signif(tab[[padj_col]][i], 3))
      lines <<- c(lines, paste0("- ", bits))
    }
  }
  add_enrich("Feature enrichment (query vs background)", feature_enrichment)
  add_enrich("GO enrichment", go_results)
  add_enrich("KEGG enrichment", kegg_results)
  add_enrich("GREAT enrichment", great_results)

  lines <- c(lines, "", "## DMR-linked genes")
  if (!is.null(gene_assignment) && !is.null(gene_assignment$targets) &&
      nrow(gene_assignment$targets) > 0L) {
    t <- head(gene_assignment$targets, 50L)
    lines <- c(lines, paste0("- top genes (n_regions, kb from TSS): ",
      paste0(t$gene_name, " (", t$n_regions, ", ",
             round(t$dist_min_tss / 1000, 1), ")", collapse = "; ")))
  } else {
    lines <- c(lines, "- not provided")
  }

  if (!is.null(dmr_table) && nrow(dmr_table) > 0L) {
    lines <- c(lines, "", "## DMR table digest")
    sig <- if (!is.null(dmr_table$significant)) sum(dmr_table$significant == "Y" |
                                                      dmr_table$significant == TRUE)
           else nrow(dmr_table)
    lines <- c(lines, paste0("- regions: ", nrow(dmr_table),
                             ", significant: ", sig))
    if (!is.null(dmr_table$diff_frac)) {
      lines <- c(lines, paste0("- median |diff_frac|: ",
                               round(median(abs(dmr_table$diff_frac),
                                            na.rm = TRUE), 3)))
    }
    has <- c("seg_chrom", "seg_start", "seg_end") %in% names(dmr_table)
    if (all(has)) {
      padj <- if (!is.null(dmr_table$padj)) dmr_table$padj else NULL
      ord <- if (!is.null(padj)) order(padj) else seq_len(nrow(dmr_table))
      top <- dmr_table[utils::head(ord, top_n), , drop = FALSE]
      lines <- c(lines, paste0("- top rows (", paste0(top$seg_chrom, ":",
        top$seg_start, "-", top$seg_end), ")", collapse = "; "))
    }
  }

  if (!is.null(extra_context) && nzchar(extra_context)) {
    lines <- c(lines, "", "## Analyst-provided context", extra_context)
  }

  # Hard cap: keep whole lines until the budget is spent, then note truncation
  sizes <- cumsum(nchar(lines) + 1L)
  if (tail(sizes, 1L) > max_chars) {
    keep <- sum(sizes <= max_chars - 60L)
    lines <- c(lines[seq_len(max(keep, 1L))],
               "[... additional rows truncated to fit the prompt budget ...]")
  }
  paste(lines, collapse = "\n")
}

# Sections the interpretation prompt asks for; checked after the call so a
# truncated or off-format answer is surfaced instead of silently accepted.
.INTERPRET_SECTIONS <- c("Overview", "Genomic-feature distribution",
  "Pathway findings", "Top candidate genes", "Caveats",
  "Suggested follow-up analyses")

#' Report requested interpretation sections missing from a markdown answer
#' @keywords internal
interpretation_missing_sections <- function(text) {
  lines <- strsplit(as.character(text)[1], "\n", fixed = TRUE)[[1]]
  heads <- lines[grepl("^#{1,6}[[:space:]]+", lines)]
  heads <- trimws(sub("^#{1,6}[[:space:]]*", "", heads))
  heads <- trimws(sub("^[0-9]+[.)]?[[:space:]]+", "", heads))
  heads <- tolower(gsub("[[:space:]]+", " ", heads))
  missing <- character(0)
  for (sec in .INTERPRET_SECTIONS)
    if (!any(heads == tolower(sec))) missing <- c(missing, sec)
  missing
}

.INTERPRET_SYSTEM <- paste(
  "You are a bioinformatics analyst specialising in epigenetics and",
  "nanopore modification data. Read the summary statistics you are given",
  "(region annotations, enrichment tables, gene lists) and write a concise",
  "biological interpretation in markdown with exactly these sections:",
  "Overview; Genomic-feature distribution; Pathway findings;",
  "Top candidate genes; Caveats (statistics were computed elsewhere - do not",
  "recompute, and flag small-n or weak-support items); Suggested follow-up",
  "analyses. Be specific about directionality where the data shows it, and",
  "do not invent results that are not in the summary.")

#' AI interpretation of annotation and enrichment results
#'
#' Formats the outputs of \code{\link{annotate_regions}},
#' \code{\link{enrich_features}}, \code{\link{assign_region_genes}} and the
#' optional \code{enrich_go()}/\code{enrich_kegg()}/\code{enrich_great()}
#' wrappers into one capped prompt, sends a single non-streaming LLM call and
#' returns the markdown interpretation. Works with the Anthropic Messages API
#' or any OpenAI-compatible endpoint (see \code{\link[=interpret_enrichment]{ai_config()}} for
#' the environment variables). Only summary statistics travel - no raw
#' sequence data - and a privacy notice is printed before the call.
#'
#' The HTTP client (httr2, httr or curl + jsonlite) must already be
#' installed; none is a hard dependency or installed by default (all are
#' optional Suggests).
#'
#' @section API configuration:
#' The key is read from environment variables only (never a CLI flag or webui
#' field, so it cannot leak into shell history or logs); resolution order is
#' explicit argument > environment variable > default. Variables:
#' \describe{
#'   \item{GG_MOD_AI_API_KEY}{API key; the generic key, honoured for both
#'     providers. Falls back to \code{ANTHROPIC_API_KEY} / \code{OPENAI_API_KEY}
#'     per provider when unset.}
#'   \item{GG_MOD_AI_PROVIDER}{\code{"anthropic"} (default) or \code{"openai"}.}
#'   \item{GG_MOD_AI_BASE_URL}{API endpoint; defaults to the provider's
#'     official URL. Point it at a proxy or any OpenAI-compatible service.}
#'   \item{GG_MOD_AI_MODEL}{Model name; defaults to \code{claude-sonnet-4-5}
#'     (anthropic) or \code{gpt-4o} (openai). A custom base URL requires an
#'     explicit model (e.g. \code{deepseek-chat} for DeepSeek).}
#' }
#' Persist them in \code{~/.Renviron} (one \code{NAME=value} per line;
#' \code{usethis::edit_r_environ()}), then restart R or call
#' \code{readRenviron("~/.Renviron")}. For OpenAI-compatible services set
#' provider \code{"openai"} plus \code{GG_MOD_AI_BASE_URL} and the service's
#' model name, e.g. DeepSeek:
#' \code{GG_MOD_AI_BASE_URL=https://api.deepseek.com},
#' \code{GG_MOD_AI_MODEL=deepseek-chat}. Verify with
#' \code{ai_complete("Reply with exactly the word: ok", max_tokens = 64)}.
#'
#' @param annotated \code{annotate_regions()} output (optional).
#' @param feature_enrichment \code{enrich_features()} output (optional).
#' @param gene_assignment \code{assign_region_genes()} output (optional).
#' @param go_results,kegg_results,great_results Enrichment tables from the
#'   optional wrappers (optional).
#' @param dmr_table Optional \code{dmr_test()} result for a digest of the
#'   underlying DMRs.
#' @param top_n Rows per table in the prompt.
#' @param extra_context Free-text context the analyst wants the model to use.
#' @param provider,api_key,base_url,model,max_tokens,timeout_sec,max_retries,stream
#'   Passed to \code{\link{ai_complete}}.
#' @param verbose Print the privacy notice and prompt size.
#' @return A markdown string of class \code{ggMod_interpretation} (printed
#'   verbatim by its print method), with the API usage as \code{attr "usage"}.
#' @export
#' @examples
#' \dontrun{
#' # after annotating + enriching DMRs (see annotate_regions examples)
#' md <- interpret_enrichment(annotated = annot,
#'                            feature_enrichment = enr,
#'                            gene_assignment = ga)
#' writeLines(md, "interpretation.md")
#' }
interpret_enrichment <- function(annotated          = NULL,
                                 feature_enrichment = NULL,
                                 gene_assignment    = NULL,
                                 go_results         = NULL,
                                 kegg_results       = NULL,
                                 great_results      = NULL,
                                 dmr_table          = NULL,
                                 top_n              = 15L,
                                 extra_context      = NULL,
                                 provider           = NULL,
                                 api_key            = NULL,
                                 base_url           = NULL,
                                 model              = NULL,
                                 max_tokens         = 4096L,
                                 timeout_sec        = 180,
                                 max_retries        = 3L,
                                 stream             = FALSE,
                                 verbose            = TRUE) {
  inputs <- list(annotated, feature_enrichment, gene_assignment, go_results,
                 kegg_results, great_results, dmr_table)
  if (all(vapply(inputs, is.null, logical(1)))) {
    stop("nothing to interpret: pass at least one results table")
  }
  prompt <- build_interpretation_prompt(
    annotated = annotated, feature_enrichment = feature_enrichment,
    gene_assignment = gene_assignment, go_results = go_results,
    kegg_results = kegg_results, great_results = great_results,
    dmr_table = dmr_table, top_n = top_n, extra_context = extra_context)
  if (verbose) {
    message("interpret: sending ", nchar(prompt),
            " chars of summary statistics to the AI endpoint (no raw ",
            "sequence data leaves this machine)")
  }
  res <- ai_complete(prompt, system_prompt = .INTERPRET_SYSTEM,
                     provider = provider, api_key = api_key,
                     base_url = base_url, model = model,
                     max_tokens = max_tokens, timeout_sec = timeout_sec,
                     max_retries = max_retries, stream = stream)
  out <- res$content
  missing <- interpretation_missing_sections(out)
  if (length(missing))
    warning("AI interpretation omitted requested section(s): ",
            paste(missing, collapse = ", "), call. = FALSE)
  class(out) <- c("ggMod_interpretation", "character")
  attr(out, "usage") <- res$usage
  attr(out, "model") <- res$model
  attr(out, "missing_sections") <- missing
  out
}

#' @export
print.ggMod_interpretation <- function(x, ...) {
  cat(x, sep = "\n")
  invisible(x)
}
