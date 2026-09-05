# AI interpretation of enrichment results ---------------------------------------

# Single-shot LLM interpretation over the Anthropic Messages API or any
# OpenAI-compatible /v1/chat/completions endpoint. Zero declared dependencies:
# the HTTP client is probed at runtime in priority order (httr2, then
# httr + jsonlite, then curl + jsonlite — all near-universal installs), and
# the call stops with a manual install hint when none is present.


#' Resolve AI endpoint configuration
#'
#' Resolution order: explicit argument > environment variable > default.
#' Environment variables: \code{GG_MOD_AI_PROVIDER} (\code{"anthropic"} or
#' \code{"openai"}), \code{GG_MOD_AI_API_KEY} (the provider-native
#' \code{ANTHROPIC_API_KEY} / \code{OPENAI_API_KEY} work as fallbacks),
#' \code{GG_MOD_AI_BASE_URL} (for proxies / alternative OpenAI-compatible
#' services), \code{GG_MOD_AI_MODEL}.
#'
#' @return list(provider, api_key, base_url, model); stops with the env var
#'   names when no API key resolves.
#' @keywords internal
ai_config <- function(provider = NULL, api_key = NULL, base_url = NULL,
                      model = NULL) {
  provider <- tolower(provider %||%
                        Sys.getenv("GG_MOD_AI_PROVIDER", unset = "anthropic"))
  provider <- match.arg(provider, c("anthropic", "openai"))

  key <- api_key
  if (is.null(key) || !nzchar(key)) {
    for (e in c("GG_MOD_AI_API_KEY",
                if (provider == "anthropic") "ANTHROPIC_API_KEY" else "OPENAI_API_KEY")) {
      v <- Sys.getenv(e, unset = "")
      if (nzchar(v)) { key <- v; break }
    }
  }
  if (is.null(key) || !nzchar(key)) {
    stop("no AI API key found — set GG_MOD_AI_API_KEY (or ",
         if (provider == "anthropic") "ANTHROPIC_API_KEY" else "OPENAI_API_KEY",
         "), or pass api_key = directly", call. = FALSE)
  }

  base <- base_url
  if (is.null(base) || !nzchar(base)) {
    base <- Sys.getenv("GG_MOD_AI_BASE_URL", unset = "")
    if (!nzchar(base)) {
      base <- if (provider == "anthropic") "https://api.anthropic.com"
              else "https://api.openai.com/v1"
    }
  }
  base <- sub("/+$", "", base)
  model <- model
  if (is.null(model) || !nzchar(model)) {
    model <- Sys.getenv("GG_MOD_AI_MODEL", unset = "")
    if (!nzchar(model)) {
      model <- if (provider == "anthropic") "claude-opus-5" else "gpt-4o"
    }
  }
  list(provider = provider, api_key = key, base_url = base, model = model)
}

#' Detect an available HTTP client (priority: httr2 > httr > curl, + jsonlite)
#' @keywords internal
.need_ai_client <- function() {
  if (requireNamespace("httr2", quietly = TRUE)) return("httr2")
  if (requireNamespace("httr", quietly = TRUE) &&
      requireNamespace("jsonlite", quietly = TRUE)) return("httr")
  if (requireNamespace("curl", quietly = TRUE) &&
      requireNamespace("jsonlite", quietly = TRUE)) return("curl")
  stop("AI interpretation needs an HTTP client already installed on this ",
       "system: httr2 (or httr + jsonlite, or curl + jsonlite).\n",
       "none of these are ggMod dependencies and nothing is auto-installed; ",
       "e.g. install.packages(\"httr2\")", call. = FALSE)
}

#' One non-streaming completion call over either protocol
#'
#' @param prompt User prompt.
#' @param system_prompt Optional system prompt.
#' @param provider,api_key,base_url,model Overrides; environment variables
#'   \code{GG_MOD_AI_PROVIDER} / \code{GG_MOD_AI_API_KEY} /
#'   \code{GG_MOD_AI_BASE_URL} / \code{GG_MOD_AI_MODEL} supply the rest (see
#'   \code{\link{interpret_enrichment}} for the full resolution rules and
#'   provider examples).
#' @param max_tokens Response token cap (non-streaming, so keep moderate).
#' @param timeout_sec Request timeout.
#' @return list(content, usage, model, provider).
#' @export
ai_complete <- function(prompt,
                        system_prompt = NULL,
                        provider      = NULL,
                        api_key       = NULL,
                        base_url      = NULL,
                        model         = NULL,
                        max_tokens    = 4096L,
                        timeout_sec   = 180) {
  cfg <- ai_config(provider, api_key, base_url, model)
  client <- .need_ai_client()
  base <- cfg$base_url

  if (cfg$provider == "anthropic") {
    url <- paste0(base, "/v1/messages")
    headers <- c("x-api-key" = cfg$api_key,
                 "anthropic-version" = "2023-06-01",
                 "content-type" = "application/json")
    body <- list(model = cfg$model, max_tokens = as.integer(max_tokens),
                 messages = list(list(role = "user", content = prompt)))
    if (!is.null(system_prompt) && nzchar(system_prompt)) {
      body$system <- system_prompt
    }
  } else {
    url <- paste0(base, "/chat/completions")
    headers <- c(Authorization = paste("Bearer", cfg$api_key),
                 "content-type" = "application/json")
    msgs <- list(list(role = "user", content = prompt))
    if (!is.null(system_prompt) && nzchar(system_prompt)) {
      msgs <- c(list(list(role = "system", content = system_prompt)), msgs)
    }
    body <- list(model = cfg$model, max_tokens = as.integer(max_tokens),
                 messages = msgs)
  }

  if (client == "httr2") {
    req <- httr2::request(url) |>
      httr2::req_headers(!!!headers) |>
      httr2::req_body_json(body) |>
      httr2::req_timeout(timeout_sec) |>
      httr2::req_error(is_error = function(resp) FALSE)
    resp <- tryCatch(httr2::req_perform(req),
                     error = function(e)
                       stop("AI request failed: ", conditionMessage(e), call. = FALSE))
    status <- httr2::resp_status(resp)
    raw <- httr2::resp_body_string(resp)
  } else if (client == "httr") {
    resp <- tryCatch(
      httr::POST(url, httr::add_headers(.headers = headers),
                 body = body, encode = "json",
                 httr::timeout(timeout_sec)),
      error = function(e)
        stop("AI request failed: ", conditionMessage(e), call. = FALSE))
    status <- httr::status_code(resp)
    raw <- httr::content(resp, as = "text", encoding = "UTF-8")
  } else {
    h <- curl::new_handle()
    curl::handle_setheaders(h, .list = as.list(headers))
    curl::handle_setform(h, NULL)
    resp <- tryCatch(
      curl::curl_fetch_memory(url, handle = h,
        postfields = jsonlite::toJSON(body, auto_unbox = TRUE)),
      error = function(e)
        stop("AI request failed: ", conditionMessage(e), call. = FALSE))
    status <- resp$status_code
    raw <- rawToChar(resp$content)
  }

  if (status >= 300L) {
    stop("AI request returned HTTP ", status, ": ",
         substr(raw, 1L, 300L), call. = FALSE)
  }
  out <- jsonlite::fromJSON(raw, simplifyVector = FALSE)

  content <- if (cfg$provider == "anthropic") {
    txt <- vapply(out$content, function(b) {
      if (identical(b$type, "text")) b$text else ""
    }, character(1))
    paste(txt, collapse = "")
  } else {
    out$choices[[1]]$message$content
  }
  if (is.null(content) || !nzchar(content)) {
    stop("AI response carried no text (model '", cfg$model, "')", call. = FALSE)
  }
  list(content = content, usage = out$usage, model = cfg$model,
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
#' the environment variables). Only summary statistics travel — no raw
#' sequence data — and a privacy notice is printed before the call.
#'
#' The HTTP client (httr2, httr or curl + jsonlite) must already be
#' installed; none of them is a ggMod dependency and nothing is auto-installed.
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
#'   \item{GG_MOD_AI_MODEL}{Model name; defaults to \code{claude-opus-5}
#'     (anthropic) or \code{gpt-4o} (openai).}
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
#' @param provider,api_key,base_url,model,max_tokens,timeout_sec Passed to
#'   \code{\link{ai_complete}}.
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
                     max_tokens = max_tokens, timeout_sec = timeout_sec)
  out <- res$content
  class(out) <- c("ggMod_interpretation", "character")
  attr(out, "usage") <- res$usage
  attr(out, "model") <- res$model
  out
}

#' @export
print.ggMod_interpretation <- function(x, ...) {
  cat(x, sep = "\n")
  invisible(x)
}
