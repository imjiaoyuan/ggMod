# MCP validation layer: path policy, region parsing, argument coercion and
# resource limits. Every tool handler funnels its raw JSON arguments through
# these helpers so the rules live in one place. Failures raise mcp_tool_error
# with a stable code and message; the protocol loop turns them into
# isError tool results without killing the server.

# Resource limits (single knob per dimension; overridable via env for tests)
mcp_limits <- function() {
  list(
    max_region_span   = 52428800L,  # 50 Mb plotted window
    max_reads         = 20000L,     # per-BAM read cap for locus/summaries
    max_files         = 12L,        # per-request input file count
    max_table_rows    = 200L,      # rows inlined into a table preview
    max_cells         = 20000L,     # cells written to any one artifact table
    max_text_chars    = 60000L,     # chars of markdown/text inlined per result
    max_interval_rows = 500000L     # BED intervals accepted by segmeth
  )
}

mcp_tool_error <- function(code, message, details = NULL) {
  # must carry the error/condition classes so tryCatch(error=) and
  # conditionMessage() treat it as a proper condition
  structure(list(message = message, code = code, details = details),
            class = c("mcp_tool_error", "error", "condition"))
}

mcp_tool_error_response <- function(e) {
  # not reached at the protocol layer (tools/call maps this to isError);
  # kept for the request-level guard so a leaked error still answers cleanly
  mcp_jsonrpc_error(MCP_ERRORS$internal, e$message, data = e$details)
}

# Shared failure helper for handlers: raise the structured error
mcp_fail <- function(code, message, details = NULL) {
  # signalCondition carries the structured object; stop(cond) alone warns
  # about extra args when given call. = FALSE
  signalCondition(mcp_tool_error(code, message, details))
  stop(mcp_tool_error(code, message, details))
}

mcp_denied  <- function(message, details = NULL) mcp_fail("ACCESS_DENIED",  message, details)
mcp_missing <- function(message, details = NULL) mcp_fail("FILE_NOT_FOUND", message, details)
mcp_bad     <- function(message, details = NULL) mcp_fail("INVALID_INPUT",  message, details)
mcp_unsupported <- function(message, details = NULL) mcp_fail("UNSUPPORTED", message, details)

# Path policy ---------------------------------------------------------------

# A local path with no URL scheme, no shell metacharacters and no ~user
# expansion. Pipes/backticks would only matter if we ever system()d the
# string, but rejecting them at the door documents the contract.
mcp_path_allowed_chars <- function(p) {
  !grepl("[`$|;&<>]", p) && !grepl("^(https?|ftp|file|s3)://", p, ignore.case = TRUE)
}

mcp_roots <- function() {
  v <- Sys.getenv("GG_MOD_MCP_ROOTS", "")
  if (!nzchar(v)) return(NULL)
  roots <- trimws(strsplit(v, .Platform$path.sep, fixed = TRUE)[[1]])
  roots <- roots[nzchar(roots)]
  if (length(roots) == 0L) NULL else vapply(roots, mcp_realpath, "")
}

mcp_within_roots <- function(path) {
  roots <- mcp_roots()
  if (is.null(roots)) return(TRUE)
  rp <- mcp_realpath(path)
  any(startsWith(rp, paste0(roots, .Platform$file.sep))) || rp %in% roots
}

# realpath() that tolerates nonexistent tails (outputs): resolve the deepest
# existing ancestor, then paste the remainder. Symlinks in the existing part
# are followed; the remainder cannot be followed (it does not exist yet).
mcp_realpath <- function(path) {
  path <- path.expand(path)
  if (nzchar(path) && file.exists(path)) return(normalizePath(path, winslash = "/"))
  # Keep the WHOLE missing tail, not just basename(): collapsing nested
  # directories (out/saved/x.png -> out/x.png) made mcp_check_output_path()
  # return a path the caller never asked for, so ggmod_save_plot wrote the
  # copy beside the session dir instead of into the requested subdirectory.
  tail_parts <- character(0)
  d <- path
  depth <- 0L
  while (!dir.exists(d) && depth < 64L) {
    tail_parts <- c(basename(d), tail_parts)
    parent <- dirname(d)
    if (identical(parent, d)) break
    d <- parent
    depth <- depth + 1L
  }
  do.call(file.path,
          c(list(normalizePath(d, winslash = "/", mustWork = TRUE)),
            as.list(tail_parts)))
}

# Validate an INPUT path: exists, allowed characters, within roots. Returns
# the canonical absolute path.
mcp_check_input_path <- function(p, what = "input file") {
  if (!is.character(p) || length(p) != 1L || is.na(p) || !nzchar(p))
    mcp_bad(paste0(what, " must be a non-empty path string"))
  if (!mcp_path_allowed_chars(p))
    mcp_denied(paste0("path rejected for ", what, ": URLs and shell metacharacters are not accepted"))
  if (!file.exists(p))
    mcp_missing(paste0(what, " not found: ", p))
  rp <- mcp_realpath(p)
  if (!mcp_within_roots(rp))
    mcp_denied(paste0("path is outside the allowed roots (GG_MOD_MCP_ROOTS): ", rp))
  rp
}

# Validate an INPUT path that may not exist yet (e.g. BAM index): returns
# list(exists = logical, path = canonical or original)
mcp_check_optional_input <- function(p, what = "input file") {
  if (is.null(p) || length(p) == 0L || is.na(p) || !nzchar(p)) {
    return(list(exists = FALSE, path = NULL))
  }
  if (!mcp_path_allowed_chars(p))
    mcp_denied(paste0("path rejected for ", what, ": URLs and shell metacharacters are not accepted"))
  ok <- file.exists(p)
  rp <- if (ok) mcp_realpath(p) else p
  if (ok && !mcp_within_roots(rp))
    mcp_denied(paste0("path is outside the allowed roots (GG_MOD_MCP_ROOTS): ", rp))
  list(exists = ok, path = if (ok) rp else p)
}

# Validate a vector of input paths at once with a per-file label in errors
mcp_check_input_paths <- function(paths, what = "input file") {
  if (length(paths) == 0L) return(character(0))
  if (length(paths) > mcp_limits()$max_files)
    mcp_bad(paste0("too many files (", length(paths), "): the limit is ",
                   mcp_limits()$max_files))
  vapply(paths, function(p) mcp_check_input_path(p, what), character(1),
         USE.NAMES = FALSE)
}

# Validate an OUTPUT path: parent creatable, allowed characters, within
# roots, no overwrite unless allowed. Returns the canonical absolute path.
mcp_check_output_path <- function(p, what = "output", overwrite = FALSE) {
  if (!is.character(p) || length(p) != 1L || is.na(p) || !nzchar(p))
    mcp_bad(paste0(what, " must be a non-empty path string"))
  if (!mcp_path_allowed_chars(p))
    mcp_denied(paste0("path rejected for ", what, ": URLs and shell metacharacters are not accepted"))
  if (file.exists(p) && !overwrite)
    mcp_bad(paste0(what, " already exists (pass overwrite = true to replace): ", p))
  rp <- mcp_realpath(p)
  if (!mcp_within_roots(rp))
    mcp_denied(paste0("output path is outside the allowed roots (GG_MOD_MCP_ROOTS): ", rp))
  rp
}

# Argument coercion ---------------------------------------------------------

# Required string argument
mcp_arg_str <- function(args, name) {
  v <- args[[name]]
  if (is.null(v) || length(v) != 1L || is.na(v) || !nzchar(as.character(v)))
    mcp_bad(paste0("missing required string argument: ", name))
  as.character(v)
}

# Optional string argument (NULL when absent/empty)
mcp_arg_str_opt <- function(args, name) {
  v <- args[[name]]
  if (is.null(v) || length(v) == 0L) return(NULL)
  v <- as.character(v)[[1]]
  if (is.na(v) || !nzchar(v)) NULL else v
}

# Optional string-vector argument (JSON array of strings)
mcp_arg_str_vec <- function(args, name) {
  v <- args[[name]]
  if (is.null(v) || length(v) == 0L) return(NULL)
  out <- trimws(as.character(v))
  out <- out[nzchar(out) & !is.na(out)]
  if (length(out) == 0L) NULL else out
}

# Optional numeric-vector argument (JSON array of numbers)
mcp_arg_num_opt_vec <- function(args, name) {
  v <- args[[name]]
  if (is.null(v) || length(v) == 0L) return(NULL)
  out <- suppressWarnings(as.numeric(v))
  if (any(is.na(out))) mcp_bad(paste0("argument ", name, " must be an array of numbers"))
  out
}

# Optional number with range check
mcp_arg_num_opt <- function(args, name, min = -Inf, max = Inf) {
  v <- args[[name]]
  if (is.null(v) || length(v) == 0L) return(NULL)
  n <- suppressWarnings(as.numeric(v[[1]]))
  if (is.na(n)) mcp_bad(paste0("argument ", name, " must be a number"))
  if (n < min || n > max)
    mcp_bad(paste0("argument ", name, " must be in [", min, ", ", max, "]: ", n))
  n
}

mcp_arg_int_opt <- function(args, name, min = -.Machine$integer.max,
                            max = .Machine$integer.max) {
  n <- mcp_arg_num_opt(args, name, min, max)
  if (is.null(n)) return(NULL)
  as.integer(n)
}

# Optional boolean (JSON true/false). Garbage input must FAIL, never
# silently become FALSE: "ture" meaning "on" is exactly the silent-fallback
# bug class the project forbids.
mcp_arg_bool_opt <- function(args, name) {
  v <- args[[name]]
  if (is.null(v) || length(v) == 0L) return(NULL)
  if (is.logical(v)) return(isTRUE(v[[1]]))
  if (is.character(v[[1]])) {
    s <- tolower(trimws(v[[1]]))
    if (s %in% c("true", "1", "yes")) return(TRUE)
    if (s %in% c("false", "0", "no")) return(FALSE)
  } else if (is.numeric(v[[1]]) && v[[1]] %in% c(0, 1)) {
    return(v[[1]] == 1)
  }
  mcp_bad(sprintf("argument '%s' must be a boolean (true/false), got: %s",
                  name, as.character(v[[1]])))
}

# Enum argument with allowed values
mcp_arg_enum_opt <- function(args, name, choices) {
  v <- mcp_arg_str_vec(args, name)
  if (is.null(v)) return(NULL)
  if (!(v[[1]] %in% choices))
    mcp_bad(paste0("argument ", name, " must be one of: ",
                   paste(choices, collapse = ", "), " (got: ", v[[1]], ")"))
  v[[1]]
}

# Region string "chr:start-end" -> list(chrom, start, end); span checked
# against the limit. Also accepts whole-chromosome "chr1" when allow_whole.
mcp_arg_region <- function(args, name = "region", allow_whole = FALSE) {
  v <- mcp_arg_str(args, name)
  parts <- strsplit(v, ":", fixed = TRUE)[[1]]
  if (length(parts) == 1L && allow_whole)
    return(list(chrom = parts[1], start = NULL, end = NULL, span = Inf,
                string = v))
  if (length(parts) != 2L)
    mcp_bad(paste0("invalid region '", v, "': expected chr:start-end"))
  coords <- strsplit(parts[2], "-", fixed = TRUE)[[1]]
  if (length(coords) != 2L)
    mcp_bad(paste0("invalid region '", v, "': expected chr:start-end"))
  s <- suppressWarnings(as.integer(coords[1])); e <- suppressWarnings(as.integer(coords[2]))
  if (is.na(s) || is.na(e))
    mcp_bad(paste0("invalid region '", v, "': coordinates must be integers"))
  if (s < 1L) mcp_bad(paste0("region start must be >= 1: ", v))
  if (e < s) mcp_bad(paste0("region end must be >= start: ", v))
  span <- e - s + 1L
  if (span > mcp_limits()$max_region_span)
    mcp_bad(paste0("region span (", span, " bp) exceeds the ",
                   mcp_limits()$max_region_span, " bp limit"))
  list(chrom = parts[1], start = s, end = e, span = span, string = v)
}

# Mod-name vector: canonicalised against the registry so agents can pass
# "m", "5mC" or "17596" interchangeably, matching plot_locus()'s tolerance.
mcp_arg_mods <- function(args, name = "mods", rna = FALSE) {
  v <- mcp_arg_str_vec(args, name)
  if (is.null(v)) return(NULL)
  lut <- MOD_CONSTANTS$NAME_TO_CODE
  idx <- match(tolower(v), tolower(names(lut)))
  unknown <- v[is.na(idx)]
  if (length(unknown) > 0L) {
    mcp_bad(paste0("unknown modification name(s): ", paste(unknown, collapse = ", "),
                   "; valid names: ",
                   paste(sort(names(lut)), collapse = ", ")))
  }
  mod_code_to_name(unname(lut[idx]), rna_mode = rna)
}
