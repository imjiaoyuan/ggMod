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
    max_cells         = 20000L,     # cells inlined in a table preview
    max_text_chars    = 60000L,     # chars of markdown/text inlined per result
    max_interval_rows = 500000L,    # BED intervals accepted by segmeth
    timeout_seconds  = 300L,
    max_artifact_bytes = 1024^3,
    max_handles = 512L,
    max_jobs = 2L
  )
}

mcp_tool_error <- function(code, message, details = NULL) {
  # must carry the error/condition classes so tryCatch(error=) and
  # conditionMessage() treat it as a proper condition
  structure(list(message = message, code = code, details = details),
            class = c("mcp_tool_error", "error", "condition"))
}

mcp_tool_error_response <- function(e, id = NULL) {
  # not reached at the protocol layer (tools/call maps this to isError);
  # kept for the request-level guard so a leaked error still answers cleanly
  mcp_jsonrpc_error(MCP_ERRORS$internal, e$message, id = id, data = e$details)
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
  any(vapply(roots, function(root)
    rp == root || startsWith(rp, paste0(sub("/+$", "", root), "/")), logical(1)))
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
  base <- normalizePath(d, winslash = "/", mustWork = TRUE)
  # normalizePath() cannot resolve missing tails. Collapse their dot segments
  # ourselves so allowed/new/../../outside never passes a prefix check.
  for (part in tail_parts) {
    if (part == ".") next
    base <- if (part == "..") dirname(base) else file.path(base, part)
  }
  base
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
  # Readers open cache members and index sidecars internally. Validate those
  # too, otherwise an in-root directory can hide an out-of-root symlink.
  members <- if (dir.exists(rp) && file.exists(file.path(rp, "META.json")))
    list.files(rp, full.names = TRUE, all.files = TRUE, no.. = TRUE) else character()
  if (!dir.exists(rp)) members <- c(members, paste0(rp, c(".bai", ".csi", ".tbi", ".fai")))
  for (member in members[file.exists(members)]) {
    if (!mcp_within_roots(member))
      mcp_denied(paste0("cache member/index outside allowed roots: ", member))
  }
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

# Clients that stringify array arguments deliver one string holding JSON text
# (e.g. "[\"a.bam\",\"b.bam\"]"); decode it back so an array never collapses
# into a single path or a single NA. Only exact JSON arrays decode - plain
# scalars, comma lists and invalid JSON are untouched. strict = TRUE is for
# typed tools, where array-looking garbage fails loudly instead of becoming a
# bogus file path; the flat api layer keeps the string when decoding fails
# because the declared argument type is unknown there.
mcp_decode_json_array <- function(s, name, strict = TRUE) {
  s <- trimws(s)
  if (!startsWith(s, "[") || !endsWith(s, "]")) return(NULL)
  out <- tryCatch(jsonlite::fromJSON(s, simplifyVector = TRUE),
                  error = function(e) NULL)
  if (is.null(out)) {
    if (strict) mcp_bad(paste0("argument ", name,
      " looks like a JSON array but does not decode"))
    return(NULL)
  }
  if (!is.atomic(out) || !is.null(dim(out))) {
    if (strict) mcp_bad(paste0("argument ", name, " must decode to a flat array"))
    return(NULL)
  }
  out
}

mcp_arg_maybe_decode <- function(v, name, strict = TRUE) {
  if (!is.character(v) || length(v) != 1L) return(v)
  decoded <- mcp_decode_json_array(v, name, strict = strict)
  if (is.null(decoded)) v else decoded
}

# Optional string-vector argument (JSON array of strings)
mcp_arg_str_vec <- function(args, name) {
  v <- mcp_arg_maybe_decode(args[[name]], name)
  if (is.null(v) || length(v) == 0L) return(NULL)
  out <- trimws(as.character(v))
  out <- out[nzchar(out) & !is.na(out)]
  if (length(out) == 0L) NULL else out
}

# Optional numeric-vector argument (JSON array of numbers)
mcp_arg_num_opt_vec <- function(args, name) {
  v <- mcp_arg_maybe_decode(args[[name]], name)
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
  if (n != floor(n)) mcp_bad(paste0("argument ", name, " must be an integer"))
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
  if (any(!grepl("^[0-9]+$", coords)))
    mcp_bad(paste0("invalid region '", v, "': coordinates must be integers"))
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

# Validate the advertised subset of JSON Schema before any coercion or I/O.
mcp_validate_schema <- function(value, schema, path = "arguments", wire = FALSE) {
  if (!is.null(schema$anyOf)) {
    valid <- vapply(schema$anyOf, function(s) tryCatch({
      mcp_validate_schema(value, s, path, wire)
      TRUE
    }, error = function(e) FALSE), logical(1))
    if (!any(valid)) mcp_bad(paste0(path, " does not match its declared schema"))
    return(invisible(NULL))
  }
  if (is.null(schema$type)) return(invisible(NULL))
  is_array <- is.list(value) && is.null(names(value)) ||
    is.atomic(value) && length(value) > 1L
  valid <- switch(schema$type,
    object = is.list(value) && (!is.null(names(value)) || !wire && length(value) == 0L),
    array = is_array || !wire && is.atomic(value) && length(value) == 1L,
    string = is.character(value) && length(value) == 1L && !is.na(value),
    boolean = is.logical(value) && length(value) == 1L && !is.na(value),
    number = is.numeric(value) && length(value) == 1L && is.finite(value),
    integer = is.numeric(value) && length(value) == 1L && is.finite(value) &&
      value == floor(value),
    `null` = is.null(value), FALSE)
  if (!isTRUE(valid)) mcp_bad(paste0(path, " must have type ", schema$type))
  if (identical(schema$type, "object")) {
    missing <- setdiff(unlist(schema$required), names(value))
    if (length(missing)) mcp_bad(paste0("missing required argument(s): ",
      paste(missing, collapse = ", ")))
    if (identical(schema$additionalProperties, FALSE)) {
      unknown <- setdiff(names(value), names(schema$properties))
      if (length(unknown)) mcp_bad(paste0("unknown argument(s): ", paste(unknown, collapse = ", ")))
    }
    for (n in intersect(names(value), names(schema$properties)))
      mcp_validate_schema(value[[n]], schema$properties[[n]], paste0(path, ".", n), wire)
    if (is.list(schema$additionalProperties)) {
      for (n in setdiff(names(value), names(schema$properties)))
        mcp_validate_schema(value[[n]], schema$additionalProperties, paste0(path, ".", n), wire)
    }
  }
  if (identical(schema$type, "array") && !is.null(schema$items)) {
    for (i in seq_along(value))
      mcp_validate_schema(value[[i]], schema$items, paste0(path, "[", i, "]"), wire)
  }
  if (!is.null(schema$enum) && !value %in% unlist(schema$enum))
    mcp_bad(paste0(path, " must be one of: ", paste(schema$enum, collapse = ", ")))
  if (!is.null(schema$minimum) && value < schema$minimum)
    mcp_bad(paste0(path, " is below minimum ", schema$minimum))
  if (!is.null(schema$maximum) && value > schema$maximum)
    mcp_bad(paste0(path, " is above maximum ", schema$maximum))
  invisible(NULL)
}

mcp_validate_nested_regions <- function(args) {
  for (n in names(args)) {
    if (n %in% c("region", "regions", "highlight_region", "highlight_regions") &&
        (is.character(args[[n]]) || is.list(args[[n]]) && is.null(names(args[[n]])))) {
      v <- unlist(args[[n]])
      if (identical(n, "region") && length(v) == 3L && !grepl(":", v[1])) {
        mcp_arg_region(list(region = paste0(v[1], ":", v[2], "-", v[3])))
      } else for (r in v) if (is.character(r)) {
        if (n == "regions" && file.exists(r)) mcp_check_input_path(r, "regions")
        else mcp_arg_region(list(region = r))
      }
    }
    if (n %in% c("bw_args", "locus_args", "arguments") && is.list(args[[n]]))
      mcp_validate_nested_regions(args[[n]])
  }
  invisible(NULL)
}

mcp_request_file_budget <- function(args) {
  collect <- function(x, depth = 0L) {
    if (depth > 30L) mcp_bad("argument nesting exceeds 30 levels")
    paths <- character()
    for (n in names(x)) {
      if (startsWith(n, "$")) next
      v <- x[[n]]
      is_path <- n %in% c("files", "bams", "ctbams", "agbams", "bam", "inventory",
        "path", "modcalls_dir", "modcalls_dirs", "ref_fasta", "teref_fasta") ||
        grepl("(_files?|_paths?)$", n)
      if (is_path && !grepl("^output", n) &&
          (is.character(v) || is.list(v) && is.null(names(v))))
        paths <- c(paths, as.character(unlist(v)))
      if (is.list(v) && !is.null(names(v))) paths <- c(paths, collect(v, depth + 1L))
    }
    paths
  }
  if (length(unique(collect(args))) > mcp_limits()$max_files)
    mcp_bad("too many input files across this request")
  invisible(NULL)
}

# Capture printed output as well as messages: package APIs may use print()/cat().
mcp_with_tool_output <- function(fn) {
  log <- tempfile("ggmod-mcp-log-")
  con <- file(log, "wt")
  depth <- sink.number()
  sink(con)
  on.exit({
    while (sink.number() > depth) sink()
    close(con)
    lines <- readLines(log, n = 200L, warn = FALSE)
    if (length(lines)) mcp_log(paste(lines, collapse = "\n"))
    unlink(log)
    setTimeLimit(cpu = Inf, elapsed = Inf, transient = FALSE)
  }, add = TRUE)
  setTimeLimit(elapsed = mcp_limits()$timeout_seconds, transient = TRUE)
  fn()
}
