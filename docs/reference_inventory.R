# Build offline metadata from source, Rd files and the installed package API.
# From the repository root: Rscript docs/reference_inventory.R <output.json>
output_args <- commandArgs(trailingOnly = TRUE)
if (length(output_args) != 1L) stop("provide one output JSON path")
ns <- asNamespace("ggMod")
exports <- getNamespaceExports(ns)

rd_text <- function(x) {
  out <- character()
  con <- textConnection("out", "w", local = TRUE)
  on.exit(close(con))
  tools::Rd2txt(x, out = con, fragment = TRUE, options = list(width = 100))
  paste(out, collapse = "\n")
}

get_tag <- function(rd, tag) {
  Filter(function(x) identical(attr(x, "Rd_tag"), paste0("\\", tag)), rd)
}

rd_index <- list()
for (path in list.files("man", "\\.Rd$", full.names = TRUE)) {
  rd <- tools::parse_Rd(path)
  aliases <- unlist(get_tag(rd, "alias"))
  parameters <- list()
  for (section in get_tag(rd, "arguments")) {
    for (item in section) {
      if (!identical(attr(item, "Rd_tag"), "\\item")) next
      label <- paste(unlist(item[[1]]), collapse = "")
      for (name in trimws(strsplit(label, ",", fixed = TRUE)[[1]])) {
        parameters[[name]] <- rd_text(item[[2]])
      }
    }
  }
  sections <- list()
  for (tag in c("title", "description", "details", "value", "seealso", "examples", "section")) {
    nodes <- get_tag(rd, tag)
    if (!length(nodes)) next
    sections[[tag]] <- if (tag %in% c("examples", "section")) {
      vapply(nodes, function(x) paste(unlist(x), collapse = ""), character(1))
    } else {
      vapply(nodes, rd_text, character(1))
    }
  }
  entry <- list(path = path, arguments = parameters, sections = sections)
  for (alias in aliases) rd_index[[alias]] <- entry
}

functions <- list()
modules <- list()
for (path in list.files("R", "\\.R$", full.names = TRUE)) {
  expressions <- parse(path, keep.source = TRUE)
  locations <- attr(expressions, "srcref")
  members <- character()
  for (i in seq_along(expressions)) {
    expression <- expressions[[i]]
    if (!is.call(expression) || !is.symbol(expression[[1]]) ||
        !as.character(expression[[1]]) %in% c("<-", "=") || length(expression) != 3L ||
        !is.symbol(expression[[2]]) || !is.call(expression[[3]]) ||
        !identical(expression[[3]][[1]], as.name("function"))) next
    name <- as.character(expression[[2]])
    definition <- expression[[3]]
    defaults <- lapply(as.list(definition[[2]]), function(x) {
      paste(deparse(x, width.cutoff = 100L), collapse = " ")
    })
    if (name %in% exports &&
        !identical(formals(eval(definition)), formals(get(name, ns)))) {
      stop("installed signature differs from source: ", name, "; reinstall ggMod")
    }
    calls <- native <- errors <- warnings <- character()
    walk <- function(x) {
      if (!is.call(x)) return()
      if (is.symbol(x[[1]])) {
        target <- as.character(x[[1]])
        calls <<- c(calls, target)
        if (target %in% c("stop", "warning") && length(x) > 1L) {
          literals <- Filter(is.character, as.list(x)[-1])
          message <- paste(unlist(literals), collapse = " ... ")
          if (nzchar(message)) {
            if (target == "stop") errors <<- c(errors, message)
            else warnings <<- c(warnings, message)
          }
        }
        if (target == ".Call" && length(x) > 1L) {
          native <<- c(native, paste(deparse(x[[2]]), collapse = ""))
        }
      }
      # Missing arguments in calls such as x[, column] are not AST subtrees.
      for (child in as.list(x)[-1]) tryCatch(walk(child), error = function(e) NULL)
    }
    walk(definition[[3]])
    functions[[name]] <- list(
      name = name, file = path, line = as.integer(locations[[i]][1]),
      public = name %in% exports, defaults = defaults, rd = rd_index[[name]],
      calls = sort(unique(calls)), native = sort(unique(native)),
      error_literals = unique(errors), warning_literals = unique(warnings)
    )
    members <- c(members, name)
  }
  modules[[path]] <- members
}

cli <- list()
for (mode in c("locus", "segmeth", "wgmeth", "bigwig", "multiomics",
               "annotate", "enrich", "recommend", "metagene", "annotation")) {
  specifications <- get(paste0(mode, "_specs"), ns)()
  flat <- list()
  for (spec in specifications) {
    if (inherits(spec, "flag_spec")) flat[[length(flat) + 1L]] <- spec
    else for (entry in spec) flat[[length(flat) + 1L]] <- entry
  }
  defaults <- get("parse_flag_args", ns)(character(), specifications)
  cli[[mode]] <- lapply(flat, function(spec) {
    spec$effective_default <- defaults[spec$dest]
    unclass(spec)
  })
}
jsonlite::write_json(list(
  exports = exports, functions = functions, modules = modules,
  mcp = get("mcp_registry_definitions", ns)(), cli = cli
), output_args[1], pretty = TRUE, auto_unbox = TRUE, null = "null")
