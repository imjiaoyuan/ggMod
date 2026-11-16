#!/usr/bin/env Rscript
# Offline smoke verification of the curated function-reference examples.
# Optional positional argument: comma-separated function names to rerun.
# External/service/cache/destructive/interactive/deprecated templates are skipped.
args <- commandArgs(trailingOnly = TRUE)
`%||%` <- function(x, y) if (is.null(x)) y else x
notes <- jsonlite::fromJSON("docs/reference-notes.json", simplifyVector = FALSE)
source("docs/reference-data.R")
selected <- if (length(args)) strsplit(args[1], ",", fixed = TRUE)[[1]] else names(notes)
unknown <- setdiff(selected, names(notes))
if (length(unknown)) stop("unknown function names: ", paste(unknown, collapse = ", "))
records <- list()
for (name in selected) {
  entry <- notes[[name]]
  if (!entry$kind %in% c("local", "synthetic")) {
    records[[name]] <- data.frame(
      function_name = name, status = "SKIP", prerequisite = entry$kind,
      result_class = "", rows = NA_integer_, seconds = 0, warnings = "", error = ""
    )
    next
  }
  started <- proc.time()[["elapsed"]]
  warnings <- character()
  error <- ""
  result <- tryCatch(withCallingHandlers({
    env <- new.env(parent = .GlobalEnv)
    value <- eval(parse(text = entry$example), env)
    if (inherits(value, "ggplot")) {
      ggplot2::ggsave(file.path(ref_output, paste0(name, ".pdf")), value,
                     width = attr(value, "width") %||% 9,
                     height = attr(value, "height") %||% 6, limitsize = FALSE)
    }
    value
  }, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = function(e) {
    error <<- conditionMessage(e)
    NULL
  })
  records[[name]] <- data.frame(
    function_name = name, status = if (nzchar(error)) "FAIL" else "OK",
    prerequisite = entry$kind, result_class = paste(class(result), collapse = "/"),
    rows = if (is.data.frame(result)) nrow(result) else NA_integer_,
    seconds = round(proc.time()[["elapsed"]] - started, 3),
    warnings = paste(unique(warnings), collapse = " | "), error = error
  )
  cat(name, records[[name]]$status, error, "\n")
}
results <- do.call(rbind, records)
result_path <- file.path(ref_output, "example-results.tsv")
if (length(args) && file.exists(result_path)) {
  previous <- read.delim(result_path, check.names = FALSE)
  previous <- previous[!previous$function_name %in% results$function_name, , drop = FALSE]
  results <- rbind(previous, results)
}
results <- results[order(results$function_name), , drop = FALSE]
write.table(results, result_path, sep = "\t",
            quote = TRUE, row.names = FALSE)
print(table(factor(results$status, levels = c("OK", "SKIP", "FAIL"))))
if (any(results$status == "FAIL")) stop("reference examples failed; inspect example-results.tsv")
