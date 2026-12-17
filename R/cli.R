#' Define a CLI flag specification
#'
#' @param flags Character vector of flag names (e.g. "--mods", or
#' @param dest Destination name in the result list
#' @param type Value type: "flag", "neg_flag", "str", "num", "int",
#' @param default Default value (NULL if not specified)
#' @param help Help text (used by format_help_from_specs)
#' @param validate Optional validation: numeric(2) for range c(min, max),
#' @param category Help-text grouping label (e.g. "Basic", "Smoothing").
#' @return A named list with keys: flags, dest, type, default, help,
#' @keywords internal
flag_spec <- function(
  flags, dest, type = c(
    "flag", "neg_flag", "str",
    "num", "int", "str_list", "num_list", "named_num_list"
  ), default = NULL,
  help = "", validate = NULL, category = ""
) {
  type <- match.arg(type)
  structure(list(
    flags    = flags,
    dest     = dest,
    type     = type,
    default  = default,
    help     = help,
    validate = validate,
    category = category
  ), class = "flag_spec")
}

# Shared flag specs used by multiple subcommands.
# Returns a flag_spec directly (not wrapped in list), so callers can
# splice it into any list(...) call without nesting.
shared_specs <- function() {
  list(
    flag_spec(
      "--min-prob", "min_prob", "num", NULL,
      "[legacy] Shorthand for --meth-thresh"
    ),
    flag_spec(
      "--rna", "RNA_mode", "flag", FALSE,
      "RNA modification mode (uses RNA mod naming: m6A, m5C, etc.)"
    )
  )
}

#' Parse CLI arguments according to flag specifications
#'
#' @param args Character vector of CLI arguments
#' @param specs List of flag_spec entries
#' @param start_idx Integer index in args to start parsing from
#' @return A named list of parsed argument values
#' @keywords internal
parse_flag_args <- function(args, specs, start_idx = 1L) {
  # Flatten nested lists (shared_specs() returns a list that gets embedded)
  flat_specs <- list()
  for (s in specs) {
    if (inherits(s, "flag_spec")) {
      flat_specs[[length(flat_specs) + 1L]] <- s
    } else if (is.list(s)) {
      for (ss in s) flat_specs[[length(flat_specs) + 1L]] <- ss
    }
  }
  specs <- flat_specs
  # Initialize result with defaults (first spec per dest wins). Keys are
  # pre-seeded for EVERY dest even when the default is NULL: [[<- drops
  # NULL-valued entries, and once "gene" is gone opt$gene partial-matches
  # "gene_track_pos" and silently picks up "bottom" (list $ access does
  # partial matching). unique() keeps one key per dest - flag/neg_flag pairs
  # share a dest and a duplicated name would make do.call() see multiple
  # actual arguments for one formal.
  dests <- vapply(specs, function(s) s$dest, character(1))
  result <- setNames(vector("list", length(unique(dests))), unique(dests))
  for (s in specs) {
    if (is.null(result[[s$dest]]) && !is.null(s$default)) {
      result[[s$dest]] <- s$default
    }
  }

  # Build flag-to-spec mapping
  flag_map <- list()
  for (s in specs) {
    for (f in s$flags) {
      flag_map[[f]] <- s
    }
  }

  i <- start_idx
  while (i <= length(args)) {
    arg <- args[i]

    if (arg %in% names(flag_map)) {
      s <- flag_map[[arg]]

      if (s$type == "flag") {
        result[[s$dest]] <- TRUE
        i <- i + 1L
      } else if (s$type == "neg_flag") {
        result[[s$dest]] <- FALSE
        i <- i + 1L
      } else {
        # Consume next argument as value
        if (i + 1L > length(args)) {
          stop("Missing value for flag: ", arg, call. = FALSE)
        }
        val <- args[i + 1L]

        # Parse value according to type
        parsed <- switch(s$type,
          str      = val,
          num      = as.numeric(val),
          int      = as.integer(val),
          str_list = strsplit(val, ",")[[1]],
          num_list = as.numeric(strsplit(val, ",")[[1]]),
          # "5mC=0.8,6mA=0.3" -> named numeric (per-mod thresholds); a plain
          # "0.8" stays an unnamed numeric, which plot_locus() reads as global.
          named_num_list = {
            parts <- strsplit(val, ",")[[1]]
            if (all(grepl("=", parts, fixed = TRUE))) {
              keys <- sub("=.*$", "", parts)
              vals <- suppressWarnings(
                as.numeric(sub("^[^=]*=", "", parts))
              )
              if (anyNA(vals))
                stop("Expected NAME=VALUE pairs, got: ", val, call. = FALSE)
              stats::setNames(vals, keys)
            } else {
              as.numeric(parts)
            }
          },
          val
        )
        result[[s$dest]] <- parsed
        i <- i + 2L
      }
    } else {
      if (grepl("^--", arg)) {
        stop("Unknown flag: ", arg, call. = FALSE)
      }
      i <- i + 1L
    }
  }

  # Validate - invalid values produce a warning followed by stop().
  # This prevents silent propagation of illegal arguments to downstream code.
  for (s in specs) {
    val <- result[[s$dest]]
    if (is.null(val) || is.null(s$validate)) next

    if (is.function(s$validate)) {
      if (!s$validate(val)) {
        stop(
          "Invalid value for ", paste(s$flags, collapse = "/"),
          ": ", val, call. = FALSE
        )
      }
    } else if (is.numeric(s$validate) && length(s$validate) == 2) {
      if (val < s$validate[1] || val > s$validate[2]) {
        stop(
          "Value for ", paste(s$flags, collapse = "/"),
          " (", val, ") must be in [", s$validate[1], ", ", s$validate[2], "]",
          call. = FALSE
        )
      }
    } else if (is.character(s$validate)) {
      if (!val %in% s$validate) {
        stop(
          "Value for ", paste(s$flags, collapse = "/"),
          " must be one of: ", paste(s$validate, collapse = ", "),
          call. = FALSE
        )
      }
    }
  }

  result
}

#' Format a single flag spec for help output
#' @param s A flag_spec object
#' @return Character string
#' @keywords internal
format_one_spec <- function(s) {
  flags_str <- paste(s$flags, collapse = ", ")
  def_str <- format_default(s$default, s$type)
  sprintf(
    "  %-30s %s", flags_str,
    if (nchar(def_str) > 0) {
      paste0(s$help, " [", def_str, "]")
    } else {
      s$help
    }
  )
}

#' Format a default value for display
#' @param val Default value
#' @param type Flag type string
#' @return Formatted string
#' @keywords internal
format_default <- function(val, type) {
  if (is.null(val)) {
    return("")
  }
  if (length(val) == 1 && is.na(val)) {
    return("")
  }
  if (is.logical(val)) {
    return(if (val) "on" else "off")
  }
  if (is.character(val) && length(val) > 1) {
    return(paste(val, collapse = ","))
  }
  if (is.numeric(val) && length(val) > 1) {
    return(paste(val, collapse = ","))
  }
  as.character(val)
}

#' Format help text from flag specifications
#'
#' @param title Help text title
#' @param usage Usage line
#' @param specs List of flag_spec entries
#' @param footer Optional footer text
#' @param file Output file ("" = stdout)
#' @keywords internal
format_help_from_specs <- function(title, usage, specs, footer = NULL, file = "") {
  # Flatten nested lists (shared_specs() returns a list embedded inside locus_specs)
  is_spec <- function(x) is.list(x) && !is.null(x$flags)
  specs <- unlist(lapply(specs, function(x) if (is_spec(x)) list(x) else x),
                  recursive = FALSE)

  cat(title, "\n\n", file = file)
  cat("Usage:\n  ", usage, "\n\n", file = file)
  cat("Options:\n", file = file)

  # Group by category
  cats <- vapply(specs, function(s) s$category %||% NA_character_, character(1))
  seen_cats <- character(0)

  for (i in seq_along(specs)) {
    cat_i <- cats[i]
    if (nchar(cat_i) > 0 && !cat_i %in% seen_cats) {
      cat("\n", cat_i, ":\n", file = file)
      seen_cats <- c(seen_cats, cat_i)
    }
    cat(format_one_spec(specs[[i]]), "\n", file = file)
  }

  if (!is.null(footer)) cat("\n", footer, "\n", file = file)
}

#' Resolve output path with SVG support
#'
#' @param output User-specified output path (NULL = auto-generate)
#' @param svg_output If TRUE, prefer SVG extension
#' @param default_stem Default filename stem
#' @param default_ext Default extension (".pdf")
#' @return Resolved output path
#' @keywords internal
resolve_output_path <- function(output, svg_output = FALSE,
                                default_stem = "ggmod_output",
                                default_ext = ".pdf") {
  if (!is.null(output) && nchar(output) > 0) {
    return(output)
  }
  ext <- if (isTRUE(svg_output)) ".svg" else default_ext
  file.path(getwd(), paste0(default_stem, ext))
}

#' Save a ggplot object using its width/height attributes
#'
#' @param plot A ggplot object with optional \code{width} and \code{height} attributes.
#' @param output Output file path.
#' @param ... Additional arguments passed to \code{ggplot2::ggsave()}.
#' @return Invisibly returns the output path.
#' @export
save_plot <- function(plot, output, ...) {
  width  <- attr(plot, "width")  %||% 10
  height <- attr(plot, "height") %||% 8
  dir.create(dirname(output), showWarnings = FALSE, recursive = TRUE)
  args <- list(...)
  args$filename <- output
  args$plot <- plot
  args$width <- args$width %||% width
  args$height <- args$height %||% height
  args$limitsize <- args$limitsize %||% FALSE
  suppressMessages(do.call(ggplot2::ggsave, args))
  message(sprintf("Saved: %s (%.1f x %.1f %s)", output, args$width, args$height,
    args$units %||% "in"))
  invisible(output)
}

#' Locus mode CLI flag specifications
#'
#' @return List of flag_spec entries
#' @keywords internal
locus_specs <- function() {
  list(
    flag_spec("--bams", "bam_files", "str_list", NULL,
      "BAM files (comma-separated)",
      category = "Input"
    ),
    flag_spec("--ctbams", "ctbam_files", "str_list", NULL,
      "C/T substitution BAM(s)",
      category = "Input"
    ),
    flag_spec("--agbams", "agbam_files", "str_list", NULL,
      "A/G substitution BAM(s) (DNA 6mA)",
      category = "Input"
    ),
    flag_spec("--modcalls", "modcalls_dir", "str", NULL,
      "Path to .modcalls directory (pre-extracted mod data)",
      category = "Input"
    ),
    flag_spec("--bedMethyl", "bedmethyl_files", "str_list", NULL,
      paste("modkit pileup bedMethyl .gz file(s) (per-position aggregate;",
            "no reads panel)"),
      category = "Input"
    ),
    flag_spec("--extractCalls", "extract_files", "str_list", NULL,
      paste("modkit extract calls .txt.gz file(s), per-read; alone = full",
            "read-level plot, with --bedMethyl = adds reads panel while",
            "smooth/coverage stay from bedMethyl"),
      category = "Input"
    ),

    flag_spec("--mods", "mods", "str_list", NULL,
      "Mod types: 5mC,6mA,...",
      category = "Basic"
    ),
    flag_spec("--meth-thresh", "meth_thresh", "named_num_list", 0.8,
      "Modified base threshold; NAME=VALUE pairs give per-mod thresholds",
      validate = function(v) all(is.finite(v) & v >= 0 & v <= 1),
      category = "Basic"
    ),
    flag_spec("--can-thresh", "can_thresh", "named_num_list", 0.8,
      "Canonical base threshold; NAME=VALUE pairs give per-mod thresholds",
      validate = function(v) all(is.finite(v) & v >= 0 & v <= 1),
      category = "Basic"
    ),
    flag_spec("--bam-colors", "bam_colors", "str_list", NULL,
      "Sample colors (HEX,...)",
      category = "Basic"
    ),
    flag_spec("--bam-labels", "bam_labels", "str_list", NULL,
      "Sample labels",
      category = "Basic"
    ),
    flag_spec("--mod-colors", "mod_colors", "str_list", NULL,
      "Per-modification colors, e.g. 5mC=#E69F00,6mA=#0072B2",
      category = "Colors"
    ),
    flag_spec("--panel-ratios", "panel_ratios", "num_list", NULL,
      "Panel height ratios",
      category = "Basic"
    ),
    flag_spec("--read-linewidth", "read_linewidth", "num", 0.7,
      "Read line width",
      validate = c(0, 10), category = "Basic"
    ),
    flag_spec("--read-alpha", "read_line_alpha", "num", 0.55,
      "Read transparency",
      validate = c(0, 1), category = "Basic"
    ),
    flag_spec("--raster-reads", "raster_reads", "flag", FALSE,
      paste("Rasterise the reads panel (bitmap inside the PDF): same look,",
            "much smaller file for deep data"),
      category = "Basic"
    ),
    flag_spec("--no-raster-reads", "raster_reads", "neg_flag", FALSE,
      "Keep the reads panel fully vector (default)",
      category = "Basic"
    ),
    flag_spec("--raster-dpi", "raster_dpi", "int", 300L,
      "Raster resolution for --raster-reads (dots per inch)",
      validate = c(72, 1200), category = "Basic"
    ),
    flag_spec("--shape", "read_marker_shape", "str", "circle",
      "Mod mark shape family (filled=modified, hollow=canonical)",
      validate = c("circle", "triangle", "square", "diamond"),
      category = "Basic"
    ),
    flag_spec("--meth-ylim", "meth_ylim", "num_list", NULL,
      "Freq track y range c(min,max), e.g. -0.05,0.6",
      category = "Basic"
    ),
    flag_spec("--no-gene", "no_gene", "flag", FALSE,
      "Skip gene model",
      category = "Basic"
    ),
    flag_spec("--gtf", "gtf_file", "str", NULL,
      "GTF/GFF annotation file",
      category = "Basic"
    ),
    flag_spec("--output", "output", "str", NULL,
      "Output file",
      category = "Basic"
    ),

    flag_spec("--smooth-window-size", "smooth_window_size", "int", NULL,
      "Smoothing window size in called sites (default: auto)",
      validate = c(2, 10000), category = "Smoothing"
    ),
    flag_spec("--smooth-bin-size", "smooth_bin_size", "int", 1L,
      "Optional bedMethyl genomic bin width in bp before smoothing (default: 1)",
      validate = c(1, 10000000), category = "Smoothing"
    ),
    flag_spec("--smooth-window-step", "smooth_window_step", "int", 1L,
      "Sliding window step",
      validate = c(1, 1000), category = "Smoothing"
    ),
    flag_spec("--smooth-func", "smooth_func", "str", "hanning",
      "Window function",
      validate = c("hanning", "hamming", "bartlett", "blackman", "flat"),
      category = "Smoothing"
    ),
    flag_spec(c("--show-canonical", "--canonical"), "show_canonical", "flag", TRUE,
      "Show unmodified marks",
      category = "Smoothing"
    ),
    flag_spec("--no-canonical", "show_canonical", "neg_flag", FALSE,
      "Hide unmodified marks",
      category = "Smoothing"
    ),
    flag_spec("--ambiguous", "show_ambiguous", "flag", FALSE,
      "Draw between-threshold calls as gray dots (display-only, never counted in statistics)",
      category = "Smoothing"
    ),
    flag_spec("--no-ambiguous", "show_ambiguous", "neg_flag", FALSE,
      "Drop ambiguous calls entirely",
      category = "Smoothing"
    ),
    flag_spec("--smoothed", "show_meth_smooth", "flag", NULL,
      "Show smoothed meth panel (default: on for DNA, off with --rna)",
      category = "Smoothing"
    ),
    flag_spec("--no-smoothed", "show_meth_smooth", "neg_flag", NULL,
      "Hide smoothed meth panel",
      category = "Smoothing"
    ),
    flag_spec("--heatmap", "show_meth_heatmap", "flag", FALSE,
      "Show smoothed meth as heatmap (tile) instead of lines",
      category = "Smoothing"
    ),
    flag_spec("--no-heatmap", "show_meth_heatmap", "neg_flag", FALSE,
      "Show smoothed meth as lines (default)",
      category = "Smoothing"
    ),
    flag_spec("--smooth-csv", "meth_smooth_csv", "str", NULL,
      "Export smoothed data to CSV",
      category = "Smoothing"
    ),
    flag_spec("--mask-cutoff", "mask_cutoff", "int", 1L,
      "Min read coverage for smoothed panel",
      validate = c(1, 1e6), category = "Smoothing"
    ),
    flag_spec("--nomask", "nomask", "flag", FALSE,
      "Skip low-coverage masking",
      category = "Smoothing"
    ),
    flag_spec("--min-calls", "min_mods_coverage", "int", 0L,
      "Min calls per mod-space position",
      validate = c(0, 1e6), category = "Smoothing"
    ),
    flag_spec("--max-masked-frac", "max_mask_frac", "num", NULL,
      "Max fraction of masked positions per sample",
      validate = c(0, 1), category = "Smoothing"
    ),
    # --sliding-window-size removed: it forwarded a `sliding_window_size`
    # param that plot_locus() does not accept (hard crash). The live flag is
    # --smooth-window-size above.

    flag_spec(c("--show-mod-prob", "--raw-stat"), "show_mod_prob", "flag", FALSE,
      "Show raw probability panel",
      category = "Panels"
    ),
    flag_spec(c("--no-show-mod-prob", "--no-raw-stat"), "show_mod_prob", "neg_flag", FALSE,
      "Hide raw probability panel",
      category = "Panels"
    ),
    flag_spec("--mod-link", "show_mod_link", "flag", TRUE,
      "Show mod-space link panel",
      category = "Panels"
    ),
    flag_spec("--no-mod-link", "show_mod_link", "neg_flag", FALSE,
      "Hide mod-space link panel",
      category = "Panels"
    ),
    flag_spec("--show-mod-align", "show_mod_align", "flag", TRUE,
      "Show the read alignment panel",
      category = "Panels"
    ),
    flag_spec("--no-mod-align", "show_mod_align", "neg_flag", FALSE,
      "Hide the read alignment panel",
      category = "Panels"
    ),
    flag_spec("--skip-align-plot", "skip_align_plot", "flag", NULL,
      "[deprecated] Hide the read alignment panel; use --no-mod-align",
      category = "Panels"
    ),
    flag_spec("--coverage-bams", "coverage_bams", "str", NULL,
      "Coverage track BAM(s); omit to use the sample BAMs (one line per sample)",
      category = "Panels"
    ),
    flag_spec("--show-coverage", "show_coverage", "flag", FALSE,
      "Draw the per-sample coverage panel",
      category = "Panels"
    ),
    flag_spec("--rna-coverage", "RNA_coverage", "flag", NULL,
      "Draw the RNA coverage band (RNA mode: on by default)",
      category = "Panels"
    ),
    flag_spec("--no-rna-coverage", "RNA_coverage", "neg_flag", NULL,
      "Hide the RNA coverage band (frequency band stays)",
      category = "Panels"
    ),
    flag_spec("--rna-cov-ylim", "RNA_cov_ylim", "num_list", NULL,
      "RNA coverage band y-axis window c(min, max); falls back to --coverage-ylim",
      category = "Panels"
    ),
    flag_spec("--show-mod-freq", "Show_mod_freq", "flag", NULL,
      "Draw the per-mod frequency peak panel (0-1). RNA mode: on by default",
      category = "Panels"
    ),
    flag_spec("--freq-mincalls", "Freq_mincalls", "int", 5L,
      "Min calls backing a frequency site; lower-count sites are dropped",
      validate = c(0, 100000), category = "Panels"
    ),
    flag_spec("--freq-linewidth", "Freq_linewidth", "num", 0.4,
      "Frequency line/stem width (the bar style uses --freq-barwidth)",
      validate = c(0, 10), category = "Panels"
    ),
    flag_spec("--freq-barwidth", "Freq_barwidth", "num", NULL,
      "Frequency bar thickness in points (bar style; default sizes bars from the site pitch)",
      validate = c(0, 40), category = "Panels"
    ),
    flag_spec("--freq-alpha", "Freq_alpha", "num", 0.85,
      "Frequency line transparency",
      validate = c(0, 1), category = "Panels"
    ),
    flag_spec("--freq-style", "Freq_style", "str", NULL,
      "Frequency drawing style: bar (default, one bar per site), spike (stems), heatmap",
      validate = c("bar", "spike", "heatmap"), category = "Panels"
    ),
    flag_spec("--freq-ylim", "Freq_ylim", "num_list", NULL,
      "Frequency band y-axis window c(min, max) shared by every RNA track",
      category = "Panels"
    ),
    flag_spec("--freq-color-by", "Freq_color_by", "str", NULL,
      "Frequency line colour: sample (single-mod default) or mod",
      validate = c("sample", "mod"), category = "Panels"
    ),
    flag_spec("--read-splice", "Read_splice", "flag", FALSE,
      "Splice-aware read backbones (exon blocks + intron connectors). RNA mode: on by default",
      category = "Panels"
    ),
    flag_spec("--no-read-splice", "Read_splice", "neg_flag", FALSE,
      "Straight start-to-end read backbones (DNA default)",
      category = "Panels"
    ),
    flag_spec("--log-coverage", "coverage_ylim_log", "flag", FALSE,
      "Log-transform coverage",
      category = "Panels"
    ),
    flag_spec(c("--mod-prob-label", "--raw-signal-label"), "mod_prob_label", "str", NULL,
      "Probability panel y-axis label (unset = the sample name)",
      category = "Panels"
    ),
    flag_spec("--mod-prob-size", "mod_prob_size", "num", NULL,
      "Probability dot size (default 0.6)",
      validate = c(0, 20), category = "Panels"
    ),
    flag_spec("--mod-prob-color", "mod_prob_color", "str_list", NULL,
      "Probability dot colour(s): one flat colour or a ramp (e.g. blue,white,red)",
      category = "Panels"
    ),
    flag_spec("--mod-prob-alpha", "mod_prob_alpha", "num", NULL,
      "Probability dot transparency (unset = map probability to alpha)",
      validate = c(0, 1), category = "Panels"
    ),
    flag_spec("--coverage-nbins", "coverage_nbins", "int", 500L,
      "Coverage bin count",
      validate = c(1, 10000), category = "Panels"
    ),
    flag_spec("--coverage-style", "coverage_style", "str", NULL,
      "Coverage draw style: bar (per-bin stems) or line (envelope); default bar in RNA mode, line otherwise",
      validate = c("bar", "line"), category = "Panels"
    ),
    flag_spec("--coverage-ylim", "coverage_ylim", "num_list", NULL,
      "Coverage y-axis range c(min, max); one value sets the minimum",
      category = "Panels"
    ),
    flag_spec("--coverage-linetype", "coverage_linetype", "str", "solid",
      "Coverage line type",
      validate = c("solid", "dashed", "dotted", "dotdash", "longdash",
                   "twodash"), category = "Panels"
    ),
    flag_spec("--coverage-linewidth", "coverage_linewidth", "num", 1,
      "Coverage line width",
      validate = c(0, 10), category = "Panels"
    ),
    flag_spec("--coverage-smooth", "coverage_smooth", "int", 3L,
      "Coverage moving-average width (0 = raw polyline)",
      validate = c(0, 1000), category = "Panels"
    ),
    flag_spec("--meth-ht-color", "meth_ht_color", "str_list", NULL,
      "Heatmap ramp colours, e.g. blue,white,red",
      category = "Panels"
    ),
    flag_spec("--meth-ht-range", "meth_ht_range", "num_list", NULL,
      "Heatmap colour range c(min,max), e.g. 0,0.3",
      category = "Panels"
    ),
    flag_spec("--bed", "bed_file", "str", NULL,
      "BED annotation track (BED3+)",
      category = "Annotations"
    ),
    flag_spec("--bed-label", "bed_label", "flag", TRUE,
      "Show BED labels",
      category = "Annotations"
    ),
    flag_spec("--no-bed-label", "bed_label", "neg_flag", TRUE,
      "Hide BED labels",
      category = "Annotations"
    ),
    flag_spec("--highlight-region", "highlight_regions", "str", NULL,
      "Highlight regions: chr:start-end,... or a BED file",
      category = "Annotations"
    ),
    flag_spec("--highlight-color", "highlight_color", "str", "#FFE066",
      "Highlight fill color (recycled across regions)",
      category = "Annotations"
    ),
    flag_spec("--highlight-alpha", "highlight_alpha", "num", 0.25,
      "Highlight transparency",
      validate = c(0, 1), category = "Annotations"
    ),
    flag_spec("--genes", "gene_show", "str_list", NULL,
      "Filter genes by name",
      category = "Annotations"
    ),
    flag_spec("--hide-gene-labels", "hide_gene_labels", "flag", FALSE,
      "Hide gene name labels",
      category = "Annotations"
    ),
    flag_spec("--exon-height", "exon_height", "num", 0.6,
      "Exon/CDS rectangle height (fraction of row height)",
      validate = c(0, 5), category = "Annotations"
    ),
    flag_spec("--exon-color", "exon_color", "str", NULL,
      "Exon fill color",
      category = "Annotations"
    ),
    flag_spec("--exon-color-by", "exon_color_by", "str", NULL,
      "Color exons by gene/transcript",
      validate = c("gene_name", "gene_id", "transcript_name"), category = "Annotations"
    ),
    flag_spec("--intron-width", "intron_width", "num", 0.8,
      "Intron line width",
      validate = c(0, 10), category = "Annotations"
    ),
    flag_spec("--intron-color", "intron_color", "str", NULL,
      "Intron line color",
      category = "Annotations"
    ),
    flag_spec("--intron-linetype", "intron_linetype", "str", "solid",
      "Intron line type",
      validate = c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash"), category = "Annotations"
    ),
    flag_spec("--arrow-size", "arrow_size", "num", 1,
      "Strand arrow size (overall scale, default 1)",
      validate = c(0.1, 5), category = "Annotations"
    ),
    flag_spec("--arrow-color", "arrow_color", "str", NULL,
      "Strand arrow color",
      category = "Annotations"
    ),
    flag_spec("--arrow-type", "arrow_type", "str", "open",
      "Arrow head style",
      validate = c("closed", "open"), category = "Annotations"
    ),
    flag_spec("--arrow-height-ratio", "arrow_height_ratio", "num", 0.1,
      "Arrow height as fraction of CDS block height (default 0.1)",
      validate = c(0.1, 3), category = "Annotations"
    ),
    flag_spec("--gene-label", "gene_label", "str", "gene_name",
      "Gene label type",
      validate = c("gene_name", "gene_id", "transcript_name", "none"), category = "Annotations"
    ),
    flag_spec("--transcript-style", "transcript_style", "str", "collapse",
      "Transcript display: collapse = merged, expand = all isoforms (one labelled row each)",
      validate = c("expand", "collapse"), category = "Annotations"
    ),
    flag_spec("--transcript-show", "transcript_show", "str_list", NULL,
      "Transcript names to show in expand mode (comma-separated; default = all)",
      category = "Annotations"
    ),
    flag_spec("--gene-biotype", "gene_biotype", "str_list", NULL,
      "Keep only genes with these GTF gene_biotype values (comma-separated, e.g. protein_coding,lncRNA)",
      category = "Annotations"
    ),
    flag_spec("--exclude-genes", "exclude_genes", "str_list", NULL,
      "Drop genes whose name/id matches these regex patterns (comma-separated, e.g. ^Gm[0-9]+$)",
      category = "Annotations"
    ),
    flag_spec("--gene-label-size", "gene_label_size", "num", NULL,
      "Gene label font size in mm (default: auto-fit to the gene panel row height)",
      category = "Annotations"
    ),
    flag_spec("--max-reads", "max_reads", "int", NULL,
      "Cap reads drawn in the reads panel per sample, leftmost first (default: all)",
      validate = c(1, 1e9), category = "Reads"
    ),
    flag_spec("--utr-height-ratio", "utr_height_ratio", "num", 0.5,
      "UTR height relative to CDS height (default 0.5)",
      validate = c(0, 1), category = "Annotations"
    ),
    flag_spec("--gene-palette", "gene_palette", "str", "browser",
      "Gene color palette (default: browser blue)",
      category = "Annotations"
    ),
    flag_spec("--gene-color", "gene_color", "str", NULL,
      "Gene-to-color mapping (Gene=#RRGGBB,...)",
      category = "Annotations"
    ),

    flag_spec("--read-marker-size", "read_marker_size", "num", NULL,
      "Mark size anchor (modified dot 0.55x, canonical 0.65x; auto when unset)",
      validate = c(0, 20), category = "Display"
    ),
    flag_spec("--marker-alpha", "read_marker_alpha", "num", 1.0,
      "Marker transparency",
      validate = c(0, 1), category = "Display"
    ),
    flag_spec("--amb-shape", "ambig_shape", "str", NULL,
      "Ambiguous mark shape (name or pch 0-25; default 19)",
      category = "Reads"
    ),
    flag_spec("--amb-color", "ambig_color", "str", "#999999",
      "Ambiguous marker color",
      category = "Display"
    ),
    flag_spec("--amb-size", "ambig_size", "num", NULL,
      "Ambiguous mark size",
      validate = c(0, 20), category = "Display"
    ),
    flag_spec("--amb-alpha", "ambig_alpha", "num", 0.5,
      "Ambiguous mark transparency",
      validate = c(0, 1), category = "Display"
    ),
    flag_spec("--meth-shape", "meth_shape", "str", NULL,
      "Modified mark shape (name or pch 0-25)",
      validate = function(v)
        v %in% c("circle", "triangle", "square", "diamond") ||
        (grepl("^[0-9]+$", v) && as.integer(v) %in% 0:25),
      category = "Display"
    ),
    flag_spec("--unmeth-shape", "unmeth_shape", "str", NULL,
      "Unmodified mark shape (name or pch 0-25)",
      validate = function(v)
        v %in% c("circle", "triangle", "square", "diamond") ||
        (grepl("^[0-9]+$", v) && as.integer(v) %in% 0:25),
      category = "Display"
    ),
    flag_spec("--meth-fill", "meth_fill", "str", NULL,
      "Modified mark fill color",
      category = "Display"
    ),
    flag_spec("--unmeth-fill", "unmeth_fill", "str", NA_character_,
      "Unmodified mark fill color",
      category = "Display"
    ),
    flag_spec("--meth-color", "meth_color", "str", "#000000",
      "Modified mark color",
      category = "Display"
    ),
    flag_spec("--meth-size", "meth_size", "num", NULL,
      "Modified mark size (default 0.55 x read_marker_size)",
      validate = c(0, 20), category = "Display"
    ),
    flag_spec("--meth-alpha", "meth_alpha", "num", NULL,
      "Modified mark transparency (NULL follows read_marker_alpha)",
      validate = c(0, 1), category = "Display"
    ),
    flag_spec("--unmeth-color", "unmeth_color", "str", NULL,
      "Uniform color for unmodified marks (NULL = per-sample color)",
      category = "Display"
    ),
    flag_spec("--unmeth-alpha", "unmeth_alpha", "num", 0.45,
      "Unmodified mark transparency",
      validate = c(0, 1), category = "Display"
    ),
    flag_spec("--unmeth-size", "unmeth_size", "num", NULL,
      "Unmodified mark size (default 0.65 x read_marker_size)",
      validate = c(0, 20), category = "Display"
    ),
    flag_spec("--show-read-lines", "show_read_lines", "flag", TRUE,
      "Draw read backbone lines",
      category = "Display"
    ),
    flag_spec("--no-read-lines", "show_read_lines", "neg_flag", FALSE,
      "Hide read backbone lines",
      category = "Display"
    ),
    flag_spec("--read-line-type", "read_line_type", "str", "solid",
      "Read line type",
      validate = c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash"), category = "Display"
    ),
    flag_spec("--read-line-color", "read_line_color", "str", NULL,
      "Read backbone colour override (default: per-sample colours)",
      category = "Display"
    ),
    flag_spec("--read-newstyle", "read_newstyle", "flag", FALSE,
      "Accessible-chromatin colouring mode",
      category = "Display"
    ),
    flag_spec("--newstyle-meth-fill", "newstyle_meth_fill", "str", "#DC267F",
      "Newstyle modified mark fill colour",
      category = "Display"
    ),
    flag_spec("--newstyle-unmeth-fill", "newstyle_unmeth_fill", "str", "#648FFF",
      "Newstyle canonical mark colour",
      category = "Display"
    ),
    flag_spec("--reads-mask", "reads_mask", "str", NULL,
      "Mask read sub-intervals",
      category = "Display"
    ),
    flag_spec("--smooth-alpha", "smooth_line_alpha", "num", 1.0,
      "Smooth line transparency",
      validate = c(0, 1), category = "Display"
    ),
    flag_spec("--smooth-linewidth", "smooth_linewidth", "num", 1.0,
      "Smooth line width",
      validate = c(0, 10), category = "Display"
    ),
    flag_spec("--x-axis-limits", "x_axis_limits", "num_list", NULL,
      "X-axis limits (min,max)",
      category = "Output"
    ),
    flag_spec("--x-axis-breaks", "x_axis_breaks", "str", NULL,
      "X-axis tick breaks",
      category = "Output"
    ),
    flag_spec("--x-axis-label", "x_axis_label", "str", NULL,
      "X-axis title",
      category = "Output"
    ),
    flag_spec("--x-axis-label-size", "x_axis_label_size", "num", 10,
      "X-axis title size",
      category = "Output"
    ),
    flag_spec("--x-axis-text-size", "x_axis_text_size", "num", 8,
      "X-axis tick label size",
      category = "Output"
    ),
    flag_spec("--x-axis-text-angle", "x_axis_text_angle", "num", 0,
      "X-axis tick label angle",
      validate = c(0, 360), category = "Output"
    ),
    flag_spec("--x-axis-pos", "x_axis_pos", "str", "top",
      "X-axis position",
      validate = c("bottom", "top"), category = "Output"
    ),
    flag_spec("--chr-axis", "chr_axis", "str", "default",
      "Chromosome axis strip on top",
      validate = c("default", "ideogram"), category = "Output"
    ),
    flag_spec("--cytoband-file", "cytoband_file", "str", NULL,
      "UCSC cytoBand.txt(.gz) for --chr-axis ideogram",
      category = "Output"
    ),
    flag_spec("--chr-ticklabels-pos", "chr_ticklabels_pos", "str", "below",
      "Ideogram tick-label position",
      validate = c("below", "above", "none"), category = "Output"
    ),
    flag_spec("--width", "width", "num", NULL,
      "Plot width in inches",
      validate = c(1, 200), category = "Output"
    ),
    flag_spec("--height", "height", "num", NULL,
      "Plot height in inches",
      validate = c(1, 200), category = "Output"
    ),
    flag_spec("--svg", "svg_output", "flag", FALSE,
      "Output SVG format",
      category = "Output"
    ),
    flag_spec("--theme", "theme", "str", "classic",
      "ggplot2 theme",
      validate = c("classic", "bw", "minimal", "gray", "dark", "light",
                   "void", "nanopre", "track", "chrom"),
      category = "Output"
    ),

    flag_spec("--ref", "ref_fasta", "str", NULL,
      "Reference genome FASTA",
      category = "Motif"
    ),
    flag_spec("--motif", "motif", "str", NULL,
      "Expected motif (e.g. CG); keeps only calls matching the reference context",
      category = "Motif"
    ),
    flag_spec("--motif-size", "motif_size", "int", NULL,
      "Motif size",
      validate = c(1, 10), category = "Motif"
    ),

    flag_spec("--gene", "gene_name", "str", NULL,
      "Auto-query gene coordinates",
      category = "Gene/CT"
    ),
    flag_spec("--variants", "vcf_file", "str_list", NULL,
      "VCF file with variants (one per bam, or a single shared file)",
      category = "Variants"
    ),
    flag_spec("--variant-split", "variant_split", "str", NULL,
      "Variant ID for sample splitting",
      category = "Variants"
    ),
    flag_spec("--variant-type", "variant_type", "str_list", NULL,
      "Keep only these variant types (SNV/INDEL/DEL/DUP/INS/INV/BND)",
      category = "Variants"
    ),
    flag_spec("--variant-shape", "variant_shape", "str_list", NULL,
      "Marker pch per type: single pch or TYPE=pch pairs (e.g. DEL=25,INS=17)",
      category = "Variants"
    ),
    flag_spec("--split-strand", "split_strand", "flag", FALSE,
      "Split reads/frequency tracks by strand",
      category = "Variants"
    ),
    flag_spec("--strand-show", "strand_show", "str", "both",
      "Strand to draw when split: both/positive/negative",
      validate = c("both", "positive", "negative"), category = "Variants"
    ),
    flag_spec("--strand-colors", "strand_colors", "str_list", NULL,
      "Colors for + and - strands when split (one value tints the negative strand)",
      category = "Variants"
    ),
    flag_spec("--duplex", "duplex", "str", "all",
      "Dorado duplex read selection (all/duplex/simplex)",
      category = "Variants"
    ),
    flag_spec("--variant-palette", "variant_palette", "str_list", "Set1",
      "Variant marker colors by type: palette name or TYPE=color pairs",
      category = "Variants"
    ),
    flag_spec("--variant-size", "variant_size", "num", 4,
      "Size of variant markers",
      validate = c(0.1, 20), category = "Variants"
    ),

    flag_spec("--show-phased", "show_phased", "flag", FALSE,
      "Split reads by haplotype (HP)",
      category = "Advanced"
    ),
    flag_spec("--phased", "show_phased", "flag", FALSE,
      "(deprecated, use --show-phased) Split reads by haplotype (HP tag)",
      category = "Advanced"
    ),
    flag_spec("--phase-colors", "phase_colors", "str_list", NULL,
      "Haplotype colors, positional or HP-keyed (HP1=red,HP2=blue)",
      category = "Advanced"
    ),
    flag_spec("--phased-linewidth", "phased_linewidth", "num", 1,
      "Line width of the phasediff difference curve",
      validate = c(0.1, 5), category = "Advanced"
    ),
    flag_spec("--phasediff-ylim", "phasediff_ylim", "num_list", NULL,
      "Phasediff panel y range c(min,max), e.g. -0.02,0.5 (default adds a 0.02 gap below 0; ticks print from 0)",
      category = "Advanced"
    ),
    flag_spec("--phasediff", "show_phasediff", "flag", FALSE,
      "Draw the HP1-vs-HP2 methylation difference panel (with --show-phased)",
      category = "Advanced"
    ),
    flag_spec("--show-phaseset", "show_phaseset", "flag", FALSE,
      "Group by PS (phase set) as well as HP: reads from different phase blocks never share a group",
      category = "Advanced"
    ),
    flag_spec("--ignore-ps", "ignore_ps", "flag", FALSE,
      "(deprecated, inverted; use --show-phaseset) Ignore PS tag",
      category = "Advanced"
    ),
    flag_spec("--phase-labels", "phase_labels", "str_list", NULL,
      "HP label mapping: HP1=Name1,HP2=Name2 or 1:Dad,2:Mum",
      category = "Advanced"
    ),
    flag_spec("--show-unphased", "show_unphased", "flag", FALSE,
      "Include unphased (HP=0) reads",
      category = "Advanced"
    ),
    flag_spec("--include-unphased", "show_unphased", "flag", FALSE,
      "(deprecated, use --show-unphased) Include unphased reads",
      category = "Advanced"
    ),
    flag_spec("--min-mapq", "min_mapq", "int", 0L,
      "Min mapping quality",
      validate = c(0, 60), category = "Advanced"
    ),
    flag_spec("--no-exon-filter", "Exon_filter", "neg_flag", TRUE,
      "Disable RNA exon-only mark filtering (gene track unaffected)",
      category = "Advanced"
    ),
    flag_spec("--min-calls-per-read", "min_mods_calls", "int", 0L,
      "Min mod calls per read (0 keeps zero-call reads)",
      validate = c(0, 1e6), category = "Advanced"
    ),
    flag_spec("--keep-read-flags", "read_flags", "str_list", "primary",
      paste("Alignment classes kept in the reads panel, from primary",
            "duplicate secondary supplementary"),
      category = "Advanced"
    ),
    flag_spec("--no-merge-mates", "merge_mates", "neg_flag", TRUE,
      "Draw each alignment record on its own row (skip mate merging)",
      category = "Advanced"
    ),
    flag_spec("--min-mod-frac", "min_mods_frac", "num", NULL,
      "Min modified fraction per read",
      validate = c(0, 1), category = "Advanced"
    ),
    flag_spec("--max-mod-frac", "max_mods_frac", "num", NULL,
      "Max modified fraction per read",
      validate = c(0, 1), category = "Advanced"
    ),

    shared_specs()
  )
}

#' Print locus mode help text
#' @keywords internal
print_locus_help <- function() {
  format_help_from_specs(
    title = "ggMod locus -- per-read methylation plots (locus mode)",
    usage = "Rscript ggMod.R [--bams bam1,bam2] <chr:start-end> [options]",
    specs = locus_specs(),
    footer = "Dual-threshold filtering:
  prob >= meth-thresh -> modified (colored marks)
  prob <= 1-can-thresh -> canonical (hollow marks)
  Otherwise -> ambiguous (gray dots in the reads panel; --no-ambiguous
  drops them; never counted in statistics)

Legacy backward-compat: --min-prob N sets meth_thresh=N, can_thresh=1.0

Examples (sample paths are placeholders; actual local paths: docs/test-data.md):
  # Basic locus plot
  Rscript ggMod.R chr17:31278000-31338000 \\
      --bams sample.bam --mods 5mC

  # Multi-sample
  Rscript ggMod.R chr17:31278000-31338000 \\
      --bams sample1.bam,sample2.bam \\
      --mods 5mC --smooth-window-size 38 --smooth-func hanning \\
      --show-mod-prob \\
      --bam-labels 'NC,PTFE 400' --bam-colors '#1F77B4,#FF7F0E'

  # Gene lookup
  Rscript ggMod.R --bams sample.bam --gene NF1 --mods 5mC --gtf genes.gtf.gz

  # Native + C/T substitution (WGBS/EM-seq)
  Rscript ggMod.R chr17:31278000-31338000 \\
      --bams native.bam --ctbams ct_data.bam --mods 5mC

  # Variant highlighting
  Rscript ggMod.R chr17:31278000-31338000 \\
      --bams sample.bam --mods 5mC --variants sample.variants.vcf.gz

  # Structural variants (sawfish/sniffles VCF): type-filtered strip above reads
  Rscript ggMod.R chr19:56600000-57000000 \\
      --bams sample.bam --mods 5mC \\
      --variants sample.sawfish.vcf.gz \\
      --variant-type DEL,DUP,INS \\
      --variant-shape DEL=25,DUP=17,INS=15 \\
      --variant-palette DEL=#E41A1C,DUP=#377EB8,INS=#4DAF4A
"
  )
}

#' Parse CLI arguments for locus (default) mode
#'
#' @param args Character vector of CLI arguments (subcommand already stripped)
#' @return A named list suitable for do.call(plot_locus, ...) with an extra
#'   \code{$output} entry for the output path.
#' @keywords internal
parse_locus_args <- function(args) {
  if (length(args) < 1) {
    stop("Usage: Rscript ggMod.R [--bams bam1,bam2] <chr:start-end> [options]")
  }

  chrom <- NULL
  r_start <- NULL
  r_end <- NULL
  pos_bams <- NULL

  # Find where flag options start (first --arg)
  opt_idx <- 1L
  for (i in seq_along(args)) {
    if (grepl("^--", args[i])) { opt_idx <- i; break }
  }

  # Scan only the positional prefix for chr:start-end - scanning flag VALUES
  # too let e.g. --highlight-region chr1:100-200 hijack the main region
  if (opt_idx > 1L) {
    for (i in seq_len(opt_idx - 1L)) {
      if (grepl(":", args[i]) && grepl("-", args[i])) {
        parsed <- parse_interval(args[i])
        if (!is.null(parsed)) {
          chrom <- parsed$chrom
          r_start <- parsed$start
          r_end <- parsed$end
          break
        }
      }
    }
  }
  # Fallback: chr start end
  if (is.null(chrom) && length(args) >= 3L) {
    chr_idx <- which(grepl("^chr", args) & !grepl(":", args))[1]
    if (!is.na(chr_idx) && chr_idx <= length(args) - 2L) {
      chrom <- args[chr_idx]
      r_start <- as.integer(args[chr_idx + 1L])
      r_end <- as.integer(args[chr_idx + 2L])
    }
  }
  # Collect positional BAM files (args before the first flag)
  if (opt_idx > 1L) {
    pre_args <- args[1:(opt_idx - 1L)]
    bam_candidates <- pre_args[!grepl(":", pre_args) & !grepl("^chr", pre_args)]
    if (length(bam_candidates) > 0) pos_bams <- unlist(strsplit(bam_candidates, ","))
  }

  specs <- locus_specs()

  opt <- parse_flag_args(args, specs, start_idx = opt_idx)

  if (!is.null(opt$min_prob)) {
    # Check whether --meth-thresh was explicitly set
    has_explicit_meth <- any(grepl("^--meth-thresh$", args))
    if (!has_explicit_meth) {
      opt$meth_thresh <- as.numeric(opt$min_prob)
      if (is.na(opt$meth_thresh))
        stop("Invalid numeric value for --min-prob: ", opt$min_prob)
    }
    # For backward compat, --min-prob also sets can_thresh=1.0
    has_explicit_can <- any(grepl("^--can-thresh$", args))
    if (!has_explicit_can) {
      opt$can_thresh <- 1.0
    }
  }
  opt$min_prob <- NULL # not a plot_locus parameter

  # Parse --gene-color "GeneA=#FF0000,GeneB=#0000FF" into named vector
  if (!is.null(opt$gene_color) && is.character(opt$gene_color) && length(opt$gene_color) == 1) {
    pairs <- strsplit(opt$gene_color, ",")[[1]]
    gc <- character(0)
    for (pair in pairs) {
      kv <- strsplit(pair, "=")[[1]]
      if (length(kv) == 2) gc[trimws(kv[1])] <- trimws(kv[2])
    }
    opt$gene_color <- if (length(gc) > 0) gc else NULL
  }

  bam_files <- if (!is.null(opt$bam_files)) opt$bam_files else pos_bams
  ctbam_files <- opt$ctbam_files
  agbam_files <- opt$agbam_files
  opt$bam_files <- NULL
  opt$ctbam_files <- NULL # pass separately
  opt$agbam_files <- NULL
  bedmethyl_files <- opt$bedmethyl_files
  extract_files <- opt$extract_files
  modcalls <- opt$modcalls_dir
  if ((is.null(bam_files) || length(bam_files) == 0) &&
      (is.null(ctbam_files) || length(ctbam_files) == 0) &&
      (is.null(agbam_files) || length(agbam_files) == 0) &&
      (is.null(modcalls) || nchar(modcalls) == 0) &&
      (is.null(bedmethyl_files) || length(bedmethyl_files) == 0) &&
      (is.null(extract_files) || length(extract_files) == 0)) {
    stop("No input provided. Use --bams, --ctbams, --agbams, --modcalls, --bedMethyl, --extractCalls, or a positional BAM arg.")
  }
  # extract is a read-level source like a BAM; catch conflicts here for a
  # friendlier message than plot_locus()'s generic one
  if (!is.null(extract_files) && length(extract_files) > 0 &&
      ((!is.null(bam_files) && length(bam_files) > 0) ||
       (!is.null(ctbam_files) && length(ctbam_files) > 0) ||
       (!is.null(agbam_files) && length(agbam_files) > 0) ||
       (!is.null(modcalls) && nchar(modcalls) > 0))) {
    stop("--extractCalls cannot be combined with --bams, --ctbams, --agbams or --modcalls")
  }

  if (is.null(chrom) && !is.null(opt$gene_name)) {
    message("Looking up gene: ", opt$gene_name)
    gene_coords <- query_gene_coords(opt$gene_name, opt$gtf_file)
    if (!is.null(gene_coords)) {
      chrom <- gene_coords$chrom
      r_start <- gene_coords$start
      r_end <- gene_coords$end
      message(sprintf(
        "  Found: %s:%d-%d (strand: %s)",
        chrom, r_start, r_end, gene_coords$strand
      ))
    } else {
      stop("Gene not found: ", opt$gene_name)
    }
  }

  if (is.null(chrom) || is.null(r_start) || is.null(r_end)) {
    stop(
      "Could not parse genomic region. ",
      "Expected format: chr:start-end, ",
      "or use --gene NAME"
    )
  }

  opt$output <- resolve_output_path(opt$output, opt$svg_output,
    default_stem = "ggmod_output"
  )

  # Remove output-specific keys that plot_locus() doesn't accept
  output <- opt$output
  svg_output <- opt$svg_output
  opt$output <- NULL
  opt$svg_output <- NULL

  # Read a BED file given to --highlight-region into structured regions
  if (!is.null(opt$highlight_regions) && is.character(opt$highlight_regions) &&
      length(opt$highlight_regions) == 1 && file.exists(opt$highlight_regions)) {
    bed_df <- read_bed_annotations(opt$highlight_regions, chrom, r_start, r_end)
    if (nrow(bed_df) > 0) {
      opt$highlight_regions <- lapply(seq_len(nrow(bed_df)), function(i) {
        c(bed_df$start[i], bed_df$end[i])
      })
    } else {
      opt$highlight_regions <- NULL
    }
  }

  # Build parameter list - opt already has most plot_locus() params
  params <- opt
  # Override the few special mappings
  params$bam_files <- bam_files
  params$ctbam_files <- ctbam_files
  params$agbam_files <- agbam_files
  params$region <- sprintf("%s:%d-%d", chrom, r_start, r_end)
  params$show_gene <- !opt$no_gene
  # --variant-shape: a bare token is a single pch ("25" / "triangle");
  # TYPE=pch pairs become a named character vector — resolve_variant_shape()
  # in plot_locus() turns names and digit strings into pch integers.
  if (!is.null(params$variant_shape) && length(params$variant_shape) > 0L &&
      is.null(names(params$variant_shape))) {
    kv <- strsplit(params$variant_shape, "=", fixed = TRUE)
    if (all(lengths(kv) == 2L)) {
      vals <- vapply(kv, `[`, character(1), 2L)
      names(vals) <- vapply(kv, `[`, character(1), 1L)
      params$variant_shape <- vals
    }
  }
  # Named colour lists (`--mod-colors 5mC=#E69F00,6mA=#0072B2`) arrive as
  # "key=value" strings and must become a named vector for plot_locus().
  if (!is.null(params$mod_colors) && length(params$mod_colors) > 0L &&
      is.null(names(params$mod_colors))) {
    kv <- strsplit(params$mod_colors, "=", fixed = TRUE)
    if (all(lengths(kv) == 2L)) {
      vals <- vapply(kv, `[`, character(1), 2L)
      names(vals) <- vapply(kv, `[`, character(1), 1L)
      params$mod_colors <- vals
    }
  }
  # --variant-palette shares the key=value spelling (DEL=red,DUP=blue);
  # a bare palette name (Set1) passes through untouched.
  if (!is.null(params$variant_palette) && length(params$variant_palette) > 0L &&
      is.null(names(params$variant_palette))) {
    kv <- strsplit(params$variant_palette, "=", fixed = TRUE)
    if (all(lengths(kv) == 2L)) {
      vals <- vapply(kv, `[`, character(1), 2L)
      names(vals) <- vapply(kv, `[`, character(1), 1L)
      params$variant_palette <- vals
    }
  }
  # --phase-colors shares the key=value spelling (HP1=red,HP2=blue); a
  # positional list passes through untouched.
  if (!is.null(params$phase_colors) && length(params$phase_colors) > 0L &&
      is.null(names(params$phase_colors))) {
    kv <- strsplit(params$phase_colors, "=", fixed = TRUE)
    if (all(lengths(kv) == 2L)) {
      vals <- vapply(kv, `[`, character(1), 2L)
      names(vals) <- vapply(kv, `[`, character(1), 1L)
      params$phase_colors <- vals
    }
  }
  # --skip-align-plot (deprecated, inverted) folds into --show-mod-align
  if (!is.null(params$skip_align_plot)) {
    if (isTRUE(params$skip_align_plot) && is.null(opt$show_mod_align))
      params$show_mod_align <- FALSE
    params$skip_align_plot <- NULL
  }
  # --ignore-ps (deprecated, inverted) folds into --show-phaseset. The flag
  # spec already maps --show-phased/--phased and --show-unphased/
  # --include-unphased onto the new dests; ignore_ps keeps its own dest so
  # the inversion is visible here.
  if (!is.null(params$ignore_ps)) {
    if (isTRUE(params$ignore_ps) && is.null(opt$show_phaseset))
      params$show_phaseset <- FALSE
    params$ignore_ps <- NULL
  }
  # Remove CLI-only keys not in plot_locus() signature
  cli_only <- c("no_gene", "min_prob",
    "bw_files", "intervals_bed", "mark_region_str",
    "output", "svg_output", "gene_name")
  for (k in cli_only) params[[k]] <- NULL
  params$output <- output
  params
}

bigwig_specs <- function() {
  list(
    flag_spec("--bw", "bw_files", "str_list", NULL,
      "Bigwig files (comma-separated)",
      category = "Input"
    ),
    flag_spec("--region", "region", "str", NULL,
      "Region string (chr:start-end)",
      category = "Region"
    ),
    flag_spec("--gtf", "gtf_file", "str", NULL,
      "GTF annotation file for gene track",
      category = "Annotations"
    ),
    flag_spec("--gene", "gene", "str", NULL,
      "Gene name for coordinate lookup (requires --gtf)",
      category = "Region"
    ),
    flag_spec("--upstream", "upstream", "int", 1000,
      "Upstream extension (bp); only used with --gene, ignored with a region",
      validate = c(0, 1e7), category = "Region"
    ),
    flag_spec("--downstream", "downstream", "int", 1000,
      "Downstream extension (bp); only used with --gene, ignored with a region",
      validate = c(0, 1e7), category = "Region"
    ),
    flag_spec("--show-genes", "gene_show", "str_list", NULL,
      "Filter genes by name (comma-separated)",
      category = "Annotations"
    ),
    flag_spec("--no-gene-track", "show_gene_track", "neg_flag", TRUE,
      "Hide gene annotation panel",
      category = "Annotations"
    ),
    flag_spec("--gene-track-pos", "gene_track_pos", "str", "bottom",
      "Gene track position: top or bottom",
      validate = c("top", "bottom"), category = "Annotations"
    ),
    flag_spec("--exon-height", "exon_height", "num", 0.6,
      "Exon/CDS rectangle height (fraction of row height)",
      validate = c(0, 5), category = "Annotations"
    ),
    flag_spec("--exon-color", "exon_color", "str", NULL,
      "Exon fill color (default: gene palette)",
      category = "Annotations"
    ),
    flag_spec("--exon-color-by", "exon_color_by", "str", NULL,
      "Color exons by gene/transcript",
      validate = c("gene_name", "gene_id", "transcript_name"), category = "Annotations"
    ),
    flag_spec("--exon-color-palette", "exon_color_palette", "str", "Set2",
      "Palette for exon-color-by mapping",
      category = "Annotations"
    ),
    flag_spec("--intron-width", "intron_width", "num", 0.8,
      "Intron line width",
      validate = c(0, 10), category = "Annotations"
    ),
    flag_spec("--intron-color", "intron_color", "str", NULL,
      "Intron line color",
      category = "Annotations"
    ),
    flag_spec("--intron-linetype", "intron_linetype", "str", "solid",
      "Intron line type",
      validate = c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash"), category = "Annotations"
    ),
    flag_spec("--arrow-size", "arrow_size", "num", 1,
      "Strand arrow size (overall scale, default 1)",
      validate = c(0.1, 5), category = "Annotations"
    ),
    flag_spec("--arrow-color", "arrow_color", "str", NULL,
      "Strand arrow color",
      category = "Annotations"
    ),
    flag_spec("--arrow-type", "arrow_type", "str", "open",
      "Arrow head style",
      validate = c("closed", "open"), category = "Annotations"
    ),
    flag_spec("--arrow-height-ratio", "arrow_height_ratio", "num", 0.1,
      "Arrow height as fraction of CDS block height (default 0.1)",
      validate = c(0.1, 3), category = "Annotations"
    ),
    flag_spec("--transcript-style", "transcript_style", "str", "collapse",
      "Gene transcript display: collapse = merged, expand = all isoforms (one labelled row each)",
      validate = c("expand", "collapse"), category = "Annotations"
    ),
    flag_spec("--transcript-show", "transcript_show", "str_list", NULL,
      "Transcript names to show in expand mode (comma-separated; default = all)",
      category = "Annotations"
    ),
    flag_spec("--gene-biotype", "gene_biotype", "str_list", NULL,
      "Keep only genes with these GTF gene_biotype values (comma-separated, e.g. protein_coding,lncRNA)",
      category = "Annotations"
    ),
    flag_spec("--exclude-genes", "exclude_genes", "str_list", NULL,
      "Drop genes whose name/id matches these regex patterns (comma-separated, e.g. ^Gm[0-9]+$)",
      category = "Annotations"
    ),
    flag_spec("--utr-height-ratio", "utr_height_ratio", "num", 0.5,
      "UTR height relative to CDS height (default 0.5)",
      validate = c(0, 1), category = "Annotations"
    ),
    flag_spec("--bed", "bed_files", "str_list", NULL,
      "BED annotation files (comma-separated)",
      category = "Annotations"
    ),
    flag_spec("--bed-colors", "bed_colors", "str_list", NULL,
      "BED track fill colour(s) (comma-separated)",
      category = "Annotations"
    ),
    flag_spec("--bed-order", "bed_order", "str_list", NULL,
      "BED track labels in top-to-bottom display order (comma-separated)",
      category = "Annotations"
    ),
    flag_spec("--bed-height", "bed_height", "num", 0.1,
      "BED track rectangle height as a fraction of a track row (default 0.1)",
      category = "Annotations"
    ),
    flag_spec("--bed-space", "bed_space", "num", 0.2,
      "Vertical gap between BED track rows (default 0.2)",
      category = "Annotations"
    ),
    flag_spec("--links", "link_files", "str_list", NULL,
      "Link/loop files (comma-separated; BED-like or headered table with start/end, BED5 score maps to colour)",
      category = "Annotations"
    ),
    flag_spec("--link-labels", "link_labels", "str_list", NULL,
      "Link track labels (comma-separated; default link1,link2,...)",
      category = "Annotations"
    ),
    flag_spec("--link-colors", "link_colors", "str_list", NULL,
      "Static colour per link track (comma-separated; default Set1 palette)",
      category = "Annotations"
    ),
    flag_spec("--link-color-col", "link_color_col", "str", "value",
      "Numeric column for link colour mapping (default: value = BED5 score)",
      category = "Annotations"
    ),
    flag_spec("--link-palette", "link_palette", "str_list", NULL,
      "Link signal gradient colours (2 = low,high; >2 = gradientn stops; default green-to-orange)",
      category = "Annotations"
    ),
    flag_spec("--link-linewidth", "link_linewidth", "num", 0.5,
      "Link arc line width (default 0.5)",
      category = "Annotations"
    ),
    flag_spec("--link-linetype", "link_linetype", "str", "solid",
      "Link arc line type",
      validate = c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash"), category = "Annotations"
    ),
    flag_spec("--link-order", "link_order", "str_list", NULL,
      "Link track labels in top-to-bottom display order (comma-separated)",
      category = "Annotations"
    ),
    flag_spec("--link-arc-orient", "link_arc_orient", "str", "down",
      "Link arc opening direction (down = arch, up = valley)",
      validate = c("down", "up"), category = "Annotations"
    ),
    flag_spec("--link-arc-height", "link_arc_height", "num", 0.5,
      "Link arc apex height as a fraction of a track row (default 0.5)",
      validate = c(0.05, 0.95), category = "Annotations"
    ),
    flag_spec("--link-space", "link_space", "num", 0.2,
      "Vertical gap between link track rows (default 0.2)",
      validate = c(0, 5), category = "Annotations"
    ),
    flag_spec("--ht-matrix", "ht_matrix", "str", NULL,
      "RNAseq expression matrix file (tsv/csv; row or column names must match track labels)",
      category = "Annotations"
    ),
    flag_spec("--ht-color", "ht_color", "str_list", c("#2166AC", "#B2182B"),
      "Expression heatmap gradient colours (low,high)",
      category = "Annotations"
    ),
    flag_spec("--ht-color-range", "ht_color_range", "num_list", c(-2, 0, 2),
      "Expression heatmap gradient breaks (e.g. -2,0,2)",
      category = "Annotations"
    ),
    flag_spec("--ht-scale", "ht_scale", "str", "row",
      "Expression heatmap scaling",
      validate = c("row", "none"), category = "Annotations"
    ),
    flag_spec("--ht-pos", "ht_pos", "str", "right",
      "Expression heatmap placement beside the tracks",
      validate = c("right", "left"), category = "Annotations"
    ),
    flag_spec("--bw-labels", "bw_labels", "str_list", NULL,
      "Display labels (comma-separated)",
      category = "Display"
    ),
    flag_spec("--bw-colors", "bw_colors", "str_list", NULL,
      "Fill colours (comma-separated hex or names)",
      category = "Display"
    ),
    flag_spec("--bin-size", "binSize", "int", NULL,
      "Bin size for aggregation (NULL = full resolution)",
      validate = c(0, 1e6), category = "Processing"
    ),
    flag_spec("--bw-alpha", "bw_alpha", "num", 0.7,
      "Fill transparency (0-1)",
      validate = c(0, 1), category = "Display"
    ),
    flag_spec("--x-label", "x_label", "str", NULL,
      "X-axis label",
      category = "Display"
    ),
    flag_spec("--bw-label-colors", "bw_label_colors", "str_list", "black",
      "Track label colour (one per track, comma-separated)",
      category = "Display"
    ),
    flag_spec("--theme", "theme", "str", "classic",
      "ggplot2 theme (classic/bw/minimal/gray/dark/light/void/nanopre/track)",
      validate = c("classic", "bw", "minimal", "gray", "dark", "light",
                   "void", "nanopre", "track"),
      category = "Display"
    ),
    flag_spec("--output", "output", "str", NULL,
      "Output file path (.pdf/.svg)",
      category = "Output"
    ),
    flag_spec("--width", "width", "num", 10,
      "Plot width in inches",
      category = "Output"
    ),
    flag_spec("--height", "height", "num", NULL,
      "Plot height in inches (auto if NULL)",
      category = "Output"
    ),
    flag_spec("--svg", "svg_output", "flag", FALSE,
      "Output as SVG",
      category = "Output"
    ),
    flag_spec("--ylim", "ylim", "str_list", NULL,
      paste0("Y range: 'min,max' for all tracks, or per-track ",
             "'label:min-max' entries (comma-separated; labels = bw_labels)"),
      category = "Display"
    ),
    flag_spec("--y-scale", "y_scale", "str", "free",
      "Y-axis scale: free (per-track) or fixed (shared)",
      validate = c("free", "fixed"), category = "Display"
    ),
    flag_spec("--highlight-region", "highlight_region", "str_list", NULL,
      "Highlight intervals (comma-separated start-end pairs)",
      category = "Annotations"
    ),
    flag_spec("--highlight-color", "highlight_color", "str_list", "#FFE066",
      "Highlight region colour(s)",
      category = "Annotations"
    ),
    flag_spec("--highlight-alpha", "highlight_alpha", "num", 0.25,
      "Highlight region transparency (0-1)",
      validate = c(0, 1), category = "Annotations"
    ),
    flag_spec("--motif", "motif_files", "str_list", NULL,
      "Directional motif track files (bigwig mode; comma-separated BED-like with a strand column)",
      category = "Annotations"
    ),
    flag_spec("--motif-label", "motif_labels", "str_list", NULL,
      "Motif track labels (comma-separated; default basenames)",
      category = "Annotations"
    ),
    flag_spec("--motif-strand-col", "motif_strand_col", "str", "strand",
      "Column holding motif strand (+/-)",
      category = "Annotations"
    ),
    flag_spec("--motif-height", "motif_height", "num", 0.5,
      "Motif chevron height as a fraction of a track row (default 0.5)",
      validate = c(0.05, 0.95), category = "Annotations"
    ),
    flag_spec("--motif-space", "motif_space", "num", 0.2,
      "Vertical gap between motif track rows (default 0.2)",
      validate = c(0, 5), category = "Annotations"
    ),
    flag_spec("--motif-color", "motif_colors", "str_list", NULL,
      "Motif chevron colour(s)",
      category = "Annotations"
    ),
    flag_spec("--bw-order", "bw_order", "str_list", NULL,
      "Signal-track display order (comma-separated labels)",
      category = "Display"
    ),
    flag_spec("--baseline-width", "baseline_width", "num", 0.3,
      "Line width for the y=0 baseline",
      category = "Display"
    ),
    flag_spec("--bw-ht", "bw_ht", "flag", FALSE,
      "Render as heatmap tiles instead of bars",
      category = "Display"
    ),
    flag_spec("--bw-ht-low", "bw_ht_low", "str", "#FFF7EC",
      "Heatmap low colour",
      category = "Display"
    ),
    flag_spec("--bw-ht-high", "bw_ht_high", "str", "#1A1A6B",
      "Heatmap high colour",
      category = "Display"
    ),
    flag_spec("--back-color", "back_color", "flag", FALSE,
      "Add per-track background shading",
      category = "Display"
    ),
    flag_spec("--no-back-color", "back_color", "neg_flag", FALSE,
      "No background shading",
      category = "Display"
    ),
    flag_spec("--back-alpha", "back_alpha", "num", 0.15,
      "Background shading transparency (0-1)",
      validate = c(0, 1), category = "Display"
    ),
    flag_spec("--chr-axis", "chr_axis", "str", "default",
      "Chromosome axis strip on top: default (none) or ideogram (needs --cytoband)",
      validate = c("default", "ideogram"), category = "Display"
    ),
    flag_spec("--cytoband", "cytoband_file", "str", NULL,
      "UCSC cytoBand.txt(.gz) for the ideogram chromosome axis",
      category = "Annotations"
    ),
    flag_spec("--chr-ticklabels-pos", "chr_ticklabels_pos", "str", "below",
      "Chromosome-axis tick label position: below, above, or none",
      validate = c("below", "above", "none"), category = "Display"
    ),
    flag_spec("--show-ylim", "show_ylim", "flag", TRUE,
      "Show y-axis range text inside each track",
      category = "Display"
    ),
    flag_spec("--no-show-ylim", "show_ylim", "neg_flag", FALSE,
      "No in-track y-axis text",
      category = "Display"
    ),
    flag_spec("--bw-label-pos", "bw_label_pos", "str", "strip",
      "Label position: strip, inside, or none",
      validate = c("strip", "inside", "none"), category = "Display"
    ),
    flag_spec("--x-axis-pos", "x_axis_pos", "str", "bottom",
      "X-axis position: bottom, top, or none",
      validate = c("bottom", "top", "none"), category = "Display"
    ),
    flag_spec("--x-label-pos", "x_label_pos", "str", "bottom",
      "X-axis label position: bottom, top, or none. 'top' promotes the x-label to a centred title and hides the region subtitle",
      validate = c("bottom", "top", "none"), category = "Display"
    ),
    flag_spec("--grid", "grid", "flag", FALSE,
      "Show panel grid lines (default off: clean background)",
      category = "Display"
    ),
    flag_spec("--x-axis-angle", "x_axis_angle", "num", 0,
      "X-axis text angle (degrees)",
      validate = c(0, 90), category = "Display"
    ),
    flag_spec("--x-axis-breaks", "x_axis_breaks", "str", NULL,
      "X-axis breaks: integer N or comma-separated positions",
      category = "Display"
    ),
    flag_spec("--bw-space", "bw_space", "num", 0.5,
      "Vertical spacing between tracks (cm)",
      category = "Display"
    ),
    flag_spec("--panel-ratio", "panel_ratio", "num_list", NULL,
      "Panel height ratios (comma-separated)",
      category = "Display"
    )
  )
}


#' @keywords internal
print_bigwig_help <- function() {
  format_help_from_specs(
    title = "ggMod bigwig -- UCSC-style bigwig track browser",
    usage = "Rscript ggMod.R bigwig <bw1,bw2,...> <chrom:start-end> [options]",
    specs = bigwig_specs(),
    footer = "Examples:\n  Rscript ggMod.R bigwig bw1.bw,bw2.bw chr10:93692000-93776000\n  Rscript ggMod.R bigwig --bw bw1.bw --region chr10:93692000-93776000"
  )
}


#' Convert the --ylim flag value into a global pair or per-track windows
#'
#' \code{min,max} stays a length-2 numeric (the historical form); entries
#' shaped \code{label:min-max} become a named list of per-track windows for
#' \code{\link{plot_bigwig}} (labels must match \code{bw_labels}; tracks left
#' out keep their free data-driven scale). Mixing the two forms is rejected -
#' one or the other.
#' @param x Character vector (comma-split flag value) or NULL.
#' @return NULL, a numeric length 2, or a named list of length-2 numerics.
#' @keywords internal
parse_ylim_flag <- function(x) {
  if (is.null(x)) return(NULL)
  x <- trimws(x)
  per <- grepl(":", x, fixed = TRUE)
  if (all(per)) {
    m <- regmatches(x, regexec("^([^:]+):(-?[0-9.eE]+)-(-?[0-9.eE]+)$", x))
    bad <- vapply(m, length, integer(1)) != 4L
    if (any(bad))
      stop("Invalid --ylim entry: ", paste(x[bad], collapse = ", "),
           " - use label:min-max (e.g. RS2:0-10)", call. = FALSE)
    out <- lapply(m, function(g) as.numeric(g[3:4]))
    names(out) <- vapply(m, function(g) g[2], character(1))
    return(out)
  }
  if (any(per))
    stop("--ylim must be either 'min,max' or per-track 'label:min-max' ",
         "entries, not both", call. = FALSE)
  v <- suppressWarnings(as.numeric(x))
  if (length(v) != 2L || any(is.na(v)))
    stop("Invalid --ylim: expected 'min,max' (e.g. 0,100)", call. = FALSE)
  v
}


#' Parse CLI arguments for bigwig mode
#' @param args Character vector of CLI arguments (subcommand already stripped)
#' @return Named list for do.call(plot_bigwig, ...) + $output
#' @keywords internal
parse_bigwig_args <- function(args) {
  if (length(args) < 1) {
    stop("Usage: Rscript ggMod.R bigwig <bw1,bw2,...> <chrom:start-end> [options]")
  }

  # Try positional: bw1,bw2 chrom:start-end
  bw_paths <- NULL
  region_str <- NULL
  flag_start <- 1L

  if (!grepl("^--", args[1])) {
    bw_paths <- strsplit(args[1], ",")[[1]]
    if (length(args) >= 2 && !grepl("^--", args[2])) {
      region_str <- args[2]
      flag_start <- 3L
    } else {
      flag_start <- 2L
    }
  }

  opt <- parse_flag_args(args, bigwig_specs(), start_idx = flag_start)
  if (is.null(bw_paths)) bw_paths <- opt$bw_files
  opt$bw_files <- NULL

  # Parse region string (positional overrides --region / --chrom/--start/--end)
  if (!is.null(region_str)) {
    opt$region <- region_str
  }

  if (is.null(bw_paths) || length(bw_paths) == 0) {
    stop("No bigwig files provided. Use: --bw file1.bw,file2.bw")
  }

  # Resolve binSize: 0 -> NULL (full resolution)
  binSize <- opt$binSize
  if (identical(binSize, 0L)) binSize <- NULL

  # Resolve x_axis_breaks: string -> numeric (single int or comma-sep vector)
  xab <- opt$x_axis_breaks
  if (!is.null(xab) && is.character(xab)) {
    # Parse precisely; malformed input is a hard error, not a silent NULL fallback
    xab <- if (grepl(",", xab)) {
      v <- as.numeric(strsplit(xab, ",", fixed = TRUE)[[1]])
      if (anyNA(v)) stop("invalid --x-axis-breaks (comma-separated numbers): ", xab)
      v
    } else {
      v <- suppressWarnings(as.integer(xab))
      if (is.na(v)) stop("invalid --x-axis-breaks (single integer): ", xab)
      v
    }
  }

  # Resolve highlight_region: CLI returns str_list (already comma-split);
  # if a single string contains commas, split it further
  hr <- opt$highlight_region
  if (!is.null(hr) && length(hr) == 1 && grepl(",", hr)) {
    hr <- unlist(strsplit(hr, ","))
  }

  # Resolve highlight_color: if str_list, use as-is; if single, wrap
  hc <- opt$highlight_color

  params <- list(
    bw_files          = bw_paths,
    region            = opt$region,
    bw_labels         = opt$bw_labels,
    bw_colors         = opt$bw_colors,
    binSize           = binSize,
    baseline_width    = opt$baseline_width %||% 0.3,
    bw_alpha          = opt$bw_alpha %||% 0.7,
    x_label           = opt$x_label,
    bw_label_colors   = opt$bw_label_colors %||% "black",
    theme             = opt$theme %||% "classic",
    width             = opt$width %||% 10,
    height            = opt$height,
    ylim              = parse_ylim_flag(opt$ylim),
    y_scale           = opt$y_scale %||% "free",
    highlight_region  = hr,
    highlight_color   = hc,
    highlight_alpha   = opt$highlight_alpha %||% 0.25,
    bw_order          = opt$bw_order,
    gtf_file          = opt$gtf_file,
    gene              = opt$gene,
    upstream          = opt$upstream %||% 1000,
    downstream        = opt$downstream %||% 1000,
    gene_show        = opt$gene_show,
    show_gene_track   = opt$show_gene_track,
    gene_track_pos    = opt$gene_track_pos %||% "bottom",
    bed_files         = opt$bed_files,
    bed_height        = opt$bed_height %||% 0.1,
    bed_space         = opt$bed_space %||% 0.2,
    bed_colors        = opt$bed_colors,
    bed_order         = opt$bed_order,
    link_files        = opt$link_files,
    link_labels       = opt$link_labels,
    link_colors       = opt$link_colors,
    link_color_col    = opt$link_color_col %||% "value",
    link_palette      = opt$link_palette,
    link_linewidth    = opt$link_linewidth %||% 0.5,
    link_linetype     = opt$link_linetype %||% "solid",
    link_arc_height   = opt$link_arc_height %||% 0.5,
    link_space        = opt$link_space %||% 0.2,
    link_order        = opt$link_order,
    link_arc_orient   = opt$link_arc_orient %||% "down",
    motif_files       = opt$motif_files,
    motif_labels      = opt$motif_labels,
    motif_strand_col  = opt$motif_strand_col %||% "strand",
    motif_height      = opt$motif_height %||% 0.5,
    motif_space       = opt$motif_space %||% 0.2,
    motif_colors      = opt$motif_colors,
    ht_matrix         = if (!is.null(opt$ht_matrix))
      read_expr_matrix(opt$ht_matrix) else NULL,
    ht_color          = opt$ht_color %||% c("#2166AC", "#B2182B"),
    ht_color_range    = opt$ht_color_range %||% c(-2, 0, 2),
    ht_scale          = opt$ht_scale %||% "row",
    ht_pos            = opt$ht_pos %||% "right",
    bw_ht             = opt$bw_ht %||% FALSE,
    bw_ht_low         = opt$bw_ht_low %||% "#FFF7EC",
    bw_ht_high        = opt$bw_ht_high %||% "#1A1A6B",
    back_color        = opt$back_color %||% FALSE,
    back_alpha        = opt$back_alpha %||% 0.15,
    chr_axis          = opt$chr_axis %||% "default",
    cytoband_file     = opt$cytoband_file,
    chr_ticklabels_pos = opt$chr_ticklabels_pos %||% "below",
    show_ylim         = opt$show_ylim,
    bw_label_pos      = opt$bw_label_pos %||% "strip",
    x_axis_pos        = opt$x_axis_pos %||% "bottom",
    x_label_pos       = opt$x_label_pos %||% "bottom",
    grid              = opt$grid %||% FALSE,
    x_axis_angle      = opt$x_axis_angle %||% 0,
    x_axis_breaks     = xab,
    bw_space          = opt$bw_space %||% 0.5,
    panel_ratio       = opt$panel_ratio,
    transcript_style  = opt$transcript_style %||% "collapse",
    transcript_show   = opt$transcript_show,
    gene_biotype      = opt$gene_biotype,
    exclude_genes     = opt$exclude_genes,
    utr_height_ratio  = opt$utr_height_ratio %||% 0.5,
    exon_height       = opt$exon_height %||% 0.6,
    exon_color        = opt$exon_color,
    exon_color_by     = opt$exon_color_by,
    exon_color_palette = opt$exon_color_palette %||% "Set2",
    intron_width      = opt$intron_width %||% 0.8,
    intron_color      = opt$intron_color,
    intron_linetype   = opt$intron_linetype %||% "solid",
    arrow_size        = opt$arrow_size %||% 1,
    arrow_color       = opt$arrow_color,
    arrow_type        = opt$arrow_type %||% "open",
    arrow_height_ratio = opt$arrow_height_ratio %||% 0.1
  )

  # show_ylim: spec default is TRUE, so params$show_ylim is never NULL here
  # (the fallback `if (is.null(...)) <- TRUE` was unreachable)

  params$output <- resolve_output_path(opt$output, opt$svg_output,
    default_stem = "ggmod_bigwig"
  )
  params
}

segmeth_specs <- function() {
  list(
    flag_spec("--bams", "bam_files", "str_list", NULL,
      "BAM files (comma-separated)",
      category = "Input"
    ),
    flag_spec("--intervals", "intervals_bed", "str", NULL,
      "BED file with intervals (required)",
      category = "Required"
    ),
    flag_spec("--mods", "mods", "str_list", NULL,
      "Mod types",
      category = "Basic"
    ),
    flag_spec("--meth-thresh", "meth_thresh", "num", 0.8,
      "Modified threshold",
      validate = c(0, 1), category = "Basic"
    ),
    flag_spec("--can-thresh", "can_thresh", "num", 0.8,
      "Canonical threshold",
      validate = c(0, 1), category = "Basic"
    ),
    shared_specs(),
    flag_spec("--labels", "labels", "str_list", NULL,
      "Sample labels",
      category = "Basic"
    ),
    flag_spec("--max-reads", "max_reads", "int", NULL,
      "Max reads per interval",
      validate = c(1, 1e7), category = "Basic"
    ),
    flag_spec("--predict-dmr", "predict_dmr", "flag", FALSE,
      "Predict differentially methylated regions",
      category = "DMR"
    ),
    flag_spec("--pairwise-test", "pairwise_test", "flag", FALSE,
      "Two-sample DMR test (Fisher exact + effect size, needs 2 BAMs)",
      category = "DMR"
    ),
    flag_spec("--dmr-minreads", "dmr_minreads", "int", 8L,
      "Min reads for DMR",
      validate = c(1, 1e6), category = "DMR"
    ),
    flag_spec("--dmr-minratio", "dmr_minratio", "num", 0.05,
      "Min ratio for DMR",
      validate = c(0, 1), category = "DMR"
    ),
    flag_spec("--dmr-maxoverlap", "dmr_maxoverlap", "num", 0.15,
      "Max overlap for DMR",
      validate = c(0, 1), category = "DMR"
    ),
    flag_spec("--dmr-mindiff", "dmr_mindiff", "num", 0.3,
      "Min difference for DMR",
      validate = c(0, 1), category = "DMR"
    ),
    flag_spec("--output", "output", "str", NULL,
      "Output TSV file",
      category = "Output"
    )
  )
}

#' Print segmeth mode help text
#' @keywords internal
print_segmeth_help <- function() {
  format_help_from_specs(
    title = "ggMod segmeth -- aggregate methylation over BED intervals",
    usage = "Rscript ggMod.R segmeth <bam1,bam2> --intervals BED [options]",
    specs = segmeth_specs(),
    footer = "Legacy backward-compat: --min-prob N sets meth_thresh=N, can_thresh=1.0"
  )
}

#' Parse CLI arguments for segmeth mode
#' @param args Character vector of CLI arguments (subcommand already stripped)
#' @return Named list with bam_paths, intervals_bed, output + run_segmeth params
#' @keywords internal
parse_segmeth_args <- function(args) {
  if (length(args) < 1) {
    stop("Usage: Rscript ggMod.R segmeth <bam1,bam2> --intervals BED [options]")
  }

  if (grepl("^--", args[1])) {
    bam_paths <- NULL
    flag_start <- 1L
  } else {
    bam_paths <- strsplit(args[1], ",")[[1]]
    flag_start <- 2L
  }

  opt <- parse_flag_args(args, segmeth_specs(), start_idx = flag_start)
  if (is.null(bam_paths)) bam_paths <- opt$bam_files
  opt$bam_files <- NULL

  if (!is.null(opt$min_prob)) {
    if (!any(grepl("^--meth-thresh$", args))) {
      opt$meth_thresh <- as.numeric(opt$min_prob)
      if (is.na(opt$meth_thresh))
        stop("Invalid numeric value for --min-prob: ", opt$min_prob)
    }
    if (!any(grepl("^--can-thresh$", args))) {
      opt$can_thresh <- 1.0
    }
  }
  opt$min_prob <- NULL

  if (is.null(opt$intervals_bed)) {
    stop("Error: --intervals BED required")
  }

  if (is.null(opt$output)) {
    opt$output <- file.path(
      getwd(),
      paste0("segmeth_", gsub("\\..*", "", basename(opt$intervals_bed)), ".tsv")
    )
  }
  opt$output <- normalizePath(opt$output, mustWork = FALSE)

  output <- opt$output
  opt$output <- NULL

  params <- list(
    bam_paths = bam_paths,
    intervals_bed = opt$intervals_bed,
    labels = opt$labels,
    mods = opt$mods,
    meth_thresh = opt$meth_thresh,
    can_thresh = opt$can_thresh,
    max_reads = opt$max_reads,
    predict_dmr = opt$predict_dmr,
    pairwise_test = isTRUE(opt$pairwise_test),
    dmr_minreads = opt$dmr_minreads,
    dmr_minratio = opt$dmr_minratio,
    dmr_maxoverlap = opt$dmr_maxoverlap,
    dmr_mindiff = opt$dmr_mindiff,
    RNA_mode = isTRUE(opt$RNA_mode),
    gtf_file = opt$gtf_file
  )
  params$output <- output
  params
}

wgmeth_specs <- function() {
  list(
    flag_spec("--bam", "bam_path", "str", NULL,
      "BAM file",
      category = "Input"
    ),
    flag_spec("--mods", "mods", "str_list", NULL,
      "Mod types",
      category = "Basic"
    ),
    flag_spec("--meth-thresh", "meth_thresh", "num", 0.8,
      "Modified threshold",
      validate = c(0, 1), category = "Basic"
    ),
    flag_spec("--can-thresh", "can_thresh", "num", 0.8,
      "Canonical threshold",
      validate = c(0, 1), category = "Basic"
    ),
    shared_specs(),
    flag_spec("--window", "window", "int", 1L,
      "Window size for binning",
      validate = c(1, 1e7), category = "Basic"
    ),
    flag_spec("--min-coverage", "min_coverage", "int", 1L,
      "Min coverage per site",
      validate = c(1, 1e6), category = "Basic"
    ),
    flag_spec("--chroms", "chroms", "str_list", NULL,
      "Chromosomes to process",
      category = "Basic"
    ),
    flag_spec("--region", "region", "str", NULL,
      "Restrict parsing to genomic region(s) chr:start-end (comma-separated)",
      category = "Basic"
    ),
    flag_spec("--dss", "dss", "flag", FALSE,
      "Output DSS format instead of bedMethyl",
      category = "Output"
    ),
    flag_spec("--output", "output", "str", NULL,
      "Output TSV file",
      category = "Output"
    )
  )
}

#' Print wgmeth mode help text
#' @keywords internal
print_wgmeth_help <- function() {
  format_help_from_specs(
    title = "ggMod wgmeth -- genome-wide bedMethyl/DSS output",
    usage = "Rscript ggMod.R wgmeth <bam> [options]",
    specs = wgmeth_specs(),
    footer = "Legacy backward-compat: --min-prob N sets meth_thresh=N, can_thresh=1.0"
  )
}

#' Parse CLI arguments for wgmeth mode
#' @param args Character vector of CLI arguments (subcommand already stripped)
#' @return Named list with bam_path, output + write_wgmeth params
#' @keywords internal
parse_wgmeth_args <- function(args) {
  if (length(args) < 1) {
    stop("Usage: Rscript ggMod.R wgmeth <bam> [options]")
  }

  if (grepl("^--", args[1])) {
    bam_path <- NULL
    flag_start <- 1L
  } else {
    bam_path <- args[1]
    flag_start <- 2L
  }

  opt <- parse_flag_args(args, wgmeth_specs(), start_idx = flag_start)
  if (is.null(bam_path)) bam_path <- opt$bam_path
  opt$bam_path <- NULL

  if (!is.null(opt$min_prob)) {
    if (!any(grepl("^--meth-thresh$", args))) {
      opt$meth_thresh <- as.numeric(opt$min_prob)
      if (is.na(opt$meth_thresh))
        stop("Invalid numeric value for --min-prob: ", opt$min_prob)
    }
    if (!any(grepl("^--can-thresh$", args))) {
      opt$can_thresh <- 1.0
    }
  }
  opt$min_prob <- NULL

  if (is.null(opt$output)) {
    opt$output <- file.path(getwd(), "ggmod_wgmeth.tsv")
  }
  opt$output <- normalizePath(opt$output, mustWork = FALSE)

  output <- opt$output
  opt$output <- NULL

  params <- list(
    bam_path     = bam_path,
    mods         = opt$mods,
    meth_thresh  = opt$meth_thresh,
    can_thresh   = opt$can_thresh,
    window       = opt$window,
    min_coverage = opt$min_coverage,
    chroms       = opt$chroms,
    region        = opt$region,
    format       = if (isTRUE(opt$dss)) "dss" else "bedmethyl",
    RNA_mode     = isTRUE(opt$RNA_mode),
    gtf_file     = opt$gtf_file
  )
  params$output <- output
  params
}

#' annotate mode CLI flag specifications
#' @keywords internal
annotate_specs <- function() {
  list(
    flag_spec("--gtf", "gtf_file", "str", NULL,
      "GTF file (required)",
      category = "Required"
    ),
    flag_spec("--cpg", "cpg_file", "str", NULL,
      "UCSC CpG island BED (cpgIslandExt)",
      category = "Input"
    ),
    flag_spec("--tss-up", "tss_up", "int", 2000L,
      "Promoter upstream of TSS [bp]",
      validate = c(1, 1e6), category = "Annotation"
    ),
    flag_spec("--tss-down", "tss_down", "int", 1000L,
      "Promoter downstream of TSS [bp]",
      validate = c(1, 1e6), category = "Annotation"
    ),
    flag_spec("--promoter-level", "promoter_level", "str", "gene",
      "Promoter windows per gene or per transcript isoform",
      validate = c("gene", "transcript"), category = "Annotation"
    ),
    flag_spec("--shore", "shore", "int", 2000L,
      "CpG shore width [bp]",
      validate = c(1, 1e6), category = "Annotation"
    ),
    flag_spec("--shelf", "shelf", "int", 2000L,
      "CpG shelf width [bp]",
      validate = c(1, 1e6), category = "Annotation"
    ),
    flag_spec("--downstream", "downstream", "int", 2000L,
      "Downstream window past TES [bp]",
      validate = c(1, 1e6), category = "Annotation"
    ),
    flag_spec("--biotype", "gene_biotype", "str_list", NULL,
      "Gene biotype keep-list (comma-separated)",
      category = "Annotation"
    ),
    flag_spec("--exclude-genes", "exclude_genes", "str_list", NULL,
      "Drop genes by name/id regex (comma-separated)",
      category = "Annotation"
    ),
    flag_spec("--no-dedup", "no_dedup", "flag", FALSE,
      "Keep per-mod rows (dmr_test long tables annotate per row)",
      category = "Annotation"
    ),
    flag_spec("--output", "output", "str", NULL,
      "Output TSV file",
      category = "Output"
    )
  )
}

#' Print annotate mode help text
#' @keywords internal
print_annotate_help <- function() {
  format_help_from_specs(
    title = "ggMod annotate -- region annotation",
    usage = "Rscript ggMod.R annotate <regions.bed|dmr.tsv> --gtf GTF [options]",
    specs = annotate_specs(),
    footer = paste("Regions: BED file, dmr_test()/segmeth TSV (auto-deduplicated",
                   "to unique regions unless --no-dedup).")
  )
}

#' Parse CLI arguments for annotate mode
#' @keywords internal
parse_annotate_args <- function(args) {
  if (length(args) < 1L || grepl("^--", args[1])) {
    stop("Usage: Rscript ggMod.R annotate <regions.bed|dmr.tsv> --gtf GTF")
  }
  regions_file <- args[1]
  opt <- parse_flag_args(args, annotate_specs(), start_idx = 2L)
  if (is.null(opt$gtf_file)) stop("Error: --gtf GTF required")

  if (is.null(opt$output)) {
    opt$output <- file.path(
      getwd(),
      paste0("annotate_", gsub("\\..*", "", basename(regions_file)), ".tsv"))
  }

  output <- opt$output
  params <- list(
    regions_file = regions_file,
    gtf_file     = opt$gtf_file,
    cpg_file     = opt$cpg_file,
    tss_up       = opt$tss_up,
    tss_down     = opt$tss_down,
    shore        = opt$shore,
    shelf        = opt$shelf,
    downstream   = opt$downstream,
    promoter_level = opt$promoter_level,
    gene_biotype = opt$gene_biotype,
    exclude_genes = opt$exclude_genes,
    dedupe       = !opt$no_dedup,
    output       = output
  )
  params
}

#' enrich mode CLI flag specifications
#' @keywords internal
enrich_specs <- function() {
  list(
    flag_spec("--gtf", "gtf_file", "str", NULL,
      "GTF file (required unless input is an annotate TSV)",
      category = "Input"
    ),
    flag_spec("--cpg", "cpg_file", "str", NULL,
      "UCSC CpG island BED (reused for background annotation)",
      category = "Input"
    ),
    flag_spec("--background", "background", "str", NULL,
      "Background regions (BED/TSV/annotate TSV) for the enrichment universe",
      category = "Input"
    ),
    flag_spec("--no-features", "no_features", "flag", FALSE,
      "Skip feature-distribution enrichment",
      category = "Enrichment"
    ),
    flag_spec("--upkb", "upkb", "num", 5,
      "Gene window upstream of TSS [kb]",
      validate = c(0, 1000), category = "Enrichment"
    ),
    flag_spec("--downkb", "downkb", "num", 1,
      "Gene window downstream of TES [kb]",
      validate = c(0, 1000), category = "Enrichment"
    ),
    flag_spec("--go", "go", "flag", FALSE,
      "GO enrichment (needs clusterProfiler + org db installed)",
      category = "Enrichment"
    ),
    flag_spec("--kegg", "kegg", "flag", FALSE,
      "KEGG enrichment (needs clusterProfiler + org db installed)",
      category = "Enrichment"
    ),
    flag_spec("--ont", "ont", "str", "BP",
      "GO ontology for --go",
      validate = c("BP", "MF", "CC"), category = "Enrichment"
    ),
    flag_spec("--species", "species", "str", NULL,
      "Species for GO/KEGG (mouse, human, ...)",
      category = "Enrichment"
    ),
    flag_spec("--orgdb", "orgdb", "str", NULL,
      "org.Xx.eg.db package name (overrides --species)",
      category = "Enrichment"
    ),
    flag_spec("--keytype", "keytype", "str", "auto",
      "Gene id type",
      validate = c("auto", "ENSEMBL", "SYMBOL", "ENTREZID"),
      category = "Enrichment"
    ),
    flag_spec("--great", "great", "flag", FALSE,
      "GREAT online enrichment (needs rGREAT installed + internet)",
      category = "Enrichment"
    ),
    flag_spec("--genome", "genome", "str", "mm10",
      "GREAT assembly name",
      category = "Enrichment"
    ),
    flag_spec("--plot", "plot", "str", "dotplot",
      "Enrichment figure style (drawn next to the TSVs)",
      validate = c("dotplot", "barplot", "lollipop", "none"),
      category = "Plot"
    ),
    flag_spec("--terms", "terms", "str_list", NULL,
      "Draw only these GO/KEGG terms (IDs or name fragments, comma-separated;",
      category = "Plot"
    ),
    flag_spec("--topn", "topn", "int", 15L,
      "Top rows per table (also feeds the AI prompt)",
      validate = c(1, 500), category = "AI"
    ),
    flag_spec("--ai", "ai", "flag", FALSE,
      "AI interpretation of the results (needs an HTTP client installed)",
      category = "AI"
    ),
    flag_spec("--ai-provider", "ai_provider", "str", NULL,
      "anthropic (default) or openai; env GG_MOD_AI_PROVIDER",
      validate = c("anthropic", "openai"), category = "AI"
    ),
    flag_spec("--ai-model", "ai_model", "str", NULL,
      "Model name; env GG_MOD_AI_MODEL (default per provider; required for custom base URL)",
      category = "AI"
    ),
    flag_spec("--ai-base-url", "ai_base_url", "str", NULL,
      "API endpoint; env GG_MOD_AI_BASE_URL (OpenAI-compatible services)",
      category = "AI"
    ),
    flag_spec("--output", "output", "str", NULL,
      "Output stem (files: <stem>_feature_enrichment.tsv, _gene_targets.tsv,",
      category = "Output"
    )
  )
}

#' Print enrich mode help text
#' @keywords internal
print_enrich_help <- function() {
  format_help_from_specs(
    title = "ggMod enrich -- DMR enrichment analysis",
    usage = paste("Rscript ggMod.R enrich <annotated.tsv|regions.bed>",
                  "--gtf GTF [--background bg] [--go --species mouse] [--ai]"),
    specs = enrich_specs(),
    footer = paste("Outputs (only the requested ones): <stem>_feature_enrichment.tsv,",
                   "_gene_targets.tsv, _go.tsv, _kegg.tsv, _great.tsv, _dotplot.pdf",
                   "(--plot style; --terms selects IDs/name fragments),",
                   "_interpretation.md. GO/KEGG/GREAT/AI are optional extensions:",
                   "the needed packages must already be installed.")
  )
}

#' Parse CLI arguments for enrich mode
#' @keywords internal
parse_enrich_args <- function(args) {
  if (length(args) < 1L || grepl("^--", args[1])) {
    stop("Usage: Rscript ggMod.R enrich <annotated.tsv|regions.bed> --gtf GTF")
  }
  regions_file <- args[1]
  opt <- parse_flag_args(args, enrich_specs(), start_idx = 2L)

  if (is.null(opt$output)) {
    opt$output <- file.path(
      getwd(),
      paste0("enrich_", gsub("\\..*", "", basename(regions_file))))
  }

  list(
    regions_file = regions_file,
    gtf_file     = opt$gtf_file,
    cpg_file     = opt$cpg_file,
    background   = opt$background,
    no_features  = opt$no_features,
    upkb         = opt$upkb,
    downkb       = opt$downkb,
    go           = opt$go,
    kegg         = opt$kegg,
    ont          = opt$ont,
    species      = opt$species,
    orgdb        = opt$orgdb,
    keytype      = opt$keytype,
    great        = opt$great,
    genome       = opt$genome,
    plot         = opt$plot,
    terms        = opt$terms,
    topn         = opt$topn,
    ai           = opt$ai,
    ai_provider  = opt$ai_provider,
    ai_model     = opt$ai_model,
    ai_base_url  = opt$ai_base_url,
    output_stem  = opt$output
  )
}

#' Execute the enrich CLI pipeline (writes the requested output files)
#' @keywords internal
.run_enrich_cli <- function(parsed) {
  stem <- parsed$output_stem
  write_tsv <- function(df, suffix) {
    path <- paste0(stem, suffix)
    dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
    utils::write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE)
    message("Saved: ", path, " (", nrow(df), " rows)")
    invisible(path)
  }
  is_annotated_tsv <- function(path) {
    if (!grepl("\\.tsv(\\.gz)?$", path)) return(FALSE)
    cols <- names(utils::read.delim(path, nrows = 1L, check.names = FALSE))
    "feature" %in% cols
  }

  # Input: a previous annotate TSV re-read as-is, or regions annotated now
  if (is_annotated_tsv(parsed$regions_file)) {
    annotated <- utils::read.delim(parsed$regions_file,
                                   stringsAsFactors = FALSE,
                                   check.names = FALSE)
    message("enrich: input is an annotated TSV (", nrow(annotated), " regions)")
  } else {
    if (is.null(parsed$gtf_file)) {
      stop("Error: --gtf required unless the input is an annotate TSV")
    }
    annotated <- annotate_regions(
      parsed$regions_file, gtf_file = parsed$gtf_file,
      cpg_file = parsed$cpg_file)
  }

  # Background: annotated TSV reused, or annotated now with the same params
  bg_annotated <- NULL
  if (!is.null(parsed$background)) {
    if (is_annotated_tsv(parsed$background)) {
      bg_annotated <- utils::read.delim(parsed$background,
                                        stringsAsFactors = FALSE,
                                        check.names = FALSE)
    } else {
      bg_annotated <- annotate_regions(
        parsed$background, gtf_file = parsed$gtf_file,
        cpg_file = parsed$cpg_file)
    }
  }

  if (!parsed$no_features) {
    if (is.null(bg_annotated)) {
      message("enrich: no --background supplied; skipping feature enrichment")
    } else {
      write_tsv(enrich_features(annotated, bg_annotated),
                "_feature_enrichment.tsv")
    }
  }

  ga <- NULL
  if (!is.null(parsed$gtf_file)) {
    ga <- assign_region_genes(
      parsed$regions_file, gtf_file = parsed$gtf_file,
      upstream_kb = parsed$upkb, downstream_kb = parsed$downkb,
      background = parsed$background, verbose = FALSE)
    write_tsv(ga$targets, "_gene_targets.tsv")
  }

  go_res <- kegg_res <- great_res <- NULL
  if (parsed$go || parsed$kegg) {
    if (is.null(ga)) stop("--go/--kegg need --gtf for gene assignment")
    uni <- if (identical(nrow(ga$universe), nrow(ga$targets)) &&
              identical(ga$universe$gene_id, ga$targets$gene_id)) NULL
           else ga$universe$gene_id
    if (parsed$go) {
      go_res <- enrich_go(ga$targets$gene_id, universe = uni,
                          species = parsed$species, org_db = parsed$orgdb,
                          key_type = parsed$keytype, ont = parsed$ont)
      write_tsv(as.data.frame(go_res), "_go.tsv")
    }
    if (parsed$kegg) {
      kegg_res <- enrich_kegg(ga$targets$gene_id, universe = uni,
                              species = parsed$species, org_db = parsed$orgdb,
                              key_type = parsed$keytype)
      write_tsv(as.data.frame(kegg_res), "_kegg.tsv")
    }
  }
  if (parsed$great) {
    great_res <- enrich_great(parsed$regions_file, species = parsed$genome)
    write_tsv(as.data.frame(great_res), "_great.tsv")
  }

  # Enrichment figure: the native ggplot2 plots over whichever result the
  # user asked for (GO preferred, then KEGG, then GREAT).
  if (parsed$plot != "none") {
    fig_res <- go_res %||% kegg_res %||% great_res
    if (is.null(fig_res)) {
      message("enrich: no GO/KEGG/GREAT result to plot - skipping the figure ",
              "(enable --go/--kegg/--great)")
    } else {
      draw_fn <- switch(parsed$plot, dotplot = plot_enrich_dotplot,
                        barplot = plot_enrich_barplot,
                        lollipop = plot_enrich_lollipop)
      p <- draw_fn(fig_res, terms = parsed$terms, n_terms = 15)
      fig_path <- save_plot(p, paste0(stem, "_", parsed$plot, ".pdf"))
      message("Saved: ", fig_path)
    }
  }

  if (parsed$ai) {
    md <- interpret_enrichment(
      annotated = annotated, gene_assignment = ga,
      go_results = go_res, kegg_results = kegg_res,
      great_results = great_res, top_n = parsed$topn,
      provider = parsed$ai_provider, model = parsed$ai_model,
      base_url = parsed$ai_base_url)
    path <- paste0(stem, "_interpretation.md")
    dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
    writeLines(md, path)
    message("Saved: ", path)
  }
  invisible(NULL)
}

#' metagene mode CLI flag specifications
#' @keywords internal
metagene_specs <- function() {
  list(
    flag_spec("--labels", "labels", "str_list", NULL,
      "Sample labels (comma-separated, matching the dirs)",
      category = "Input"
    ),
    flag_spec("--gtf", "gtf_file", "str", NULL,
      "GTF file (genes collected over the data span)",
      category = "Input"
    ),
    flag_spec("--chrom", "chrom", "str", NULL,
      "Chromosome (default: the unique chr in the data)",
      category = "Input"
    ),
    flag_spec("--mods", "mods", "str", NULL,
      "Single mod type (default: first found)",
      category = "Input"
    ),
    flag_spec("--upstream", "upstream", "int", 2000L,
      "Upstream flank [bp]",
      validate = c(1, 1e6), category = "Binning"
    ),
    flag_spec("--downstream", "downstream", "int", 2000L,
      "Downstream flank [bp]",
      validate = c(1, 1e6), category = "Binning"
    ),
    flag_spec("--n-bins", "n_bins", "int", 40L,
      "Gene-body bins",
      validate = c(1, 1000), category = "Binning"
    ),
    flag_spec("--flank-bins", "flank_bins", "int", 20L,
      "Bins per flank",
      validate = c(1, 1000), category = "Binning"
    ),
    flag_spec("--min-reads", "min_reads", "int", 1L,
      "Min calls per gene x bin",
      validate = c(1, 1e6), category = "Binning"
    ),
    flag_spec("--no-cluster", "no_cluster", "flag", FALSE,
      "Keep genomic row order (skip hclust)",
      category = "Plot"
    ),
    flag_spec("--max-rows", "max_rows", "int", 2000L,
      "Row cap (above it, genes truncate in genomic order)",
      validate = c(1, 1e6), category = "Plot"
    ),
    flag_spec("--palette", "palette", "str", "Blues",
      "Fill palette",
      category = "Plot"
    ),
    flag_spec("--output", "output", "str", NULL,
      "Output file (extension picks the device; PNG advised >1000 genes)",
      category = "Output"
    )
  )
}

#' Print metagene mode help text
#' @keywords internal
print_metagene_help <- function() {
  format_help_from_specs(
    title = "ggMod metagene -- gene-body metagene heatmap",
    usage = paste("Rscript ggMod.R metagene <modcalls_dir1,modcalls_dir2>",
                  "--gtf GTF --chrom chr8 [options]"),
    specs = metagene_specs(),
    footer = paste("Input: .modcalls directories written by write_modcalls().",
                   "All genes overlapping the data span are plotted;",
                   "subset gene sets from R via plot_metagene_heatmap().")
  )
}

#' Parse CLI arguments for metagene mode
#' @keywords internal
parse_metagene_args <- function(args) {
  if (length(args) < 1L || grepl("^--", args[1])) {
    stop("Usage: Rscript ggMod.R metagene <modcalls_dir1,dir2> --gtf GTF")
  }
  dirs <- strsplit(args[1], ",")[[1]]
  opt <- parse_flag_args(args, metagene_specs(), start_idx = 2L)
  if (!all(dir.exists(dirs))) {
    stop("not a .modcalls directory: ",
         paste(dirs[!dir.exists(dirs)], collapse = ", "))
  }
  if (!is.null(opt$labels) && length(opt$labels) != length(dirs)) {
    stop("--labels needs one label per .modcalls dir (", length(dirs), ")")
  }
  labels <- opt$labels %||% basename(dirs)
  names(dirs) <- labels

  default_stem <- paste0("metagene_", opt$chrom %||% labels[1])
  output <- resolve_output_path(opt$output, default_stem = default_stem,
                                default_ext = ".pdf")

  list(
    modcalls_dirs = dirs,
    genes         = NULL,
    gtf_file      = opt$gtf_file,
    chrom         = opt$chrom,
    upstream      = opt$upstream,
    downstream    = opt$downstream,
    n_bins        = opt$n_bins,
    flank_bins    = opt$flank_bins,
    mod           = opt$mods,
    min_reads     = opt$min_reads,
    cluster_rows  = !opt$no_cluster,
    max_rows      = opt$max_rows,
    palette       = opt$palette,
    output        = output
  )
}

#' recommend mode CLI flag specifications
#'
#' AI (or heuristic) analysis orchestration: ggMod reads the data inventory
#' and the stated goal, then writes a step-by-step plan plus a runnable R
#' script. Files are positional (comma-separated for multiple), like other
#' modes' inputs.
#' @return List of flag_spec entries
#' @keywords internal
recommend_specs <- function() {
  list(
    flag_spec("--goal", "goal", "str", NULL,
      "The biological question in one or two sentences (required)",
      category = "Planning"
    ),
    flag_spec("--samples", "samples", "str_list", NULL,
      "Sample labels matching the input files order (comma-separated)",
      category = "Planning"
    ),
    flag_spec("--species", "species", "str", NULL,
      "Species name (mouse, human, ...) for GO/KEGG step selection",
      category = "Planning"
    ),
    flag_spec("--genome", "genome", "str", NULL,
      "Genome build (mm10, hg38, ...)",
      category = "Planning"
    ),
    flag_spec("--mods", "mods", "str_list", NULL,
      "Modification types of interest (5mC, 6mA, m6A, ...)",
      category = "Planning"
    ),
    flag_spec("--constraints", "constraints", "str", NULL,
      "Extra constraints the plan must respect (quoted string)",
      category = "Planning"
    ),
    flag_spec("--no-ai", "no_ai", "flag", FALSE,
      "Skip the AI call: build the local heuristic skeleton instead",
      category = "AI"
    ),
    flag_spec("--ai-provider", "ai_provider", "str", NULL,
      "anthropic (default) or openai; env GG_MOD_AI_PROVIDER",
      validate = c("anthropic", "openai"), category = "AI"
    ),
    flag_spec("--ai-model", "ai_model", "str", NULL,
      "Model name; env GG_MOD_AI_MODEL (default per provider; required for custom base URL)",
      category = "AI"
    ),
    flag_spec("--ai-base-url", "ai_base_url", "str", NULL,
      "API endpoint; env GG_MOD_AI_BASE_URL (OpenAI-compatible services)",
      category = "AI"
    ),
    flag_spec("--output", "output", "str", NULL,
      "Output stem (files: <stem>_plan.md and <stem>_plan.R)",
      category = "Output"
    )
  )
}

#' Print recommend mode help text
#' @keywords internal
print_recommend_help <- function() {
  format_help_from_specs(
    title = "ggMod recommend -- AI analysis orchestration",
    usage = paste("Rscript ggMod.R recommend <file1.bam,file2.bam,...gtf,bed>",
                  "--goal 'find DMRs between KO and WT' [--samples KO,WT]"),
    specs = recommend_specs(),
    footer = paste("Writes <stem>_plan.md (the plan) and <stem>_plan.R",
                   "(a runnable script skeleton). The AI only sees file names,",
                   "sizes and assay labels - never file contents. Without an API",
                   "key use --no-ai for the local heuristic plan.")
  )
}

#' Parse CLI arguments for recommend mode
#' @keywords internal
parse_recommend_args <- function(args) {
  if (length(args) < 1L || grepl("^--", args[1])) {
    stop("Usage: Rscript ggMod.R recommend <files> --goal 'question'")
  }
  files <- strsplit(args[1], ",")[[1]]
  opt <- parse_flag_args(args, recommend_specs(), start_idx = 2L)
  if (is.null(opt$goal) || !nzchar(opt$goal)) {
    stop("--goal is required: describe the biological question")
  }
  missing_files <- files[!file.exists(files)]
  if (length(missing_files)) {
    stop("input file not found: ", paste(missing_files, collapse = ", "))
  }
  if (!is.null(opt$samples) && length(opt$samples) > length(files)) {
    stop("--samples has ", length(opt$samples), " labels but only ",
         length(files), " files were given")
  }
  default_stem <- paste0("plan_", format(Sys.Date(), "%Y%m%d"))
  output <- opt$output %||% file.path(getwd(), default_stem)

  list(
    files        = files,
    goal         = opt$goal,
    samples      = opt$samples,
    species      = opt$species,
    genome       = opt$genome,
    mods         = opt$mods,
    constraints  = opt$constraints,
    ai           = !opt$no_ai,
    provider     = opt$ai_provider,
    model        = opt$ai_model,
    base_url     = opt$ai_base_url,
    output_stem  = output
  )
}

#' Run the recommend subcommand: plan + script to disk
#' @keywords internal
.run_recommend_cli <- function(parsed) {
  plan <- plan_analysis(
    inventory   = parsed$files,
    goal        = parsed$goal,
    species     = parsed$species,
    genome      = parsed$genome,
    mods        = parsed$mods,
    samples     = parsed$samples,
    constraints = parsed$constraints,
    ai          = parsed$ai,
    provider    = parsed$provider,
    model       = parsed$model,
    base_url    = parsed$base_url,
    verbose     = TRUE)

  stem <- parsed$output_stem
  dir.create(dirname(stem), showWarnings = FALSE, recursive = TRUE)
  md_path <- paste0(stem, "_plan.md")
  writeLines(attr(plan, "md"), md_path)
  message("Saved: ", md_path)
  r_path <- paste0(stem, "_plan.R")
  writeLines(plan$script, r_path)
  message("Saved: ", r_path)
  invisible(plan)
}

#' Annotation mode CLI flag specifications
#'
#' @return List of flag_spec entries
#' @keywords internal
annotation_specs <- function() {
  list(
    flag_spec("--source", "source", "str", NULL,
      "Annotation source filter (GENCODE, Ensembl, Ensembl Plants, UCSC)",
      category = "Select"
    ),
    flag_spec("--version", "version", "str", NULL,
      "Annotation version filter (e.g. v49)",
      category = "Select"
    ),
    flag_spec("--type", "type", "str", "gtf",
      "Resource type: gtf (gene annotation) or cytoband (ideogram axis)",
      validate = c("gtf", "cytoband"), category = "Select"
    ),
    flag_spec("--force", "force", "flag", FALSE,
      "Re-download even when the annotation is already cached",
      category = "Install"
    ),
    flag_spec("--installed", "installed", "flag", FALSE,
      "List only annotations already in the local cache",
      category = "List"
    ),
    flag_spec("--path", "path", "flag", FALSE,
      "Print only the cached file path of the selected annotation",
      category = "List"
    )
  )
}

#' Print annotation mode help text
#' @keywords internal
print_annotation_help <- function() {
  format_help_from_specs(
    title = "ggMod annotation -- built-in genome annotation catalogue",
    usage = paste("Rscript ggMod.R annotation list [genome]",
                  "| install <genome> | remove <genome> [options]"),
    specs = annotation_specs(),
    footer = paste(
      "Genomes are downloaded once into the user cache and reused by every
",
      "later run, so a GTF is never re-parsed per figure.\n\n",
      "The cache lives in GG_MOD_ANNOTATION_DIR when set, otherwise\n",
      "tools::R_user_dir('ggMod', 'cache')/annotations.\n\n",
      "Examples:\n",
      "  Rscript ggMod.R annotation list\n",
      "  Rscript ggMod.R annotation install hg38\n",
      "  Rscript ggMod.R annotation install mm10 --source Ensembl\n",
      "  Rscript ggMod.R annotation install hg38 --type cytoband\n",
      "  Rscript ggMod.R annotation remove hg19\n\n",
      "Once installed, pass --genome to any mode instead of --gtf:\n",
      "  Rscript ggMod.R bigwig bw.bw chr19:56,172,382-56,187,168 --genome hg38",
      sep = "")
  )
}

#' Parse CLI arguments for annotation mode
#'
#' @param args Character vector of CLI arguments (action + parameters)
#' @return A list with action and the parsed options
#' @keywords internal
parse_annotation_args <- function(args) {
  actions <- c("list", "install", "remove")
  if (length(args) < 1L || !args[1L] %in% actions) {
    stop("Usage: Rscript ggMod.R annotation list|install|remove [genome] [options]")
  }
  action <- args[1L]
  rest <- args[-1L]
  genome <- NULL
  if (length(rest) >= 1L && !grepl("^--", rest[1L])) {
    genome <- rest[1L]
    rest <- rest[-1L]
  }
  opt <- parse_flag_args(rest, annotation_specs())
  if (action == "list" && !is.null(genome) && !length(genome)) genome <- NULL
  list(action = action, genome = genome, source = opt$source,
       version = opt$version, type = opt$type %||% "gtf",
       force = isTRUE(opt$force), installed = isTRUE(opt$installed),
       path_only = isTRUE(opt$path))
}

#' Run annotation mode
#' @keywords internal
run_annotation_cli <- function(parsed) {
  action <- parsed$action

  if (action == "list") {
    df <- list_annotations(genome = parsed$genome, type = parsed$type,
                           installed_only = parsed$installed)
    if (isTRUE(parsed$path_only)) {
      hits <- df$path[!is.na(df$path)]
      cat(paste(hits, collapse = "\n"), if (length(hits)) "\n" else "", sep = "")
      return(invisible(df))
    }
    if (nrow(df) == 0L) {
      cat("No annotations match.\n")
      return(invisible(df))
    }
    show <- data.frame(
      Genome = df$genome, Assembly = df$assembly, Species = df$species,
      Source = df$source, Version = df$version, Status = df$status,
      `Size(MB)` = df$size_mb, check.names = FALSE)
    print(show, row.names = FALSE)
    cat("\nCache: ", annotation_cache_dir(), "\n", sep = "")
    cat("Install with: Rscript ggMod.R annotation install <genome>\n")
    return(invisible(df))
  }

  if (is.null(parsed$genome)) {
    stop("annotation ", action, " needs a genome id, e.g. hg38")
  }

  if (action == "install") {
    path <- install_annotation(parsed$genome, parsed$source, parsed$version,
                               parsed$type, force = parsed$force)
    row <- resolve_annotation_row(parsed$genome, parsed$source,
                                  parsed$version, parsed$type)
    cat(paste0("Downloaded: ", row$species, " ", row$genome, " / ", row$assembly,
               "\n  Source   : ", row$source, " ", row$version,
               "\n  File     : ", path,
               "\n  Cached   : ", annotation_cache_dir(), "\n"))
    if (identical(parsed$type, "gtf")) {
      cat("\nUse it with --genome ", parsed$genome, ", or:\n",
          "  --gtf ", path, "\n", sep = "")
    }
    return(invisible(path))
  }

  if (action == "remove") {
    ok <- remove_annotation(parsed$genome, parsed$source, parsed$version,
                            parsed$type)
    cat(if (ok) paste0("Removed cached annotation: ", parsed$genome, "\n")
        else paste0("No cached annotation for: ", parsed$genome, "\n"))
    return(invisible(ok))
  }
}

# --- MultiOmics mode (integrated bigwig + locus) -------------------------- #

multiomics_specs <- function() {
  own <- list(
    flag_spec("--bw", "bw_files", "str_list", NULL,
      "BigWig files (comma-separated)", category = "Input"
    ),
    flag_spec("--region", "region", "str", NULL,
      "Region string (chr:start-end)", category = "Input"
    ),
    flag_spec("--cytoband", "cytoband_file", "str", NULL,
      "UCSC cytoBand file for the ideogram strip", category = "Input"
    ),
    flag_spec("--bw-height-ratio", "bw_height_ratio", "num", 1,
      "Signal-block height multiplier",
      validate = c(0.1, 10), category = "Layout"
    ),
    flag_spec("--x-axis", "x_axis", "str", "bottom",
      "Shared coordinate axis: bottom (default) or top",
      validate = c("bottom", "top"), category = "Layout"
    ),
    # One shared highlight for both blocks (bigwig spells it singular, locus
    # plural — the browser owns the unified spelling and forwards both ways).
    flag_spec("--highlight-region", "highlight_region", "str_list", NULL,
      "Highlight intervals in both blocks (chr:start-end,... or a BED file)",
      category = "Annotations"
    ),
    flag_spec("--highlight-color", "highlight_color", "str_list", "#FFE066",
      "Highlight region colour(s) (recycled across intervals)",
      category = "Annotations"
    ),
    flag_spec("--highlight-alpha", "highlight_alpha", "num", 0.25,
      "Highlight region transparency (0-1)",
      validate = c(0, 1), category = "Annotations"
    )
  )
  # bigwig flags minus what the multiomics layout owns / what clashes with locus
  bw_skip <- c("bw_files", "region", "gtf_file", "gene", "upstream",
    "downstream", "gene_show", "output", "svg_output", "theme",
    "chr_axis", "cytoband_file", "chr_ticklabels_pos",
    "highlight_region", "highlight_color", "highlight_alpha")
  bw <- Filter(function(s) !s$dest %in% bw_skip, bigwig_specs())
  # locus highlights are the plural spelling; the browser owns the singular
  # one; theme is per-block (bigwig "bw" / locus "classic"), reached through
  # --bigwig-args/--locus-args styling flags, not a shared flag.
  loc_skip <- c("highlight_regions", "highlight_color", "highlight_alpha",
    "theme")
  loc <- Filter(function(s) !s$dest %in% loc_skip, locus_specs())
  c(own, loc, bw)
}

print_multiomics_help <- function() {
  format_help_from_specs(
    title = "ggMod multiomics -- integrated bigwig + read-methylation browser",
    usage = paste("Rscript ggMod.R multiomics [--bams bam1,bam2] [--bw bw1,bw2]",
                  "chr19:56150000-56200000 [options]"),
    specs = multiomics_specs(),
    footer = paste0("Examples:\n",
      "  Rscript ggMod.R multiomics --bams s.bam --bw t.bw chr19:56150000-56200000 --raster-reads\n",
      "  Fixed track order: ideogram, genes, bigwig, bed/link/motif,\n",
      "  reads, mod-links, raw, smooth, coverage")
  )
}

# Tokens parse_flag_args would leave unconsumed: neither a flag name nor a
# value eaten by one. The walk mirrors parse_flag_args' own consumption rule
# (every type except flag/neg_flag takes the next argument as its value).
positional_tokens <- function(args, specs, start_idx = 1L) {
  flat <- list()
  for (s in specs) {
    if (inherits(s, "flag_spec")) flat[[length(flat) + 1L]] <- s
    else if (is.list(s)) for (ss in s) flat[[length(flat) + 1L]] <- ss
  }
  flag_map <- list()
  for (s in flat) for (f in s$flags) flag_map[[f]] <- s
  keep <- logical(length(args))
  i <- start_idx
  while (i <= length(args)) {
    if (args[i] %in% names(flag_map)) {
      s <- flag_map[[args[i]]]
      i <- if (s$type %in% c("flag", "neg_flag")) i + 1L else i + 2L
    } else {
      keep[i] <- TRUE
      i <- i + 1L
    }
  }
  args[keep]
}

parse_multiomics_args <- function(args) {
  opt <- parse_flag_args(args, multiomics_specs(), start_idx = 1L)
  # Positional region fallback (chr:start-end among the non-flag args). Only
  # tokens parse_flag_args would NOT consume qualify: a --highlight-region
  # value like chr12:1-100 is itself region-shaped and used to satisfy the
  # grep first (it sits earlier in argv), silently re-windowing the figure.
  if (is.null(opt$region) || is.na(opt$region) || !nzchar(opt$region)) {
    cand <- grep("^[A-Za-z0-9_.]+:[0-9,]+-[0-9,]+$",
                 positional_tokens(args, multiomics_specs()), value = TRUE)
    if (length(cand) == 0)
      stop("Region required: pass chr:start-end or --region")
    opt$region <- cand[1]
  }
  has_reads <- length(opt$bam_files %||% character(0)) > 0 ||
    length(opt$ctbam_files %||% character(0)) > 0 ||
    length(opt$extract_files %||% character(0)) > 0 ||
    length(opt$bedmethyl_files %||% character(0)) > 0 ||
    nchar(opt$modcalls_dir %||% "") > 0
  if (!has_reads && length(opt$bw_files %||% character(0)) == 0) {
    stop("No input: pass --bams (reads block) and/or --bw (signal block)")
  }
  output <- resolve_output_path(opt$output, opt$svg_output,
                                default_stem = "ggmod_multiomics")
  opt$output <- NULL
  opt$svg_output <- NULL
  # --mod-colors NAME=HEX pairs -> named vector (same as the locus mode)
  if (!is.null(opt$mod_colors) && length(opt$mod_colors) > 0L &&
      is.null(names(opt$mod_colors))) {
    kv <- strsplit(opt$mod_colors, "=", fixed = TRUE)
    if (all(lengths(kv) == 2L)) {
      vals <- vapply(kv, `[`, character(1), 2L)
      names(vals) <- vapply(kv, `[`, character(1), 1L)
      opt$mod_colors <- vals
    }
  }
  # Shared highlight: the browser owns one spelling that feeds both blocks.
  # Resolve a single comma-carrying string; BED/file paths are read inside
  # plot_multiomics() (it already parses the region for chrom/start/end).
  if (!is.null(opt$highlight_region) && length(opt$highlight_region) == 1 &&
      !is.na(opt$highlight_region) && grepl(",", opt$highlight_region)) {
    opt$highlight_region <- unlist(strsplit(opt$highlight_region, ","))
  }

  loc_formals <- names(formals(plot_locus))
  bw_formals <- names(formals(plot_bigwig))
  own <- c("bw_files", "region", "gtf_file", "cytoband_file", "chr_axis",
    "chr_ticklabels_pos", "bw_height_ratio", "x_axis",
    "highlight_region", "highlight_color", "highlight_alpha",
    "width", "height")
  params <- list(region = opt$region)
  locus_args <- list()
  bigwig_args <- list()
  for (nm in names(opt)) {
    if (nm == "region") next
    v <- opt[[nm]]
    if (is.null(v)) next
    if (nm %in% own) {
      params[[nm]] <- v
    } else if (nm %in% bw_formals && !nm %in% loc_formals) {
      bigwig_args[[nm]] <- v
    } else if (nm %in% loc_formals) {
      locus_args[[nm]] <- v
    }
  }
  params$bw_args <- bigwig_args
  params$locus_args <- locus_args
  params$output <- output
  params
}

#' Run the ggMod CLI
#'
#' @param args Character vector of CLI arguments (default: commandArgs(TRUE))
#' @return Invisibly returns NULL. Output is written to files.
#' @export
ggMod_cli <- function(args = commandArgs(trailingOnly = TRUE)) {
  SUBCOMMANDS <- c("segmeth", "wgmeth", "bigwig", "multiomics",
                   "annotate", "enrich", "recommend", "metagene",
                   "annotation")

  HELP_FUNS <- list(
    segmeth    = print_segmeth_help,
    wgmeth     = print_wgmeth_help,
    bigwig     = print_bigwig_help,
    multiomics = print_multiomics_help,
    annotate   = print_annotate_help,
    enrich     = print_enrich_help,
    recommend  = print_recommend_help,
    metagene   = print_metagene_help,
    annotation = print_annotation_help
  )

  subcommand <- NULL
  if (length(args) >= 1L && args[1L] %in% SUBCOMMANDS) {
    subcommand <- args[1L]
    args <- args[-1L]
  }

  if (any(c("--help", "-h") %in% args)) {
    if (is.null(subcommand)) {
      print_locus_help()
    } else if (!is.null(HELP_FUNS[[subcommand]])) {
      HELP_FUNS[[subcommand]]()
    }
    return(invisible(NULL))
  }

  if (is.null(subcommand)) {
    if (length(args) < 2L) {
      print_locus_help()
      return(invisible(NULL))
    }
    parsed <- parse_locus_args(args)
    output <- parsed$output
    parsed$output <- NULL
    p <- do.call(plot_locus, parsed)
    save_plot(p, output)

  } else if (subcommand == "segmeth") {
    parsed <- parse_segmeth_args(args)
    output <- parsed$output
    parsed$output <- NULL
    result <- do.call(run_segmeth, parsed)
    write_segmeth(result, output)

  } else if (subcommand == "wgmeth") {
    parsed <- parse_wgmeth_args(args)
    output <- parsed$output
    parsed$output <- NULL
    do.call(write_wgmeth, c(parsed, list(output_path = output)))

  } else if (subcommand == "bigwig") {
    parsed <- parse_bigwig_args(args)
    output <- parsed$output
    parsed$output <- NULL
    p <- do.call(plot_bigwig, parsed)
    save_plot(p, output)

  } else if (subcommand == "multiomics") {
    parsed <- parse_multiomics_args(args)
    output <- parsed$output
    bw_args <- parsed$bw_args
    locus_args <- parsed$locus_args
    parsed$output <- NULL
    parsed$bw_args <- NULL
    parsed$locus_args <- NULL
    p <- do.call(plot_multiomics, c(parsed,
      list(bw_args = bw_args, locus_args = locus_args)))
    save_plot(p, output)

  } else if (subcommand == "annotate") {
    parsed <- parse_annotate_args(args)
    output <- parsed$output
    parsed$output <- NULL
    regions_file <- parsed$regions_file
    parsed$regions_file <- NULL
    annotated <- do.call(annotate_regions,
                         c(list(regions = regions_file), parsed))
    dir.create(dirname(output), showWarnings = FALSE, recursive = TRUE)
    utils::write.table(annotated, output, sep = "\t", quote = FALSE,
                       row.names = FALSE)
    message("Saved: ", output, " (", nrow(annotated), " regions)")
    print(summarize_region_features(annotated))

  } else if (subcommand == "enrich") {
    .run_enrich_cli(parse_enrich_args(args))

  } else if (subcommand == "recommend") {
    .run_recommend_cli(parse_recommend_args(args))

  } else if (subcommand == "metagene") {
    parsed <- parse_metagene_args(args)
    output <- parsed$output
    parsed$output <- NULL
    dirs <- parsed$modcalls_dirs
    parsed$modcalls_dirs <- NULL
    p <- do.call(plot_metagene_heatmap,
                 c(list(mod_data = dirs), parsed))
    save_plot(p, output)

  } else if (subcommand == "annotation") {
    run_annotation_cli(parse_annotation_args(args))
  }

  invisible(NULL)
}


#' Launch the ggMod web interface
#'
#' Starts the Shiny app bundled inside the installed package, so no source
#' checkout or file paths are needed: after installing ggMod just call
#' \code{run_webui()}. The app drives the installed ggMod library in-process
#' (reinstall the package before testing R changes against it).
#'
#' @param host Bind address. Defaults to \code{GG_MOD_WEBUI_HOST} or
#'   \code{127.0.0.1}.
#' @param port First port to try; when already taken the next free port is
#'   used. Defaults to \code{GG_MOD_WEBUI_PORT} or 8790.
#' @param launch.browser Whether to open a browser automatically. \code{NULL}
#'   (default) opens one in interactive sessions with a browser configured
#'   (RStudio qualifies); headless sessions stay quiet.
#' @return Called for its side effect; blocks the R session until the app is
#'   stopped.
#' @export
run_webui <- function(host = NULL, port = NULL, launch.browser = NULL) {
  if (!requireNamespace("shiny", quietly = TRUE))
    stop("run_webui() needs the 'shiny' package: install.packages(\"shiny\")")
  if (!requireNamespace("DT", quietly = TRUE))
    stop("the web interface needs the 'DT' package: install.packages(\"DT\")")

  app_dir <- system.file("webui", package = "ggMod")
  if (!nzchar(app_dir) || !file.exists(file.path(app_dir, "server.R")))
    stop("webui/ is missing from the installed ggMod; reinstall the package")

  if (is.null(host) || !nzchar(host))
    host <- Sys.getenv("GG_MOD_WEBUI_HOST", "127.0.0.1")
  if (is.null(host) || !nzchar(host)) host <- "127.0.0.1"
  if (is.null(port))
    port <- suppressWarnings(as.integer(Sys.getenv("GG_MOD_WEBUI_PORT")))
  if (is.na(port) || port <= 0L) port <- 8790L

  # same fallback as inst/webui/app.R: candidate busy -> walk forward
  port_free <- function(p) {
    con <- tryCatch(
      suppressWarnings(socketConnection("127.0.0.1", p, open = "r", timeout = 0.2)),
      error = function(e) NULL)
    if (is.null(con)) TRUE else { close(con); FALSE }
  }
  try_port <- port
  if (!port_free(port)) {
    for (p in seq.int(port + 1L, port + 200L)) {
      if (port_free(p)) { try_port <- p; break }
    }
  }

  if (is.null(launch.browser)) {
    lb <- getOption("shiny.launch.browser")
    if (!is.null(lb)) {
      launch.browser <- lb
    } else {
      # like webui/app.R: only auto-open where a browser is actually configured,
      # otherwise browseURL() aborts the app (SSH console, options("browser") = "")
      br <- getOption("browser")
      launch.browser <- interactive() && !is.null(br) && nzchar(br)
    }
  }

  cat(sprintf(
    "\n  ggMod WebUI  ->  http://%s:%d%s\n\n",
    if (host == "0.0.0.0") "localhost" else host, try_port,
    if (try_port != port)
      sprintf("  (port %d in use - fell back to %d)", port, try_port) else ""
  ))

  # runApp() serves with wd = app dir (inside the R library when installed);
  # the app resolves output dirs and dev defaults against this cwd instead.
  Sys.setenv(GG_MOD_WEBUI_WD = getwd())
  on.exit(Sys.unsetenv("GG_MOD_WEBUI_WD"), add = TRUE)

  shiny::runApp(app_dir, host = host, port = try_port,
                launch.browser = launch.browser)
}
