
#' Run the full extraction pipeline on one or more BAM files
#'
#' @param bam_paths Character vector of BAM file paths
#' @param labels Optional sample labels (defaults to filenames)
#' @param output_dir Base output directory (default: "mod_data")
#' @param mods Modification types to extract (NULL = all)
#' @param meth_thresh Modified threshold (default: 0.8)
#' @param can_thresh Canonical threshold (default: 0.8)
#' @param verbose Print progress information
#' @details Deprecated. Use explicit read_mod_bam(), write_modcalls(),
#'   summarize_mod_positions() and write_modpos() calls. This wrapper scans
#'   whole BAMs and uses the legacy mod_fraction fallback when writing modpos;
#'   compute meth_frac explicitly in the replacement workflow.
#' @return Invisibly returns a data.frame with sample, bam_path, modcalls_path
#'   and modpos_path, or NULL when no sample produced calls.
#' @export
run_pipeline <- function(bam_paths, labels = NULL, output_dir = "mod_data",
                         mods = NULL, meth_thresh = 0.8, can_thresh = 0.8,
                         verbose = TRUE) {
  .Deprecated("read_mod_bam() + write_modcalls() + summarize_mod_positions() + write_modpos()")
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

  if (is.null(labels)) {
    labels <- tools::file_path_sans_ext(basename(bam_paths))
  }

  if (length(labels) != length(bam_paths)) {
    stop("Number of labels must match number of BAM files")
  }

  process_sample <- function(i) {
    bam <- bam_paths[i]
    label <- labels[i]

    modcalls_dir <- file.path(output_dir, paste0(label, ".modcalls"))
    modpos_dir <- file.path(output_dir, paste0(label, ".modpos"))

    # Read BAM once, derive both outputs (avoids double I/O)
    mod_data <- read_mod_bam(bam,
      meth_thresh = meth_thresh, can_thresh = can_thresh,
      mods = mods, verbose = verbose
    )
    if (is.null(mod_data) || nrow(mod_data) == 0) {
      warning("No modification data extracted from ", bam, " - skipping sample")
      return(NULL)
    }
    write_modcalls(mod_data, modcalls_dir)
    pos_data <- summarize_mod_positions(mod_data)
    write_modpos(pos_data, modpos_dir)

    data.frame(
      sample = label,
      bam_path = bam,
      modcalls_path = modcalls_dir,
      modpos_path = modpos_dir,
      stringsAsFactors = FALSE
    )
  }

  idx <- seq_along(bam_paths)
  result_list <- lapply(idx, process_sample)

  results <- do.call(rbind, result_list)

  if (verbose) message("Pipeline complete.")
  invisible(results)
}
