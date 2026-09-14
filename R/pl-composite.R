#' Plot composite TE methylation profiles
#'
#' Stretches per-element methylation profiles to a uniform TE consensus length
#' via linear interpolation, then stacks and averages them. Produces a 3-panel
#' figure: mean methylation, TE structure + motifs, wiggle profiles.
#'
#' @param bam_paths Character vector of BAM file paths
#' @param segdata_bed Path to BED3+ file with TE intervals
#' @param ref_fasta Path to indexed reference genome FASTA
#' @param teref_fasta Path to TE consensus FASTA (single sequence)
#' @param motif Expected modification motif (e.g., "CG")
#' @param mod Modification type (e.g., "5mC"). Auto-detected if NULL.
#' @param labels Sample labels (default: basename)
#' @param colors Sample colors (default: auto)
#' @param lenfrac Minimum fraction of TE length that must align (default: 0.95)
#'
#' @param meth_thresh Modified threshold (default: 0.8)
#' @param can_thresh Canonical threshold (default: 0.8)
#' @param maxelts Max elements to plot per sample (default: 50)
#' @param minelts Min elements required per sample (default: 5)
#'
#' @param smooth_window_size Window size for smoothing (auto if NULL)
#' @param smooth_func Window function (default: "hanning")
#' @param palette Color palette name (default: "tab10")
#' @param linewidth Line width for wiggle plot (default: 0.8)
#' @param alpha Transparency for wiggle plot (default: 0.25)
#' @param blocks_path Optional BED file for block annotations on TE structure
#'
#' @param width Plot width in inches (default: 16)
#' @param height Plot height in inches (default: 6)
#'
#' @return A ggplot object with attributes \code{width} and \code{height}
#' @seealso [plot_locus()], [run_segmeth()]
#' @export
plot_composite <- function(
  bam_paths, segdata_bed,
  ref_fasta, teref_fasta, motif = "CG", mod = NULL,
  meth_thresh = 0.8, can_thresh = 0.8,
  smooth_window_size = NULL, smooth_func = "hanning",
  lenfrac = 0.95, palette = "tab10",
  labels = NULL, colors = NULL,
  maxelts = 50, minelts = 5,
  linewidth = 0.8, alpha = 0.25,
  width = 16, height = 6,
  blocks_path = NULL
) {
  labels <- labels %||% default_labels(bam_paths)
  n_samples <- length(bam_paths)

  if (is.null(colors)) colors <- palette_colors(palette, length(bam_paths))

  # Read TE consensus sequence
  if (!file.exists(teref_fasta)) stop("TE consensus FASTA not found: ", teref_fasta)
  te_lines <- readLines(teref_fasta)
  te_lines <- te_lines[!grepl("^>", te_lines)]
  te_ref_seq <- paste(te_lines, collapse = "")
  message(sprintf("TE consensus: %d bp", nchar(te_ref_seq)))

  # Open reference genome
  if (!file.exists(paste0(ref_fasta, ".fai"))) {
    Rsamtools::indexFa(ref_fasta)
  }
  ref_fa <- Rsamtools::FaFile(ref_fasta)
  open(ref_fa)
  on.exit(close(ref_fa), add = TRUE)

  # Parse BED intervals using C-based batch parser
  bed_lines <- readLines(segdata_bed, warn = FALSE)
  bed_lines <- bed_lines[!grepl("^#", bed_lines)]
  bed_lines <- bed_lines[nchar(trimws(bed_lines)) > 0]

  bed_df <- parse_bed_lines_cpp(bed_lines, NULL, NULL, NULL)
  if (is.null(bed_df) || nrow(bed_df) == 0) {
    stop("No valid BED intervals found in: ", segdata_bed)
  }
  intervals <- lapply(seq_len(nrow(bed_df)), function(i) {
    strand <- bed_df$strand[i]
    if (!strand %in% c("+", "-")) {
      lab <- bed_df$label[i]
      if (lab %in% c("+", "-")) strand <- lab else strand <- "."
    }
    name <- bed_df$label[i]
    if (is.null(name) || nchar(name) == 0 || name %in% c("+", "-")) {
      name <- paste0(bed_df$chrom[i], ":", bed_df$start[i] - 1L, "-", bed_df$end[i])
    }
    list(
      chrom = bed_df$chrom[i], start = as.integer(bed_df$start[i]),
      end = as.integer(bed_df$end[i]), strand = strand, name = name
    )
  })
  message(sprintf("Loaded %d TE intervals from BED", length(intervals)))

  # Auto-detect mod if not specified
  if (is.null(mod)) {
    sbp <- Rsamtools::ScanBamParam(
      what = c("qname"),
      which = GenomicRanges::GRanges(
        intervals[[1]]$chrom,
        IRanges::IRanges(intervals[[1]]$start, intervals[[1]]$end)
      ),
      tag = mod_tag_fields()
    )
    chunk <- Rsamtools::scanBam(bam_paths[1], param = sbp)[[1]]
    chunk$tag <- coalesce_mod_tags(chunk$tag)
    detected <- detect_mod_names(chunk$tag$MM)
    if (length(detected) == 0) stop("Could not detect modification type. Use --mod.")
    mod <- detected[1]
    message("Auto-detected mod: ", mod)
  }

  motif_size <- nchar(motif)
  target_length <- nchar(te_ref_seq)

  # Collect profiles per sample
  all_profiles <- list() # sample -> list of (coord_meth_pos, meth_profile, elt_info)

  for (s in seq_len(n_samples)) {
    bam <- bam_paths[s]
    sample <- labels[s]
    message(sprintf("[%d/%d] %s", s, n_samples, sample))
    all_profiles[[sample]] <- list()

    # Batch scanBam: all intervals in one call
    iv_chroms <- vapply(intervals, `[[`, character(1), "chrom")
    iv_starts <- vapply(intervals, `[[`, numeric(1),  "start")
    iv_ends   <- vapply(intervals, `[[`, numeric(1),  "end")
    iv_gr <- GenomicRanges::GRanges(
      iv_chroms, IRanges::IRanges(iv_starts, iv_ends)
    )
    sbp <- Rsamtools::ScanBamParam(
      what = c("qname", "flag", "pos", "cigar", "seq"),
      which = iv_gr, tag = mod_tag_fields()
    )
    all_chunks <- Rsamtools::scanBam(bam, param = sbp)
    all_chunks <- lapply(all_chunks, function(x) {
      x$tag <- coalesce_mod_tags(x$tag); x
    })

    # Build per-interval lists
    # as.character(): scanBam returns S4 DNAStringSet, C expects character
    seqs_list   <- lapply(all_chunks, function(x) as.character(x$seq))
    flags_list  <- lapply(all_chunks, `[[`, "flag")
    mm_list     <- lapply(all_chunks, function(x) x$tag$MM)
    ml_list     <- lapply(all_chunks, function(x) x$tag$ML)
    cigars_list <- lapply(all_chunks, `[[`, "cigar")
    refs_list   <- lapply(all_chunks, `[[`, "pos")

    # One C call for all intervals: parse + classify + CIGAR→genomic
    batch <- process_composite_batch(
      seqs_list, flags_list, mm_list, ml_list,
      cigars_list, refs_list,
      iv_starts, iv_ends,
      mod, meth_thresh, can_thresh
    )

    # Per-interval R-side processing (mod-space, smoothing, interpolation)
    for (iv_idx in seq_along(intervals)) {
      iv <- intervals[[iv_idx]]
      meth_df <- batch[[iv_idx]]
      if (is.null(meth_df) || nrow(meth_df) == 0) next
      meth_df$sample <- "composite"

      all_locs <- sort(unique(meth_df$loc_rel))
      elt_length <- max(all_locs) - min(all_locs) + 1
      if (length(all_locs) < 5 || elt_length < 10) next
      if (length(all_locs) / elt_length < lenfrac) next

      mod_map <- build_mod_space_map(all_locs)
      meth_df$orig_loc <- meth_df$loc_rel
      # Windows are counted in called sites (the unit sw_size is in), matching
      # its rank-based slide_window(); the window centres are then
      # mapped back to coordinates by mod_space_lookup() below.
      meth_df$mod_space <- mod_map$mod_space_pos[
        match(meth_df$loc_rel, mod_map$genomic_pos)
      ]

      sw_size <- if (is.null(smooth_window_size)) {
        auto_smooth_window_size(nrow(mod_map))
      } else {
        as.integer(smooth_window_size)
      }
      if (sw_size %% 2 != 0) sw_size <- sw_size + 1

      windowed <- slide_window(meth_df, "composite",
        width = sw_size, step = 2L, loc_col = "mod_space"
      )
      if (length(windowed) < sw_size) next

      smoothed_meth <- smooth_np(as.numeric(windowed), sw_size, smooth_func)

      cpg_keys <- as.integer(names(windowed))
      coord_meth_pos <- mod_space_lookup(
        mod_map$mod_space_pos, mod_map$genomic_pos, cpg_keys
      )
      keep <- !is.na(coord_meth_pos)
      coord_meth_pos <- coord_meth_pos[keep]
      meth_profile <- smoothed_meth[keep]

      if (length(coord_meth_pos) < 3) next

      ip <- stats::approx(
        coord_meth_pos, meth_profile,
        xout = seq(1, elt_length, length.out = target_length),
        rule = 2
      )

      if (!is.null(iv$strand) && iv$strand == "-") {
        ip$y <- rev(ip$y)
      }

      elt_info <- paste(iv$chrom, iv$start, iv$end, iv$strand, sep = "_")
      all_profiles[[sample]][[length(all_profiles[[sample]]) + 1]] <- list(
        coord_meth_pos = ip$x,
        meth_profile   = ip$y,
        elt_info       = elt_info
      )
    }

    n_elts <- length(all_profiles[[sample]])
    message(sprintf("  %d usable elements", n_elts))
    if (n_elts < minelts) {
      warning(sprintf(
        "%s: fewer than --minelts (%d) usable elements (%d)", sample, minelts, n_elts
      ))
    }
  }

  mod_start <- 1
  mod_end <- nchar(te_ref_seq)
  n_elts_max <- maxelts

  # Mean plot data — two-pass pre-allocation to avoid O(n²) vector growth
  total_n <- 0L
  for (sample in names(all_profiles)) {
    for (prof in all_profiles[[sample]]) {
      total_n <- total_n + length(prof$coord_meth_pos)
    }
  }
  coord_vec <- numeric(total_n)
  meth_vec <- numeric(total_n)
  sample_vec <- character(total_n)
  idx <- 1L
  for (sample in names(all_profiles)) {
    for (prof in all_profiles[[sample]]) {
      n <- length(prof$coord_meth_pos)
      coord_vec[idx:(idx + n - 1L)] <- prof$coord_meth_pos
      meth_vec[idx:(idx + n - 1L)] <- prof$meth_profile
      sample_vec[idx:(idx + n - 1L)] <- sample
      idx <- idx + n
    }
  }
  mean_df <- data.frame(
    coord = coord_vec, meth = meth_vec, sample = sample_vec,
    stringsAsFactors = FALSE
  )

  # Wiggle plot data — pre-allocate list to avoid incremental growth
  n_wiggle <- 0L
  for (sample in names(all_profiles)) {
    n_prof <- length(all_profiles[[sample]])
    n_wiggle <- n_wiggle + min(n_prof, n_elts_max)
  }
  wiggle_lines <- vector("list", n_wiggle)
  # Deterministic subsample without polluting the user's global RNG state
  if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    rs <- .GlobalEnv$.Random.seed
    on.exit(.GlobalEnv$.Random.seed <- rs, add = TRUE)
  }
  set.seed(42)
  wi <- 1L
  for (sample in names(all_profiles)) {
    profiles <- all_profiles[[sample]]
    if (length(profiles) > n_elts_max) {
      profiles <- sample(profiles, n_elts_max)
    }
    for (prof in profiles) {
      wiggle_lines[[wi]] <- data.frame(
        coord = prof$coord_meth_pos,
        meth = prof$meth_profile,
        sample = sample,
        group = paste(sample, wi, sep = "_"),
        color = colors[match(sample, names(all_profiles))],
        stringsAsFactors = FALSE
      )
      wi <- wi + 1L
    }
  }
  wiggle_df <- if (n_wiggle > 0L) {
    do.call(rbind, wiggle_lines)
  } else {
    data.frame(
      coord = numeric(0), meth = numeric(0), sample = character(0),
      group = character(0), color = character(0)
    )
  }

  # Motif site positions in TE consensus — use C for speed
  motif_sites <- find_motif_sites(te_ref_seq, motif)

  # Layout: mean (ratio 3), structure (1), wiggles (8)
  unit_h <- 0.5
  y0 <- 0
  y1_mean <- 3 * unit_h
  y1_struct <- y1_mean + unit_h
  y1_wig <- y1_struct + 8 * unit_h
  total_h <- y1_wig

  L <- list()

  # Panel 0: Mean methylation
  if (nrow(mean_df) > 0) {
    L[[length(L) + 1]] <- ggplot2::annotate("rect",
      xmin = mod_start, xmax = mod_end,
      ymin = y0, ymax = y1_mean, fill = NA, color = "#CCCCCC", linewidth = 0.3
    )
    for (samp in unique(mean_df$sample)) {
      sd <- mean_df[mean_df$sample == samp, , drop = FALSE]
      if (nrow(sd) > 1) {
        L[[length(L) + 1]] <- ggplot2::geom_smooth(
          data = sd, ggplot2::aes(
            x = .data$coord, y = .data$meth * y1_mean,
            color = .data$sample
          ),
          method = "loess", se = TRUE, linewidth = 1.2, span = 0.5
        )
      }
    }
    # (ylim folded into scale_y_continuous to avoid a duplicate y-scale warning)
  }

  # Panel 1: TE structure
  struct_y <- y1_mean
  L[[length(L) + 1]] <- ggplot2::annotate("rect",
    xmin = mod_start, xmax = mod_end,
    ymin = struct_y, ymax = struct_y + unit_h,
    fill = "#cfcfcf", color = "#555555", linewidth = 0.3
  )

  # Block annotations
  if (!is.null(blocks_path) && file.exists(blocks_path)) {
    blocks <- read.table(blocks_path,
      header = FALSE, stringsAsFactors = FALSE,
      comment.char = "#"
    )
    if (ncol(blocks) >= 4) {
      for (bi in seq_len(nrow(blocks))) {
        b_start <- blocks[bi, 1]
        b_end <- blocks[bi, 2]
        b_col <- if (ncol(blocks) >= 4) blocks[bi, 4] else "#FF4500"
        if (is.numeric(b_start) && is.numeric(b_end)) {
          L[[length(L) + 1]] <- ggplot2::annotate("rect",
            xmin = b_start, xmax = b_end,
            ymin = struct_y, ymax = struct_y + unit_h,
            fill = b_col, color = NA, alpha = 0.7
          )
        }
      }
    }
  }

  # Motif site markers
  if (length(motif_sites) > 0) {
    L[[length(L) + 1]] <- ggplot2::annotate("segment",
      x = motif_sites, xend = motif_sites,
      y = struct_y, yend = struct_y + unit_h,
      color = "#FF4500", alpha = 0.5, linewidth = 0.5
    )
  }

  # Panel 2: Wiggle profiles
  if (nrow(wiggle_df) > 0) {
    wig_y_base <- y1_struct
    wig_y_range <- y1_wig - y1_struct
    wiggle_df$yplot <- wig_y_base + wiggle_df$meth * wig_y_range

    L[[length(L) + 1]] <- ggplot2::geom_line(
      data = wiggle_df,
      ggplot2::aes(
        x = .data$coord, y = .data$yplot,
        group = .data$group, color = I(.data$color)
      ),
      linewidth = linewidth, alpha = alpha
    )

    L[[length(L) + 1]] <- ggplot2::annotate("rect",
      xmin = mod_start, xmax = mod_end,
      ymin = wig_y_base, ymax = y1_wig,
      fill = NA, color = "#CCCCCC", linewidth = 0.3
    )
  }

  # Legend
  L[[length(L) + 1]] <- ggplot2::scale_color_manual(
    values = setNames(colors, labels), name = NULL
  )

  p <- ggplot2::ggplot() +
    L +
    ggplot2::scale_x_continuous(
      limits = c(mod_start, mod_end), expand = c(0, 0.02)
    ) +
    ggplot2::scale_y_continuous(limits = c(0, total_h + 0.5), expand = c(0, 0)) +
    ggplot2::labs(x = "Consensus position", y = NULL) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      legend.position = "bottom",
      legend.title = ggplot2::element_blank()
    )

  attr(p, "width") <- width
  attr(p, "height") <- height
  p
}


