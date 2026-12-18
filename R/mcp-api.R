# Every callable is reviewed here; neither exported names nor client strings grant execution.
# GG_MOD_MCP_API_TOOLS trims the flat layer for clients that only need the
# curated tools: "none" drops every ggmod_api_* tool, otherwise a
# comma-separated allow-list exposes just those names. Unset or "all" keeps
# the full reviewed list (the default, and what clients see today).
mcp_api_names <- function() {
  sel <- Sys.getenv("GG_MOD_MCP_API_TOOLS", "all")
  all <- c("ai_complete", "annotate_regions", "annotation_path", "arrange_plots", "as_regions",
    "assign_region_genes", "auto_mod_space", "auto_smooth_window_size", "bigwig_chroms",
    "build_mod_space_link_data", "build_mod_space_map", "calculate_bam_coverage",
    "clear_bedmethyl_cache", "clear_extract_cache", "combine_mod_data", "create_frequency_data",
    "custom_mod_plot", "dmr_test", "enrich_features", "enrich_go", "enrich_great", "enrich_kegg",
    "expand_motif", "generate_window", "install_annotation", "interpret_enrichment",
    "ks_test_meth", "ks_test_segmeth", "layer_bed_annotations", "layer_coverage",
    "layer_frequency_track", "layer_gene_model", "layer_mod_link", "layer_mod_marks",
    "layer_raw_probability", "layer_read_segments", "layer_smoothed_frequency",
    "layer_smoothed_heatmap", "list_annotations", "load_gtf_genes", "mask_meth_frac",
    "methylation_entropy", "mod_frame_x", "mod_to_genomic", "new_regions", "pack_bed_annotations",
    "panel_coverage", "panel_genes", "panel_mod_freq", "panel_mod_link", "panel_raw_prob",
    "panel_reads", "panel_smooth", "plan_analysis", "plot_annotation_bar", "plot_bed",
    "plot_bigwig", "plot_bigwig_grid", "plot_circos", "plot_circos_bigwig", "plot_composite",
    "plot_cooccurrence", "plot_correlation", "plot_dmr_volcano", "plot_enrich_barplot",
    "plot_enrich_dotplot", "plot_enrich_genes", "plot_enrich_lollipop", "plot_enrichment",
    "plot_genome_track", "plot_haplotype", "plot_link", "plot_locus", "plot_locus_6ma",
    "plot_locus_dna", "plot_locus_rna", "plot_metagene", "plot_metagene_genes",
    "plot_metagene_heatmap", "plot_dmr_heatmap", "plot_meth_heatmap", "plot_meth_scatter",
    "plot_mod_composition", "plot_mod_density",
    "plot_mod_frequency", "plot_mod_landscape", "plot_motif", "plot_multiomics", "plot_scatter",
    "plot_scoredist", "plot_segplot", "plot_summary_composite", "prepare_per_read_data",
    "print_annotations", "read_ag_bam", "read_bed_annotations", "read_bedmethyl", "read_bigwig",
    "read_ct_bam", "read_cytoband", "read_expr_matrix", "read_mod_bam", "read_modcalls",
    "read_modkit_dmr", "read_modkit_extract", "read_modkit_segments", "read_modpos",
    "read_rna_bam", "remove_annotation", "resolve_motif", "run_pipeline", "run_segmeth",
    "save_plot", "slide_window", "smooth_np", "subsample_mod_space", "summarize_mod_positions",
    "summarize_read_mods", "summarize_region_features", "theme_chrom", "theme_ggmod",
    "theme_nanopre", "theme_track", "to_mod_space", "write_modcalls", "write_modpos",
    "write_segmeth", "write_wgmeth")
  if (identical(sel, "all") || !nzchar(sel)) return(all)
  if (identical(sel, "none")) return(character(0))
  keep <- trimws(strsplit(sel, ",", fixed = TRUE)[[1]])
  keep <- keep[nzchar(keep)]
  unknown <- setdiff(keep, all)
  if (length(unknown))
    mcp_log("warning: GG_MOD_MCP_API_TOOLS ignores unknown names: ",
            paste(unknown, collapse = ", "))
  intersect(all, keep)
}

mcp_api_exclusions <- function() {
  list(ggMod_cli = "CLI launcher; use the corresponding MCP tools directly",
    run_webui = "interactive Shiny server; launch separately",
    run_mcp_server = "transport entry point; cannot nest a protocol server in a tool",
    ggmod_agent = "client-side tool loop; the MCP client is the agent",
    ggmod_ai_setup = "writes local credential files; not part of the tool surface")
}

mcp_api_formals <- function(name) {
  f <- formals(get(name, envir = asNamespace("ggMod"), inherits = FALSE))
  # Explicit forwarding maps expose current parameters, never arbitrary dots.
  parent <- switch(name, plot_locus_dna = "plot_locus", plot_locus_rna = "plot_locus",
    plot_locus_6ma = "plot_locus", plot_bigwig_grid = "plot_bigwig",
    plot_multiomics = "plot_locus", NULL)
  if (!is.null(parent)) {
    more <- formals(get(parent, asNamespace("ggMod")))
    f <- c(f, more[setdiff(names(more), names(f))])
  }
  f <- f[!names(f) %in% c("...", ".return_panels")]
  if (name == "combine_mod_data") f["items"] <- list(quote(expr = ))
  if (name == "theme_ggmod") f["elements"] <- list(NULL)
  if (name == "custom_mod_plot") {
    f <- c(f, list(max_reads = NULL, sample_label = "sample", mod_colors = NULL,
      read_color = NULL, read_linewidth = NULL, read_line_alpha = NULL,
      shape = NULL, mod_size = NULL, mod_alpha = NULL))
  }
  if (name == "save_plot") {
    for (n in c("width", "height", "dpi", "units", "bg", "limitsize", "scale"))
      f[n] <- list(NULL)
  }
  if (name == "plot_enrichment") {
    for (target in c("enrich_go", "enrich_kegg", "enrich_great")) {
      more <- formals(get(target, asNamespace("ggMod")))
      keys <- setdiff(names(more), c(names(f), "targets", "universe", "regions"))
      f <- c(f, more[keys])
    }
  }
  f
}

.mcp_api_cache <- new.env(parent = emptyenv())
.mcp_object_registry <- new.env(parent = emptyenv())

mcp_api_help <- function(name) {
  if (!exists("help", .mcp_api_cache, inherits = FALSE)) {
    text <- function(x) trimws(gsub("[[:space:]]+", " ", paste(unlist(x), collapse = "")))
    tags <- function(x) vapply(x, function(node) attr(node, "Rd_tag") %||% "", "")
    help <- list()
    db <- tryCatch(tools::Rd_db("ggMod"), error = function(e) {
      # devtools::load_all() puts the source tree on .libPaths, so
      # find.package("ggMod") resolves there and has no compiled help;
      # retry against the installed copy so tests describe what production
      # serves. A genuinely broken install degrades to name-only tool
      # descriptions instead of taking the whole registry down with it.
      libs <- Filter(function(l)
        file.exists(file.path(l, "ggMod", "help", "ggMod.rdb")), .libPaths())
      if (!length(libs)) {
        mcp_log("warning: Rd_db('ggMod') unavailable (", conditionMessage(e),
          "); api tool descriptions degrade to names")
        return(NULL)
      }
      tryCatch(tools::Rd_db("ggMod", lib.loc = libs[[1]]), error = function(e) NULL)
    })
    if (!is.null(db)) {
      for (rd in db) {
        tag <- tags(rd)
        aliases <- vapply(rd[tag == "\\alias"], text, "")
        title <- text(rd[tag == "\\title"])
        description <- text(rd[tag == "\\description"])
        params <- list()
        for (block in rd[tag == "\\arguments"]) {
          for (item in block[tags(block) == "\\item"]) {
            keys <- trimws(strsplit(text(item[[1]]), ",", fixed = TRUE)[[1]])
            for (key in keys) params[[key]] <- text(item[[2]])
          }
        }
        for (alias in aliases) help[[alias]] <- list(title = title,
          description = description, parameters = params)
      }
    }
    .mcp_api_cache$help <- help
  }
  .mcp_api_cache$help[[name]] %||% list()
}

mcp_api_schema <- function(name) {
  f <- mcp_api_formals(name)
  help <- mcp_api_help(name)
  parent <- switch(name, plot_locus_dna = "plot_locus", plot_locus_rna = "plot_locus",
    plot_locus_6ma = "plot_locus", plot_bigwig_grid = "plot_bigwig",
    plot_multiomics = "plot_locus", NULL)
  if (!is.null(parent)) help$parameters <- utils::modifyList(
    mcp_api_help(parent)$parameters %||% list(), help$parameters %||% list())
  body_text <- paste(gsub("[[:space:]]+", "", deparse(body(get(name, asNamespace("ggMod"))))),
    collapse = "")
  props <- lapply(names(f), function(n) {
    desc <- paste0(help$parameters[[n]] %||% paste0("R argument `", n, "` of ggMod::", name),
      " Complex values: {$handle: id}, {$table: columns}, {$matrix: rows}.")
    if (identical(f[[n]], quote(expr = ))) return(list(description =
      paste0("Required. ", desc)))
    v <- f[[n]]
    if (is.call(v) && identical(v[[1]], quote(c)) && length(v) > 1L &&
        all(vapply(as.list(v)[-1], is.character, logical(1))) &&
        grepl(paste0("match[.]arg[(]", n, "[),]"), body_text))
      return(mcp_schema_str(desc, unlist(as.list(v)[-1])))
    if (n %in% c("meth_thresh", "can_thresh")) {
      scalar <- mcp_schema_num(desc, 0, 1)
      named <- mcp_schema_required(list(`$named` = list(type = "object",
        additionalProperties = mcp_schema_num("per-modification threshold", 0, 1))),
        list("$named"))
      return(list(description = desc, anyOf = list(scalar, named)))
    }
    if (grepl("(^|_)alpha$", n) && n != "sample_alpha")
      return(mcp_schema_num(desc, 0, 1))
    if (n == "max_reads") return(mcp_schema_int(desc, 1, mcp_limits()$max_reads))
    if (n == "min_mapq") return(mcp_schema_int(desc, 0, 255))
    if (n %in% c("width", "height") && startsWith(name, "plot_"))
      return(mcp_schema_num(desc, 0.1, 100))
    if (n == "timeout_sec") return(mcp_schema_num(desc, 1, 86400))
    if (n == "k" && name == "methylation_entropy") return(mcp_schema_int(desc, 2, 16))
    if (is.logical(v) && length(v) == 1L && !is.na(v)) return(mcp_schema_bool(desc, v))
    if (is.numeric(v) && length(v) == 1L && is.finite(v)) return(mcp_schema_num(desc, dflt = v))
    if (is.character(v) && length(v) == 1L) return(list(description = desc))
    list(description = desc)
  })
  names(props) <- names(f)
  required <- names(f)[vapply(f, function(v) identical(v, quote(expr = )), logical(1))]
  # Inherited defaults must not make alias-only optional parameters mandatory.
  if (name %in% c("plot_locus_dna", "plot_locus_rna")) required <- character()
  mcp_schema_required(props, as.list(required))
}

mcp_api_tools <- function() {
  if (!exists("tools", .mcp_api_cache, inherits = FALSE)) {
    .mcp_api_cache$tools <- lapply(mcp_api_names(), function(name) {
      force(name)
      list(name = paste0("ggmod_api_", name),
        description = paste0(mcp_api_help(name)$title %||% name, ". Full R API: ggMod::", name,
          "(). Uses the exact R argument names; accepts server object handles and inline ",
          "tables/matrices. Returns a reusable handle plus plot/table/text artifacts. ",
          "No R expressions or arbitrary function names are evaluated."),
        inputSchema = mcp_api_schema(name),
        annotations = list(readOnlyHint = FALSE,
          destructiveHint = name %in% c("install_annotation", "remove_annotation",
            "clear_bedmethyl_cache", "clear_extract_cache"), idempotentHint = FALSE,
          openWorldHint = name %in% c("ai_complete", "interpret_enrichment", "plan_analysis",
            "install_annotation", "annotation_path", "enrich_go", "enrich_kegg", "enrich_great")),
        handler = function(args, session) mcp_api_call(name, args, session))
    })
  }
  c(.mcp_api_cache$tools, list(mcp_tool_compose(), mcp_tool_object_info()))
}

mcp_object_put <- function(value, session) {
  if (length(ls(.mcp_object_registry)) >= mcp_limits()$max_handles)
    mcp_bad("object handle limit reached; release unused handles with ggmod_object_info")
  path <- mcp_next_path(session, "object", "rds")
  saveRDS(value, path)
  if (file.size(path) > mcp_limits()$max_artifact_bytes) {
    unlink(path)
    mcp_bad("object exceeds max_artifact_bytes")
  }
  id <- basename(tempfile("obj-"))
  assign(id, list(path = path, session = mcp_realpath(session$dir),
    class = as.list(class(value))), .mcp_object_registry)
  id
}

mcp_object_entry <- function(id, session) {
  if (!is.character(id) || length(id) != 1L ||
      !exists(id, .mcp_object_registry, inherits = FALSE)) mcp_bad("unknown object handle")
  entry <- get(id, .mcp_object_registry, inherits = FALSE)
  if (!identical(entry$session, mcp_realpath(session$dir)))
    mcp_denied("object handle belongs to another session")
  mcp_check_input_path(entry$path, "server object")
  entry
}

mcp_decode_value <- function(value, session, depth = 0L) {
  if (depth > 30L) mcp_bad("argument nesting exceeds 30 levels")
  if (is.character(value) && length(value) == 1L)
    return(mcp_arg_maybe_decode(value, "argument", strict = FALSE))
  if (!is.list(value)) return(value)
  if ("$handle" %in% names(value)) {
    if (length(value) != 1L) mcp_bad("$handle cannot be combined with other fields")
    return(readRDS(mcp_object_entry(value[["$handle"]], session)$path))
  }
  if ("$table" %in% names(value)) {
    cols <- value[["$table"]]
    if (!is.list(cols) || is.null(names(cols))) mcp_bad("$table must contain named columns")
    cols <- lapply(cols, function(x) {
      if (is.list(x)) unlist(lapply(x, function(v) if (is.null(v)) NA else v)) else x
    })
    if (length(unique(lengths(cols))) > 1L) mcp_bad("$table columns must have equal lengths")
    return(as.data.frame(cols, stringsAsFactors = FALSE, check.names = FALSE))
  }
  if ("$matrix" %in% names(value)) {
    rows <- value[["$matrix"]]
    if (!is.list(rows) || length(unique(lengths(rows))) > 1L)
      mcp_bad("$matrix must be an array of equally sized rows")
    mat <- do.call(rbind, lapply(rows, unlist))
    if (!is.null(value$row_names)) rownames(mat) <- unlist(value$row_names)
    if (!is.null(value$column_names)) colnames(mat) <- unlist(value$column_names)
    return(mat)
  }
  if ("$named" %in% names(value)) return(unlist(value[["$named"]]))
  out <- lapply(value, mcp_decode_value, session = session, depth = depth + 1L)
  # JSON arrays of primitives map to R vectors; nested arrays/objects remain lists.
  if (is.null(names(value)) && length(out) &&
      all(vapply(out, function(x) is.atomic(x) && length(x) == 1L, logical(1))))
    return(unlist(out, use.names = FALSE))
  out
}

mcp_annotation_policy <- function() {
  mcp_check_output_path(annotation_cache_dir(), "annotation cache", overwrite = TRUE)
  invisible(NULL)
}

mcp_validate_request_paths <- function(args, api = NULL) {
  # These arguments are paths by API contract, including nested browser configs.
  inputs <- c("bams", "ctbams", "agbams", "bam", "bam_path", "bam_paths", "bam_files",
    "ctbam_files", "agbam_files", "coverage_bams", "bw_file", "bw_files", "gtf_file",
    "bed_file", "bed_files", "link_files", "motif_files", "vcf_file", "ref_fasta",
    "teref_fasta", "cytoband_file", "cpg_file", "blocks_path", "intervals_bed", "segdata_bed",
    "modcalls_dir", "extract_files", "extract_file", "bedmethyl_files", "bedmethyl_file",
    "query_tsv", "background_tsv", "segmeth_tsv", "annotated_tsv", "regions_bed",
    "feature_enrichment_tsv", "gene_assignment_tsv", "go_tsv", "kegg_tsv", "great_tsv",
    "dmr_tsv", "ht_matrix", "path")
  outputs <- c("output", "output_path", "output_dir", "meth_smooth_csv", "file")
  if (!is.null(api) && api %in% c("write_modcalls", "write_modpos")) {
    inputs <- setdiff(inputs, "path")
    outputs <- c(outputs, "path")
  }
  if (!is.null(api)) {
    if (api == "as_regions") inputs <- c(inputs, "x")
    if (api %in% c("annotate_regions", "assign_region_genes", "enrich_great", "plot_enrichment"))
      inputs <- c(inputs, "regions", "background")
    if (api == "plot_metagene_heatmap") inputs <- c(inputs, "mod_data")
  }
  for (n in names(args)) {
    v <- args[[n]]
    if (is.null(v)) next
    if (n %in% inputs && (is.character(v) || is.list(v) && is.null(names(v)))) {
      paths <- unlist(v)
      if (length(paths) > mcp_limits()$max_files) mcp_bad("too many input files")
      for (p in paths) if (is.character(p)) mcp_check_input_path(p, n)
    }
    if (n %in% outputs && is.character(v)) {
      if (identical(n, "meth_smooth_csv") && identical(v, "auto"))
        mcp_bad("use an explicit meth_smooth_csv output path in MCP")
      mcp_check_output_path(v, n)
    }
    if (n %in% c("bw_args", "locus_args") && is.list(v))
      mcp_validate_request_paths(v)
  }
  invisible(NULL)
}

mcp_api_call <- function(name, args, session) {
  # This check remains local even when called without the protocol registry.
  if (!name %in% mcp_api_names()) mcp_denied("function is not in the MCP API allow-list")
  mcp_validate_schema(args, mcp_api_schema(name))
  args <- lapply(args, mcp_decode_value, session = session)
  mcp_validate_request_paths(args, name)
  if (name %in% c("install_annotation", "remove_annotation", "annotation_path")) {
    passthrough <- name == "annotation_path" && !is.null(args$genome) &&
      file.exists(args$genome)
    if (passthrough) args$genome <- mcp_check_input_path(args$genome, "annotation")
    if (name != "annotation_path" || isTRUE(args$install)) mcp_annotation_policy()
    if (!passthrough && !is.null(args$genome) && grepl("[/\\\\]", args$genome))
      mcp_bad("genome must be an annotation ID")
  }
  # No API can turn a file path or a JSON string into an R expression.
  if (name == "plan_analysis" && is.null(args$ai)) args$ai <- FALSE
  if (name == "custom_mod_plot") args$sample_label <- args$sample_label %||% "sample"
  if (name == "plan_analysis" && !is.null(args$inventory)) {
    for (entry in as.list(args$inventory)) {
      p <- if (is.list(entry)) entry$path else entry
      if (is.character(p)) mcp_check_input_path(p, "inventory path")
    }
  }
  mcp_validate_nested_regions(args)
  for (pair in list(c("start", "end"), c("region_start", "region_end"))) {
    if (all(pair %in% names(args)) && all(lengths(args[pair]) == 1L)) {
      coord <- unlist(args[pair])
      if (!is.numeric(coord) || any(!is.finite(coord)) || any(coord != floor(coord)))
        mcp_bad("genomic coordinates must be finite integers")
      if (coord[1] < 1 || coord[2] < coord[1] ||
          coord[2] - coord[1] + 1 > mcp_limits()$max_region_span)
        mcp_bad("genomic coordinates are invalid or exceed max_region_span")
    }
  }
  f <- mcp_api_formals(name)
  if ("max_reads" %in% names(f)) {
    args$max_reads <- mcp_arg_int_opt(args, "max_reads", 1, mcp_limits()$max_reads) %||%
      mcp_limits()$max_reads
  }
  if (name == "plot_scoredist")
    args$n_sample <- mcp_arg_int_opt(args, "n_sample", 1, mcp_limits()$max_reads) %||%
      mcp_limits()$max_reads
  if (name == "run_segmeth") {
    con <- gzfile(args$intervals_bed, "rt")
    count <- tryCatch(length(readLines(con, n = mcp_limits()$max_interval_rows + 1L,
      warn = FALSE)), finally = close(con))
    if (count > mcp_limits()$max_interval_rows) mcp_bad("BED exceeds max_interval_rows")
  }
  if (name == "run_pipeline") {
    args$output_dir <- args$output_dir %||% mcp_next_path(session, "pipeline", "dir")
    if (any(grepl("[/\\\\]", args$labels %||% character())))
      mcp_bad("pipeline labels cannot contain path separators")
  }
  if (name == "combine_mod_data") {
    items <- args$items
    if (!is.list(items) || !length(items)) mcp_bad("items must be a non-empty array of datasets")
    args$items <- NULL
    args <- c(items, args)
  }
  if (name == "plot_multiomics") {
    args$locus_args <- args$locus_args %||% list()
    args$locus_args$max_reads <- mcp_arg_int_opt(args$locus_args, "max_reads", 1,
      mcp_limits()$max_reads) %||% args$max_reads %||% mcp_limits()$max_reads
    args$max_reads <- NULL
  }
  if (name == "theme_ggmod" && !is.null(args$elements)) {
    elements <- args$elements
    if (!is.list(elements) || is.null(names(elements))) mcp_bad("elements must be named")
    elements <- lapply(elements, function(x) {
      if (!is.list(x) || is.null(x[["$element"]])) return(x)
      type <- x[["$element"]]
      factories <- list(text = ggplot2::element_text, line = ggplot2::element_line,
        rect = ggplot2::element_rect, blank = ggplot2::element_blank)
      if (!is.character(type) || length(type) != 1L || !type %in% names(factories))
        mcp_bad("unknown theme element type")
      x[["$element"]] <- NULL
      allowed <- setdiff(names(formals(factories[[type]])), "...")
      if (length(setdiff(names(x), allowed))) mcp_bad("unknown theme element parameter")
      do.call(factories[[type]], x)
    })
    if (any(names(elements) %in% names(args))) mcp_bad("theme elements duplicate base parameters")
    args$elements <- NULL
    args <- c(args, elements)
  }
  for (n in intersect(names(args), c("bw_args", "locus_args"))) {
    target <- if (n == "bw_args") "plot_bigwig" else "plot_locus"
    unknown <- setdiff(names(args[[n]]), names(mcp_api_formals(target)))
    if (length(unknown)) mcp_bad(paste0("unknown ", n, " argument: ",
      paste(unknown, collapse = ", ")))
  }
  pw <- mcp_with_captured_warnings(function() {
    value <- do.call(get(name, asNamespace("ggMod"), inherits = FALSE), args)
    if (name == "annotation_path" && !is.null(value)) value <- mcp_check_input_path(value)
    value
  })
  out <- mcp_api_result(pw$value, name, session, pw$warnings)
  for (n in intersect(names(args), c("output", "output_path", "output_dir", "file", "path"))) {
    if (n == "path" && !name %in% c("write_modcalls", "write_modpos")) next
    p <- args[[n]]
    if (is.character(p) && length(p) == 1L && file.exists(p)) {
      entry <- mcp_artifact_entry(mcp_check_input_path(p), paste0(name, " output"))
      out$structuredContent$artifacts <- c(out$structuredContent$artifacts, list(entry))
    }
  }
  mcp_result_ok(out$content[-length(out$content)], out$structuredContent)
}

mcp_api_result <- function(value, name, session, warnings = character()) {
  id <- mcp_object_put(value, session)
  metadata <- list(api = name, handle = id, class = as.list(class(value)))
  artifacts <- list()
  content <- list()
  kind <- "summary"
  if (inherits(value, "ggplot") || inherits(value, "patchwork")) {
    kind <- "plot"
    art <- mcp_save_plot_artifact(session, value, name)
    artifacts <- list(art$entry)
    content <- art$content
  } else if (is.data.frame(value) || is.matrix(value)) {
    kind <- "table"
    tab <- as.data.frame(value)
    art <- mcp_save_table_artifact(session, tab, name)
    artifacts <- list(art$entry)
    metadata$preview <- art$preview
    metadata$n_rows <- nrow(tab)
  } else if (inherits(value, "ggMod_plan") || inherits(value, "ggMod_interpretation")) {
    kind <- "markdown"
    text <- attr(value, "md") %||% paste(utils::capture.output(print(value)), collapse = "\n")
    art <- mcp_save_text_artifact(session, text, name)
    artifacts <- list(art$entry)
    content <- list(mcp_text_content(art$inline))
  } else if (is.character(value) && length(value) == 1L && nchar(value) > 2000L) {
    kind <- "markdown"
    art <- mcp_save_text_artifact(session, value, name, "txt")
    artifacts <- list(art$entry)
    content <- list(mcp_text_content(art$inline))
  } else if (is.atomic(value) && length(value) <= 200L) {
    metadata$value <- as.list(value)
  } else if (is.atomic(value)) {
    kind <- "table"
    tab <- data.frame(value = unname(value))
    if (!is.null(names(value))) tab$name <- names(value)
    art <- mcp_save_table_artifact(session, tab, name)
    artifacts <- list(art$entry)
    metadata$preview <- art$preview
    metadata$n_rows <- nrow(tab)
  } else if (is.list(value)) {
    metadata$members <- as.list(names(value))
  }
  text <- paste0(name, " completed; object handle: ", id)
  if (!length(content)) content <- list(mcp_text_content(text))
  mcp_result_ok(content, mcp_manifest(kind, text, artifacts, warnings, metadata))
}

mcp_tool_compose <- function() {
  list(name = "ggmod_compose", description = paste0(
    "Add server-created layer/theme handles to a plot handle in order. ",
    "Use ggmod_api_custom_mod_plot, ggmod_api_layer_* and ggmod_api_theme_* first."),
    inputSchema = mcp_schema_required(list(plot = mcp_schema_str("plot handle"),
      components = mcp_schema_str_array("layer/theme handles in application order")),
      list("plot", "components")),
    handler = function(args, session) {
      p <- readRDS(mcp_object_entry(args$plot, session)$path)
      if (!inherits(p, "ggplot")) mcp_bad("plot must reference a ggplot object")
      for (id in unlist(args$components)) {
        layer <- readRDS(mcp_object_entry(id, session)$path)
        if (!(inherits(layer, "Layer") || inherits(layer, "theme") ||
              is.list(layer) && !inherits(layer, "data.frame")))
          mcp_bad("components must reference layers, layer lists or themes")
        p <- p + layer
      }
      mcp_api_result(p, "compose", session)
    })
}

mcp_tool_object_info <- function() {
  list(name = "ggmod_object_info", description = paste0(
    "Inspect a server object handle, select a named list member (returns a new handle), ",
    "or release it. Handles last for this server session; they never accept client RDS paths."),
    inputSchema = mcp_schema_required(list(handle = mcp_schema_str("object handle"),
      member = mcp_schema_str("optional named list member"),
      index = mcp_schema_int("optional 1-based list/vector element index", 1),
      release = mcp_schema_bool("delete this handle and its stored object", FALSE)),
      list("handle")),
    handler = function(args, session) {
      e <- mcp_object_entry(args$handle, session)
      if (isTRUE(args$release)) {
        unlink(e$path)
        rm(list = args$handle, envir = .mcp_object_registry)
        return(mcp_result_ok(list(mcp_text_content("object released")),
          mcp_manifest("summary", "object released")))
      }
      v <- readRDS(e$path)
      if (!is.null(args$index)) {
        if (!is.null(args$member)) mcp_bad("use either member or index")
        if (args$index > length(v)) mcp_bad("object index is out of bounds")
        return(mcp_api_result(v[[args$index]], "element", session))
      }
      if (!is.null(args$member)) {
        if (!is.list(v) || !args$member %in% names(v)) mcp_bad("unknown list member")
        return(mcp_api_result(v[[args$member]], "member", session))
      }
      m <- mcp_manifest("summary", "object metadata", metadata = list(
        handle = args$handle, class = e$class, names = as.list(names(v)),
        length = length(v), size_bytes = file.size(e$path), dimensions = as.list(dim(v))))
      mcp_result_ok(list(mcp_text_content(m$data)), m)
    })
}
