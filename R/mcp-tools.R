# MCP tool handlers. Each mcp_tool_* builds the registry entry (name,
# description, inputSchema) and the handler(args, session) that validates,
# calls one exported ggMod function and normalises output into the manifest.
# Input schemas document the controlled subset - anything not in the schema
# is not callable through MCP.

# P0: capabilities ----------------------------------------------------------

mcp_tool_capabilities <- function() {
  list(
    name = "ggmod_capabilities",
    description = paste0(
      "ggMod server capabilities: version, available tools, supported input ",
      "file types, resource limits and output kinds. Call this first to ",
      "discover what the server can do."),
    inputSchema = mcp_schema_required(list(), list()),
    handler = function(args, session) {
      lim <- mcp_limits()
      m <- mcp_manifest("summary",
        data = paste0("ggMod MCP ", as.character(utils::packageVersion("ggMod")),
                      ": ", length(mcp_registry()), " tools"),
        metadata = list(
          version = as.character(utils::packageVersion("ggMod")),
          tools = vapply(mcp_registry(), function(t) t$name, character(1)),
          input_types = c("bam", "bam_index", "bigwig", "gtf", "bed", "vcf",
                          "fasta", "bedmethyl", "modkit_extract",
                          "modcalls_dir", "modpos_dir"),
          output_kinds = c("plot", "table", "markdown", "plan", "summary"),
          limits = as.list(lim),
          path_policy = list(
            roots_env = "GG_MOD_MCP_ROOTS",
            description = if (is.null(mcp_roots()))
              "all local paths allowed" else
              paste("inputs and outputs must resolve under:",
                    paste(mcp_roots(), collapse = ":"))),
          ai = list(
            provider_env = "GG_MOD_AI_PROVIDER",
            needs_key = !nzchar(Sys.getenv("GG_MOD_AI_API_KEY")) &&
              !nzchar(Sys.getenv("ANTHROPIC_API_KEY")) &&
              !nzchar(Sys.getenv("OPENAI_API_KEY")))))
      mcp_result_ok(list(mcp_text_content(m$data)), m)
    })
}

# P0: inspect inputs --------------------------------------------------------

mcp_tool_inspect_inputs <- function() {
  list(
    name = "ggmod_inspect_inputs",
    description = paste0(
      "Check input files before analysis: existence, guessed type, index ",
      "presence (BAM .bai/.csi), size, and chromosome names for bigWig / ",
      "GTF / .modcalls. Reads headers only - never scans BAM contents."),
    inputSchema = mcp_schema_required(
      list(files = mcp_schema_str_array("local file paths to inspect")),
      list("files")),
    handler = function(args, session) {
      files <- mcp_arg_str_vec(args, "files")
      if (is.null(files)) mcp_bad("files must be a non-empty array of paths")
      if (length(files) > mcp_limits()$max_files)
        mcp_bad(paste0("too many files (", length(files), "): the limit is ",
                       mcp_limits()$max_files))
      entries <- lapply(files, function(p) {
        chk <- mcp_check_optional_input(p)
        if (!chk$exists) {
          return(list(path = p, exists = FALSE,
                      problem = "file not found (or outside allowed roots)"))
        }
        rp <- chk$path
        list(path = rp, exists = TRUE, type = mcp_guess_input_type(rp),
             size_bytes = as.numeric(file.info(rp)$size),
             index = mcp_index_state(rp),
             chroms = mcp_header_chroms(rp))
      })
      ok <- vapply(entries, function(e) isTRUE(e$exists), logical(1))
      m <- mcp_manifest("summary",
        data = paste0(sum(ok), "/", length(files), " file(s) usable"),
        metadata = list(files = entries),
        warnings = vapply(entries[!ok], function(e)
          paste0(e$path, ": ", e$problem), character(1)))
      txt <- paste0(vapply(entries, function(e) {
        if (!isTRUE(e$exists)) paste0("MISSING  ", e$path, " - ", e$problem)
        else paste0("OK       ", e$path, " (", e$type, ", ",
                    if (length(e$chroms))
                      paste0(length(e$chroms), " chroms, ") else "",
                    format(e$size_bytes, big.mark = ","), " bytes)")
      }, character(1)), collapse = "\n")
      mcp_result_ok(list(mcp_text_content(txt)), m)
    })
}

mcp_guess_input_type <- function(p) {
  b <- tolower(basename(p))
  if (grepl("\\.bam$", b)) "bam"
  else if (grepl("\\.(bw|bigwig)$", b)) "bigwig"
  else if (grepl("\\.gtf(\\.gz)?$", b)) "gtf"
  else if (grepl("\\.bed(\\.gz)?$", b)) "bed"
  else if (grepl("\\.vcf(\\.gz)?$", b)) "vcf"
  else if (grepl("\\.(fa|fasta)(\\.gz)?$", b)) "fasta"
  else if (grepl("\\.(tsv|txt)(\\.gz)?$", b) && grepl("bedmethyl|bed|Methyl", b))
    "bedmethyl"
  else if (grepl("\\.(tsv|txt)(\\.gz)?$", b)) "text_table"
  else if (dir.exists(p) && length(list.files(p, pattern = "\\.tsv\\.gz$")))
    "modcalls_dir"
  else "unknown"
}

mcp_index_state <- function(p) {
  if (!grepl("\\.bam$", p, ignore.case = TRUE)) return(NULL)
  for (ext in c(".bam.bai", ".bai", ".bam.csi", ".csi")) {
    cand <- if (startsWith(ext, ".bam.")) paste0(p, sub("^\\.bam", "", ext))
            else sub("\\.bam$", ext, p, ignore.case = TRUE)
    if (file.exists(cand)) return(basename(cand))
  }
  "missing (run: samtools index <bam>)"
}

# Header-only chromosome listing; NA (dropped) when the type has no cheap
# header path
mcp_header_chroms <- function(p) {
  type <- mcp_guess_input_type(p)
  tryCatch({
    if (type == "bigwig") bigwig_chroms(p)
    else if (type == "modcalls_dir")
      sub("\\.tsv\\.gz$", "", basename(list.files(p, pattern = "\\.tsv\\.gz$")))
    else if (type == "bam") {
      # header read is cheap with an index; without one Rsamtools still reads
      # the BAM header sequentially
      names(Rsamtools::seqinfo(Rsamtools::BamFile(p)))
    } else NULL
  }, error = function(e) NULL)
}

# P0: plan analysis ---------------------------------------------------------

mcp_tool_plan_analysis <- function() {
  list(
    name = "ggmod_plan_analysis",
    description = paste0(
      "Build an analysis plan (strategy + ordered steps + runnable R script) ",
      "from a data inventory and a biological goal. ai=false (default) ",
      "builds a deterministic offline heuristic plan; ai=true calls the ",
      "configured LLM (only file paths/sizes/assay labels are sent, never ",
      "file contents)."),
    inputSchema = mcp_schema_required(
      list(
        goal = mcp_schema_str("the biological question, one or two sentences"),
        inventory = mcp_schema_str_array(
          "local file paths; optionally 'path:assay' with assay one of dna_bam, rna_bam, bedmethyl, bigwig, gtf, bed, extract"),
        samples = mcp_schema_str_array("sample/condition names (e.g. KO, WT)"),
        species = mcp_schema_str("species name (e.g. mouse)"),
        genome = mcp_schema_str("genome build (e.g. mm10)"),
        mods = mcp_schema_str_array("modification types of interest"),
        constraints = mcp_schema_str("free-text constraints"),
        ai = mcp_schema_bool("use the LLM planner (needs an API key); default false", FALSE)),
      list("goal")),
    handler = function(args, session) {
      goal <- mcp_arg_str(args, "goal")
      paths <- mcp_arg_str_vec(args, "inventory") %||% character(0)
      inv <- lapply(paths, function(p) {
        parts <- strsplit(p, ":", fixed = TRUE)[[1]]
        if (length(parts) >= 2L && parts[2] %in%
            c("dna_bam", "rna_bam", "bedmethyl", "bigwig", "gtf", "bed",
              "extract", "vcf", "fasta")) {
          chk <- mcp_check_optional_input(parts[1])
          list(path = chk$path %||% parts[1], assay = parts[2])
        } else {
          chk <- mcp_check_optional_input(p)
          list(path = chk$path %||% p, assay = mcp_guess_input_type(p))
        }
      })
      ai <- isTRUE(mcp_arg_bool_opt(args, "ai"))
      pw <- mcp_with_captured_warnings(function()
        plan_analysis(inventory = inv, goal = goal,
          species = mcp_arg_str_opt(args, "species"),
          genome = mcp_arg_str_opt(args, "genome"),
          mods = mcp_arg_mods(args, "mods"),
          samples = mcp_arg_str_vec(args, "samples"),
          constraints = mcp_arg_str_opt(args, "constraints"),
          ai = ai, verbose = FALSE))
      plan <- pw$value
      warn <- pw$warnings
      md <- attr(plan, "md") %||% paste0("strategy: ", plan$strategy)
      art <- mcp_save_text_artifact(session, md, "plan", "md", "analysis plan")
      m <- mcp_manifest("plan", data = art$inline,
        artifacts = list(art$entry),
        warnings = warn,
        metadata = list(source = attr(plan, "source") %||% "heuristic",
                        ai = ai,
                        n_steps = length(plan$steps)))
      content <- list(mcp_text_content(art$inline))
      if (nzchar(plan$script %||% ""))
        content <- c(content, list(mcp_text_content(
          paste0("\n--- runnable script ---\n", plan$script))))
      mcp_result_ok(content, m)
    })
}

# Warning capture helper: runs expr, collects warning() text and returns both.
# expr must be an anonymous function; note expr() - evaluating the promise
# alone would yield the function object, not its result.
mcp_with_captured_warnings <- function(expr) {
  collected <- character(0)
  value <- withCallingHandlers(
    expr(),
    warning = function(w) {
      collected <<- c(collected, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  list(value = value, warnings = collected)
}

# P1: plot locus ------------------------------------------------------------

mcp_tool_plot_locus <- function() {
  list(
    name = "ggmod_plot_locus",
    description = paste0(
      "Per-read modification locus plot (reads/probability/smooth/frequency/",
      "coverage panels) over one genomic region. Input is exactly one of ",
      "bams (comma-free array of MM/ML BAMs), modcalls_dir, extract_files ",
      "(modkit extract per-read TSV) - optionally plus bedmethyl_files ",
      "aggregate tracks. Writes a PNG artifact and returns its path."),
    inputSchema = mcp_schema_required(
      list(
        region = mcp_schema_str("genomic window, chr:start-end (e.g. chr19:56172382-56187168)"),
        bams = mcp_schema_str_array("MM/ML-tagged BAM files"),
        ctbams = mcp_schema_str_array("C/T-substitution BAM files (EM-seq/TAPS)"),
        agbams = mcp_schema_str_array("A/G-substitution BAM files (6mA)"),
        modcalls_dir = mcp_schema_str("path to a .modcalls directory"),
        extract_files = mcp_schema_str_array("modkit extract per-read .txt.gz files"),
        bedmethyl_files = mcp_schema_str_array("modkit pileup bedMethyl .gz files"),
        mods = mcp_schema_str_array("modification types (5mC, 6mA, 5hmC, ...)"),
        gtf_file = mcp_schema_str("GTF gene model file"),
        bam_labels = mcp_schema_str_array("sample labels, same order as bams"),
        meth_thresh = mcp_schema_num("modified-call probability threshold [0,1]", 0, 1, 0.8),
        max_reads = mcp_schema_int("cap on reads drawn per sample", 1, 100000),
        rna = mcp_schema_bool("RNA mode (m6A/m5C naming, exon-focused)", FALSE),
        show_canonical = mcp_schema_bool("draw hollow canonical marks", TRUE),
        smooth_func = mcp_schema_str("smoothing window", c("hanning", "hamming", "bartlett", "blackman", "flat")),
        format = mcp_schema_str("artifact format", c("png", "pdf"))),
      list("region")),
    handler = function(args, session) {
      reg <- mcp_arg_region(args, "region")
      bams <- mcp_check_input_paths(mcp_arg_str_vec(args, "bams") %||% character(0), "BAM")
      ctbams <- mcp_check_input_paths(mcp_arg_str_vec(args, "ctbams") %||% character(0), "C/T BAM")
      agbams <- mcp_check_input_paths(mcp_arg_str_vec(args, "agbams") %||% character(0), "A/G BAM")
      nsrc <- (length(bams) + length(ctbams) + length(agbams) > 0) +
        !is.null(mcp_arg_str_opt(args, "modcalls_dir")) +
        (length(mcp_arg_str_vec(args, "extract_files") %||% character(0)) > 0)
      if (nsrc == 0)
        mcp_bad("provide one of: bams/ctbams/agbams, modcalls_dir, or extract_files")
      if (nsrc > 1 && !(length(mcp_arg_str_vec(args, "extract_files") %||% character(0)) > 0))
        mcp_bad("read-level sources are mutually exclusive: pick one of bams, modcalls_dir, extract_files (extract_files may pair with bedmethyl_files)")
      mods <- mcp_arg_mods(args, "mods", rna = isTRUE(mcp_arg_bool_opt(args, "rna")))
      max_reads <- mcp_arg_int_opt(args, "max_reads", 1, mcp_limits()$max_reads)
      fmt <- mcp_arg_enum_opt(args, "format", c("png", "pdf")) %||% "png"
      pw <- mcp_with_captured_warnings(function() {
        all_bams <- c(bams, ctbams, agbams)
        p <- plot_locus(
          bam_files = if (length(all_bams)) all_bams else NULL,
          modcalls_dir = mcp_opt_path(args, "modcalls_dir"),
          extract_files = mcp_check_input_paths(
            mcp_arg_str_vec(args, "extract_files") %||% character(0), "extract file"),
          bedmethyl_files = mcp_check_input_paths(
            mcp_arg_str_vec(args, "bedmethyl_files") %||% character(0), "bedMethyl"),
          region = reg$string,
          mods = mods,
          gtf_file = mcp_opt_path(args, "gtf_file"),
          bam_labels = mcp_arg_str_vec(args, "bam_labels"),
          meth_thresh = mcp_arg_num_opt(args, "meth_thresh", 0, 1) %||% 0.8,
          max_reads = max_reads,
          rna_mode = isTRUE(mcp_arg_bool_opt(args, "rna")),
          show_canonical = mcp_arg_bool_opt(args, "show_canonical") %||% TRUE,
          smooth_func = mcp_arg_enum_opt(args, "smooth_func",
            c("hanning", "hamming", "bartlett", "blackman", "flat")) %||% "hanning")
        p
      })
      art <- mcp_save_plot_artifact(session, pw$value, "locus", fmt,
                                    paste0("locus plot ", reg$string))
      m <- mcp_manifest("plot",
        data = paste0("locus plot of ", reg$string, " -> ", art$entry$path),
        artifacts = list(art$entry),
        warnings = pw$warnings,
        metadata = list(region = reg$string, mods = mods %||% list(),
                        format = fmt,
                        width_in = art$dims[["width"]], height_in = art$dims[["height"]]))
      mcp_result_ok(art$content, m)
    })
}

# Optional existing-path argument (NULL when absent)
mcp_opt_path <- function(args, name, what = name) {
  v <- mcp_arg_str_opt(args, name)
  if (is.null(v)) return(NULL)
  mcp_check_input_path(v, what)
}

# P1: plot bigwig -----------------------------------------------------------

mcp_tool_plot_bigwig <- function() {
  list(
    name = "ggmod_plot_bigwig",
    description = paste0(
      "Multi-track genome browser figure from bigWig signal files over one ",
      "region, with optional GTF gene track, BED tracks, link tracks and ",
      "motif tracks. Writes a PNG artifact and returns its path."),
    inputSchema = mcp_schema_required(
      list(
        bw_files = mcp_schema_str_array("bigWig signal files, bottom-up stack order"),
        region = mcp_schema_str("genomic window, chr:start-end"),
        gtf_file = mcp_schema_str("GTF gene model file"),
        bw_labels = mcp_schema_str_array("track labels, same order as bw_files"),
        bw_colors = mcp_schema_str_array("track fill colors (hex)"),
        bed_files = mcp_schema_str_array("BED interval track files"),
        link_files = mcp_schema_str_array("paired-BED link/arc track files"),
        motif_files = mcp_schema_str_array("BED motif track files"),
        bin_size = mcp_schema_int("aggregation bin size in bp", 1, 1000000),
        heatmap = mcp_schema_bool("heatmap mode instead of ribbons", FALSE),
        ylim = mcp_schema_num_array("y-axis limits [min, max]", 0),
        y_scale = mcp_schema_str("per-track y scaling", c("free", "fixed")),
        format = mcp_schema_str("artifact format", c("png", "pdf"))),
      list("bw_files", "region")),
    handler = function(args, session) {
      bws <- mcp_check_input_paths(mcp_arg_str_vec(args, "bw_files") %||% character(0),
                                   "bigWig")
      if (length(bws) == 0L) mcp_bad("bw_files must be a non-empty array of bigWig paths")
      reg <- mcp_arg_region(args, "region")
      fmt <- mcp_arg_enum_opt(args, "format", c("png", "pdf")) %||% "png"
      pw <- mcp_with_captured_warnings(function()
        plot_bigwig(
          bw_files = bws,
          region = reg$string,
          gtf_file = mcp_opt_path(args, "gtf_file"),
          bw_labels = mcp_arg_str_vec(args, "bw_labels"),
          bw_colors = mcp_arg_str_vec(args, "bw_colors"),
          bed_files = mcp_check_input_paths(mcp_arg_str_vec(args, "bed_files") %||% character(0), "BED"),
          link_files = mcp_check_input_paths(mcp_arg_str_vec(args, "link_files") %||% character(0), "link BED"),
          motif_files = mcp_check_input_paths(mcp_arg_str_vec(args, "motif_files") %||% character(0), "motif BED"),
          binSize = mcp_arg_int_opt(args, "bin_size", 1, 1000000),
          bw_ht = isTRUE(mcp_arg_bool_opt(args, "heatmap")),
          ylim = mcp_arg_num_array_value(args, "ylim"),
          y_scale = mcp_arg_enum_opt(args, "y_scale", c("free", "fixed"))))
      art <- mcp_save_plot_artifact(session, pw$value, "bigwig", fmt,
                                    paste0("bigwig browser ", reg$string))
      m <- mcp_manifest("plot",
        data = paste0("bigwig figure of ", reg$string, " (", length(bws),
                      " tracks) -> ", art$entry$path),
        artifacts = list(art$entry),
        warnings = pw$warnings,
        metadata = list(region = reg$string, n_tracks = length(bws), format = fmt,
                        width_in = art$dims[["width"]], height_in = art$dims[["height"]]))
      mcp_result_ok(art$content, m)
    })
}

mcp_arg_num_array_value <- function(args, name) {
  v <- args[[name]]
  if (is.null(v) || length(v) == 0L) return(NULL)
  nums <- suppressWarnings(as.numeric(unlist(v)))
  if (anyNA(nums)) mcp_bad(paste0("argument ", name, " must contain only numbers"))
  if (length(nums) == 1L) c(nums, nums) else nums[1:2]
}

# P1: read modifications ----------------------------------------------------

mcp_tool_read_modifications <- function() {
  list(
    name = "ggmod_read_modifications",
    description = paste0(
      "Read per-read modification calls from a BAM (MM/ML), a .modcalls ",
      "directory or a modkit extract TSV over a region, cache them as a ",
      ".modcalls artifact directory for reuse by later tools, and return a ",
      "small summary (calls per mod, reads, fraction modified). The big ",
      "data.frame never travels through JSON."),
    inputSchema = mcp_schema_required(
      list(
        bam = mcp_schema_str("MM/ML-tagged BAM file"),
        modcalls_dir = mcp_schema_str("existing .modcalls directory"),
        extract_file = mcp_schema_str("modkit extract per-read .txt.gz file"),
        region = mcp_schema_str("genomic window, chr:start-end"),
        mods = mcp_schema_str_array("modification types to keep"),
        meth_thresh = mcp_schema_num("modified-call probability threshold [0,1]", 0, 1, 0.8),
        max_reads = mcp_schema_int("cap on reads parsed", 1, 100000),
        rna = mcp_schema_bool("RNA mode (m6A/m5C naming)", FALSE)),
      list("region")),
    handler = function(args, session) {
      reg <- mcp_arg_region(args, "region")
      bam <- mcp_opt_path(args, "bam", "BAM")
      mcdir <- mcp_opt_path(args, "modcalls_dir", ".modcalls directory")
      exf <- mcp_opt_path(args, "extract_file", "modkit extract file")
      nsrc <- !is.null(bam) + !is.null(mcdir) + !is.null(exf)
      if (nsrc != 1)
        mcp_bad("provide exactly one of: bam, modcalls_dir, extract_file")
      mods <- mcp_arg_mods(args, "mods", rna = isTRUE(mcp_arg_bool_opt(args, "rna")))
      max_reads <- mcp_arg_int_opt(args, "max_reads", 1, mcp_limits()$max_reads)
      pw <- mcp_with_captured_warnings(function() {
        md <- if (!is.null(bam)) {
          if (isTRUE(mcp_arg_bool_opt(args, "rna")))
            read_rna_bam(bam, region = reg$string, mods = mods,
                         meth_thresh = mcp_arg_num_opt(args, "meth_thresh", 0, 1) %||% 0.8,
                         max_reads = max_reads, verbose = FALSE)
          else
            read_mod_bam(bam, region = reg$string, mods = mods,
                         meth_thresh = mcp_arg_num_opt(args, "meth_thresh", 0, 1) %||% 0.8,
                         max_reads = max_reads, verbose = FALSE)
        } else if (!is.null(mcdir)) {
          read_modcalls(mcdir, chrom = reg$chrom, start = reg$start, end = reg$end)
        } else {
          read_modkit_extract(exf, chrom = reg$chrom, start = reg$start,
                              end = reg$end, mods = mods)
        }
        md
      })
      md <- pw$value
      if (is.null(md) || nrow(md) == 0L)
        mcp_bad(paste0("no modification calls found in ", reg$string,
                       "; check the chromosome name (chr1 vs 1) and that the ",
                       "BAM carries MM/ML tags"))
      # cache as a reusable .modcalls artifact
      stem <- tools::file_path_sans_ext(basename(bam %||% mcdir %||% exf))
      cache_dir <- mcp_next_path(session, paste0(stem, ".modcalls"), "dir")
      write_modcalls(md, cache_dir)
      tab <- table(md$mod_name)
      frac <- tapply(md$call, md$mod_name, function(x) mean(x == "modified"))
      sm <- data.frame(mod = names(tab), n_calls = as.integer(tab),
                       frac_modified = round(as.numeric(frac[names(tab)]), 4),
                       stringsAsFactors = FALSE)
      arts <- list(mcp_artifact_entry(cache_dir, "modcalls cache", NA))
      m <- mcp_manifest("summary",
        data = paste0(nrow(md), " calls over ", length(unique(md$read_id)),
                      " reads cached at ", cache_dir),
        artifacts = arts,
        warnings = pw$warnings,
        metadata = list(region = reg$string, per_mod = sm,
                        n_reads = length(unique(md$read_id)),
                        chroms = as.character(unique(md$chr))))
      mcp_result_ok(list(mcp_text_content(
        paste(utils::capture.output(print(sm)), collapse = "\n"))), m)
    })
}

# P1: summarize modifications ----------------------------------------------

mcp_tool_summarize_modifications <- function() {
  list(
    name = "ggmod_summarize_modifications",
    description = paste0(
      "Summarise parsed modification data: per-position aggregate table ",
      "(with optional binning), per-read statistics, or methylation entropy. ",
      "Input is a .modcalls directory (from ggmod_read_modifications or ",
      "written by ggMod directly) plus a region. Returns a table preview ",
      "and a full TSV artifact."),
    inputSchema = mcp_schema_required(
      list(
        modcalls_dir = mcp_schema_str("path to a .modcalls directory"),
        region = mcp_schema_str("genomic window, chr:start-end"),
        level = mcp_schema_str("what to compute", c("position", "read", "entropy")),
        mod = mcp_schema_str("modification type for entropy"),
        k = mcp_schema_int("entropy k-mer length", 2, 20, 4),
        bin_width = mcp_schema_int("position-level bin size in bp", 1, 1000000)),
      list("modcalls_dir", "region", "level")),
    handler = function(args, session) {
      mcdir <- mcp_opt_path(args, "modcalls_dir", ".modcalls directory")
      reg <- mcp_arg_region(args, "region")
      level <- mcp_arg_str(args, "level")
      md <- read_modcalls(mcdir, chrom = reg$chrom, start = reg$start,
                          end = reg$end)
      if (nrow(md) == 0L)
        mcp_bad(paste0("no calls found in ", mcdir, " at ", reg$string))
      if (!"chr" %in% names(md)) md$chr <- reg$chrom
      pw <- mcp_with_captured_warnings(function() {
        if (identical(level, "position"))
          summarize_mod_positions(md,
            bin_width = mcp_arg_int_opt(args, "bin_width", 1, 1000000))
        else if (identical(level, "read"))
          summarize_read_mods(md)
        else
          methylation_entropy(md,
            k = mcp_arg_int_opt(args, "k", 2, 20) %||% 4L,
            mod = mcp_arg_str_opt(args, "mod"))
      })
      tab <- pw$value
      if (is.null(tab) || nrow(tab) == 0L)
        mcp_bad(paste0("the ", level, " summary of ", reg$string, " is empty"))
      art <- mcp_save_table_artifact(session, tab, paste0("summary-", level),
                                     paste0(level, " summary"))
      m <- mcp_manifest("table",
        data = paste0(nrow(tab), " rows x ", ncol(tab), " cols -> ",
                      art$entry$path),
        artifacts = list(art$entry),
        warnings = pw$warnings,
        metadata = list(level = level, region = reg$string,
                        columns = as.character(names(tab)),
                        n_rows = nrow(tab), preview = art$preview))
      mcp_result_ok(list(mcp_text_content(paste(
        paste0("columns: ", paste(names(tab), collapse = ", ")),
        paste0("rows: ", nrow(tab), " (first ", art$preview_rows, " shown)"),
        paste(utils::capture.output(print(utils::head(tab, art$preview_rows))),
              collapse = "\n"), sep = "\n"))), m)
    })
}

# P2: annotate regions ------------------------------------------------------

mcp_tool_annotate_regions <- function() {
  list(
    name = "ggmod_annotate_regions",
    description = paste0(
      "region-annotation genomic annotation of regions (a BED file) against a ",
      "GTF: promoter/5'UTR/3'UTR/exon/intron/downstream classes with hit ",
      "genes, optional CpG context. Returns a table preview and full TSV."),
    inputSchema = mcp_schema_required(
      list(
        regions_bed = mcp_schema_str("BED file of query regions"),
        gtf_file = mcp_schema_str("GTF gene model file"),
        background_bed = mcp_schema_str("optional BED of assayed background regions (for enrichment later)"),
        cpg_file = mcp_schema_str("optional CpG island BED for cpg_context"),
        gene_biotype = mcp_schema_str_array("keep-list of gene biotypes"),
        exclude_genes = mcp_schema_str_array("gene name/id regex drop-list")),
      list("regions_bed", "gtf_file")),
    handler = function(args, session) {
      bed <- mcp_check_input_path(mcp_arg_str(args, "regions_bed"), "regions BED")
      gtf <- mcp_check_input_path(mcp_arg_str(args, "gtf_file"), "GTF")
      bg <- mcp_opt_path(args, "background_bed", "background BED")
      pw <- mcp_with_captured_warnings(function() {
        ann <- annotate_regions(bed, gtf,
          cpg_file = mcp_opt_path(args, "cpg_file", "CpG BED"),
          gene_biotype = mcp_arg_str_vec(args, "gene_biotype"),
          exclude_genes = mcp_arg_str_vec(args, "exclude_genes"),
          verbose = FALSE)
        bgann <- if (!is.null(bg))
          annotate_regions(bg, gtf,
            cpg_file = mcp_opt_path(args, "cpg_file", "CpG BED"),
            gene_biotype = mcp_arg_str_vec(args, "gene_biotype"),
            exclude_genes = mcp_arg_str_vec(args, "exclude_genes"),
            verbose = FALSE) else NULL
        list(ann = ann, bgann = bgann)
      })
      ann <- pw$value$ann
      art <- mcp_save_table_artifact(session, ann, "annotated-regions",
                                     "annotated regions")
      arts <- list(art$entry)
      content <- list(mcp_text_content(paste(
        paste0("annotated ", nrow(ann), " regions -> "), art$entry$path, "\n",
        paste(utils::capture.output(print(utils::head(ann, 10))), collapse = "\n"))))
      if (!is.null(pw$value$bgann)) {
        bart <- mcp_save_table_artifact(session, pw$value$bgann,
                                        "annotated-background",
                                        "annotated background")
        arts <- c(arts, list(bart$entry))
        content <- c(content, list(mcp_text_content(paste0(
          "background annotated: ", bart$entry$path))))
      }
      m <- mcp_manifest("table",
        data = paste0(nrow(ann), " annotated regions -> ", art$entry$path),
        artifacts = arts,
        warnings = pw$warnings,
        metadata = list(n_regions = nrow(ann), has_background = !is.null(bg),
                        columns = as.character(names(ann)),
                        preview = art$preview))
      mcp_result_ok(content, m)
    })
}

# P2: enrich features -------------------------------------------------------

mcp_tool_enrich_features <- function() {
  list(
    name = "ggmod_enrich_features",
    description = paste0(
      "Hypergeometric enrichment of genomic feature classes (promoter/exon/",
      "intron/CpG context) between an annotated query set and an annotated ",
      "background. Both inputs are the annotate-regions TSV artifacts this ",
      "server produced (or any TSV with the same columns)."),
    inputSchema = mcp_schema_required(
      list(
        query_tsv = mcp_schema_str("TSV artifact from ggmod_annotate_regions (query set)"),
        background_tsv = mcp_schema_str("TSV artifact from ggmod_annotate_regions (background)"),
        min_count = mcp_schema_int("minimum query count per term", 1, 10000, 1),
        padj_method = mcp_schema_str("p-value adjustment", c("BH", "holm", "hochberg", "hommel", "bonferroni", "BY", "none"))),
      list("query_tsv", "background_tsv")),
    handler = function(args, session) {
      q <- mcp_check_input_path(mcp_arg_str(args, "query_tsv"), "query TSV")
      b <- mcp_check_input_path(mcp_arg_str(args, "background_tsv"), "background TSV")
      qdf <- mcp_read_artifact_tsv(q)
      bdf <- mcp_read_artifact_tsv(b)
      pw <- mcp_with_captured_warnings(function()
        enrich_features(qdf, bdf,
          min_count = mcp_arg_int_opt(args, "min_count", 1, 10000) %||% 1L,
          padj_method = mcp_arg_enum_opt(args, "padj_method",
            c("BH", "holm", "hochberg", "hommel", "bonferroni", "BY", "none")) %||% "BH"))
      tab <- pw$value
      art <- mcp_save_table_artifact(session, tab, "enrichment-features",
                                     "feature enrichment")
      m <- mcp_manifest("table",
        data = paste0(nrow(tab), " enriched terms -> ", art$entry$path),
        artifacts = list(art$entry),
        warnings = pw$warnings,
        metadata = list(n_terms = nrow(tab), columns = as.character(names(tab)),
                        preview = art$preview))
      mcp_result_ok(list(mcp_text_content(paste(
        paste(utils::capture.output(print(utils::head(tab, 20))), collapse = "\n"),
        "\nfull table: ", art$entry$path))), m)
    })
}

mcp_read_artifact_tsv <- function(path) {
  df <- utils::read.delim(path, sep = "\t", quote = "", check.names = FALSE,
                          stringsAsFactors = FALSE, na.strings = c("", "NA"))
  if (nrow(df) == 0L) mcp_bad(paste0("TSV artifact is empty: ", path))
  df
}

# P2: interpret enrichment --------------------------------------------------

mcp_tool_interpret_enrichment <- function() {
  list(
    name = "ggmod_interpret_enrichment",
    description = paste0(
      "AI interpretation of enrichment results (annotated regions, ",
      "enrichment tables, DMR tables) into a biological narrative. Requires ",
      "an AI API key (GG_MOD_AI_API_KEY / ANTHROPIC_API_KEY / OPENAI_API_KEY) ",
      "- without one this tool fails with a clear error rather than faking a ",
      "result. Only summary statistics are sent, never raw sequence data."),
    inputSchema = mcp_schema_required(
      list(
        annotated_tsv = mcp_schema_str("TSV artifact from ggmod_annotate_regions"),
        enrichment_tsv = mcp_schema_str("TSV artifact from ggmod_enrich_features"),
        dmr_tsv = mcp_schema_str("TSV of DMR results (optional)"),
        top_n = mcp_schema_int("top rows per table sent to the model", 5, 100, 15),
        extra_context = mcp_schema_str("free-text context for the model")),
      list()),
    handler = function(args, session) {
      ann <- mcp_opt_path(args, "annotated_tsv", "annotated TSV")
      enr <- mcp_opt_path(args, "enrichment_tsv", "enrichment TSV")
      dmr <- mcp_opt_path(args, "dmr_tsv", "DMR TSV")
      if (is.null(ann) && is.null(enr) && is.null(dmr))
        mcp_bad("pass at least one of annotated_tsv, enrichment_tsv, dmr_tsv")
      pw <- mcp_with_captured_warnings(function()
        interpret_enrichment(
          annotated = if (!is.null(ann)) mcp_read_artifact_tsv(ann) else NULL,
          feature_enrichment = if (!is.null(enr)) mcp_read_artifact_tsv(enr) else NULL,
          dmr_table = if (!is.null(dmr)) mcp_read_artifact_tsv(dmr) else NULL,
          top_n = mcp_arg_int_opt(args, "top_n", 5, 100) %||% 15L,
          extra_context = mcp_arg_str_opt(args, "extra_context"),
          verbose = FALSE))
      txt <- pw$value
      art <- mcp_save_text_artifact(session, txt, "interpretation", "md",
                                    "AI interpretation")
      m <- mcp_manifest("markdown", data = art$inline,
        artifacts = list(art$entry), warnings = pw$warnings,
        metadata = list(model = attr(txt, "model") %||% NULL))
      mcp_result_ok(list(mcp_text_content(art$inline)), m)
    })
}

# P2: run segmeth -----------------------------------------------------------

mcp_tool_run_segmeth <- function() {
  list(
    name = "ggmod_run_segmeth",
    description = paste0(
      "Aggregate per-read modification calls over BED intervals for one or ",
      "more BAMs: per-interval methylation fractions per sample, optional ",
      "two-sample DMR prediction. Returns a full TSV artifact."),
    inputSchema = mcp_schema_required(
      list(
        bams = mcp_schema_str_array("MM/ML BAM files (2+ samples for DMR tests)"),
        intervals_bed = mcp_schema_str("BED file of intervals"),
        labels = mcp_schema_str_array("sample labels, same order as bams"),
        mods = mcp_schema_str_array("modification types"),
        meth_thresh = mcp_schema_num("modified-call threshold [0,1]", 0, 1, 0.8),
        max_reads = mcp_schema_int("cap on reads parsed per BAM", 1, 100000),
        predict_dmr = mcp_schema_bool("run two-sample DMR prediction", FALSE),
        rna = mcp_schema_bool("RNA mode", FALSE)),
      list("bams", "intervals_bed")),
    handler = function(args, session) {
      bams <- mcp_check_input_paths(mcp_arg_str_vec(args, "bams") %||% character(0), "BAM")
      if (length(bams) == 0L) mcp_bad("bams must be a non-empty array of BAM paths")
      bed <- mcp_check_input_path(mcp_arg_str(args, "intervals_bed"), "intervals BED")
      n_int <- length(readLines(bed, warn = FALSE))
      if (n_int > mcp_limits()$max_interval_rows)
        mcp_bad(paste0("BED has ", n_int, " intervals; the limit is ",
                       mcp_limits()$max_interval_rows))
      pw <- mcp_with_captured_warnings(function()
        run_segmeth(bams, bed,
          labels = mcp_arg_str_vec(args, "labels"),
          mods = mcp_arg_mods(args, "mods", rna = isTRUE(mcp_arg_bool_opt(args, "rna"))),
          meth_thresh = mcp_arg_num_opt(args, "meth_thresh", 0, 1) %||% 0.8,
          max_reads = mcp_arg_int_opt(args, "max_reads", 1, mcp_limits()$max_reads),
          predict_dmr = isTRUE(mcp_arg_bool_opt(args, "predict_dmr")),
          rna_mode = isTRUE(mcp_arg_bool_opt(args, "rna")),
          verbose = FALSE))
      seg <- pw$value
      art <- mcp_save_table_artifact(session, seg, "segmeth", "segmeth table")
      m <- mcp_manifest("table",
        data = paste0(nrow(seg), " interval rows -> ", art$entry$path),
        artifacts = list(art$entry),
        warnings = pw$warnings,
        metadata = list(n_samples = length(bams), n_rows = nrow(seg),
                        columns = as.character(names(seg)),
                        preview = art$preview))
      mcp_result_ok(list(mcp_text_content(paste(
        paste(utils::capture.output(print(utils::head(seg, 10))), collapse = "\n"),
        "\nfull table: ", art$entry$path))), m)
    })
}

# P2: write wgmeth ----------------------------------------------------------

mcp_tool_write_wgmeth <- function() {
  list(
    name = "ggmod_write_wgmeth",
    description = paste0(
      "Genome-wide (or region-wide) windowed methylation from one BAM as ",
      "bedMethyl or DSS TSV. Heavy on large BAMs - pass region or chrom to ",
      "bound the scan. Returns the output file path."),
    inputSchema = mcp_schema_required(
      list(
        bam = mcp_schema_str("MM/ML-tagged BAM file"),
        region = mcp_schema_str("bound the scan, chr:start-end (strongly recommended on large BAMs)"),
        mods = mcp_schema_str_array("modification types"),
        window = mcp_schema_int("window size in bp", 1, 1000000, 1),
        min_coverage = mcp_schema_int("minimum calls per window", 1, 1000, 1),
        format = mcp_schema_str("output format", c("bedmethyl", "dss")),
        rna = mcp_schema_bool("RNA mode", FALSE)),
      list("bam")),
    handler = function(args, session) {
      bam <- mcp_check_input_path(mcp_arg_str(args, "bam"), "BAM")
      reg <- NULL
      if (!is.null(args$region)) {
        r <- mcp_arg_region(args, "region")
        reg <- r$string
      }
      fmt <- mcp_arg_enum_opt(args, "format", c("bedmethyl", "dss")) %||% "bedmethyl"
      out <- mcp_next_path(session, "wgmeth",
                           if (identical(fmt, "dss")) "dss.tsv" else "tsv")
      pw <- mcp_with_captured_warnings(function()
        write_wgmeth(bam,
          mods = mcp_arg_mods(args, "mods", rna = isTRUE(mcp_arg_bool_opt(args, "rna"))),
          meth_thresh = 0.8,
          window = mcp_arg_int_opt(args, "window", 1, 1000000) %||% 1L,
          min_coverage = mcp_arg_int_opt(args, "min_coverage", 1, 1000) %||% 1L,
          region = reg, format = fmt, output_path = out,
          rna_mode = isTRUE(mcp_arg_bool_opt(args, "rna"))))
      entry <- mcp_artifact_entry(out, paste0("wgmeth ", fmt))
      n <- 0
      try(n <- length(readLines(out, n = 1L, warn = FALSE)), silent = TRUE)
      m <- mcp_manifest("table",
        data = paste0("wgmeth written -> ", out),
        artifacts = list(entry),
        warnings = pw$warnings,
        metadata = list(format = fmt, region = reg %||% "whole genome",
                        output = out))
      mcp_result_ok(list(mcp_text_content(paste0("wgmeth output: ", out,
                                                 if (n) " (non-empty)" else " (empty!)"))), m)
    })
}
