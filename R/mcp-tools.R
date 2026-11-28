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
          api_coverage = list(functions = as.list(mcp_api_names()),
            exclusions = mcp_api_exclusions(),
            full_api_prefix = "ggmod_api_", object_transport = "$handle"),
          tools = vapply(mcp_registry(), function(t) t$name, character(1)),
          input_types = c("bam", "bam_index", "bigwig", "gtf", "bed", "vcf",
                          "fasta", "bedmethyl", "modkit_extract",
                          "modcalls_dir", "modpos_dir"),
          output_kinds = c("plot", "table", "markdown", "plan", "summary", "job"),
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

# Stat a freshly produced artifact. An unreadable file is disclosed to the
# agent (warning + NA) rather than silently reported as a 0-byte file.
mcp_file_size <- function(path) {
  tryCatch(file.size(path), error = function(e) {
    warning("cannot stat artifact ", path, ": ", conditionMessage(e),
            call. = FALSE)
    NA_real_
  })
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
        max_reads = mcp_schema_int("cap on reads drawn per sample", 1, mcp_limits()$max_reads),
        rna = mcp_schema_bool("RNA mode (m6A/m5C naming, exon-focused)", FALSE),
        show_canonical = mcp_schema_bool("draw hollow canonical marks", TRUE),
        smooth_func = mcp_schema_str("smoothing window", c("hanning", "hamming", "bartlett", "blackman", "flat")),
        ref_fasta = mcp_schema_str("reference FASTA for motif context filtering"),
        motif = mcp_schema_str("motif sequence to filter calls by reference context (e.g. CG; needs ref_fasta)"),
        motif_size = mcp_schema_int("motif length", 1, 64),
        nomask = mcp_schema_bool("disable motif masking", FALSE),
        vcf_file = mcp_schema_str("phased VCF for the variant strip (single or comma-free array)"),
        variant_type = mcp_schema_str_array("variant types to keep (SNV, INDEL, ...)"),
        variant_split = mcp_schema_str("VID column to split variant rows on"),
        show_phased = mcp_schema_bool("draw HP1/HP2 phased read blocks", FALSE),
        show_unphased = mcp_schema_bool("draw unphased reads in phased mode", FALSE),
        split_strand = mcp_schema_bool("split the reads panel into +/- strands", FALSE),
        strand_show = mcp_schema_str("which strands to draw when split_strand is on", c("both", "positive", "negative")),
        highlight_regions = mcp_schema_str_array("sub-regions to highlight (chr:start-end strings)"),
        min_mapq = mcp_schema_int("minimum mapping quality", 0, 255),
        read_flags = mcp_schema_str_array("read flag keep-list",
          c("primary", "duplicate", "secondary", "supplementary")),
        show_coverage = mcp_schema_bool("draw the coverage panel", TRUE),
        show_mod_freq = mcp_schema_bool("draw the per-site frequency panel", TRUE),
        show_meth_smooth = mcp_schema_bool("draw the smoothed methylation curve", NULL),
        show_mod_link = mcp_schema_bool("draw the mod-link fan", TRUE),
        show_mod_prob = mcp_schema_bool("draw the raw probability panel", FALSE),
        show_gene_panel = mcp_schema_bool("draw the gene model panel", TRUE),
        gene_label = mcp_schema_str("gene label GTF tag, or 'none' to hide gene and isoform labels"),
        gene_biotype = mcp_schema_str_array("gene biotype keep-list (e.g. protein_coding)"),
        exclude_genes = mcp_schema_str("regex of gene names/IDs to drop from the gene model (e.g. ^Gm[0-9]+$)"),
        transcript_style = mcp_schema_str("multi-transcript display", c("collapse", "expand")),
        freq_style = mcp_schema_str("frequency band style", c("bar", "spike", "heatmap")),
        theme = mcp_schema_str("ggplot theme", c("classic", "bw", "minimal", "gray", "dark", "light", "void", "nanopre", "track", "chrom")),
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
      if (nsrc == 0 && !length(mcp_arg_str_vec(args, "bedmethyl_files")))
        mcp_bad("provide bams/ctbams/agbams, modcalls_dir, extract_files or bedmethyl_files")
      if (nsrc > 1)
        mcp_bad("read-level sources are mutually exclusive: pick one of bams, modcalls_dir, extract_files (extract_files may pair with bedmethyl_files)")
      mods <- mcp_arg_mods(args, "mods", rna = isTRUE(mcp_arg_bool_opt(args, "rna")))
      max_reads <- mcp_arg_int_opt(args, "max_reads", 1, mcp_limits()$max_reads) %||% mcp_limits()$max_reads
      fmt <- mcp_arg_enum_opt(args, "format", c("png", "pdf")) %||% "png"
      motif <- mcp_arg_str_opt(args, "motif")
      ref_fasta <- mcp_opt_path(args, "ref_fasta", "reference FASTA")
      if (!is.null(motif) && is.null(ref_fasta))
        mcp_bad("motif filtering needs ref_fasta")
      vcfs <- mcp_arg_str_vec(args, "vcf_file")
      if (length(vcfs) > 1L) mcp_bad("vcf_file takes one path")
      vcf <- if (length(vcfs) == 1L) mcp_check_input_path(vcfs, "VCF") else NULL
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
            c("hanning", "hamming", "bartlett", "blackman", "flat")) %||% "hanning",
          ref_fasta = ref_fasta,
          motif = motif,
          motif_size = mcp_arg_int_opt(args, "motif_size", 1, 64),
          nomask = isTRUE(mcp_arg_bool_opt(args, "nomask")),
          vcf_file = vcf,
          variant_type = mcp_arg_str_vec(args, "variant_type"),
          variant_split = mcp_arg_str_opt(args, "variant_split"),
          show_phased = isTRUE(mcp_arg_bool_opt(args, "show_phased")),
          show_unphased = isTRUE(mcp_arg_bool_opt(args, "show_unphased")),
          split_strand = isTRUE(mcp_arg_bool_opt(args, "split_strand")),
          strand_show = mcp_arg_enum_opt(args, "strand_show",
            c("both", "positive", "negative")) %||% "both",
          highlight_regions = mcp_arg_str_vec(args, "highlight_regions"),
          min_mapq = mcp_arg_int_opt(args, "min_mapq", 0, 255) %||% 0L,
          read_flags = mcp_arg_str_vec(args, "read_flags") %||% "primary",
          show_coverage = mcp_arg_bool_opt(args, "show_coverage") %||% TRUE,
          show_mod_freq = mcp_arg_bool_opt(args, "show_mod_freq") %||% TRUE,
          show_meth_smooth = mcp_arg_bool_opt(args, "show_meth_smooth"),
          show_mod_link = mcp_arg_bool_opt(args, "show_mod_link") %||% TRUE,
          show_mod_prob = isTRUE(mcp_arg_bool_opt(args, "show_mod_prob")),
          show_gene_panel = mcp_arg_bool_opt(args, "show_gene_panel") %||% TRUE,
          gene_label = mcp_arg_str_opt(args, "gene_label"),
          gene_biotype = mcp_arg_str_vec(args, "gene_biotype"),
          exclude_genes = mcp_arg_str_opt(args, "exclude_genes"),
          transcript_style = mcp_arg_enum_opt(args, "transcript_style",
            c("collapse", "expand")),
          freq_style = mcp_arg_enum_opt(args, "freq_style",
            c("bar", "spike", "heatmap")),
          theme = mcp_arg_enum_opt(args, "theme",
            c("classic", "bw", "minimal", "gray", "dark", "light", "void",
              "nanopre", "track", "chrom")))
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
  v <- mcp_arg_maybe_decode(args[[name]], name)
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
      "directory, a modkit extract TSV or a modkit pileup bedMethyl over a ",
      "region. Read-level sources (bam / modcalls_dir / extract_file) are ",
      "cached as a .modcalls artifact directory for reuse by later tools; the ",
      "per-position bedMethyl source is cached as a .modpos artifact. Returns ",
      "a small summary (calls or positions per mod, fraction modified). The ",
      "big data.frame never travels through JSON."),
    inputSchema = mcp_schema_required(
      list(
        bam = mcp_schema_str("MM/ML-tagged BAM file"),
        modcalls_dir = mcp_schema_str("existing .modcalls directory"),
        extract_file = mcp_schema_str("modkit extract per-read .txt.gz file"),
        bedmethyl_file = mcp_schema_str("modkit pileup bedMethyl .gz file (per-position aggregate)"),
        region = mcp_schema_str("genomic window, chr:start-end"),
        mods = mcp_schema_str_array("modification types to keep"),
        meth_thresh = mcp_schema_num("modified-call probability threshold [0,1]", 0, 1, 0.8),
        min_coverage = mcp_schema_int("bedMethyl: minimum coverage per position", 1, 100000, 1),
        max_reads = mcp_schema_int("cap on reads parsed", 1, mcp_limits()$max_reads),
        rna = mcp_schema_bool("RNA mode (m6A/m5C naming)", FALSE)),
      list("region")),
    handler = function(args, session) {
      reg <- mcp_arg_region(args, "region")
      bam <- mcp_opt_path(args, "bam", "BAM")
      mcdir <- mcp_opt_path(args, "modcalls_dir", ".modcalls directory")
      exf <- mcp_opt_path(args, "extract_file", "modkit extract file")
      bmf <- mcp_opt_path(args, "bedmethyl_file", "bedMethyl file")
      nsrc <- sum(!is.null(bam), !is.null(mcdir), !is.null(exf), !is.null(bmf))
      if (nsrc != 1)
        mcp_bad("provide exactly one of: bam, modcalls_dir, extract_file, bedmethyl_file")
      mods <- mcp_arg_mods(args, "mods", rna = isTRUE(mcp_arg_bool_opt(args, "rna")))
      max_reads <- mcp_arg_int_opt(args, "max_reads", 1, mcp_limits()$max_reads) %||% mcp_limits()$max_reads
      if (!is.null(bmf)) {
        # per-position aggregate: cache as .modpos, summarise per mod
        pw <- mcp_with_captured_warnings(function()
          read_bedmethyl(bmf, reg$chrom, reg$start, reg$end, mods = mods,
                         min_coverage = mcp_arg_int_opt(args, "min_coverage", 1, 100000) %||% 1L,
                         rna_mode = isTRUE(mcp_arg_bool_opt(args, "rna"))))
        md <- pw$value
        if (is.null(md) || nrow(md) == 0L)
          mcp_bad(paste0("no bedMethyl positions found in ", reg$string,
                         "; check the chromosome name (chr1 vs 1) and the mods filter"))
        stem <- tools::file_path_sans_ext(tools::file_path_sans_ext(basename(bmf)))
        cache_dir <- mcp_next_path(session, paste0(stem, ".modpos"), "dir")
        write_modpos(md, cache_dir)
        tab <- table(md$mod_name)
        sm <- data.frame(mod = names(tab),
                         n_positions = as.integer(tab),
                         mean_meth_frac = round(tapply(md$meth_frac,
                           md$mod_name, mean)[names(tab)], 4),
                         stringsAsFactors = FALSE)
        arts <- list(mcp_artifact_entry(cache_dir, "modpos cache", NA))
        m <- mcp_manifest("summary",
          data = paste0(nrow(md), " positions cached at ", cache_dir),
          artifacts = arts,
          warnings = pw$warnings,
          metadata = list(region = reg$string, source = "bedmethyl",
                          per_mod = sm, chroms = as.character(unique(md$chr))))
        return(mcp_result_ok(list(mcp_text_content(
          paste(utils::capture.output(print(sm)), collapse = "\n"))), m))
      }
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
        k = mcp_schema_int("entropy k-mer length", 2, 16, 4),
        bin_width = mcp_schema_int("position-level bin size in bp", 1, 1000000)),
      list("modcalls_dir", "region", "level")),
    handler = function(args, session) {
      mcdir <- mcp_opt_path(args, "modcalls_dir", ".modcalls directory")
      reg <- mcp_arg_region(args, "region")
      level <- mcp_arg_str(args, "level")
      if (!level %in% c("position", "read", "entropy"))
        mcp_bad("level must be one of: position, read, entropy")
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
            k = mcp_arg_int_opt(args, "k", 2, 16) %||% 4L,
            mod = mcp_arg_str_opt(args, "mod"))
      })
      # The library returns both per-read rows and a per-mod summary in a list.
      tab <- if (identical(level, "read")) pw$value$reads else pw$value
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
                        read_summary = if (identical(level, "read")) pw$value$summary else NULL,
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
      "Genomic annotation of regions (a BED file) against a ",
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
        max_reads = mcp_schema_int("cap on reads parsed per BAM", 1, mcp_limits()$max_reads),
        predict_dmr = mcp_schema_bool("run two-sample DMR prediction", FALSE),
        rna = mcp_schema_bool("RNA mode", FALSE)),
      list("bams", "intervals_bed")),
    handler = function(args, session) {
      bams <- mcp_check_input_paths(mcp_arg_str_vec(args, "bams") %||% character(0), "BAM")
      if (length(bams) == 0L) mcp_bad("bams must be a non-empty array of BAM paths")
      bed <- mcp_check_input_path(mcp_arg_str(args, "intervals_bed"), "intervals BED")
      con <- gzfile(bed, "rt")
      n_int <- tryCatch(length(readLines(con,
        n = mcp_limits()$max_interval_rows + 1L, warn = FALSE)), finally = close(con))
      if (n_int > mcp_limits()$max_interval_rows)
        mcp_bad(paste0("BED has ", n_int, " intervals; the limit is ",
                       mcp_limits()$max_interval_rows))
      pw <- mcp_with_captured_warnings(function()
        run_segmeth(bams, bed,
          labels = mcp_arg_str_vec(args, "labels"),
          mods = mcp_arg_mods(args, "mods", rna = isTRUE(mcp_arg_bool_opt(args, "rna"))),
          meth_thresh = mcp_arg_num_opt(args, "meth_thresh", 0, 1) %||% 0.8,
          max_reads = mcp_arg_int_opt(args, "max_reads", 1, mcp_limits()$max_reads) %||% mcp_limits()$max_reads,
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

# P2: plot metagene ---------------------------------------------------------

mcp_tool_plot_metagene <- function() {
  list(
    name = "ggmod_plot_metagene",
    description = paste0(
      "Per-gene gene-body modification heatmap (upstream / ",
      "TSS-TES body / downstream bins, optional row clustering, mean profile ",
      "on top) from one or more .modcalls directories plus a GTF. Writes a ",
      "PNG/PDF artifact and returns its path."),
    inputSchema = mcp_schema_required(
      list(
        modcalls_dirs = mcp_schema_str_array(".modcalls directories (one per sample; from ggmod_read_modifications or write_modcalls)"),
        gtf_file = mcp_schema_str("GTF gene model file (genes collected over the data span)"),
        labels = mcp_schema_str_array("sample labels, same order as modcalls_dirs"),
        chrom = mcp_schema_str("chromosome (default: the unique chr in the data)"),
        mod = mcp_schema_str("single modification type (default: first found)"),
        upstream = mcp_schema_int("upstream flank in bp", 1, 1000000, 2000),
        downstream = mcp_schema_int("downstream flank in bp", 1, 1000000, 2000),
        n_bins = mcp_schema_int("gene-body bins", 1, 1000, 40),
        flank_bins = mcp_schema_int("bins per flank", 1, 1000, 20),
        min_reads = mcp_schema_int("min calls per gene x bin", 1, 1000000, 1),
        cluster_rows = mcp_schema_bool("hclust row ordering (default true)", TRUE),
        max_rows = mcp_schema_int("row cap before clustering", 1, 1000000, 2000),
        palette = mcp_schema_str("fill palette", c("Blues", "Viridis", "RdYlBu", "Spectral", "YlGnBu")),
        format = mcp_schema_str("artifact format", c("png", "pdf"))),
      list("modcalls_dirs", "gtf_file")),
    handler = function(args, session) {
      dirs <- mcp_check_input_paths(mcp_arg_str_vec(args, "modcalls_dirs") %||% character(0),
                                    ".modcalls directory")
      if (length(dirs) == 0L)
        mcp_bad("modcalls_dirs must be a non-empty array of .modcalls directories")
      gtf <- mcp_opt_path(args, "gtf_file", "GTF")
      if (is.null(gtf)) mcp_bad("gtf_file is required")
      labels <- mcp_arg_str_vec(args, "labels")
      if (!is.null(labels) && length(labels) != length(dirs))
        mcp_bad(paste0("labels needs one label per .modcalls dir (", length(dirs), ")"))
      if (is.null(labels)) labels <- basename(dirs)
      names(dirs) <- labels
      fmt <- mcp_arg_enum_opt(args, "format", c("png", "pdf")) %||% "png"
      pw <- mcp_with_captured_warnings(function()
        plot_metagene_heatmap(mod_data = dirs,
          gtf_file = gtf,
          chrom = mcp_arg_str_opt(args, "chrom"),
          mod = mcp_arg_str_opt(args, "mod"),
          upstream = mcp_arg_int_opt(args, "upstream", 1, 1000000) %||% 2000L,
          downstream = mcp_arg_int_opt(args, "downstream", 1, 1000000) %||% 2000L,
          n_bins = mcp_arg_int_opt(args, "n_bins", 1, 1000) %||% 40L,
          flank_bins = mcp_arg_int_opt(args, "flank_bins", 1, 1000) %||% 20L,
          min_reads = mcp_arg_int_opt(args, "min_reads", 1, 1000000) %||% 1L,
          cluster_rows = mcp_arg_bool_opt(args, "cluster_rows") %||% TRUE,
          max_rows = mcp_arg_int_opt(args, "max_rows", 1, 1000000) %||% 2000L,
          palette = mcp_arg_enum_opt(args, "palette",
            c("Blues", "Viridis", "RdYlBu", "Spectral", "YlGnBu")) %||% "Blues"))
      art <- mcp_save_plot_artifact(session, pw$value, "metagene", fmt,
                                    "metagene heatmap")
      m <- mcp_manifest("plot",
        data = paste0("metagene heatmap (", length(dirs), " sample(s)) -> ",
                      art$entry$path),
        artifacts = list(art$entry),
        warnings = pw$warnings,
        metadata = list(n_samples = length(dirs), labels = labels,
                        chrom = mcp_arg_str_opt(args, "chrom"),
                        format = fmt,
                        width_in = art$dims[["width"]], height_in = art$dims[["height"]]))
      mcp_result_ok(art$content, m)
    })
}

# P2: plot qc ---------------------------------------------------------------

mcp_tool_plot_qc <- function() {
  list(
    name = "ggmod_plot_qc",
    description = paste0(
      "QC composite figures from modification calls: type=composition ",
      "(donut/pie composition, probability density, co-occurrence, metagene) ",
      "or type=genomic (genome track, per-chromosome landscape, frequency). ",
      "Input is one BAM (region-restricted scan keeps memory bounded) or a ",
      ".modcalls directory. Writes a PNG artifact."),
    inputSchema = mcp_schema_required(
      list(
        bam = mcp_schema_str("MM/ML-tagged BAM file"),
        modcalls_dir = mcp_schema_str("existing .modcalls directory"),
        region = mcp_schema_str("region-restricted BAM scan, chr:start-end (strongly recommended on large BAMs)"),
        type = mcp_schema_str("which composite to draw", c("composition", "genomic")),
        mods = mcp_schema_str_array("modification types to keep"),
        meth_thresh = mcp_schema_num("modified-call probability threshold [0,1]", 0, 1, 0.8),
        max_reads = mcp_schema_int("cap on reads parsed", 1, mcp_limits()$max_reads),
        chrom = mcp_schema_str("chromosome for the genomic track (default: busiest)"),
        bin_width = mcp_schema_int("landscape bin width in bp", 1000, 10000000, 100000),
        rna = mcp_schema_bool("RNA mode (m6A/m5C naming)", FALSE)),
      list("type")),
    handler = function(args, session) {
      bam <- mcp_opt_path(args, "bam", "BAM")
      mcdir <- mcp_opt_path(args, "modcalls_dir", ".modcalls directory")
      if (!is.null(bam) && !is.null(mcdir))
        mcp_bad("provide exactly one of: bam, modcalls_dir")
      typ <- mcp_arg_str(args, "type")
      chrom <- mcp_arg_str_opt(args, "chrom")
      pw <- mcp_with_captured_warnings(function() {
        md <- if (!is.null(bam)) {
          reg <- NULL
          if (!is.null(args$region)) reg <- mcp_arg_region(args, "region")$string
          if (isTRUE(mcp_arg_bool_opt(args, "rna")))
            read_rna_bam(bam, region = reg,
              mods = mcp_arg_mods(args, "mods", rna = TRUE),
              meth_thresh = mcp_arg_num_opt(args, "meth_thresh", 0, 1) %||% 0.8,
              max_reads = mcp_arg_int_opt(args, "max_reads", 1, mcp_limits()$max_reads) %||% mcp_limits()$max_reads,
              verbose = FALSE)
          else
            read_mod_bam(bam, region = reg,
              mods = mcp_arg_mods(args, "mods"),
              meth_thresh = mcp_arg_num_opt(args, "meth_thresh", 0, 1) %||% 0.8,
              max_reads = mcp_arg_int_opt(args, "max_reads", 1, mcp_limits()$max_reads) %||% mcp_limits()$max_reads,
              verbose = FALSE)
        } else {
          if (is.null(mcdir))
            mcp_bad("provide one of: bam (with region recommended), modcalls_dir")
          read_modcalls(mcdir, chrom = chrom)
        }
        if (is.null(md) || nrow(md) == 0L)
          mcp_bad("no modification calls parsed; check the region / chromosome name")
        md
      })
      md <- pw$value
      grob <- mcp_with_captured_warnings(function()
        plot_summary_composite(md, type = typ, chrom = chrom,
          bin_width = mcp_arg_int_opt(args, "bin_width", 1000, 10000000) %||% 100000))
      dims <- if (identical(typ, "composition")) c(12, 10) else c(14, 10)
      path <- mcp_next_path(session, "qc", "png")
      # plot_summary_composite returns a grob, not a ggplot: draw it on an
      # explicit device (same sizes the QC PDF writer uses)
      grDevices::png(path, width = dims[[1]], height = dims[[2]], units = "in",
                     res = 150)
      tryCatch({
        grid::grid.draw(grob$value)
        grDevices::dev.off()
      }, error = function(e) {
        grDevices::dev.off()
        stop(e)
      })
      entry <- mcp_artifact_entry(path, paste0("QC ", typ))
      content <- list(mcp_text_content(paste0("QC composite saved: ", path)))
      sz <- mcp_file_size(path)
      if (!is.na(sz) && sz > 0 && sz <= 5 * 1024 * 1024)
        content <- c(content, list(mcp_image_content(path)))
      m <- mcp_manifest("plot",
        data = paste0("QC ", typ, " composite -> ", path),
        artifacts = list(entry),
        warnings = c(pw$warnings, grob$warnings),
        metadata = list(type = typ, n_calls = nrow(md),
                        n_samples = if ("sample" %in% names(md)) length(unique(md$sample)) else 1L,
                        width_in = dims[[1]], height_in = dims[[2]]))
      mcp_result_ok(content, m)
    })
}

# P1: save plot (controlled handle) ----------------------------------------

mcp_tool_save_plot <- function() {
  list(
    name = "ggmod_save_plot",
    description = paste0(
      "Copy a plot artifact this server produced to a user-specified path. ",
      "Input is the artifact path from a previous ggmod_plot_* result - not ",
      "an arbitrary file. The destination extension must match the source ",
      "format (.png or .pdf; re-run the plot tool with format= to change ",
      "format). Returns the destination path."),
    inputSchema = mcp_schema_required(
      list(
        artifact_path = mcp_schema_str("plot artifact path from a previous ggmod_plot_* result"),
        output_path = mcp_schema_str("destination path ending in .png or .pdf")),
      list("artifact_path", "output_path")),
    handler = function(args, session) {
      src_rel <- mcp_arg_str(args, "artifact_path")
      candidate <- if (grepl("^(/|[A-Za-z]:[/\\\\])", src_rel)) src_rel else
        file.path(session$dir, src_rel)
      src <- mcp_check_input_path(candidate, "plot artifact")
      root <- mcp_realpath(session$dir)
      if (!startsWith(src, paste0(sub("/+$", "", root), "/")))
        mcp_bad("not a plot artifact of this session")
      if (dir.exists(src)) mcp_bad("plot artifact must be a file")
      out <- mcp_check_output_path(mcp_arg_str(args, "output_path"))
      dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
      src_ext <- tolower(tools::file_ext(src))
      out_ext <- tolower(tools::file_ext(out))
      if (!out_ext %in% c("png", "pdf"))
        mcp_bad("output_path must end in .png or .pdf")
      if (!identical(src_ext, out_ext))
        mcp_unsupported(paste0("cannot convert a .", src_ext,
          " artifact to .", out_ext,
          "; re-run the plot tool with format = ", out_ext))
      if (!file.copy(src, out))
        mcp_bad(paste0("failed to copy ", src, " to ", out))
      entry <- mcp_artifact_entry(out, "saved plot")
      m <- mcp_manifest("plot",
        data = paste0("plot saved -> ", out),
        artifacts = list(entry),
        metadata = list(source = src, output = out))
      mcp_result_ok(list(mcp_text_content(paste0("plot saved: ", out))), m)
    })
}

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
        meth_thresh = mcp_schema_num("modified-class probability threshold", 0, 1, 0.8),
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
          meth_thresh = mcp_arg_num_opt(args, "meth_thresh", 0, 1) %||% 0.8,
          window = mcp_arg_int_opt(args, "window", 1, 1000000) %||% 1L,
          min_coverage = mcp_arg_int_opt(args, "min_coverage", 1, 1000) %||% 1L,
          region = reg, format = fmt, output_path = out,
          rna_mode = isTRUE(mcp_arg_bool_opt(args, "rna"))))
      entry <- mcp_artifact_entry(out, paste0("wgmeth ", fmt))
      n <- 0
      # a failed stat is a real failure: let file.size errors propagate
      # instead of an IO problem masquerading as an empty output
      n <- file.size(out)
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

# P2: circos -----------------------------------------------------------------

mcp_tool_plot_circos <- function() {
  list(
    name = "ggmod_plot_circos",
    description = paste0(
      "Circos-style ring plot. mode = \"bigwig\" stacks signal bigWig rings ",
      "(anchored at each ring's inner edge, growing outward) plus optional ",
      "GTF gene ring and BED motif ring over one region; mode = \"reads\" ",
      "draws per-read methylation arcs from MM/ML BAMs. Writes a PNG/PDF ",
      "artifact and returns its path."),
    inputSchema = mcp_schema_required(
      list(
        mode = mcp_schema_str("which circos variant", c("bigwig", "reads")),
        region = mcp_schema_str("genomic window, chr:start-end"),
        bw_files = mcp_schema_str_array("bigWig signal files (mode bigwig)"),
        bams = mcp_schema_str_array("MM/ML BAM files (mode reads)"),
        bed_files = mcp_schema_str_array("BED interval files drawn as the inner motif ring (mode bigwig)"),
        gtf_file = mcp_schema_str("GTF gene model file"),
        bw_labels = mcp_schema_str_array("track labels, same order as bw_files"),
        bw_colors = mcp_schema_str_array("track fill colours (hex), same order"),
        mods = mcp_schema_str_array("modification types (mode reads)"),
        ylim = mcp_schema_num("signal cap (length-1) - the window is c(0, ylim)"),
        y_scale = mcp_schema_str("per-ring y scaling", c("free", "fixed")),
        binSize = mcp_schema_int("signal bin size in bp", 1, 1000000),
        ring_type = mcp_schema_str("signal ring style", c("histogram", "line")),
        show_ylim = mcp_schema_bool("print the [low-high] range label per ring", TRUE),
        gene_ring_show = mcp_schema_bool("draw the gene ring", TRUE),
        gene_name = mcp_schema_str_array("restrict the gene ring to these gene names"),
        show_bed = mcp_schema_bool("draw the BED ring (mode bigwig)", TRUE),
        meth_thresh = mcp_schema_num("modified-call probability threshold (mode reads)", 0, 1, 0.8),
        theme = mcp_schema_str("ggplot theme", c("void", "bw", "minimal")),
        base_size = mcp_schema_num("base font size", 4, 32, 10),
        width = mcp_schema_num("figure width in inches", 2, 40, 8),
        height = mcp_schema_num("figure height in inches", 2, 40, 8),
        format = mcp_schema_str("artifact format", c("png", "pdf"))),
      list("mode", "region")),
    handler = function(args, session) {
      reg <- mcp_arg_region(args, "region")
      mode <- mcp_arg_enum_opt(args, "mode", c("bigwig", "reads")) %||% "bigwig"
      fmt <- mcp_arg_enum_opt(args, "format", c("png", "pdf")) %||% "png"
      bws <- mcp_check_input_paths(mcp_arg_str_vec(args, "bw_files") %||% character(0), "bigWig")
      bams <- mcp_check_input_paths(mcp_arg_str_vec(args, "bams") %||% character(0), "BAM")
      beds <- mcp_check_input_paths(mcp_arg_str_vec(args, "bed_files") %||% character(0), "BED")
      if (identical(mode, "bigwig") && length(bws) == 0L)
        mcp_bad("mode = bigwig needs bw_files")
      if (identical(mode, "reads") && length(bams) == 0L)
        mcp_bad("mode = reads needs bams")
      if (identical(mode, "reads") && length(bams) > mcp_limits()$max_files)
        mcp_bad(paste0("too many BAMs (limit ", mcp_limits()$max_files, ")"))
      pw <- mcp_with_captured_warnings(function() {
        common <- list(
          region = reg$string,
          gtf_file = mcp_opt_path(args, "gtf_file"),
          bw_labels = mcp_arg_str_vec(args, "bw_labels"),
          bw_colors = mcp_arg_str_vec(args, "bw_colors"),
          ylim = mcp_arg_num_opt(args, "ylim", 0),
          y_scale = mcp_arg_enum_opt(args, "y_scale", c("free", "fixed")),
          binSize = mcp_arg_int_opt(args, "binSize", 1, 1000000),
          show_ylim = mcp_arg_bool_opt(args, "show_ylim") %||% TRUE,
          gene_ring_show = mcp_arg_bool_opt(args, "gene_ring_show") %||% TRUE,
          theme = mcp_arg_enum_opt(args, "theme", c("void", "bw", "minimal")) %||%
            (if (identical(mode, "bigwig")) "void" else "bw"),
          base_size = mcp_arg_num_opt(args, "base_size", 4, 32) %||% 10,
          width = mcp_arg_num_opt(args, "width", 2, 40) %||% 8,
          height = mcp_arg_num_opt(args, "height", 2, 40) %||% 8)
        if (identical(mode, "bigwig")) {
          do.call(plot_circos_bigwig, c(common, list(
            bw_files = bws,
            bed_files = if (length(beds)) beds else NULL,
            bed_labels = mcp_arg_str_vec(args, "bed_labels"),
            bed_colors = mcp_arg_str_vec(args, "bed_colors"),
            ring_type = mcp_arg_enum_opt(args, "ring_type", c("histogram", "line")),
            gene_name = mcp_arg_str_vec(args, "gene_name"),
            show_bed = mcp_arg_bool_opt(args, "show_bed") %||% TRUE)))
        } else {
          do.call(plot_circos, c(common, list(
            bam_files = bams,
            mods = mcp_arg_mods(args, "mods", rna = FALSE),
            meth_thresh = mcp_arg_num_opt(args, "meth_thresh", 0, 1) %||% 0.8)))
        }
      })
      art <- mcp_save_plot_artifact(session, pw$value, "circos", fmt,
                                    paste0("circos (", mode, ") ", reg$string))
      m <- mcp_manifest("plot",
        data = paste0("circos ", mode, " plot of ", reg$string, " -> ", art$entry$path),
        artifacts = list(art$entry),
        warnings = pw$warnings,
        metadata = list(mode = mode, region = reg$string, format = fmt,
                        width_in = art$dims[["width"]], height_in = art$dims[["height"]]))
      mcp_result_ok(art$content, m)
    })
}

# P2: bigwig grid ------------------------------------------------------------

mcp_tool_plot_bigwig_grid <- function() {
  list(
    name = "ggmod_plot_bigwig_grid",
    description = paste0(
      "Small-multiples grid of bigWig browser panels over several regions ",
      "or genes (panel styling follows ggmod_plot_bigwig; the grid resolves ",
      "gene names to windows via the GTF). Writes a PNG/PDF artifact."),
    inputSchema = mcp_schema_required(
      list(
        regions = mcp_schema_str_array("genomic windows, chr:start-end strings"),
        genes = mcp_schema_str_array("gene names - resolved against gtf_file with upstream/downstream flanks"),
        bw_files = mcp_schema_str_array("bigWig signal files"),
        bw_labels = mcp_schema_str_array("track labels, same order as bw_files"),
        bw_colors = mcp_schema_str_array("track fill colours (hex), same order"),
        gtf_file = mcp_schema_str("GTF gene model file"),
        ncol = mcp_schema_int("grid columns", 1, 12, 1),
        upstream = mcp_schema_int("upstream flank in bp for gene windows", 0, 1000000, 1000),
        downstream = mcp_schema_int("downstream flank in bp for gene windows", 0, 1000000, 1000),
        facet_yscale = mcp_schema_str("facet y scaling", c("free", "fixed")),
        heatmap = mcp_schema_bool("heatmap mode instead of ribbons", FALSE),
        bin_size = mcp_schema_int("aggregation bin size in bp", 1, 1000000),
        ylim = mcp_schema_num_array("shared y limits [min, max]"),
        y_scale = mcp_schema_str("per-track y scaling", c("free", "fixed")),
        width = mcp_schema_num("figure width in inches", 2, 60),
        height = mcp_schema_num("figure height in inches", 2, 60),
        format = mcp_schema_str("artifact format", c("png", "pdf"))),
      list("bw_files")),
    handler = function(args, session) {
      regions <- mcp_arg_str_vec(args, "regions")
      genes <- mcp_arg_str_vec(args, "genes")
      if (is.null(regions) && is.null(genes))
        mcp_bad("provide regions or genes (at least one)")
      lapply(regions %||% character(0), function(r)
        invisible(mcp_arg_region(list(region = r), "region")))
      bws <- mcp_check_input_paths(mcp_arg_str_vec(args, "bw_files"), "bigWig")
      fmt <- mcp_arg_enum_opt(args, "format", c("png", "pdf")) %||% "png"
      pw <- mcp_with_captured_warnings(function() {
        plot_bigwig_grid(
          regions = regions, genes = genes,
          gtf_file = mcp_opt_path(args, "gtf_file"),
          ncol = mcp_arg_int_opt(args, "ncol", 1, 12) %||% 1L,
          upstream = mcp_arg_int_opt(args, "upstream", 0, 1000000) %||% 1000L,
          downstream = mcp_arg_int_opt(args, "downstream", 0, 1000000) %||% 1000L,
          facet_yscale = mcp_arg_enum_opt(args, "facet_yscale", c("free", "fixed")),
          bw_files = bws,
          bw_labels = mcp_arg_str_vec(args, "bw_labels"),
          bw_colors = mcp_arg_str_vec(args, "bw_colors"),
          heatmap = mcp_arg_bool_opt(args, "heatmap") %||% FALSE,
          bin_size = mcp_arg_int_opt(args, "bin_size", 1, 1000000),
          ylim = mcp_arg_num_opt_vec(args, "ylim"),
          y_scale = mcp_arg_enum_opt(args, "y_scale", c("free", "fixed")),
          width = mcp_arg_num_opt(args, "width", 2, 60),
          height = mcp_arg_num_opt(args, "height", 2, 60))
      })
      what <- paste0(if (!is.null(regions)) paste(length(regions), "region(s)"),
                     if (!is.null(genes)) paste0(if (!is.null(regions)) " + ", length(genes), " gene(s)"))
      art <- mcp_save_plot_artifact(session, pw$value, "bigwig-grid", fmt,
                                    paste0("bigwig grid: ", what))
      m <- mcp_manifest("plot",
        data = paste0("bigwig grid of ", what, " -> ", art$entry$path),
        artifacts = list(art$entry),
        warnings = pw$warnings,
        metadata = list(regions = regions %||% list(), genes = genes %||% list(),
                        format = fmt,
                        width_in = art$dims[["width"]], height_in = art$dims[["height"]]))
      mcp_result_ok(art$content, m)
    })
}

# P2: standalone tracks ------------------------------------------------------

mcp_tool_plot_track <- function() {
  list(
    name = "ggmod_plot_track",
    description = paste0(
      "Standalone linear track figure: track_type = \"motif\" draws ",
      "directional motif site markers (arrow/rect, optional +/- strand ",
      "split) from coordinate tables; \"bed\" draws BED intervals; ",
      "\"link\" draws paired-BED arcs. Writes a PNG/PDF artifact."),
    inputSchema = mcp_schema_required(
      list(
        track_type = mcp_schema_str("which track figure", c("motif", "bed", "link")),
        files = mcp_schema_str_array("input BED/motif coordinate-table paths"),
        labels = mcp_schema_str_array("track labels, same order as files"),
        colors = mcp_schema_str_array("track colours (hex), same order"),
        region = mcp_schema_str("genomic window, chr:start-end (required for link tracks)"),
        motif_style = mcp_schema_str("motif marker style", c("arrow", "rect")),
        motif_strand = mcp_schema_str("draw both strands as separate rows", c("both", "+", "-")),
        link_color_col = mcp_schema_str("BED column name driving the arc colour gradient"),
        link_linetype = mcp_schema_str("arc line type (non-solid needs link_color_col = NULL)"),
        link_arc_height = mcp_schema_num("normalized arc apex height", 0.1, 1, 0.5),
        format = mcp_schema_str("artifact format", c("png", "pdf"))),
      list("track_type", "files")),
    handler = function(args, session) {
      type <- mcp_arg_enum_opt(args, "track_type", c("motif", "bed", "link"))
      if (is.null(type)) mcp_bad("track_type must be one of: motif, bed, link")
      files <- mcp_check_input_paths(mcp_arg_str_vec(args, "files"), paste(type, "file"))
      labels <- mcp_arg_str_vec(args, "labels")
      colors <- mcp_arg_str_vec(args, "colors")
      reg <- if (is.null(mcp_arg_str_opt(args, "region"))) NULL
             else mcp_arg_region(args, "region")
      if (identical(type, "link") && is.null(reg))
        mcp_bad("link tracks need region (arcs are drawn over a window)")
      fmt <- mcp_arg_enum_opt(args, "format", c("png", "pdf")) %||% "png"
      pw <- mcp_with_captured_warnings(function() {
        if (identical(type, "motif")) {
          plot_motif(motif_files = files, motif_labels = labels,
                     motif_colors = colors,
                     motif_style = mcp_arg_enum_opt(args, "motif_style", c("arrow", "rect")),
                     motif_strand = mcp_arg_enum_opt(args, "motif_strand", c("both", "+", "-")),
                     region = reg$string)
        } else if (identical(type, "bed")) {
          plot_bed(bed_files = files, bed_labels = labels, bed_colors = colors,
                   region = reg$string)
        } else {
          plot_link(link_files = files, link_labels = labels, link_colors = colors,
                    link_color_col = mcp_arg_str_opt(args, "link_color_col"),
                    link_linetype = mcp_arg_str_opt(args, "link_linetype"),
                    link_arc_height = mcp_arg_num_opt(args, "link_arc_height", 0.1, 1) %||% 0.5,
                    region = reg$string)
        }
      })
      art <- mcp_save_plot_artifact(session, pw$value, paste0(type, "-track"), fmt,
                                    paste(type, "track"))
      m <- mcp_manifest("plot",
        data = paste0(type, " track over ", length(files), " file(s) -> ", art$entry$path),
        artifacts = list(art$entry),
        warnings = pw$warnings,
        metadata = list(track_type = type, region = reg$string, format = fmt,
                        width_in = art$dims[["width"]], height_in = art$dims[["height"]]))
      mcp_result_ok(art$content, m)
    })
}

# P2: statistics (KS / DMR) --------------------------------------------------

# Read a segmeth TSV back as the data.frame ks_test_segmeth()/dmr_test()
# expect (first column = interval id/name, remaining columns numeric)
mcp_read_segmeth_tsv <- function(path) {
  d <- utils::read.delim(path, check.names = FALSE)
  if (nrow(d) == 0L) mcp_bad("segmeth TSV has no rows")
  d
}

mcp_tool_test_ks <- function() {
  list(
    name = "ggmod_test_ks",
    description = paste0(
      "Two-sample Kolmogorov-Smirnov test on methylation. Give segmeth_tsv ",
      "(a TSV from ggmod_run_segmeth) plus sample1/sample2 column names, or ",
      "raw per-interval fractions via values1/values2. Returns the statistic ",
      "and p-value."),
    inputSchema = mcp_schema_required(
      list(
        segmeth_tsv = mcp_schema_str("TSV written by ggmod_run_segmeth (or write_segmeth)"),
        sample1 = mcp_schema_str("first sample column name (or group prefix with sample_sep)"),
        sample2 = mcp_schema_str("second sample column name"),
        values1 = mcp_schema_num_array("raw methylation fractions, sample 1 (alternative to segmeth_tsv)"),
        values2 = mcp_schema_num_array("raw methylation fractions, sample 2"),
        mods = mcp_schema_str_array("restrict the test to these modification types")),
      list()),
    handler = function(args, session) {
      tsv <- mcp_opt_path(args, "segmeth_tsv", "segmeth TSV")
      v1 <- mcp_arg_num_opt_vec(args, "values1")
      v2 <- mcp_arg_num_opt_vec(args, "values2")
      if (is.null(tsv) && (is.null(v1) || is.null(v2)))
        mcp_bad("provide segmeth_tsv (with sample1/sample2) or values1 + values2")
      pw <- mcp_with_captured_warnings(function() {
        if (!is.null(tsv)) {
          d <- mcp_read_segmeth_tsv(tsv)
          ks_test_segmeth(d,
                          mcp_arg_str(args, "sample1"),
                          mcp_arg_str(args, "sample2"),
                          mods = mcp_arg_str_vec(args, "mods"))
        } else {
          ks_test_meth(as.numeric(v1), as.numeric(v2))
        }
      })
      r <- pw$value
      stat <- if (is.data.frame(r)) r else as.data.frame(r)
      art <- mcp_save_table_artifact(session, stat, "ks-test", "KS test result")
      m <- mcp_manifest("table",
        data = paste0("KS test -> ", art$entry$path),
        artifacts = list(art$entry),
        warnings = pw$warnings,
        metadata = list(columns = as.character(names(stat)),
                        preview = art$preview, output = art$entry$path))
      mcp_result_ok(list(mcp_text_content(paste(
        paste(utils::capture.output(print(utils::head(stat, 10))), collapse = "\n"),
        "\nfull table: ", art$entry$path))), m)
    })
}

mcp_tool_test_dmr <- function() {
  list(
    name = "ggmod_test_dmr",
    description = paste0(
      "Differentially-methylated-region test between two samples over BED ",
      "intervals (two-sided KS per interval with BH adjustment). Input is a ",
      "TSV from ggmod_run_segmeth. Returns a DMR table and, with ",
      "volcano = true, a volcano plot artifact."),
    inputSchema = mcp_schema_required(
      list(
        segmeth_tsv = mcp_schema_str("TSV written by ggmod_run_segmeth (or write_segmeth)"),
        exper = mcp_schema_str("experimental sample column name"),
        control = mcp_schema_str("control sample column name"),
        mods = mcp_schema_str_array("restrict to these modification types"),
        min_calls = mcp_schema_int("minimum calls per interval", 1, 100000, 1),
        padj_method = mcp_schema_str("p-value adjustment", c("BH", "holm", "hochberg", "hommel", "bonferroni", "BY", "none")),
        pval_col = mcp_schema_str("p column driving the group call", c("padj", "pvalue")),
        pval_cutoff = mcp_schema_num("significance cutoff on pval_col", 0, 1, 0.05),
        logfc_col = mcp_schema_str("effect column driving the group call", c("log2frac", "log2or")),
        logfc_cutoff = mcp_schema_num("minimum abs(logfc_col) for up/down", 0, 1000, 1),
        volcano = mcp_schema_bool("also render a volcano plot", FALSE),
        label_top = mcp_schema_int("label the top N volcano points", 0, 50, 0),
        format = mcp_schema_str("artifact format", c("png", "pdf"))),
      list("segmeth_tsv", "exper", "control")),
    handler = function(args, session) {
      tsv <- mcp_opt_path(args, "segmeth_tsv", "segmeth TSV")
      d <- mcp_read_segmeth_tsv(tsv)
      fmt <- mcp_arg_enum_opt(args, "format", c("png", "pdf")) %||% "png"
      pw <- mcp_with_captured_warnings(function() {
        dmr_test(d,
                 mcp_arg_str(args, "exper"),
                 mcp_arg_str(args, "control"),
                 mods = mcp_arg_str_vec(args, "mods"),
                 min_calls = mcp_arg_int_opt(args, "min_calls", 1, 100000) %||% 1L,
                 padj_method = mcp_arg_enum_opt(args, "padj_method",
                   c("BH", "holm", "hochberg", "hommel", "bonferroni", "BY", "none")) %||% "BH",
                 pval_col = mcp_arg_enum_opt(args, "pval_col", c("padj", "pvalue")) %||% "padj",
                 pval_cutoff = mcp_arg_num_opt(args, "pval_cutoff", 0, 1) %||% 0.05,
                 logfc_col = mcp_arg_enum_opt(args, "logfc_col", c("log2frac", "log2or")) %||% "log2frac",
                 logfc_cutoff = mcp_arg_num_opt(args, "logfc_cutoff", 0, 1000) %||% 1)
      })
      dmr <- as.data.frame(pw$value)
      art <- mcp_save_table_artifact(session, dmr, "dmr", "DMR test result")
      artifacts <- list(art$entry)
      content <- list(mcp_text_content(paste(
        paste(utils::capture.output(print(utils::head(dmr, 10))), collapse = "\n"),
        "\nfull table: ", art$entry$path)))
      if (isTRUE(mcp_arg_bool_opt(args, "volcano"))) {
        pv <- mcp_with_captured_warnings(function()
          plot_dmr_volcano(dmr,
                           label_top = mcp_arg_int_opt(args, "label_top", 0, 50) %||% 0L))
        vart <- mcp_save_plot_artifact(session, pv$value, "dmr-volcano", fmt,
                                       "DMR volcano plot")
        artifacts <- c(artifacts, list(vart$entry))
        content <- c(content, vart$content)
      }
      m <- mcp_manifest("table",
        data = paste0("DMR test -> ", art$entry$path,
                      if (isTRUE(mcp_arg_bool_opt(args, "volcano"))) " + volcano plot"),
        artifacts = artifacts,
        warnings = pw$warnings,
        metadata = list(n_intervals = nrow(dmr), columns = as.character(names(dmr)),
                        preview = art$preview, output = art$entry$path))
      mcp_result_ok(content, m)
    })
}

# P2: GO / KEGG / GREAT enrichment -------------------------------------------

mcp_tool_enrich_ontology <- function() {
  list(
    name = "ggmod_enrich_ontology",
    description = paste0(
      "Gene-set enrichment with clusterProfiler: method = \"go\" or ",
      "\"kegg\" over a target gene list (vs an optional universe). Needs the ",
      "clusterProfiler/org.* Suggests installed; fails with UNSUPPORTED, ",
      "not a fake result, when they are missing. Returns a full TSV."),
    inputSchema = mcp_schema_required(
      list(
        method = mcp_schema_str("enrichment backend", c("go", "kegg")),
        targets = mcp_schema_str_array("target gene identifiers"),
        universe = mcp_schema_str_array("background universe (defaults to the organism's)"),
        species = mcp_schema_str("species name, e.g. mouse / human"),
        key_type = mcp_schema_str("gene identifier type", c("auto", "ENSEMBL", "SYMBOL", "ENTREZID")),
        ont = mcp_schema_str("GO ontology (method go only)", c("BP", "MF", "CC", "ALL")),
        pvalue_cutoff = mcp_schema_num("p-value cutoff", 0, 1, 0.05),
        simplify = mcp_schema_bool("redundancy reduction (GO)", TRUE)),
      list("method", "targets")),
    handler = function(args, session) {
      method <- mcp_arg_enum_opt(args, "method", c("go", "kegg"))
      if (is.null(method)) mcp_bad("method must be one of: go, kegg")
      targets <- mcp_arg_str_vec(args, "targets")
      # surface missing optional deps as UNSUPPORTED, not INTERNAL
      if (!requireNamespace("clusterProfiler", quietly = TRUE) ||
          (identical(method, "go") && !requireNamespace("org.Hs.eg.db", quietly = TRUE) &&
           !requireNamespace("org.Mm.eg.db", quietly = TRUE)))
        mcp_unsupported(paste0(
          method, " enrichment needs the optional clusterProfiler + org.* packages: ",
          "install with install.packages(c(\"BiocManager\",\"clusterProfiler\")) ",
          "and the org.<species>.eg.db of your species"))
      pw <- mcp_with_captured_warnings(function() {
        if (identical(method, "go")) {
          enrich_go(targets,
                    universe = mcp_arg_str_vec(args, "universe"),
                    species = mcp_arg_str_opt(args, "species"),
                    key_type = mcp_arg_enum_opt(args, "key_type",
                      c("auto", "ENSEMBL", "SYMBOL", "ENTREZID")) %||% "auto",
                    ont = mcp_arg_enum_opt(args, "ont", c("BP", "MF", "CC", "ALL")) %||% "BP",
                    pvalue_cutoff = mcp_arg_num_opt(args, "pvalue_cutoff", 0, 1) %||% 0.05,
                    simplify = mcp_arg_bool_opt(args, "simplify") %||% TRUE)
        } else {
          enrich_kegg(targets,
                      universe = mcp_arg_str_vec(args, "universe"),
                      species = mcp_arg_str_opt(args, "species"),
                      key_type = mcp_arg_enum_opt(args, "key_type",
                        c("auto", "ENSEMBL", "SYMBOL", "ENTREZID")) %||% "auto",
                      pvalue_cutoff = mcp_arg_num_opt(args, "pvalue_cutoff", 0, 1) %||% 0.05)
        }
      })
      d <- as.data.frame(pw$value)
      art <- mcp_save_table_artifact(session, d, paste0("enrich-", method),
                                     paste(method, "enrichment"))
      m <- mcp_manifest("table",
        data = paste0(method, " enrichment: ", nrow(d), " term(s) -> ", art$entry$path),
        artifacts = list(art$entry),
        warnings = pw$warnings,
        metadata = list(method = method, n_terms = nrow(d),
                        columns = as.character(names(d)),
                        preview = art$preview, output = art$entry$path))
      mcp_result_ok(list(mcp_text_content(paste(
        paste(utils::capture.output(print(utils::head(d, 10))), collapse = "\n"),
        "\nfull table: ", art$entry$path))), m)
    })
}

mcp_tool_enrich_great <- function() {
  list(
    name = "ggmod_enrich_great",
    description = paste0(
      "GREAT-style region enrichment: assign genomic regions (BED) to genes ",
      "by regulatory distance and test gene-set enrichment. Needs the ",
      "rGREAT Suggests installed; set GG_MOD_GREAT_TEST=1 only in tests. ",
      "Returns a full TSV."),
    inputSchema = mcp_schema_required(
      list(
        regions_bed = mcp_schema_str("BED file of query regions"),
        species = mcp_schema_str("genome build, e.g. mm10 / hg38", NULL),
        rule = mcp_schema_str("gene-association rule", c("basalPlusExt", "twoNearest", "oneNearest"))),
      list("regions_bed", "species")),
    handler = function(args, session) {
      bed <- mcp_check_input_path(mcp_arg_str(args, "regions_bed"), "regions BED")
      if (!requireNamespace("rGREAT", quietly = TRUE))
        mcp_unsupported("GREAT enrichment needs the optional rGREAT package: ",
                        "install with BiocManager::install(\"rGREAT\")")
      pw <- mcp_with_captured_warnings(function()
        enrich_great(bed,
                     species = mcp_arg_str(args, "species"),
                     rule = mcp_arg_enum_opt(args, "rule",
                       c("basalPlusExt", "twoNearest", "oneNearest")) %||% "basalPlusExt",
                     verbose = FALSE))
      d <- as.data.frame(pw$value)
      art <- mcp_save_table_artifact(session, d, "enrich-great", "GREAT enrichment")
      m <- mcp_manifest("table",
        data = paste0("GREAT enrichment: ", nrow(d), " term(s) -> ", art$entry$path),
        artifacts = list(art$entry),
        warnings = pw$warnings,
        metadata = list(species = mcp_arg_str(args, "species"), n_terms = nrow(d),
                        columns = as.character(names(d)),
                        preview = art$preview, output = art$entry$path))
      mcp_result_ok(list(mcp_text_content(paste(
        paste(utils::capture.output(print(utils::head(d, 10))), collapse = "\n"),
        "\nfull table: ", art$entry$path))), m)
    })
}

mcp_tool_plot_enrichment <- function() {
  list(
    name = "ggmod_plot_enrichment",
    description = paste0(
      "One-call region enrichment figure: assign regions (BED) to genes, ",
      "run GO / KEGG / GREAT enrichment and render dotplot / barplot / ",
      "lollipop. Optional background BED switches the test from rank to ",
      "hypergeometric. Needs the clusterProfiler/rGREAT Suggests for ",
      "go/kegg/great. Writes a PNG/PDF artifact."),
    inputSchema = mcp_schema_required(
      list(
        regions_bed = mcp_schema_str("BED file of query regions"),
        background_bed = mcp_schema_str("optional BED of assayed background regions"),
        gtf_file = mcp_schema_str("GTF gene model file (region -> gene assignment fallback)"),
        method = mcp_schema_str("enrichment backend", c("go", "kegg", "great")),
        species = mcp_schema_str("species / genome build"),
        style = mcp_schema_str("figure style", c("dotplot", "barplot", "lollipop", "enrichplot")),
        ont = mcp_schema_str("GO ontology (method go)", c("BP", "MF", "CC", "ALL")),
        show_category = mcp_schema_int("top terms to show", 1, 50, 10),
        pvalue_cutoff = mcp_schema_num("p-value cutoff", 0, 1, 0.05),
        width = mcp_schema_num("figure width in inches", 2, 40),
        height = mcp_schema_num("figure height in inches", 2, 40),
        format = mcp_schema_str("artifact format", c("png", "pdf"))),
      list("regions_bed")),
    handler = function(args, session) {
      bed <- mcp_check_input_path(mcp_arg_str(args, "regions_bed"), "regions BED")
      bg <- mcp_opt_path(args, "background_bed", "background BED")
      fmt <- mcp_arg_enum_opt(args, "format", c("png", "pdf")) %||% "png"
      method <- mcp_arg_enum_opt(args, "method",
        c("go", "kegg", "great")) %||% "go"
      if (identical(method, "great") && !requireNamespace("rGREAT", quietly = TRUE))
        mcp_unsupported("method = great needs the optional rGREAT package")
      if (identical(method, "go") && !requireNamespace("clusterProfiler", quietly = TRUE))
        mcp_unsupported("method = go needs the optional clusterProfiler package")
      if (identical(method, "kegg") && !requireNamespace("clusterProfiler", quietly = TRUE))
        mcp_unsupported("method = kegg needs the optional clusterProfiler package")
      pw <- mcp_with_captured_warnings(function() {
        plot_enrichment(bed,
                        background = bg,
                        gtf_file = mcp_opt_path(args, "gtf_file"),
                        method = method,
                        species = mcp_arg_str_opt(args, "species"),
                        style = mcp_arg_enum_opt(args, "style",
                          c("dotplot", "barplot", "lollipop", "enrichplot")) %||% "dotplot",
                        ont = mcp_arg_enum_opt(args, "ont", c("BP", "MF", "CC", "ALL")) %||% "BP",
                        show_category = mcp_arg_int_opt(args, "show_category", 1, 50) %||% 10L,
                        pvalue_cutoff = mcp_arg_num_opt(args, "pvalue_cutoff", 0, 1) %||% 0.05,
                        plot = TRUE,
                        width = mcp_arg_num_opt(args, "width", 2, 40),
                        height = mcp_arg_num_opt(args, "height", 2, 40))
      })
      p <- pw$value
      art <- mcp_save_plot_artifact(session, p, "enrichment", fmt,
                                    paste0(method, " enrichment plot"))
      m <- mcp_manifest("plot",
        data = paste0(method, " enrichment plot -> ", art$entry$path),
        artifacts = list(art$entry),
        warnings = pw$warnings,
        metadata = list(method = method, style = mcp_arg_str_opt(args, "style") %||% "dotplot",
                        format = fmt,
                        width_in = art$dims[["width"]], height_in = art$dims[["height"]]))
      mcp_result_ok(art$content, m)
    })
}

# P2: genome annotation catalogue -------------------------------------------

mcp_tool_list_annotations <- function() {
  list(
    name = "ggmod_list_annotations",
    description = paste0(
      "List the built-in genome annotation catalogue: what is available, ",
      "which entries are already installed in the user cache (usable by ",
      "ggmod_resolve_region via genome = ...), source, version and size."),
    inputSchema = mcp_schema_required(
      list(
        genome = mcp_schema_str("restrict to one genome build, e.g. mm10 / hg38"),
        installed_only = mcp_schema_bool("only entries already downloaded", FALSE)),
      list()),
    handler = function(args, session) {
      pw <- mcp_with_captured_warnings(function()
        list_annotations(genome = mcp_arg_str_opt(args, "genome"),
                         installed_only = isTRUE(mcp_arg_bool_opt(args, "installed_only"))))
      d <- as.data.frame(pw$value)
      art <- mcp_save_table_artifact(session, d, "annotations", "annotation catalogue")
      m <- mcp_manifest("table",
        data = paste0(nrow(d), " catalogue entr(ies) -> ", art$entry$path),
        artifacts = list(art$entry),
        warnings = pw$warnings,
        metadata = list(n = nrow(d), columns = as.character(names(d)),
                        preview = art$preview, output = art$entry$path))
      mcp_result_ok(list(mcp_text_content(paste(
        paste(utils::capture.output(print(utils::head(d, 10))), collapse = "\n"),
        "\nfull table: ", art$entry$path))), m)
    })
}

mcp_tool_install_annotation <- function() {
  list(
    name = "ggmod_install_annotation",
    description = paste0(
      "Install a built-in genome annotation (GTF + optional cytoband) into ",
      "the user cache so ggmod_resolve_region can use genome = \"<build>\" ",
      "without a custom GTF. Downloads to the annotation cache; the cache must ",
      "be inside GG_MOD_MCP_ROOTS when roots are configured."),
    inputSchema = mcp_schema_required(
      list(
        genome = mcp_schema_str("genome build to install, e.g. mm10 / hg38"),
        source = mcp_schema_str("catalogue source id (defaults to the entry's primary source)"),
        version = mcp_schema_str("catalogue version (defaults to the entry's latest)"),
        force = mcp_schema_bool("re-download even when cached", FALSE)),
      list("genome")),
    handler = function(args, session) {
      genome <- mcp_arg_str(args, "genome")
      mcp_annotation_policy()
      pw <- mcp_with_captured_warnings(function()
        install_annotation(genome,
                           source = mcp_arg_str_opt(args, "source"),
                           version = mcp_arg_str_opt(args, "version"),
                           force = isTRUE(mcp_arg_bool_opt(args, "force")),
                           quiet = TRUE))
      res <- pw$value
      info <- if (is.data.frame(res)) res else as.data.frame(res)
      txt <- paste0("installed annotation for ", genome, ": ",
                    paste(utils::capture.output(print(info)), collapse = "\n"))
      m <- mcp_manifest("summary",
        data = txt,
        artifacts = list(),
        warnings = pw$warnings,
        metadata = list(genome = genome,
                        path = if (!is.null(res) && !is.data.frame(res) &&
                                   is.character(res) && length(res) == 1L) res else NULL))
      mcp_result_ok(list(mcp_text_content(txt)), m)
    })
}
