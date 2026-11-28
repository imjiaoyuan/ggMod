# AI analysis orchestration ----------------------------------------------------

# One level above interpret_enrichment(): instead of reading finished result
# tables, the LLM reads the DATA INVENTORY (what files/assay/species the user
# has) and the ANALYSIS GOAL (what biological question they want answered),
# then orchestrates - it picks which ggMod functions to run, in what order,
# with which arguments, and writes a runnable R script skeleton. The model
# only ever sees file names, sizes and declared assay metadata, never file
# contents, so the same privacy posture as interpret_enrichment() holds.

#' Build the ggMod capability catalogue for the recommendation prompt
#'
#' Pure data (offline-testable): every exported entry point the model may
#' recommend, with its role, key arguments and when it applies. Kept as a
#' deliberate allow-list - the model cannot invent functions that are not
#' listed here, and a new export only needs one new entry to become
#' recommendable.
#' @keywords internal
mod_capability_catalogue <- function() {
  list(
    list(fun = "read_mod_bam", role = "read",
         args = "bam_path, chroms, max_reads, meth_thresh, can_thresh, mods",
         when = "parse per-read MM/ML modification calls from a DNA BAM"),
    list(fun = "read_rna_bam", role = "read",
         args = "bam_path, chroms, max_reads, gtf_file, exon_filter",
         when = "parse an RNA BAM (m6A/m5C naming, exon-only option)"),
    list(fun = "read_ct_bam", role = "read", args = "bam_path, chrom",
         when = "C/T-converted BAM (EM-seq/TAPS): calls at ref CpGs"),
    list(fun = "read_bedmethyl", role = "read",
         args = "path, chrom, start, end, min_coverage",
         when = "modkit bedMethyl pileup as aggregate per-position track"),
    list(fun = "read_modkit_extract", role = "read",
         args = "path, chrom, start, end, mods",
         when = "modkit extract per-read TSV (modcalls alternative input)"),
    list(fun = "read_modkit_dmr", role = "read",
         args = "path, mods, min_effect, alpha",
         when = "modkit DMR output TSV directly as regions"),
    list(fun = "read_bigwig", role = "read",
         args = "bw_file, chrom, start, end",
         when = "any bigWig track (ChIP/coverage/other assays)"),
    list(fun = "load_gtf_genes", role = "read", args = "gtf_file",
         when = "gene models for annotation, metagenes, exon filtering"),
    list(fun = "write_modcalls", role = "cache", args = "x, path",
         when = "extract once: cache parsed reads as a .modcalls dir"),
    list(fun = "read_modcalls", role = "cache", args = "path, chrom, start, end",
         when = "replay a .modcalls dir fast (no BAM re-parse)"),
    list(fun = "summarize_mod_positions", role = "aggregate",
         args = "mod_data", when = "per-position methylation summary table"),
    list(fun = "summarize_read_mods", role = "aggregate",
         args = "mod_data, file", when = "per-read modification statistics"),
    list(fun = "methylation_entropy", role = "aggregate",
         args = "mod_data, k, mod",
         when = "epigenetic entropy/heterogeneity per position"),
    list(fun = "ks_test_meth", role = "stats", args = "x, y",
         when = "KS test between two per-read methylation vectors"),
    list(fun = "run_segmeth", role = "stats",
         args = "bam_paths, intervals_bed, labels, predict_dmr",
         when = "aggregate per-BAM modification over BED intervals"),
    list(fun = "dmr_test", role = "stats",
         args = "segmeth_data, exper, control, min_calls, pval_col, pval_cutoff, logfc_col, logfc_cutoff",
         when = "two-sample Fisher DMR test on segmeth output (exper first)"),
    list(fun = "write_wgmeth", role = "stats",
         args = "bam_path, window, min_coverage, output_path, format",
         when = "genome-wide windowed methylation (bedMethyl/DSS)"),
    list(fun = "scan_phased_bam", role = "stats",
         args = "bam_path, chrom, start, end", when = "HP-tagged haplotype scan"),
    list(fun = "plot_locus", role = "plot",
         args = "bam_files, region, gtf_file, mods, max_reads, highlight_regions",
         when = "per-read 6-panel locus view (reads/prob/smooth/freq/coverage)"),
    list(fun = "plot_bigwig", role = "plot",
         args = "bw_files, region, gtf_file, bed_files, link_files",
         when = "multi-track genome browser from bigWigs"),
    list(fun = "plot_multiomics", role = "plot",
         args = "bw_files, bam_files, region, gtf_file",
         when = "bigwig tracks + per-read locus in one figure"),
    list(fun = "plot_circos", role = "plot",
         args = "bam_files, region, gtf_file, gene_name",
         when = "circular per-read view of one locus"),
    list(fun = "plot_circos_bigwig", role = "plot",
         args = "bw_files, region, gtf_file, gene_name, bed_files",
         when = "circos signal rings from bigWigs (chrM etc.)"),
    list(fun = "plot_motif", role = "plot",
         args = "bed_files, region, motif_strand, motif_colors",
         when = "standalone linear directional motif track"),
    list(fun = "plot_bed", role = "plot", args = "bed_files, region",
         when = "linear BED interval track"),
    list(fun = "plot_link", role = "plot", args = "bed_files, region",
         when = "arc/link track from paired BED"),
    list(fun = "plot_mod_frequency", role = "qc",
         args = "mod_data, top_n", when = "per-read modification frequency"),
    list(fun = "plot_mod_density", role = "qc",
         args = "mod_data, separate", when = "modification probability density"),
    list(fun = "plot_mod_composition", role = "qc",
         args = "mod_data", when = "call composition (mod/canonical/ambiguous)"),
    list(fun = "plot_mod_landscape", role = "qc",
         args = "mod_data, bin_width", when = "genome-wide modification landscape"),
    list(fun = "plot_genome_track", role = "qc",
         args = "mod_data, chrom, start, end", when = "single-chromosome track"),
    list(fun = "plot_metagene", role = "qc",
         args = "mod_data, n_bins", when = "gene-body aggregate metagene profile"),
    list(fun = "plot_cooccurrence", role = "qc",
         args = "mod_data", when = "mod co-occurrence per read"),
    list(fun = "plot_summary_composite", role = "qc",
         args = "mod_data, type, output_dir",
         when = "2-in-1 QC composite (composition|genomic)"),
    list(fun = "plot_segplot", role = "plot",
         args = "segmeth_data, type, samples",
         when = "segment/aggregate heatmap or profile from segmeth"),
    list(fun = "plot_meth_heatmap", role = "plot",
         args = "segmeth_data, samples, mods, cluster_samples",
         when = "sample x interval methylation heatmap"),
    list(fun = "plot_scoredist", role = "qc",
         args = "bam_paths, mods, n_sample", when = "per-mod score distributions"),
    list(fun = "plot_meth_scatter", role = "plot",
         args = "segmeth_data, exper, control, mod, show_density",
         when = "sample-vs-sample methylation scatter (exper vs control)"),
    list(fun = "plot_haplotype", role = "plot",
         args = "segmeth_a, segmeth_b, label_a, label_b",
         when = "allele/haplotype methylation comparison"),
    list(fun = "plot_dmr_volcano", role = "plot",
         args = "dmr_data, label_top, dmr_label", when = "DMR volcano from dmr_test output"),
    list(fun = "plot_dmr_heatmap", role = "plot",
         args = "dmr_data, mod, group_show",
         when = "up/down DMR methylation heatmap across exper/control"),
    list(fun = "plot_metagene_genes", role = "plot",
         args = "mod_data, genes, gtf_file", when = "line metagene over gene set"),
    list(fun = "plot_metagene_heatmap", role = "plot",
         args = "mod_data, genes, gtf_file",
         when = "per-gene gene-body heatmap from .modcalls"),
    list(fun = "plot_correlation", role = "plot",
         args = "segmeth_data, mod, method", when = "sample correlation heatmap"),
    list(fun = "annotate_regions", role = "annotate",
         args = "regions, gtf_file, cpg_file",
         when = "promoter/exon/intron/shore region annotation"),
    list(fun = "assign_region_genes", role = "annotate",
         args = "regions, gtf_file, upstream_kb, downstream_kb",
         when = "map regions to target genes + background universe"),
    list(fun = "enrich_features", role = "enrich",
         args = "annotated, background",
         when = "hypergeometric feature-category enrichment"),
    list(fun = "enrich_go", role = "enrich",
         args = "targets, universe, species",
         when = "GO enrichment (clusterProfiler, optional)"),
    list(fun = "enrich_kegg", role = "enrich",
         args = "targets, universe, species",
         when = "KEGG enrichment (clusterProfiler, optional)"),
    list(fun = "enrich_great", role = "enrich",
         args = "regions, species",
         when = "GREAT-style cis-regulatory enrichment (rGREAT, online)"),
    list(fun = "plot_enrichment", role = "enrich",
         args = "regions, background, gtf_file, method, species",
         when = "one-shot assign + enrich + figure"),
    list(fun = "plot_enrich_dotplot", role = "enrich",
         args = "res, n_terms", when = "dotplot over any enrichment table"),
    list(fun = "interpret_enrichment", role = "interpret",
         args = "annotated, feature_enrichment, gene_assignment",
         when = "AI markdown interpretation of finished enrichment tables"),
    list(fun = "save_plot", role = "io",
         args = "plot, output",
         when = "save any plot with its stored width/height")
  )
}

#' Describe one inventory entry for the prompt (name, size, assay, provenance)
#' @keywords internal
describe_inventory_entry <- function(entry) {
  if (is.character(entry)) entry <- list(path = entry)
  path <- entry$path %||% entry$file %||% entry$name %||% ""
  if (!nzchar(path)) stop("inventory entry needs a path/file/name field")
  label <- entry$label %||% entry$sample %||% ""
  assay <- tolower(entry$assay %||% entry$type %||% "")
  mod   <- entry$mods %||% entry$mod %||% ""
  note  <- entry$note %||% ""
  bits <- path
  info <- file.info(path)
  if (!is.na(info$size)) {
    bits <- paste0(bits, " (", format(info$size, big.mark = ","), " bytes)")
  }
  if (nzchar(label)) bits <- paste0(bits, ", label=", label)
  if (nzchar(assay)) bits <- paste0(bits, ", assay=", assay)
  if (nzchar(mod) && !identical(mod, "")) {
    if (is.character(mod)) mod <- paste(mod, collapse = "/")
    bits <- paste0(bits, ", mods=", mod)
  }
  if (nzchar(note)) bits <- paste0(bits, ", note=", note)
  bits
}

#' Guess the file kind from its extension (prompt hint only, never a gate)
#' @keywords internal
guess_inventory_kind <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("bam")) return("BAM (needs .bai beside it)")
  if (ext %in% c("bw", "bigwig")) return("bigWig")
  if (ext == "gtf" || grepl("\\.gtf\\.gz$", tolower(path))) return("GTF gene models")
  if (ext == "bed") return("BED intervals")
  if (ext == "fa" || ext == "fasta" || grepl("\\.(fa|fasta)\\.gz$", tolower(path)))
    return("reference FASTA (motif filtering)")
  if (grepl("bedmethyl|\\.modbed$", tolower(path)) ||
      grepl("\\.tsv(\\.gz)?$", tolower(path)) &&
      grepl("modkit|pileup", tolower(path)))
    return("modkit bedMethyl pileup")
  if (ext %in% c("tsv", "tsv.gz", "txt", "gz"))
    return("table (modcalls TSV / modkit extract / DMR output)")
  if (ext == "vcf" || ext == "vcf.gz") return("variants (VCF)")
  "unknown - set the 'assay' field if this matters"
}

#' Assemble the orchestration prompt from a data inventory + goal
#'
#' Pure string building (offline-testable like build_interpretation_prompt).
#' @keywords internal
build_recommendation_prompt <- function(inventory,
                                        goal,
                                        species      = NULL,
                                        genome       = NULL,
                                        mods         = NULL,
                                        samples      = NULL,
                                        constraints  = NULL,
                                        max_chars    = 15000L) {
  if (is.null(goal) || !nzchar(trimws(goal))) {
    stop("goal is required: describe the biological question in one or two ",
         "sentences", call. = FALSE)
  }
  lines <- c(
    "Design a ggMod analysis plan (R) for the data below.",
    "",
    paste0("## Goal\n", trimws(goal)))
  if (!is.null(species) && nzchar(species))
    lines <- c(lines, paste0("Species: ", species))
  if (!is.null(genome) && nzchar(genome))
    lines <- c(lines, paste0("Genome build: ", genome))
  if (!is.null(mods) && length(mods) && any(nzchar(mods)))
    lines <- c(lines, paste0("Modification types: ",
                             paste(mods, collapse = ", ")))
  if (!is.null(samples) && length(samples) && any(nzchar(samples)))
    lines <- c(lines, paste0("Samples/conditions: ", paste(samples, collapse = ", ")))

  lines <- c(lines, "", "## Data inventory")
  if (length(inventory)) {
    for (e in inventory) {
      d <- describe_inventory_entry(e)
      kind <- if (is.character(e)) guess_inventory_kind(e) else
        guess_inventory_kind(e$path %||% e$file %||% e$name %||% "")
      lines <- c(lines, paste0("- ", d, " [", kind, "]"))
    }
  } else {
    lines <- c(lines, "- none declared (plan should start with what to obtain)")
  }

  if (!is.null(constraints) && nzchar(trimws(constraints))) {
    lines <- c(lines, "", "## Constraints", trimws(constraints))
  }

  lines <- c(lines, "", "## ggMod capabilities you may recommend")
  for (cap in mod_capability_catalogue()) {
    lines <- c(lines, paste0("- ", cap$fun, "(", cap$args, ") - ", cap$when))
  }

  lines <- c(lines, "",
    "## Output format (STRICT JSON, no prose, no code fences)",
    "Return ONLY a JSON object:",
    '{"strategy": "one short paragraph on the overall approach",',
    ' "steps": [',
    '   {"id": 1, "title": "step title", "function": "ggMod function name",
      "args": "key=-value pairs as R code", "why": "why this step"}',
    ' ],',
    ' "script": "complete runnable R script (\\n escapes), ggMod:: prefixed,
      covering every step in order, with # comments",',
    ' "caveats": "one line on the main caveat"}',
    "Rules: only functions from the capabilities list; the script must run
      top-to-bottom after filling output paths; prefer caching reads with
      write_modcalls() when a BAM is reused; cite file paths from the
      inventory verbatim.")

  sizes <- cumsum(nchar(lines) + 1L)
  if (tail(sizes, 1L) > max_chars) {
    keep <- sum(sizes <= max_chars - 60L)
    lines <- c(lines[seq_len(max(keep, 1L))],
               "[... truncated to fit the prompt budget ...]")
  }
  paste(lines, collapse = "\n")
}

.RECOMMEND_SYSTEM <- paste(
  "You are a bioinformatics analysis orchestrator for the ggMod R package",
  "(nanopore DNA methylation / RNA modification visualisation). You do not",
  "interpret results - you decide WHICH analyses to run, in what order, and",
  "write the R script that runs them. Choose functions only from the provided",
  "capability list, wire real arguments from the data inventory, and prefer",
  "the cheapest path that answers the goal (cache with write_modcalls(),",
  "subset chromosomes early). Return strict JSON only.")

#' Quote a character vector as R source: c("a", "b") argument text
#' @keywords internal
qvec <- function(x) {
  if (!length(x)) return("c()")
  x <- vapply(as.character(x), qstr, character(1))
  paste0("c(", paste0(x, collapse = ", "), ")")
}

# Single quoted R literal for embedding one path/name in generated code.
# Windows paths (C:\Users\...) break naive quote-wrapping: \U opens a
# unicode escape the parser rejects (badUnicodeHex, CI windows job), so
# every embedded value goes through encodeString, which escapes
# backslashes, quotes and control characters (gxh 26-10-10).
qstr <- function(x) encodeString(as.character(x), quote = '"')

#' Heuristic fallback plan (no AI call): standard per-assay skeleton
#'
#' Used when `ai = FALSE` and as the offline-testable core of the
#' recommendation. Builds a deterministic plan from the inventory kinds.
#' @keywords internal
build_heuristic_plan <- function(inventory, goal, species = NULL,
                                 genome = NULL, mods = NULL,
                                 samples = NULL) {
  paths <- vapply(inventory, function(e) {
    if (is.character(e)) e else (e$path %||% e$file %||% e$name %||% "")
  }, character(1))
  kinds <- vapply(paths, guess_inventory_kind, character(1))
  has <- function(...) any(kinds %in% ...)
  bam   <- paths[kinds == "BAM (needs .bai beside it)"]
  # Two-sample gating (dmr_test etc.) reads `samples`; derive them from the
  # BAM names so a plain two-BAM inventory still produces the DMR chain.
  if (length(samples) < 2L && length(bam) >= 2L) {
    samples <- tools::file_path_sans_ext(basename(bam))
  }
  bw    <- paths[kinds == "bigWig"]
  gtf   <- paths[kinds == "GTF gene models"]
  bed   <- paths[kinds == "BED intervals"]
  pileup <- paths[grepl("bedMethyl", kinds)]

  steps <- list()
  add_step <- function(fun, title, why, args = "") {
    steps[[length(steps) + 1L]] <<- list(
      id = length(steps) + 1L, title = title, "function" = fun,
      args = args, why = why)
  }

  if (length(bam)) {
    add_step("read_mod_bam", "Parse per-read modification calls from BAMs",
             "everything downstream needs parsed mod calls",
             paste0("bam_path = ", qvec(bam)))
    add_step("write_modcalls", "Cache parsed reads",
             "replay windows without re-parsing the BAM", "x = mod_data, path = \"cache/\"")
    add_step("plot_summary_composite", "QC composites (composition + genomic)",
             "check call composition and genomic spread before trusting calls",
             "mod_data = mod_data, output_dir = \"output/qc\"")
    add_step("plot_locus", "Per-read locus views at candidate regions",
             "read-level evidence for the strongest signals",
             paste0("bam_files = ", qvec(bam),
                    if (length(gtf)) paste0(", gtf_file = ", qstr(gtf[1])) else "",
                    ", region = \"chr1:1-50000\""))
  }
  if (length(bw)) {
    add_step("plot_bigwig", "Multi-track browser view",
             "aggregate signal context around loci of interest",
             paste0("bw_files = ", qvec(bw),
                    if (length(gtf)) paste0(", gtf_file = ", qstr(gtf[1])) else "",
                    ", region = \"chr1:1-50000\""))
  }
  if (length(bam) && length(bed)) {
    add_step("run_segmeth", "Aggregate modification over BED intervals",
             "per-interval methylation enables group statistics",
             paste0("bam_paths = ", qvec(bam), ", ",
                    "intervals_bed = ", qstr(bed[1]),
                    if (length(samples) > 1L && length(samples) >= length(bam))
                      paste0(", labels = ", qvec(samples[seq_along(bam)])) else ""))
    add_step("plot_meth_heatmap", "Sample x interval methylation heatmap",
             "unsupervised structure check on the segmeth matrix",
             "segmeth_data = segmeth, min_calls = 10")
    add_step("plot_meth_scatter", paste0("Scatter ", samples[1], " vs ", samples[2]),
             "global methylation shift at a glance",
             paste0("segmeth_data = segmeth, exper = ", qstr(samples[1]),
                    ", control = ", qstr(samples[2])))
    if (length(samples) > 1L) {
      add_step("dmr_test", "Two-sample DMR test",
               paste0("compare ", samples[1], " vs ", samples[2]),
               paste0("segmeth_data = segmeth, exper = ", qstr(samples[1]),
                      ", control = ", qstr(samples[2])))
      add_step("plot_dmr_volcano", "DMR volcano", "effect vs significance overview",
               "dmr_data = dmrs, label_top = 10")
      add_step("plot_dmr_heatmap", "DMR methylation heatmap",
               "up/down blocks across exper and control",
               "dmr_data = dmrs")
    }
    if (length(gtf)) {
      add_step("annotate_regions", "Annotate DMRs", "genomic feature context",
               paste0("regions = dmrs, gtf_file = ", qstr(gtf[1])))
      add_step("assign_region_genes", "Map DMRs to target genes",
               "gene-level biological readout",
               paste0("regions = dmrs, gtf_file = ", qstr(gtf[1])))
      add_step("enrich_features", "Feature-category enrichment",
               "which genomic features carry the signal",
               "annotated = annot, background = bg_annotated")
    }
  }
  if (length(pileup) && !length(bam)) {
    add_step("read_bedmethyl", "Read bedMethyl pileups",
             "aggregate per-position tracks without BAMs",
             paste0("path = ", qstr(pileup[1])))
  }
  if (!length(steps)) {
    add_step("read_mod_bam", "Parse modification BAM",
             "start by parsing the primary per-read data",
             "bam_path = \"your.bam\"")
  }

  header <- paste0(
    "# ggMod analysis plan (heuristic skeleton)\n",
    "# Goal: ", trimws(goal), "\n",
    "# Fill the region / output paths before running.\n",
    "library(ggMod)\n\n",
    if (length(bam) && length(bam) > 1L) paste0(
      "# parse every BAM (per-read MM/ML calls), stack into one mod_data with\n",
      "# a `sample` column so downstream plots/QC split by sample\n",
      "mods <- lapply(", qvec(bam), ", function(b)\n",
      "  read_mod_bam(b, max_reads = 50000))\n",
      "mod_data <- combine_mod_data(mods, samples = ",
      if (length(samples) >= length(bam)) qvec(samples[seq_along(bam)]) else
        qvec(tools::file_path_sans_ext(basename(bam))), ")\n\n")
    else if (length(bam)) paste0(
      "mod_data <- read_mod_bam(", qstr(bam[1]),
      ", max_reads = 50000)\n\n")
    else "",
    if (length(pileup) && !length(bam)) paste0(
      "bedmethyl <- read_bedmethyl(", qstr(pileup[1]), ")\n\n") else "")
  bodies <- vapply(steps, function(s) {
      body <- switch(s[["function"]],
        read_mod_bam =,
        write_modcalls = NULL,  # read chain already emitted in the header
        plot_summary_composite = paste0(
          "dir.create(\"output/qc\", recursive = TRUE, showWarnings = FALSE)\n",
          "qc <- plot_summary_composite(mod_data, type = \"composition\",\n",
          "  output_dir = \"output/qc\")\n",
          "qc <- plot_summary_composite(mod_data, type = \"genomic\",\n",
          "  output_dir = \"output/qc\")\n"),
        plot_locus = paste0(
          "# per-read locus view: pick a region from the QC landscape / DMRs\n",
          "p <- plot_locus(bam_files = ", qvec(bam),
          if (length(gtf)) paste0(",\n  gtf_file = ", qstr(gtf[1]), "\n") else "\n",
          "  , region = \"chr1:1000000-1010000\", max_reads = 100)\n",
          "save_plot(p, \"output/locus.pdf\")\n"),
        run_segmeth = paste0(
          "segmeth <- run_segmeth(bam_paths = ", qvec(bam), "\n",
          if (length(samples) > 1L && length(samples) >= length(bam))
            paste0("  , labels = ", qvec(samples[seq_along(bam)]), "\n") else "",
          if (length(samples) > 1L)
            "  , predict_dmr = TRUE, pairwise_test = TRUE\n" else "",
          ",\n  intervals_bed = ", qstr(if (length(bed)) bed[1] else "regions.bed"), ")\n",
          "write.table(segmeth, \"output/segmeth.tsv\", sep = \"\\t\",\n",
          "  row.names = FALSE, quote = FALSE)\n"),
        dmr_test = paste0(
          "dmrs <- dmr_test(segmeth, exper = ", qstr(samples[1]), ",\n",
          "  control = ", qstr(samples[2]), ", min_calls = 10)\n",
          "dmrs <- dmrs[order(dmrs$padj), ]\n",
          "write.table(dmrs, \"output/dmrs.tsv\", sep = \"\\t\",\n",
          "  row.names = FALSE, quote = FALSE)\n"),
        plot_dmr_volcano = paste0(
          "save_plot(plot_dmr_volcano(dmrs, label_top = 10),\n",
          "  \"output/dmr_volcano.pdf\")\n"),
        plot_dmr_heatmap = paste0(
          "save_plot(plot_dmr_heatmap(dmrs),\n",
          "  \"output/dmr_heatmap.pdf\")\n"),
        plot_meth_heatmap = paste0(
          "save_plot(plot_meth_heatmap(segmeth, min_calls = 10),\n",
          "  \"output/segmeth_heatmap.pdf\")\n"),
        plot_meth_scatter = paste0(
          "save_plot(plot_meth_scatter(segmeth, exper = ", qstr(samples[1]),
          ", control = ", qstr(samples[2]), "),\n",
          "  \"output/segmeth_scatter.pdf\")\n"),
        annotate_regions = paste0(
          "annot <- annotate_regions(dmrs, gtf_file = ",
          qstr(if (length(gtf)) gtf[1] else "genes.gtf.gz"), ")\n",
          "bg_annot <- annotate_regions(read.table(",
          qstr(if (length(bed)) bed[1] else "regions.bed"), ", sep = \"\\t\"),\n",
          "  gtf_file = ", qstr(if (length(gtf)) gtf[1] else "genes.gtf.gz"), ")\n"),
        assign_region_genes = paste0(
          "ga <- assign_region_genes(dmrs, gtf_file = \"",
          if (length(gtf)) gtf[1] else "genes.gtf.gz", "\",\n",
          "  upstream_kb = 5, downstream_kb = 1)\n"),
        enrich_features = paste0(
          "fenr <- enrich_features(annot, bg_annot)\n",
          "write.table(fenr, \"output/feature_enrichment.tsv\", sep = \"\\t\",\n",
          "  row.names = FALSE, quote = FALSE)\n"),
        enrich_go =,
        enrich_kegg = paste0(
          "eonr <- ", s[["function"]], "(ga$targets, universe = ga$universe,\n",
          "  species = ", qstr(if (!is.null(species)) species else "mouse"), ")\n"),
        read_bedmethyl = NULL,
        plot_bigwig = paste0(
          "save_plot(plot_bigwig(bw_files = ", qvec(bw), "\n",
          if (length(gtf)) paste0("  , gtf_file = ", qstr(gtf[1]), "\n") else "",
          "  , region = \"chr1:1000000-1100000\"),\n",
          "  \"output/bigwig.pdf\")\n"),
        # default: commented skeleton the user fills in
        paste0("# ", s[["function"]], "(", s$args, ")\n"))
      if (is.null(body)) return("")
      paste0("# Step ", s$id, ": ", s$title, "\n", body, "\n")
    }, character(1))
  script <- paste0(header, paste(bodies, collapse = ""))
  list(strategy = paste0(
         "Heuristic plan for: ", trimws(goal), ". Parse per-read calls, QC them, ",
         "aggregate over intervals, test groups, annotate and enrich. Adjust ",
         "regions and output paths to your data."),
       steps = steps,
       script = script,
       caveats = "Heuristic skeleton: fill regions, sample names and output paths; verify against ?plot_locus / ?run_segmeth.")
}

#' Parse the JSON plan returned by the model
#' @keywords internal
parse_recommendation_json <- function(txt) {
  txt <- trimws(txt)
  # tolerate stray code fences / prose around the object; (?s) lets the
  # greedy . cross newlines - perl=TRUE alone does not
  if (!grepl("^\\{", txt)) {
    m <- regmatches(txt, regexpr("(?s)\\{.*\\}", txt, perl = TRUE))
    if (length(m)) txt <- m else stop("AI plan response is not JSON", call. = FALSE)
  }
  obj <- tryCatch(jsonlite::fromJSON(txt, simplifyVector = FALSE),
                  error = function(e)
                    stop("AI plan JSON failed to parse: ",
                         conditionMessage(e), call. = FALSE))
  if (is.null(obj$steps) || !is.list(obj$steps))
    stop("AI plan JSON has no 'steps' array", call. = FALSE)
  known <- vapply(mod_capability_catalogue(), function(c) c$fun, character(1))
  bad <- character(0)
  for (s in obj$steps) {
    if (is.null(s[["function"]])) next
    if (!s[["function"]] %in% known) bad <- c(bad, s[["function"]])
  }
  if (length(bad)) {
    warning("plan recommended unknown function(s): ",
            paste(unique(bad), collapse = ", "), " - dropping those steps",
            call. = FALSE)
    obj$steps <- Filter(function(s) is.null(s[["function"]]) ||
                          s[["function"]] %in% known, obj$steps)
  }
  obj
}

#' Render a plan object to markdown (CLI file + webui view)
#' @keywords internal
format_recommendation_md <- function(plan) {
  stopifnot(!is.null(plan$steps))
  hdr <- c("# ggMod analysis plan", "")
  if (!is.null(plan$strategy) && nzchar(plan$strategy))
    hdr <- c(hdr, plan$strategy, "")
  body <- vapply(plan$steps, function(s) {
    paste0(
      "## Step ", s$id %||% "?", ". ", s$title %||% s[["function"]] %||% "", "\n",
      if (!is.null(s[["function"]]) && nzchar(s[["function"]]))
        paste0("- **function**: `ggMod::", s[["function"]], "(", s$args %||% "", ")`\n") else "",
      if (!is.null(s$why) && nzchar(s$why)) paste0("- **why**: ", s$why, "\n") else "")
  }, character(1))
  out <- c(hdr, body, "", "## Runnable script", "", "```r",
           strsplit(plan$script %||% "", "\n", fixed = TRUE)[[1]], "```")
  if (!is.null(plan$caveats) && nzchar(plan$caveats))
    out <- c(out, "", "## Caveats", "", plan$caveats)
  paste(out, collapse = "\n")
}

#' AI-recommended analysis plan (orchestration, one level above
#' \code{interpret_enrichment()})
#'
#' Instead of reading finished enrichment tables, the model reads the DATA
#' INVENTORY (file paths, sizes, assay labels - never file contents) plus the
#' analysis GOAL and orchestrates: which ggMod functions to run, in what
#' order, with which arguments, ending in a runnable R script. With
#' \code{ai = FALSE} (or \code{offline = TRUE}) a deterministic heuristic
#' skeleton is built locally from the inventory file kinds - no key, no
#' network, fully testable.
#'
#' The recommended functions come from a curated capability catalogue; the
#' model cannot invent functions outside it (unknown names are dropped with a
#' warning). Only file metadata leaves the machine, same privacy posture as
#' \code{\link{interpret_enrichment}} (see
#' \code{\link[=interpret_enrichment]{ai_config()}} for the environment
#' variables).
#'
#' @param inventory Data inventory: a character vector of file paths, or a
#'   list of entries \code{list(path =, label =, assay =, mods =, note =)}
#'   (aliases \code{file}/\code{name}, \code{sample}, \code{type} accepted).
#'   \code{assay} values like \code{"dna_bam"}, \code{"rna_bam"},
#'   \code{"bedmethyl"}, \code{"bigwig"}, \code{"gtf"}, \code{"bed"},
#'   \code{"extract"} sharpen the recommendation.
#' @param goal Required free text: the biological question, one or two
#'   sentences (e.g. \code{"find DMRs between KO and WT hypothalamus and
#'   characterise their genomic distribution"}).
#' @param species,genome Optional metadata forwarded to the model.
#' @param mods Modification types of interest (\code{c("5mC", "5hmC")}).
#' @param samples Sample/condition names; two or more switch on the DMR
#'   branch of the heuristic plan.
#' @param constraints Free-text constraints (compute budget, must-include
#'   analyses, chromosome subsets).
#' @param ai \code{TRUE} (default) call the LLM; \code{FALSE} build the
#'   heuristic plan locally (no key needed).
#' @param provider,api_key,base_url,model,max_tokens,timeout_sec Passed to
#'   \code{\link{ai_complete}}.
#' @param verbose Print the privacy notice and prompt size.
#' @return A list of class \code{ggMod_plan} with elements \code{strategy},
#'   \code{steps} (id/title/function/args/why), \code{script}, \code{caveats};
#'   \code{attr "md"} carries the ready-to-write markdown rendering. The
#'   print method shows the markdown.
#' @export
#' @examples
#' \dontrun{
#' # offline heuristic skeleton (no key, no network)
#' plan <- plan_analysis(
#'   inventory = list(
#'     list(path = "ko.bam",  assay = "dna_bam", label = "KO"),
#'     list(path = "wt.bam",  assay = "dna_bam", label = "WT"),
#'     list(path = "mm10.gtf.gz", assay = "gtf")),
#'   goal = "find hypothalamus DMRs between KO and WT",
#'   samples = c("KO", "WT"), species = "mouse", genome = "mm10",
#'   ai = FALSE)
#' writeLines(attr(plan, "md"), "plan.md")
#'
#' # same inventory, LLM-orchestrated (needs GG_MOD_AI_API_KEY)
#' plan <- plan_analysis(..., ai = TRUE)
#' }
plan_analysis <- function(inventory    = list(),
                          goal,
                          species      = NULL,
                          genome       = NULL,
                          mods         = NULL,
                          samples      = NULL,
                          constraints  = NULL,
                          ai           = TRUE,
                          provider     = NULL,
                          api_key      = NULL,
                          base_url     = NULL,
                          model        = NULL,
                          max_tokens   = 8192L,
                          timeout_sec  = 180,
                          verbose      = TRUE) {
  if (is.character(inventory)) inventory <- as.list(inventory)
  if (!is.list(inventory)) stop("inventory must be a list or character vector")
  # the goal gates both paths - a goal-less heuristic plan is just as useless
  if (is.null(goal) || !nzchar(trimws(goal))) {
    stop("goal is required: describe the biological question in one or two ",
         "sentences", call. = FALSE)
  }

  if (!isTRUE(ai)) {
    plan <- build_heuristic_plan(inventory, goal, species = species,
                                 genome = genome, mods = mods, samples = samples)
    attr(plan, "md") <- format_recommendation_md(plan)
    attr(plan, "source") <- "heuristic"
    class(plan) <- c("ggMod_plan", "list")
    if (verbose) message("plan: heuristic skeleton built locally (no AI call)")
    return(plan)
  }

  prompt <- build_recommendation_prompt(inventory, goal,
    species = species, genome = genome, mods = mods, samples = samples,
    constraints = constraints)
  if (verbose) {
    message("plan: sending the data inventory (paths/sizes/assay labels only, ",
            "no file contents) to the AI endpoint")
  }
  res <- ai_complete(prompt, system_prompt = .RECOMMEND_SYSTEM,
                     provider = provider, api_key = api_key,
                     base_url = base_url, model = model,
                     max_tokens = max_tokens, timeout_sec = timeout_sec)
  plan <- parse_recommendation_json(res$content)
  if (is.null(plan$script) || !nzchar(plan$script)) {
    # model skipped the script: synthesise one from the steps it did give
    plan$script <- paste(vapply(plan$steps, function(s)
      paste0("# ", s$title %||% "", "\nggMod::", s[["function"]] %||% "", "(",
             s$args %||% "", ")"), character(1)), collapse = "\n\n")
  }
  attr(plan, "md") <- format_recommendation_md(plan)
  attr(plan, "usage") <- res$usage
  attr(plan, "model") <- res$model
  attr(plan, "source") <- "ai"
  class(plan) <- c("ggMod_plan", "list")
  plan
}

#' @export
print.ggMod_plan <- function(x, ...) {
  cat(attr(x, "md") %||% format_recommendation_md(x), sep = "\n")
  invisible(x)
}
