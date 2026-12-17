# =============================================================================
# ggMod WebUI — shared constants, validation, execution engine, R codegen
# =============================================================================
#
# This module contains every helper needed by the Shiny app. All ggMod calls
# go through ggMod:: (or ggMod:::) so the app works against the installed
# library — the same functions the CLI drives.

APP_PORT   <- 8790L   # fixed port (override with env GG_MOD_WEBUI_PORT)
APP_HOST   <- "127.0.0.1"  # override with env GG_MOD_WEBUI_HOST ("0.0.0.0" for LAN)
# runApp() serves the app with the working directory set to the app dir, which
# for an installed package sits inside the R library — relative paths would
# write into the package install. run_webui() exports the caller's cwd via
# GG_MOD_WEBUI_WD; source launches (Rscript app.R) keep getwd().
launch_dir <- function() {
  env <- Sys.getenv("GG_MOD_WEBUI_WD")
  if (nzchar(env)) env else getwd()
}
OUT_ROOT   <- file.path(launch_dir(), "output")
CACHE_ROOT <- file.path(OUT_ROOT, "webui_cache")   # per-session tabix replay cache
EXPORT_DIR <- file.path(OUT_ROOT, "webui")
UPLOAD_DIR <- file.path(OUT_ROOT, "webui_uploads") # browser fileInput uploads land here (per session)

# Browser file uploads. The app drives the native ggMod library on server-side
# files, so clicking a fileInput uploads it to a per-session dir and the
# resulting path is auto-filled into the (still editable) path field. Large
# genomics files / index pairs are often better referenced by path, so the text
# path field is kept alongside.
# Uploads live on the LEFT panel only: every data group carries its own control
# (`lp_` ids, see LP_GROUPS), so a file is added — and its track created — where
# the track list is, and the inspector stays a pure settings surface.
# No upload size cap: Shiny's default is 5 MB per request, far below any BAM /
# bigWig. This must live in global.R (not app.R) because run_webui() and
# shiny::runApp() use the classic two-file loader, which never sources app.R.
options(shiny.maxRequestSize = Inf)

# `text`/`state` are the fields the upload fills; `label` is shared by the
# left-panel control and the "Add Data" menu entry that reveals it.
UPLOAD_FIELDS <- list(
  lp_up_bam_files = list(text = "bam_files", state = "bam_files",    multiple = TRUE,
                      label = "Upload BAM(s)"),
  lp_up_gtf_file  = list(text = "gtf_file",  state = "gtf_file",     multiple = FALSE,
                      label = "Upload GTF"),
  lp_up_ref_fasta = list(text = "ref_fasta", state = "ref_fasta",    multiple = FALSE,
                      label = "Upload reference FASTA"),
  lp_up_bw_files  = list(text = "bw_files",  state = "bw_files",     multiple = TRUE,
                      label = "Upload bigWig(s)"),
  lp_up_bw_gtf    = list(text = "bw_gtf",    state = "gtf_file",     multiple = FALSE,
                      label = "Upload GTF"),
  lp_up_bw_bed    = list(text = "bw_bed_files", state = "bed_files", multiple = TRUE,
                      label = "Upload BED(s)"),
  lp_up_bw_links  = list(text = "bw_link_files", state = "link_files", multiple = TRUE,
                      label = "Upload link file(s)"),
  lp_up_bw_htmat  = list(text = "bw_ht_matrix", state = "ht_matrix", multiple = FALSE,
                      label = "Upload matrix"),
  lp_up_qc_bam    = list(text = "qc_bam",    state = "qc_bam",       multiple = TRUE,
                      label = "Upload BAM(s) (QC)"),
  lp_up_cir_gtf   = list(text = "gtf_file",  state = "gtf_file",     multiple = FALSE,
                      label = "Upload GTF"),
  lp_up_cir_bw    = list(text = "cir_bw_files", state = "cir_bw_files", multiple = TRUE,
                      label = "Upload bigWig(s)"),
  lp_up_cir_bed   = list(text = "cir_bed_files", state = "bed_files",  multiple = TRUE,
                      label = "Upload BED(s)"),
  lp_up_enr_regions = list(text = "enr_regions", state = "enr_regions", multiple = FALSE,
                        label = "Upload regions"),
  lp_up_enr_gtf     = list(text = "enr_gtf",     state = "enr_gtf",     multiple = FALSE,
                        label = "Upload GTF"),
  lp_up_enr_cpg     = list(text = "enr_cpg",     state = "enr_cpg",     multiple = FALSE,
                        label = "Upload CpG BED"),
  lp_up_enr_bg      = list(text = "enr_bg",      state = "enr_bg",      multiple = FALSE,
                        label = "Upload background"),
  lp_up_enr_plan    = list(text = "enr_plan_files", state = "enr_plan_files", multiple = TRUE,
                        label = "Upload data files"),
  lp_up_cytoband    = list(text = "cytoband_file", state = "cytoband_file", multiple = FALSE,
                        label = "Upload cytoband")
)

# Keyed by input id, which is what the observers iterate over. A group upload
# is an *add* affordance: the stored paths are appended to what is already
# listed, so clicking it twice never drops the first file.
ALL_UPLOAD_FIELDS <- local({
  out <- lapply(UPLOAD_FIELDS, function(meta) { meta$append <- TRUE; meta })
  names(out) <- names(UPLOAD_FIELDS)
  out
})

# Left-panel data groups, per mode. These are the groups an "Add Data" entry
# belongs to, and the ones that can take an upload. Each spec is
#   title   group heading, must match the trk_group() calls in server.R
#   key     the "Add Data" menu value that reveals it (NULL = never gated)
#   fields  state$s fields whose emptiness decides whether the group is worth
#           showing at all; content in any of them shows it without a click
#   upload  the lp_* input the group carries (NULL = no upload control)
#   always  TRUE for groups that are part of the mode's baseline layout, FALSE
#           for optional ones that only appear once the user asks for them
# Trk_group() consults this: a gated group renders NULL until its key was
# clicked or its fields hold something, which is what keeps the locus panel
# (BAMs + tracks) as short as it is.
LP_GROUPS <- list(
  locus = list(
    list(title = "BAM samples", key = "bam_files", always = TRUE,
         fields = "bam_files",    upload = "lp_up_bam_files"),
    list(title = "Reference",   key = "motif",     always = FALSE,
         fields = "ref_fasta",    upload = "lp_up_ref_fasta"),
    list(title = "Ideogram",    key = "cytoband",  always = FALSE,
         fields = "cytoband_file", upload = "lp_up_cytoband"),
    list(title = "Annotation",  key = "annot",     always = FALSE,
         fields = "gtf_file",     upload = "lp_up_gtf_file")
  ),
  bigwig = list(
    list(title = "BigWig",     key = "bw_files",      always = TRUE,
         fields = "bw_files",   upload = "lp_up_bw_files"),
    list(title = "Annotation", key = "annot",         always = TRUE,
         fields = "gtf_file",   upload = "lp_up_bw_gtf"),
    list(title = "BED",        key = "bw_bed_files",  always = TRUE,
         fields = "bed_files",  upload = "lp_up_bw_bed"),
    list(title = "Links",      key = "bw_link_files", always = TRUE,
         fields = "link_files", upload = "lp_up_bw_links"),
    list(title = "Heatmap",    key = "bw_ht_matrix",  always = TRUE,
         fields = "ht_matrix",  upload = "lp_up_bw_htmat")
  ),
  circos = list(
    list(title = "Signal rings", key = "bw_files",     always = TRUE,
         fields = "cir_bw_files", upload = "lp_up_cir_bw"),
    list(title = "Annotation",   key = "annot",        always = TRUE,
         fields = "gtf_file",     upload = "lp_up_cir_gtf"),
    list(title = "BED ring",     key = "bw_bed_files", always = TRUE,
         fields = "bed_files",    upload = "lp_up_cir_bed")
  ),
  multiomics = list(
    list(title = "BAM samples", key = "bam_files", always = TRUE,
         fields = "bam_files",  upload = "lp_up_bam_files"),
    list(title = "BigWig",      key = "bw_files",  always = TRUE,
         fields = "bw_files",   upload = "lp_up_bw_files"),
    list(title = "Annotation",  key = "annot",     always = TRUE,
         fields = "gtf_file",   upload = "lp_up_bw_gtf"),
    list(title = "Ideogram",    key = "cytoband",  always = FALSE,
         fields = "cytoband_file", upload = "lp_up_cytoband")
  ),
  qc = list(
    list(title = "QC figure", key = NULL, always = TRUE,
         fields = "qc_bam", upload = "lp_up_qc_bam")
  ),
  enrich = list(
    list(title = "Regions",    key = NULL, always = TRUE,
         fields = "enr_regions", upload = "lp_up_enr_regions"),
    list(title = "Annotation", key = NULL, always = TRUE,
         fields = "enr_gtf",     upload = "lp_up_enr_gtf"),
    list(title = "Background", key = NULL, always = TRUE,
         fields = "enr_bg",      upload = "lp_up_enr_bg"),
    list(title = "CpG",        key = NULL, always = TRUE,
         fields = "enr_cpg",     upload = "lp_up_enr_cpg"),
    list(title = "Plan data",  key = NULL, always = TRUE,
         fields = "enr_plan_files", upload = "lp_up_enr_plan")
  )
)

# The group spec a title maps to in a mode, or NULL for the plain (non-data)
# groups such as "Tracks" / "Options" / "Result view".
lp_group_spec <- function(mode, title) {
  specs <- LP_GROUPS[[mode]] %||% list()
  for (sp in specs) if (identical(sp$title, title)) return(sp)
  NULL
}

# Stable DOM id for a left-panel group: app.js scrolls/highlights it after an
# "Add Data" click. trk_group() in server.R sets the same id.
lp_group_id <- function(title) {
  paste0("trk-group-",
         gsub("^-|-$|--+", "", gsub("[^a-z0-9]+", "-", tolower(title))))
}

# Is any of the group's fields filled in? Content shows a gated group without
# the user having clicked "Add Data" for it (e.g. files restored from Examples).
lp_field_filled <- function(s, fields) {
  any(vapply(fields %||% character(0), function(f) {
    v <- s[[f]]
    length(v) > 0 && any(nzchar(trimws(as.character(v))))
  }, logical(1)))
}

# Should a group be rendered? Ungated groups always are; a gated one shows once
# its "Add Data" entry was clicked or it already holds data.
lp_group_visible <- function(sp, s, added) {
  if (is.null(sp) || isTRUE(sp$always)) return(TRUE)
  isTRUE(sp$key %in% (added %||% character(0))) || lp_field_filled(s, sp$fields)
}

# The upload control a data group carries, or NULL when it has none.
lp_upload_field <- function(upload_id) {
  if (is.null(upload_id)) return(NULL)
  meta <- ALL_UPLOAD_FIELDS[[upload_id]]
  if (is.null(meta)) return(NULL)
  upload_field(upload_id, meta$label %||% "Upload",
               multiple = isTRUE(meta$multiple))
}

upload_field <- function(id, label, multiple = TRUE) {
  shiny::fileInput(id, label, multiple = multiple, width = "100%")
}

# Copy uploaded fileInput output (data.frame with datapath/name/size/type) into a
# persistent per-session upload dir and return the written file paths. The
# browser temp files are removed after the request, so they must be copied now.
store_uploaded <- function(info, session_id, id) {
  if (is.null(info) || !is.data.frame(info) || nrow(info) == 0L) return(NULL)
  dir <- file.path(UPLOAD_DIR, session_id, id)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  out <- character(nrow(info))
  for (i in seq_len(nrow(info))) {
    src <- info$datapath[i]
    name <- basename(info$name[i])
    dst <- file.path(dir, name)
    if (file.copy(src, dst, overwrite = TRUE)) out[i] <- dst
    else warning("Failed to store upload: ", name)
  }
  out[nzchar(out)]
}

MOD_DNA <- c("5mC", "5hmC", "5fC", "5caC", "5hmU", "5fU", "5caU",
             "6mA", "8oxoG", "Xao", "4mC", "Inosine", "pseU",
             "2OmeC", "2OmeA", "2OmeG", "2OmeU")
MOD_RNA <- c("m6A", "m5C", "Inosine", "pseU", "2OmeC", "2OmeA", "2OmeG", "2OmeU")

THEMES_LOCUS <- c("classic", "bw", "minimal", "dark", "light", "void",
                  "nanopre", "track", "chrom")
THEMES_BIGWIG <- c("classic", "bw", "minimal", "gray", "dark", "light",
                   "void", "nanopre", "track")
KERNELS <- c("hanning", "hamming", "bartlett", "blackman", "flat")
COLOR_PRESETS <- c("default", "Set1", "Dark2", "Paired", "Accent", "Pastel1", "Spectral")

# --- Shared UI/HTML helpers. Must live here (global.R), not ui.R: in a classic
#     two-file Shiny app the ui.R helpers are not visible to server.R, so this
#     global scope is the place both sides can use. ----------------------------
theme_select <- function(id, label, choices, selected) {
  selectInput(id, label, choices = choices, selected = selected,
              width = "100%")
}

# Mode id -> (nav label, inspector title)
MODE_LABELS <- c(
  locus      = "Genome Viewer",
  multiomics = "MultiOmics",
  bigwig     = "BigWig",
  circos     = "Circos",
  qc         = "QC",
  enrich     = "Analysis"
)

# Package version, shown in the brand so a running app can always be matched
# against the installed library (the webui ships inside the package).
APP_VERSION <- local({
  v <- tryCatch(as.character(utils::packageVersion("ggMod")),
                error = function(e) NA_character_)
  if (is.na(v)) "dev" else v
})

# ---------------------------------------------------------------------------
# Genome annotation catalogue (built-in downloads, browser-style picker)
# ---------------------------------------------------------------------------
# The catalogue itself lives in the package (R/io-annot.R): the same registry
# backs `ggMod.R annotation list|install` and the picker below, so the CLI and
# the GUI can never disagree about which genome ids exist. This layer only
# caches the table for the session and formats it for the UI.

.annot_env <- new.env(parent = emptyenv())

#' Catalogue rows (one per genome x source x version), cached per session
annotation_catalog <- function(type = "gtf") {
  key <- paste0("df_", type)
  if (is.null(.annot_env[[key]])) {
    df <- tryCatch(ggMod::list_annotations(type = type),
                   error = function(e) NULL)
    .annot_env[[key]] <- if (is.null(df)) data.frame() else df
  }
  .annot_env[[key]]
}

#' Drop the cached table after an install/remove so statuses re-resolve
rescan_annotations <- function() {
  rm(list = ls(.annot_env), envir = .annot_env)
  invisible(NULL)
}

# Catalogue species names are Latin; the picker groups by the familiar name.
SPECIES_COMMON <- c(
  "Homo sapiens"             = "Human",
  "Mus musculus"             = "Mouse",
  "Rattus norvegicus"        = "Rat",
  "Danio rerio"              = "Zebrafish",
  "Drosophila melanogaster"  = "Fruit fly",
  "Caenorhabditis elegans"   = "C. elegans",
  "Gallus gallus"            = "Chicken",
  "Saccharomyces cerevisiae" = "Yeast",
  "Arabidopsis thaliana"     = "Arabidopsis",
  "Oryza sativa"             = "Rice",
  "Zea mays"                 = "Maize",
  "Solanum lycopersicum"     = "Tomato",
  "Glycine max"              = "Soybean",
  "Hordeum vulgare"          = "Barley",
  "Triticum aestivum"        = "Wheat",
  "Vitis vinifera"           = "Grape",
  "Populus trichocarpa"      = "Poplar"
)

#' Familiar (common) name for a catalogue species string
species_common <- function(sp) {
  out <- SPECIES_COMMON[sp]
  ifelse(is.na(out), sp, unname(out))
}

#' Genome choices for the toolbar dropdown, grouped by species (optgroups)
genome_choices <- function() {
  df <- annotation_catalog("gtf")
  if (nrow(df) == 0L) return(character(0))
  df <- df[!duplicated(df$genome), , drop = FALSE]
  sp <- species_common(df$species)
  out <- lapply(unique(sp), function(s) {
    sub <- df[sp == s, , drop = FALSE]
    stats::setNames(sub$genome, sprintf("%s (%s)", sub$genome, sub$assembly))
  })
  names(out) <- unique(sp)
  out
}

#' Catalogue rows for one genome (all sources/versions), installed first
annotation_rows <- function(genome) {
  df <- annotation_catalog("gtf")
  if (nrow(df) == 0L || is.null(genome) || !nzchar(genome)) return(df[0, ])
  hit <- df[df$genome == genome, , drop = FALSE]
  hit[order(is.na(hit$path), -as.numeric(hit$default)), , drop = FALSE]
}

#' Annotation + cytoband paths for a genome, downloading on demand
#'
#' Returns both file paths (empty string when unavailable) so the toolbar
#' dropdown can drive the gene track and the ideogram axis together — the
#' mockups change build in one place and expect both to follow.
resolve_genome <- function(genome, install = FALSE) {
  gtf <- cyto <- ""
  if (!is.null(genome) && nzchar(genome)) {
    gtf <- tryCatch(ggMod::annotation_path(genome, install = install),
                    error = function(e) "") %||% ""
    cyto <- tryCatch(ggMod::annotation_path(genome, type = "cytoband",
                                            install = install),
                     error = function(e) "") %||% ""
  }
  list(gtf = gtf, cytoband = cyto)
}

#' The GTF a run should actually use: an explicit path always wins, otherwise
#' the genome picker resolves to the cached built-in annotation.
effective_gtf <- function(s) {
  p <- s$gtf_file %||% ""
  if (nzchar(p)) return(p)
  resolve_genome(s$genome %||% "")$gtf
}

#' Same for the ideogram axis table
effective_cytoband <- function(s) {
  p <- s$cytoband_file %||% ""
  if (nzchar(p)) return(p)
  resolve_genome(s$genome %||% "")$cytoband
}

#' NULL-coercing wrapper for plot-function arguments
gtf_or_null <- function(s) {
  p <- effective_gtf(s)
  if (nzchar(p)) p else NULL
}

#' Cytoband path only when the ideogram axis is actually switched on
cytoband_or_null <- function(s) {
  if (!identical(s$chr_axis %||% "default", "ideogram")) return(NULL)
  p <- effective_cytoband(s)
  if (nzchar(p)) p else NULL
}

#' Human-readable annotation status line for the inspector card
annotation_status_text <- function(genome) {
  rows <- annotation_rows(genome)
  if (nrow(rows) == 0L) {
    return(list(installed = FALSE,
                text = "No built-in annotation for this genome build."))
  }
  inst <- rows[!is.na(rows$path), , drop = FALSE]
  if (nrow(inst) > 0L) {
    r <- inst[1, , drop = FALSE]
    list(installed = TRUE, row = r, path = r$path,
         text = paste0(r$source, " ", r$version, "  ·  ",
                       r$size_mb, " MB  ·  ", r$released))
  } else {
    r <- rows[1, , drop = FALSE]
    list(installed = FALSE, row = r,
         text = paste0("Not installed · ", r$source, " ", r$version,
                       "  ·  ~", r$size_mb, " MB download"))
  }
}

#' Annotation label for the build badge next to the region box
#'
#' Shows the assembly when the build is a catalogue genome, so the toolbar
#' reads "hg38 · GRCh38" the way the mockups do.
genome_badge <- function(genome) {
  df <- annotation_catalog("gtf")
  hit <- df[df$genome == genome, , drop = FALSE]
  if (nrow(hit) == 0L) return(genome %||% "")
  asm <- hit$assembly[1]
  if (identical(asm, genome)) genome else paste0(genome, " \u00b7 ", asm)
}

#' Is this path one the catalogue itself resolved (inside the annotation cache),
#' rather than a user-typed or uploaded file?
#'
#' Switching genome build may drop a built-in path but must never discard a
#' custom GTF the user pointed at by hand.
is_builtin_annot_path <- function(p) {
  if (is.null(p) || length(p) == 0L) return(FALSE)
  p <- as.character(p)
  p <- trimws(p[nzchar(trimws(p))])
  if (!length(p)) return(FALSE)
  cache <- tryCatch(ggMod:::annotation_cache_dir(), error = function(e) NULL)
  if (is.null(cache) || !nzchar(cache)) return(FALSE)
  root <- normalizePath(cache, mustWork = FALSE)
  all(startsWith(normalizePath(p, mustWork = FALSE), root))
}

# Swatch colors for left-panel track rows (cycled per file index)
DEFAULT_TRACK_COLORS <- c("#377EB8", "#E8853D", "#59A14F", "#B07AA1",
                          "#E377C2", "#E15759", "#8CD17D", "#499894")

#' "50 kb" / "1 Mb" -> basepairs
parse_span_kb <- function(x) {
  n <- suppressWarnings(as.numeric(regmatches(x,
    regexec("^([0-9.]+)", trimws(x)))[[1]][2]))
  if (is.na(n)) return(50000)
  if (grepl("Mb", x, fixed = TRUE)) n * 1e6 else n * 1e3
}

#' Drop files whose basename is ticked off in the left panel. Order (and
#' therefore track order) is the raw comma-list order — reordering is done by
#' rewriting that list, not here.
apply_track_off <- function(files, off) {
  off <- off %||% character(0)
  if (!length(files) || !length(off)) return(files)
  files[!basename(files) %in% off]
}

#' Parallel labels/colors CSV (one entry per raw file) narrowed to the
#' effective (off-filtered) files. Returns "" when the CSV is empty or its
#' length does not match the raw file count (cannot be aligned -> drop).
subset_parallel_csv <- function(csv, raw, eff) {
  v <- split_csv(csv)
  if (!length(v) || !length(raw) || length(v) != length(raw)) return("")
  if (!length(eff)) return("")
  idx <- match(basename(eff), basename(raw))
  paste(v[idx], collapse = ",")
}

# ---- per-file track settings -------------------------------------------------
# The inspector raises one tab per bigWig (name / colour / y window). Entries are
# keyed by file BASENAME rather than by index so they survive a track reorder,
# a re-render of the pane and a re-typed path field.
track_cfg_one <- function(s, path) {
  tc <- s$track_cfg
  if (!is.list(tc)) return(list())
  tc[[basename(path)]] %||% list()
}

# The label plot_bigwig() falls back to, so an unnamed track still has one name
# per file (and the ylim lookup below stays aligned with the plotting code).
bw_default_label <- function(path) {
  sub("\\.[bB][wW]$", "",
      sub("\\.[bB][iI][gG][wW][iI][gG]$", "", basename(path)))
}

# Effective track label: the user's name, else the file name.
track_labels <- function(s, files) {
  vapply(files, function(f) {
    x <- track_cfg_one(s, f)$label
    if (is.null(x) || !nzchar(x)) bw_default_label(f) else as.character(x)
  }, character(1))
}

# Comma-joined values for one per-file field, or "" when nothing was set (so
# the plot function keeps its own default). A partial fill is completed from
# `fill` — a colour scale needs one value per track, and the labels need one
# name per track — so `labels`/`files` must be in display order.
track_parallel <- function(s, files, field, fill = NULL) {
  if (!length(files)) return("")
  v <- vapply(files, function(f) {
    x <- track_cfg_one(s, f)[[field]]
    if (is.null(x)) "" else as.character(x)
  }, character(1))
  if (!any(nzchar(v))) return("")
  if (!is.null(fill)) {
    fill <- rep(fill, length.out = length(files))
    v[!nzchar(v)] <- fill[!nzchar(v)]
  }
  paste(v, collapse = ",")
}

# Default track fill, mirroring palette_colors("Set1", n) in pl-bigwig.R — used
# only to complete a partially customised colour set.
BW_SET1 <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00",
             "#FFFF33", "#A65628", "#F781BF", "#999999")

# Per-track y windows as the named list plot_bigwig() takes, keyed by the
# effective track labels. Slots with an empty / non-numeric / inverted min-max
# are dropped (that track keeps its free scale).
track_ylim_arg <- function(s, files, labels) {
  out <- list()
  for (i in seq_along(files)) {
    c1 <- track_cfg_one(s, files[i])
    lo <- suppressWarnings(as.numeric(c1$ymin))
    hi <- suppressWarnings(as.numeric(c1$ymax))
    if (length(lo) == 1L && length(hi) == 1L && !is.na(lo) && !is.na(hi) && lo < hi)
      out[[labels[i]]] <- c(lo, hi)
  }
  if (!length(out)) NULL else out
}

# Left-panel pill text + swatch for the bigWig rows, taken from the per-file
# tabs so the panel and the canvas cannot disagree about a track's name or
# colour. Swatches fall back to the same Set1 ramp plot_bigwig() uses.
bw_pill_meta <- function(s, files) {
  if (!length(files)) return(list(labels = character(0), colors = character(0)))
  colors <- BW_SET1[rep_len(seq_along(BW_SET1), length(files))]
  for (i in seq_along(files)) {
    x <- track_cfg_one(s, files[i])$color
    if (!is.null(x) && nzchar(x)) colors[i] <- as.character(x)
  }
  list(labels = track_labels(s, files), colors = colors)
}

# The C/T-flagged subset of the current BAM list. Every --ctbam entry must
# also be in the main BAM list; we honour only the
# paths that are already listed (so the sample order, labels and colours the
# plot derives from bam_files stay aligned).
ctbam_subset <- function(s, bams) {
  ct <- basename(split_csv(s$ct_files %||% ""))
  if (!length(ct) || !length(bams)) return(character(0))
  bams[basename(bams) %in% ct]
}

# The A/G-flagged subset of the current BAM list (6mA substitution mode); same
# flag-on-the-sample-list handling as ctbam_subset().
agbam_subset <- function(s, bams) {
  ag <- basename(split_csv(s$ag_files %||% ""))
  if (!length(ag) || !length(bams)) return(character(0))
  bams[basename(bams) %in% ag]
}

# Default window for a fresh session: the ONT walkthrough of the final test
# dataset (chr17, dense 5mC/5hmC/6mA input). Each Examples entry carries its
# own `region` (see example_state()) - the fixtures live on different
# chromosomes/species, so one shared default cannot serve them all.
DEFAULT_REGION <- "chr17:31278000-31338000"
MAX_CACHE_ENTRIES <- 4L   # LRU cap on in-memory parse cache (per session)

# Dev convenience: fixture paths for the Examples modal (explicit load only).
test_fixture <- function(...) {
  for (root in c(launch_dir(), file.path(launch_dir(), "..", ".."))) {
    p <- file.path(root, "test", ...)
    if (file.exists(p)) return(normalizePath(p, mustWork = FALSE))
  }
  ""
}

# ---------------------------------------------------------------------------
# Small utilities
# ---------------------------------------------------------------------------

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

now_ms <- function() as.numeric(Sys.time()) * 1000

fmt_num <- function(x) format(x, big.mark = ",", scientific = FALSE)

#' Format a genomic span for the canvas footer: "14.78 kb" / "1.2 Mb"
fmt_span <- function(bp) {
  if (bp < 1000) return(paste0(bp, " bp"))
  if (bp < 1e6)  return(sprintf("%.2f kb", bp / 1e3))
  sprintf("%.2f Mb", bp / 1e6)
}

split_csv <- function(x) {
  if (is.null(x) || length(x) == 0L) return(character(0))
  x <- as.character(x)
  x <- x[!is.na(x)]
  if (length(x) == 0L) return(character(0))
  parts <- trimws(unlist(strsplit(x, ",", fixed = TRUE)))
  parts[nzchar(parts)]
}

csv_or_null <- function(x) {
  v <- split_csv(x)
  if (length(v)) v else NULL
}

# Numeric/string config fields are NA/"" when the user left them blank, but
# plot_locus reads NULL as "argument not supplied".
num_or_null <- function(x) if (length(x) == 1L && is.finite(x)) as.numeric(x) else NULL
# "0,0.4" -> c(0, 0.4) for the smoothed-heatmap fill limits; blank or malformed
# stays NULL so plot_locus keeps its pinned default.
num_pair_or_null <- function(x) {
  rv <- suppressWarnings(as.numeric(split_csv(x %||% "")))
  if (length(rv) == 2L && !anyNA(rv)) rv else NULL
}
str_or_null <- function(x) {
  x <- trimws(x %||% "")
  if (nzchar(x)) x else NULL
}

# show_mod_freq is tri-state in the library (NULL = auto-on for RNA without
# the smooth panel); the tracks checkbox can't hold NA, so NA in state means
# "unset" and resolves here — the checkbox shows the resolved value.
mod_freq_on <- function(s) {
  if (isTRUE(s$show_mod_freq)) TRUE
  else if (identical(s$show_mod_freq, FALSE)) FALSE
  else isTRUE(s$rna_mode) && !isTRUE(s$show_smoothed)
}

# Path fields hold either a comma string (typed/default) or a character vector
# (browser uploads write vectors into state) — normalize both to a vector.
paths_of <- function(x) {
  if (is.null(x)) return(character(0))
  if (length(x) > 1) return(trimws(x))
  split_csv(x)
}

paths_or_null <- function(x) {
  v <- paths_of(x)
  if (length(v)) v else NULL
}

existing_paths <- function(x) {
  vapply(x, function(p) file.exists(p) && !dir.exists(p), logical(1))
}

# ---------------------------------------------------------------------------
# 1. Region parsing & pre-execution validation
# ---------------------------------------------------------------------------

#' Parse "chr19:56172382-56187168" -> list(chrom, start, end)
#' Returns NULL with a reason attribute when malformed.
parse_region <- function(s) {
  bad <- function(reason) list(ok = FALSE, reason = reason)
  if (is.null(s) || !is.character(s) || length(s) == 0L ||
      !nzchar(trimws(s))) {
    return(bad("Region is empty. Expected chr:start-end (e.g. chr19:56172382-56187168)"))
  }
  s <- trimws(s)
  # accept comma-grouped coordinates (chr19:56,172,382-56,187,168)
  s <- gsub("[[:space:],]", "", s)
  m <- regmatches(s, regexec("^([A-Za-z0-9_.]+):([0-9]+)-([0-9]+)$", s))[[1]]
  if (length(m) != 4L) {
    return(bad("[ERR: Invalid format. Expected chr:start-end (e.g. chr19:56172382-56187168)]"))
  }
  chrom <- m[2]
  start <- suppressWarnings(as.integer(m[3]))
  end   <- suppressWarnings(as.integer(m[4]))
  if (is.na(start) || is.na(end) || start < 1L) {
    return(bad("[ERR: Coordinates must be positive integers]"))
  }
  if (start >= end) {
    return(bad("[ERR: Start coordinate must be smaller than End]"))
  }
  list(ok = TRUE, chrom = chrom, start = start, end = end)
}

#' Pre-execution validation. Returns list(status, msg, parsed, paths).
#' status is one of: OK / FILE_NOT_FOUND / MISSING_BAI / MISSING_TBI /
#' INVALID_REGION / NO_INPUT / CONFLICT
validate_mode_inputs <- function(mode, s) {
  # enrich takes files, not a region; region is only required for the
  # genomic-window modes. QC's optional qc_region is checked here when set so
  # a malformed window fails fast instead of surfacing as an Rsamtools error.
  if (identical(mode, "qc")) {
    parsed <- list(ok = TRUE, chrom = NA_character_, start = NA_integer_, end = NA_integer_)
    for (tk in .qc_region_tokens(s$qc_region %||% "")) {
      chk <- parse_region(tk)
      if (!chk$ok) {
        return(list(status = "INVALID_REGION", msg = chk$reason, parsed = NULL))
      }
    }
  } else if (identical(mode, "enrich")) {
    parsed <- list(ok = TRUE, chrom = NA_character_, start = NA_integer_, end = NA_integer_)
  } else {
    parsed <- parse_region(s$region)
    if (!parsed$ok) {
      return(list(status = "INVALID_REGION", msg = parsed$reason, parsed = NULL))
    }
  }

  paths <- character(0)
  if (mode == "locus") {
    paths <- c(paths, s$bam_files)
    g <- effective_gtf(s); if (nzchar(g)) paths <- c(paths, g)
  } else if (mode == "multiomics") {
    paths <- c(paths, s$bam_files, s$bw_files)
    g <- effective_gtf(s); if (nzchar(g)) paths <- c(paths, g)
    if (nzchar(s$cytoband_file %||% "")) paths <- c(paths, s$cytoband_file)
  } else if (mode == "bigwig") {
    paths <- c(paths, s$bw_files)
    g <- effective_gtf(s); if (nzchar(g)) paths <- c(paths, g)
    paths <- c(paths, paths_of(s$bed_files), paths_of(s$link_files))
    if (nzchar(s$ht_matrix %||% "")) paths <- c(paths, s$ht_matrix)
  } else if (mode == "circos") {
    paths <- c(paths, paths_of(s$cir_bw_files))
    g <- effective_gtf(s); if (nzchar(g)) paths <- c(paths, g)
    paths <- c(paths, paths_of(s$bed_files))
  } else if (mode == "qc") {
    paths <- c(paths, split_csv(s$qc_bam))
  } else if (mode == "enrich") {
    paths <- c(paths, s$enr_regions)
    # the AI-plan view runs on the plan-files inventory instead of regions
    paths <- c(paths, paths_of(s$enr_plan_files))
    if (nzchar(s$enr_gtf %||% ""))  paths <- c(paths, s$enr_gtf)
    if (nzchar(s$enr_cpg %||% ""))  paths <- c(paths, s$enr_cpg)
    if (nzchar(s$enr_bg %||% ""))   paths <- c(paths, s$enr_bg)
  }

  paths <- unique(paths[nzchar(paths)])
  # qc must carry at least one BAM
  if (mode == "qc" && length(paths) == 0) {
    return(list(status = "NO_INPUT", parsed = parsed,
      msg = "[STATUS: NO_INPUT] QC needs at least one BAM file"))
  }
  missing <- paths[!file.exists(paths)]
  if (length(missing) > 0) {
    return(list(status = "FILE_NOT_FOUND", parsed = parsed,
      msg = paste0("[STATUS: FILE_NOT_FOUND] ", paste(basename(missing), collapse = ", "),
                   "\nFull path(s): ", paste(missing, collapse = "\n  "))))
  }

  # C/T and A/G substitution BAMs are a FLAG on the BAM list, so an entry that
  # is not in that list would be silently ignored (and then fail later as
  # "no MM/ML"). Say which path is unlisted.
  if (mode %in% c("locus", "multiomics")) {
    for (spec in list(list(field = "ct_files", short = "C/T substitution"),
                      list(field = "ag_files", short = "A/G substitution"))) {
      flagged <- split_csv(s[[spec$field]] %||% "")
      unlisted <- flagged[!basename(flagged) %in% basename(s$bam_files %||% character(0))]
      if (length(unlisted) > 0) {
        return(list(status = "CONFLICT", parsed = parsed,
          msg = paste0("[STATUS: CONFLICT] ", spec$short, " BAM(s) must also be ",
            "listed as a BAM input: ", paste(basename(unlisted), collapse = ", "),
            "\nAdd them to the BAM list above (each keeps its own position, label ",
            "and colour), or clear them from the ", spec$short, " field.")))
      }
    }
  }

  # BAM index check (locus / multiomics / qc)
  if (mode %in% c("locus", "multiomics", "qc")) {
    bams <- if (mode == "qc") split_csv(s$qc_bam) else s$bam_files
    # a multiomics run may carry only the signal block
    bams <- bams[nzchar(bams)]
    for (b in bams) {
      ok <- file.exists(paste0(b, ".bai")) ||
            file.exists(sub("\\.bam$", ".bai", b)) ||
            file.exists(paste0(b, ".csi")) ||
            file.exists(sub("\\.bam$", ".csi", b))
      if (!ok) {
        return(list(status = "MISSING_BAI", parsed = parsed,
          msg = paste0("[STATUS: MISSING_BAI] ", basename(b),
            "\nRun: samtools index ", b)))
      }
    }
  }

  # GTF index existence — NOTICE only (the package streams gzip GTF directly)
  gtf_eff <- effective_gtf(s)
  if (nzchar(gtf_eff) && !file.exists(paste0(gtf_eff, ".tbi")) &&
      !file.exists(sub("\\.gz$", ".tbi", gtf_eff))) {
    return(list(status = "OK", parsed = parsed, gtf_no_index = TRUE,
      msg = "[NOTICE: GTF has no .tbi index — will stream-decompress (slower for large files)]"))
  }

  list(status = "OK", parsed = parsed, gtf_no_index = FALSE,
       msg = "[READY] All inputs valid.")
}

# ---------------------------------------------------------------------------
# 2. Error mapping — turn package / C exceptions into actionable diagnostics
# ---------------------------------------------------------------------------

map_error <- function(e, mode, s) {
  m <- conditionMessage(e)
  hint <- function(h) paste0("[ERROR] ", m, "\n", h)
  if (grepl("index not found|No index|no index|[.]bai|[.]csi", m, ignore.case = TRUE) &&
      grepl("bam", m, ignore.case = TRUE)) {
    hint("[STATUS: MISSING_BAI] BAM index is missing. Run: samtools index <file.bam>")
  } else if (grepl("file not found", m, ignore.case = TRUE)) {
    hint("[STATUS: FILE_NOT_FOUND] Check the path exists and is readable.")
  } else if (grepl("no modification data|no MM/ML|no mm/ml tags", m, ignore.case = TRUE)) {
    hint("[ERROR: No MM/ML modification tags detected in BAM reads. Ensure data was processed via Dorado/Guppy/Modkit]")
  } else if (grepl("mutually exclusive|cannot be combined", m, ignore.case = TRUE)) {
    hint("[ERROR: Mutually exclusive inputs. Select either BAM or extractCalls]")
  } else if (grepl("invalid region|expected chr:", m, ignore.case = TRUE)) {
    hint("[ERR: Invalid region format. Expected chr:start-end (e.g. chr8:105535000-105650000)]")
  } else if (grepl("cannot open|failed to open|no such file", m, ignore.case = TRUE)) {
    hint("[STATUS: FILE_NOT_FOUND] The file could not be opened for reading.")
  } else {
    hint("Check the inputs above and the R console for the full traceback.")
  }
}

# ---------------------------------------------------------------------------
# 3. In-memory parse cache + tabix replay layer (two-layer cache)
# ---------------------------------------------------------------------------
#
# Layer 1 (in memory): per (file, chrom, parse-params) parsed mod_data from
#   read_mod_bam(). Layer 2 (disk): a bgzip+tabix .modcalls directory holding
#   the current genomic window, written with write_modcalls() once per window
#   and replayed with plot_locus(modcalls_dir = <dir>), which fetches the window
#   via Rsamtools tabix random access.
#
# Aesthetic-only changes (smooth kernel, window size, theme, colors, track
# toggles, thresholds applied at plot time, gene display) never touch the BAM
# again — they either reuse the window dir or regenerate it from the cached
# chromosome data in memory.

create_cache_manager <- function() {
  env <- new.env(parent = emptyenv())
  env$entries <- list()   # ordered: oldest first
  env$dirs    <- character(0)
  suppressWarnings(dir.create(CACHE_ROOT, recursive = TRUE, showWarnings = FALSE))

  data_key <- function(mode, s, parsed) {
    paste(c(
      mode,
      paste(s$bam_files, collapse = "|"),
      s$rna_mode %||% FALSE,
      paste(basename(ctbam_subset(s, s$bam_files)), collapse = "|"),
      paste(basename(agbam_subset(s, s$bam_files)), collapse = "|"),
      s$mods %||% "any",
      s$meth_thresh %||% "0.8",
      s$can_thresh %||% "0.8",
      s$show_ambiguous %||% FALSE,
      s$min_mapq %||% 0,          # applied at parse time (read_mod_bam)
      # read_flags / merge_mates / min_mods_calls are reads-panel semantics
      # applied inside plot_locus at draw time - the parsed calls and the
      # layer-2 window are identical under any of them, so they stay out of
      # this key on purpose (a change just re-plots from the same cache).
      parsed$chrom,
      parsed$start %||% "",       # the window now bounds the indexed BAM scan
      parsed$end %||% ""
    ), collapse = "\x1f")
  }

  get <- function(key) {
    env$entries[[key]]
  }

  put <- function(key, entry) {
    env$entries[[key]] <- entry
    ids <- names(env$entries)
    if (length(ids) > MAX_CACHE_ENTRIES) {
      drop <- setdiff(ids, tail(ids, MAX_CACHE_ENTRIES))
      for (k in drop) {
        unlink(file.path(CACHE_ROOT, k), recursive = TRUE, force = TRUE)
        env$entries[[k]] <- NULL
      }
    }
    invisible(entry)
  }

  clear <- function() {
    for (k in names(env$entries)) env$entries[[k]] <- NULL
    if (dir.exists(CACHE_ROOT)) {
      for (d in list.files(CACHE_ROOT, full.names = TRUE)) {
        unlink(d, recursive = TRUE, force = TRUE)
      }
    }
  }

  list(
    get = get, put = put, clear = clear, data_key = data_key,
    root = CACHE_ROOT
  )
}

# ---------------------------------------------------------------------------
# 4. Execution engine — native ggMod function dispatch with TryCatch
# ---------------------------------------------------------------------------

capture_msgs <- function(expr) {
  msgs <- character(0)
  warns <- character(0)
  res <- withCallingHandlers(
    tryCatch(withVisible(expr), error = function(e) structure(list(e = e), class = "try-catch-error")),
    message = function(m) {
      msgs <<- c(msgs, sub("\n$", "", conditionMessage(m)))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      warns <<- c(warns, sub("\n$", "", conditionMessage(w)))
      invokeRestart("muffleWarning")
    }
  )
  if (inherits(res, "try-catch-error")) {
    return(list(ok = FALSE, error = res$e, msgs = msgs, warns = warns))
  }
  list(ok = TRUE, value = res$value, visible = res$visible, msgs = msgs, warns = warns)
}

#' Execute one mode. Returns list(status, msg, result, elapsed_ms, code).
#' result: list(kind = "plot"|"table"|"grob", object = <obj>, attrs = c(w,h), meta)
run_mode <- function(mode, s, cache) {

  if (mode == "locus")    return(run_locus(s, cache))
  if (mode == "multiomics") return(run_multiomics(s))
  if (mode == "bigwig")   return(run_bigwig(s))
  if (mode == "circos")   return(run_circos(s))
  if (mode == "qc")       return(run_qc(s))
  if (mode == "enrich")   return(run_enrich(s))
  stop("Unknown mode: ", mode)
}

# --- Locus ---------------------------------------------------------------

run_locus <- function(s, cache) {
  t0 <- now_ms()

  # ---- validation (silent pre-checks) ----
  v <- validate_mode_inputs("locus", s)
  if (v$status != "OK") {
    return(list(status = v$status, msg = v$msg, result = NULL,
                elapsed_ms = now_ms() - t0))
  }
  parsed <- v$parsed
  bams <- s$bam_files
  if (length(bams) == 0) {
    return(list(status = "NO_INPUT", msg = "[ERROR: No BAM files provided]",
                result = NULL, elapsed_ms = now_ms() - t0))
  }

  mods <- if (nzchar(s$mods %||% "")) strsplit(s$mods, ",")[[1]] else NULL
  labels <- if (length(bams) == 1) basename(bams) else basename(bams)

  # Motif (reference-context) filter: only sent when both a reference and a
  # motif are set, exactly like the CLI's --ref/--motif pair.
  ref_fa  <- if (nzchar(s$ref_fasta %||% "")) s$ref_fasta else NULL
  motif_s <- if (nzchar(s$motif %||% "")) s$motif else NULL
  motif_n <- suppressWarnings(as.integer(s$motif_size %||% NA))
  if (is.na(motif_n)) motif_n <- NULL

  # An empty "smooth span" box means NULL: the window auto-scales with the
  # number of called sites (auto_smooth_window_size()).
  sw_size <- suppressWarnings(as.integer(s$smooth_window_size %||% NA))
  if (is.na(sw_size)) sw_size <- NULL

  # ---- Layer 1: parse from BAM (only when the data key actually changed) ----
  dkey <- cache$data_key("locus", s, parsed)
  entry <- cache$get(dkey)
  source_note <- "cache"

  if (is.null(entry)) {
    chunk <- capture_msgs({
      # Region string for the indexed scan: parsed$chrom + the plotted window
      # bounds (parsed$start/end). A whole-chromosome scan of a 2-3 GB BAM
      # exhausts memory; the indexed window is what the figure needs anyway.
      bam_region <- if (!is.null(parsed$chrom) && !is.null(parsed$start))
        paste0(parsed$chrom, ":", parsed$start, "-", parsed$end) else parsed$chrom
      lapply(bams, function(b) {
        # C/T substitution is a per-file flag, marking one of
        # the BAM inputs rather than opening a separate list.
        is_ct <- basename(b) %in% basename(split_csv(s$ct_files %||% ""))
        is_ag <- basename(b) %in% basename(split_csv(s$ag_files %||% ""))
        if (isTRUE(s$rna_mode)) {
          ggMod::read_rna_bam(b, region = bam_region,
            meth_thresh = s$meth_thresh, can_thresh = s$can_thresh,
            keep_ambiguous = isTRUE(s$show_ambiguous),
            min_mapq = s$min_mapq %||% 0L,
            verbose = FALSE)
        } else if (is_ct) {
          ggMod::read_ct_bam(b, region = bam_region,
            meth_thresh = s$meth_thresh, can_thresh = s$can_thresh,
            keep_ambiguous = isTRUE(s$show_ambiguous),
            min_mapq = s$min_mapq %||% 0L,
            verbose = FALSE)
        } else if (is_ag) {
          ggMod::read_ag_bam(b, region = bam_region,
            meth_thresh = s$meth_thresh, can_thresh = s$can_thresh,
            keep_ambiguous = isTRUE(s$show_ambiguous),
            min_mapq = s$min_mapq %||% 0L,
            verbose = FALSE)
        } else {
          ggMod::read_mod_bam(b, region = bam_region,
            meth_thresh = s$meth_thresh, can_thresh = s$can_thresh,
            mods = mods, keep_ambiguous = isTRUE(s$show_ambiguous),
            min_mapq = s$min_mapq %||% 0L,
            verbose = FALSE)
        }
      })
    })
    if (!chunk$ok) {
      return(list(status = "ERROR", msg = map_error(chunk$error, "locus", s),
                  msgs = chunk$msgs, result = NULL, elapsed_ms = now_ms() - t0))
    }
    md_list <- chunk$value

    if (all(vapply(md_list, nrow, integer(1)) == 0L)) {
      return(list(status = "WARN", result = NULL, elapsed_ms = now_ms() - t0,
        msg = paste0(
          "[WARNING: 0 modified reads found in target region. Check: (1) Chromosome ",
          "naming ('", parsed$chrom, "' vs 'chr", parsed$chrom, "'); (2) MAPQ ",
          "threshold; (3) BAM covers ", parsed$chrom, "; (4) MM/ML tags present \n",
          "(Dorado/Guppy/Modkit) in the BAM?]")
        , msgs = chunk$msgs))
    }

    entry <- list(parsed = lapply(md_list, as.data.frame), chrom = parsed$chrom)
    cache$put(dkey, entry)
    source_note <- "parsed-from-bam"
    gc()
  }

  # ---- Layer 2: windowed tabix dir for the current region ----
  if (length(entry$parsed) == 1L) {
    cache_dir <- file.path(cache$root, dkey,
      sprintf("%s_%d_%d.modcalls", parsed$chrom, parsed$start, parsed$end))
    marker <- file.path(cache_dir, "WINDOW.ok")
    needs_write <- !file.exists(marker)
    if (needs_write) {
      # Keep only modifications inside the window (+small flank for read spans)
      win <- entry$parsed[[1]]
      wk <- win[win$pos >= parsed$start - 500L & win$pos <= parsed$end + 500L, , drop = FALSE]
      if (nrow(wk) == 0L) {
        return(list(status = "WARN", result = NULL, elapsed_ms = now_ms() - t0,
          msg = paste0(
            "[WARNING: no mod calls in ", parsed$chrom, ":", parsed$start, "-",
            parsed$end, " — try Zoom - or Step > ]")))
      }
        wchunk <- capture_msgs({
          suppressWarnings(unlink(cache_dir, recursive = TRUE, force = TRUE))
          ggMod::write_modcalls(wk, cache_dir)
          writeLines(as.character(Sys.time()), marker)
        })
        if (!wchunk$ok) {
          return(list(status = "ERROR", msg = map_error(wchunk$error, "locus", s),
                      msgs = wchunk$msgs, result = NULL, elapsed_ms = now_ms() - t0))
        }
    }

    # Replay through the fast tabix path — no BAM access
    pchunk <- capture_msgs({
      ggMod::plot_locus(
        modcalls_dir = cache_dir,
        region = paste0(parsed$chrom, ":", parsed$start, "-", parsed$end),
        mods = mods,
        bam_labels = labels,
        gtf_file = gtf_or_null(s),
        gene_biotype = csv_or_null(s$gene_biotype),
        exclude_genes = csv_or_null(s$exclude_genes),
        RNA_mode = isTRUE(s$rna_mode),
        meth_thresh = s$meth_thresh, can_thresh = s$can_thresh,
        smooth_func = s$smooth_func,
        smooth_window_size = sw_size,
        smooth_bin_size = s$smooth_bin_size %||% 1L,
        utr_height_ratio = s$utr_height_ratio %||% 0.5,
        theme = s$theme,
        chr_axis = s$chr_axis %||% "default",
        cytoband_file = cytoband_or_null(s),
        show_gene_panel = isTRUE(s$show_gene),
        show_meth_smooth = isTRUE(s$show_smoothed),
        show_read_lines = isTRUE(s$show_read),
        show_canonical = isTRUE(s$show_canonical),
        show_ambiguous = isTRUE(s$show_ambiguous),
        Exon_filter = isTRUE(s$exon_filter),
        show_mod_link = isTRUE(s$show_link),
        show_coverage = isTRUE(s$show_coverage),
        RNA_coverage = if (isTRUE(s$rna_mode)) isTRUE(s$show_coverage) else NULL,
        show_mod_prob = isTRUE(s$show_mod_prob),
        mod_prob_label = str_or_null(s$mod_prob_label),
        mod_prob_size = num_or_null(s$mod_prob_size),
        mod_prob_color = csv_or_null(s$mod_prob_color),
        mod_prob_alpha = num_or_null(s$mod_prob_alpha),
        show_meth_heatmap = isTRUE(s$show_meth_heatmap),
        meth_ht_color = csv_or_null(s$meth_ht_color),
        meth_ht_range = num_pair_or_null(s$meth_ht_range),
        Show_mod_freq = mod_freq_on(s),
        Freq_mincalls = as.integer(s$freq_mincalls %||% 5L),
        Freq_linewidth = s$freq_linewidth %||% 0.4,
        Freq_barwidth = num_or_null(s$freq_barwidth),
        Freq_alpha = s$freq_alpha %||% 0.85,
        Freq_style = str_or_null(s$freq_style),
        Freq_color_by = str_or_null(s$freq_color_by),
        Read_splice = if (is.na(s$read_splice %||% NA)) NULL else isTRUE(s$read_splice),
        read_flags = split_csv(s$read_flags %||% "primary"),
        merge_mates = !identical(s$merge_mates %||% TRUE, FALSE),
        min_mods_calls = as.integer(s$min_mods_calls %||% 0L),
        coverage_bams = if (isTRUE(s$show_coverage)) bams else NULL,
        ref_fasta = ref_fa, motif = motif_s, motif_size = motif_n,
        bam_colors = resolve_sample_colors(s)
      )
    })
  } else {
    # Multi-sample: plot_locus reads the BAMs itself on every call
    pchunk <- capture_msgs({
      ggMod::plot_locus(
        bam_files = bams,
        ctbam_files = ctbam_subset(s, bams),
        agbam_files = agbam_subset(s, bams),
        region = paste0(parsed$chrom, ":", parsed$start, "-", parsed$end),
        mods = mods, bam_labels = labels,
        gtf_file = gtf_or_null(s),
        gene_biotype = csv_or_null(s$gene_biotype),
        exclude_genes = csv_or_null(s$exclude_genes),
        RNA_mode = isTRUE(s$rna_mode),
        meth_thresh = s$meth_thresh, can_thresh = s$can_thresh,
        smooth_func = s$smooth_func,
        smooth_window_size = sw_size,
        smooth_bin_size = s$smooth_bin_size %||% 1L,
        utr_height_ratio = s$utr_height_ratio %||% 0.5,
        theme = s$theme,
        chr_axis = s$chr_axis %||% "default",
        cytoband_file = cytoband_or_null(s),
        show_gene_panel = isTRUE(s$show_gene),
        show_meth_smooth = isTRUE(s$show_smoothed),
        show_read_lines = isTRUE(s$show_read),
        show_canonical = isTRUE(s$show_canonical),
        show_ambiguous = isTRUE(s$show_ambiguous),
        Exon_filter = isTRUE(s$exon_filter),
        show_mod_link = isTRUE(s$show_link),
        show_coverage = isTRUE(s$show_coverage),
        RNA_coverage = if (isTRUE(s$rna_mode)) isTRUE(s$show_coverage) else NULL,
        show_mod_prob = isTRUE(s$show_mod_prob),
        mod_prob_label = str_or_null(s$mod_prob_label),
        mod_prob_size = num_or_null(s$mod_prob_size),
        mod_prob_color = csv_or_null(s$mod_prob_color),
        mod_prob_alpha = num_or_null(s$mod_prob_alpha),
        show_meth_heatmap = isTRUE(s$show_meth_heatmap),
        meth_ht_color = csv_or_null(s$meth_ht_color),
        meth_ht_range = num_pair_or_null(s$meth_ht_range),
        Show_mod_freq = mod_freq_on(s),
        Freq_mincalls = as.integer(s$freq_mincalls %||% 5L),
        Freq_linewidth = s$freq_linewidth %||% 0.4,
        Freq_barwidth = num_or_null(s$freq_barwidth),
        Freq_alpha = s$freq_alpha %||% 0.85,
        Freq_style = str_or_null(s$freq_style),
        Freq_color_by = str_or_null(s$freq_color_by),
        Read_splice = if (is.na(s$read_splice %||% NA)) NULL else isTRUE(s$read_splice),
        read_flags = split_csv(s$read_flags %||% "primary"),
        merge_mates = !identical(s$merge_mates %||% TRUE, FALSE),
        min_mods_calls = as.integer(s$min_mods_calls %||% 0L),
        coverage_bams = if (isTRUE(s$show_coverage)) bams else NULL,
        ref_fasta = ref_fa, motif = motif_s, motif_size = motif_n,
        min_mapq = s$min_mapq,
        bam_colors = resolve_sample_colors(s)
      )
    })
    source_note <- "multi-sample:bam"
  }

  if (!pchunk$ok) {
    return(list(status = "ERROR", msg = map_error(pchunk$error, "locus", s),
                msgs = pchunk$msgs, result = NULL, elapsed_ms = now_ms() - t0))
  }
  p <- pchunk$value

  attrs <- c(w = attr(p, "width") %||% 10, h = attr(p, "height") %||% 6)
  meta <- list(
    source = source_note,
    samples = length(entry$parsed),
    chrom = parsed$chrom, start = parsed$start, end = parsed$end,
    span = parsed$end - parsed$start + 1L,
    mods = paste(mods %||% "any", collapse = ",")
  )

  return(list(status = "OK", result = list(kind = "plot", object = p, attrs = attrs),
              meta = meta, msgs = pchunk$msgs, warns = pchunk$warns,
              msg = sprintf("[OK] %d sample(s), %d call(s) on %s (%s) | span %s",
                length(entry$parsed),
                sum(vapply(entry$parsed, nrow, integer(1))),
                meta$chrom, source_note, fmt_span(meta$span)),
              elapsed_ms = now_ms() - t0))
}

# --- MultiOmics ----------------------------------------------------------
#
# The integrated browser figure: one window with the bigWig block on top of the
# locus block. The reads block is handed over as plot_multiomics(locus_args = )
# instead of being replayed through the locus cache, because that cache holds a
# single-sample .modcalls window while this figure owns both blocks — a cached
# window would have to be re-driven for every bigWig-side change anyway.

run_multiomics <- function(s) {
  t0 <- now_ms()
  v <- validate_mode_inputs("multiomics", s)
  if (v$status != "OK") {
    return(list(status = v$status, msg = v$msg, result = NULL,
                elapsed_ms = now_ms() - t0))
  }
  parsed <- v$parsed
  # `bam_files` / `bw_files` default to "" (an unfilled field), so drop the
  # blanks before deciding which blocks the figure has
  bams <- paths_of(s$bam_files)
  bws  <- paths_of(s$bw_files)
  if (length(bams) == 0L && length(bws) == 0L) {
    return(list(status = "NO_INPUT", result = NULL, elapsed_ms = now_ms() - t0,
      msg = paste("[ERROR: No input]",
        "Add a BAM (reads block), a bigWig (signal block) or both.")))
  }

  mods <- if (nzchar(s$mods %||% "")) strsplit(s$mods, ",")[[1]] else NULL
  locus_args <- list(
    mods = mods,
    RNA_mode = isTRUE(s$rna_mode),
    meth_thresh = s$meth_thresh, can_thresh = s$can_thresh,
    min_mapq = s$min_mapq %||% 0L,
    bam_colors = resolve_sample_colors(s)
  )
  if (length(split_csv(s$ct_files %||% ""))) {
    locus_args$ctbam_files <- ctbam_subset(s, bams)
  }
  if (length(split_csv(s$ag_files %||% ""))) {
    locus_args$agbam_files <- agbam_subset(s, bams)
  }
  # one theme per block: signal reads best on "bw", reads on "classic" —
  # each rides inside its block's passthrough list (the unified theme= is
  # deprecated and would warn)
  locus_args$theme <- s$locus_theme %||% "classic"

  chunk <- capture_msgs({
    args <- list(
      region = paste0(parsed$chrom, ":", parsed$start, "-", parsed$end),
      gtf_file = gtf_or_null(s),
      cytoband_file = cytoband_or_null(s),
      chr_axis = s$chr_axis %||% "default",
      x_axis = s$x_axis %||% "bottom",
      bw_height_ratio = s$bw_height_ratio %||% 1,
      raster_reads = isTRUE(s$raster_reads),
      bw_args = list(theme = s$bw_theme %||% "bw"),
      locus_args = locus_args
    )
    if (length(bams)) args$bam_files <- bams
    if (length(bws)) args$bw_files <- bws
    do.call(ggMod::plot_multiomics, args)
  })
  if (!chunk$ok) {
    return(list(status = "ERROR", msg = map_error(chunk$error, "multiomics", s),
                msgs = chunk$msgs, result = NULL, elapsed_ms = now_ms() - t0))
  }
  p <- chunk$value
  attrs <- c(w = attr(p, "width") %||% 10, h = attr(p, "height") %||% 6)
  meta <- list(
    source = if (length(bams)) "bam" else "bigwig-only",
    samples = length(bams),
    tracks = length(bws),
    chrom = parsed$chrom, start = parsed$start, end = parsed$end,
    span = parsed$end - parsed$start + 1L,
    mods = paste(mods %||% "any", collapse = ",")
  )
  return(list(status = "OK", result = list(kind = "plot", object = p, attrs = attrs),
              meta = meta, msgs = chunk$msgs, warns = chunk$warns,
              msg = sprintf("[OK] %d read sample(s), %d signal track(s) on %s | span %s",
                meta$samples, meta$tracks, meta$chrom, fmt_span(meta$span)),
              elapsed_ms = now_ms() - t0))
}

# --- BigWig --------------------------------------------------------------

run_bigwig <- function(s) {
  t0 <- now_ms()
  v <- validate_mode_inputs("bigwig", s)
  if (v$status != "OK") {
    return(list(status = v$status, msg = v$msg, result = NULL,
                elapsed_ms = now_ms() - t0))
  }
  parsed <- v$parsed
  bws <- s$bw_files
  if (length(bws) == 0) {
    return(list(status = "NO_INPUT", msg = "[ERROR: No bigWig files provided]",
                result = NULL, elapsed_ms = now_ms() - t0))
  }

  chunk <- capture_msgs({
    ggMod::plot_bigwig(
      bw_files = bws,
      region = paste0(parsed$chrom, ":", parsed$start, "-", parsed$end),
      bw_labels = csv_or_null(s$bw_labels),
      bw_colors = csv_or_null(s$bw_colors),
      ylim = if (is.list(s$ylim)) s$ylim else NULL,
      bw_alpha = s$bw_alpha %||% 0.7,
      baseline_width = s$baseline_width %||% 0.3,
      back_color = isTRUE(s$back_color),
      back_alpha = s$back_alpha %||% 0.15,
      highlight_region = csv_or_null(s$highlight_region),
      highlight_color = s$highlight_color %||% "#FFE066",
      highlight_alpha = s$highlight_alpha %||% 0.25,
      gtf_file = gtf_or_null(s),
      gene_biotype = csv_or_null(s$gene_biotype),
      exclude_genes = csv_or_null(s$exclude_genes),
      show_gene_track = isTRUE(s$show_gene_track),
      utr_height_ratio = s$utr_height_ratio %||% 0.5,
      theme = s$theme,
      chr_axis = s$chr_axis %||% "default",
      cytoband_file = cytoband_or_null(s),
      bw_ht = isTRUE(s$heatmap),
      y_scale = s$y_scale,
      show_ylim = isTRUE(s$show_ylim),
      binSize = if (!is.na(s$bin_size)) s$bin_size else NULL,
      bed_files = paths_or_null(s$bed_files),
      bed_labels = csv_or_null(s$bed_labels),
      bed_colors = csv_or_null(s$bed_colors),
      bed_height = s$bed_height %||% 0.1,
      bed_space = s$bed_space %||% 0.2,
      link_files = paths_or_null(s$link_files),
      link_labels = csv_or_null(s$link_labels),
      link_colors = csv_or_null(s$link_colors),
      link_color_col = s$link_color_col %||% "value",
      link_palette = csv_or_null(s$link_palette),
      link_linewidth = s$link_linewidth %||% 0.5,
      link_linetype = s$link_linetype %||% "solid",
      link_arc_height = s$link_arc_height %||% 0.5,
      link_space = s$link_space %||% 0.2,
      ht_matrix = if (nzchar(s$ht_matrix %||% "")) ggMod::read_expr_matrix(s$ht_matrix) else NULL,
      ht_color = csv_or_null(s$ht_color),
      ht_color_range = { rv <- suppressWarnings(as.numeric(
        strsplit(trimws(s$ht_range %||% ""), ",")[[1]]))
        if (length(rv) >= 2 && !anyNA(rv)) rv else NULL },
      ht_scale = s$ht_scale %||% "row",
      ht_pos = s$ht_pos %||% "right"
    )
  })
  if (!chunk$ok) {
    return(list(status = "ERROR", msg = map_error(chunk$error, "bigwig", s),
                msgs = chunk$msgs, result = NULL, elapsed_ms = now_ms() - t0))
  }
  p <- chunk$value
  attrs <- c(w = attr(p, "width") %||% 12, h = attr(p, "height") %||% 6)
  span <- parsed$end - parsed$start + 1L
  return(list(status = "OK",
    result = list(kind = "plot", object = p, attrs = attrs),
    msgs = chunk$msgs, warns = chunk$warns,
    msg = sprintf("[OK] %d track(s), span %s", length(bws), fmt_span(span)),
    elapsed_ms = now_ms() - t0))
}

# --- Circos ---------------------------------------------------------------

#' Circular multi-track view (plot_circos_bigwig)
#'
#' Distinct enough from the linear bigwig mode to stand alone: the y-limit
#' semantics, ring geometry and gene ring all differ, and the mockups ask for
#' circos as its own entry point rather than a toggle.
run_circos <- function(s) {
  t0 <- now_ms()
  v <- validate_mode_inputs("circos", s)
  if (v$status != "OK") {
    return(list(status = v$status, msg = v$msg, result = NULL,
                elapsed_ms = now_ms() - t0))
  }
  parsed <- v$parsed
  # state may hold either a comma string (generated code / defaults) or an
  # already-split vector (collect_cfg) -- normalise like every other mode
  bws <- paths_of(s$cir_bw_files)
  if (length(bws) == 0) {
    return(list(status = "NO_INPUT", msg = "[ERROR: No bigWig files provided]",
                result = NULL, elapsed_ms = now_ms() - t0))
  }

  ylim <- suppressWarnings(as.numeric(s$ylim %||% NA))
  if (is.na(ylim)) ylim <- NULL
  bin <- suppressWarnings(as.numeric(s$bin_size %||% NA))
  if (is.na(bin)) bin <- NULL
  # the circos readers still take a region string, exactly like the CLI mode
  region <- paste0(parsed$chrom, ":", parsed$start, "-", parsed$end)

  chunk <- capture_msgs({
    ggMod::plot_circos_bigwig(
      bw_files = bws,
      region = region,
      gtf_file = gtf_or_null(s),
      bw_labels = csv_or_null(s$cir_labels),
      bw_colors = csv_or_null(s$cir_colors),
      y_scale = s$y_scale,
      ylim = ylim,
      binSize = bin,
      ring_type = s$ring_type %||% "histogram",
      ring_gap = s$ring_gap %||% 0.4,
      ring_width = s$ring_width %||% 1.2,
      ring_alpha = s$ring_alpha %||% 0.9,
      ring_linewidth = s$ring_linewidth %||% 0.5,
      show_ylim = isTRUE(s$show_ylim),
      gene_ring_show = isTRUE(s$gene_ring_show),
      gene_name = csv_or_null(s$gene_name),
      bed_files = paths_or_null(s$bed_files),
      bed_labels = csv_or_null(s$bed_labels),
      bed_colors = csv_or_null(s$bed_colors),
      theme = s$theme %||% "void",
      base_size = s$base_size %||% 10,
      width = s$width %||% 8,
      height = s$height %||% 8
    )
  })
  if (!chunk$ok) {
    return(list(status = "ERROR", msg = map_error(chunk$error, "circos", s),
                msgs = chunk$msgs, result = NULL, elapsed_ms = now_ms() - t0))
  }
  p <- chunk$value
  attrs <- c(w = attr(p, "width") %||% (s$width %||% 8),
             h = attr(p, "height") %||% (s$height %||% 8))
  span <- parsed$end - parsed$start + 1L
  return(list(status = "OK",
    result = list(kind = "plot", object = p, attrs = attrs),
    msgs = chunk$msgs, warns = chunk$warns,
    msg = sprintf("[OK] %d ring(s), span %s", length(bws), fmt_span(span)),
    elapsed_ms = now_ms() - t0))
}

# --- Enrich ----------------------------------------------------------------

# Runs the whole post-processing chain (annotate -> feature enrichment ->
# gene assignment -> optional GO/KEGG/GREAT/AI) and returns the table (or the
# markdown report) selected by enr_display. The AI call runs in its own
# capture so a missing key/client degrades to a warning instead of losing the
# tables.
run_enrich <- function(s) {
  t0 <- now_ms()
  v <- validate_mode_inputs("enrich", s)
  if (v$status != "OK") {
    return(list(status = v$status, msg = v$msg, result = NULL,
                elapsed_ms = now_ms() - t0))
  }
  display <- s$enr_display %||% "features"
  cpg <- if (nzchar(s$enr_cpg %||% "")) s$enr_cpg else NULL
  bg <- if (nzchar(s$enr_bg %||% "")) s$enr_bg else NULL
  # native plot views (dotplot/barplot/lollipop) render the enrichment figure
  plot_views <- c("dotplot", "barplot", "lollipop")
  is_plot_view <- display %in% plot_views

  # The AI-plan view orchestrates instead of analysing: it needs the file
  # inventory + the goal, not the annotate chain, so it short-circuits here.
  if (identical(display, "plan")) return(.run_enrich_plan(s, t0))

  chunk <- capture_msgs({
    annotated <- ggMod::annotate_regions(s$enr_regions, gtf_file = s$enr_gtf,
                                         cpg_file = cpg, verbose = FALSE)
    feat <- NULL
    if (!is.null(bg)) {
      bg_annotated <- ggMod::annotate_regions(bg, gtf_file = s$enr_gtf,
                                              cpg_file = cpg, verbose = FALSE)
      feat <- ggMod::enrich_features(annotated, bg_annotated)
    }
    ga <- ggMod::assign_region_genes(s$enr_regions, gtf_file = s$enr_gtf,
                                     upstream_kb = s$enr_upkb,
                                     downstream_kb = s$enr_downkb,
                                     background = bg, verbose = FALSE)
    go <- kegg <- great <- NULL
    species <- s$enr_species
    if (isTRUE(s$enr_go) || isTRUE(s$enr_kegg)) {
      uni <- ga$universe$gene_id
      if (isTRUE(s$enr_go))
        go <- ggMod::enrich_go(ga$targets, universe = uni, species = species)
      if (isTRUE(s$enr_kegg))
        kegg <- ggMod::enrich_kegg(ga$targets, universe = uni, species = species)
    }
    if (isTRUE(s$enr_great))
      great <- ggMod::enrich_great(s$enr_regions, species = s$enr_genome)
    fig <- NULL
    if (is_plot_view) {
      fig_res <- go %||% kegg %||% great
      if (is.null(fig_res)) {
        warning("plot view needs a GO/KEGG/GREAT result - tick one above")
      } else {
        terms <- if (nzchar(s$enr_terms %||% "")) split_csv(s$enr_terms) else NULL
        draw_fn <- switch(display, dotplot = ggMod::plot_enrich_dotplot,
                          barplot = ggMod::plot_enrich_barplot,
                          lollipop = ggMod::plot_enrich_lollipop)
        fig <- draw_fn(fig_res, terms = terms,
                       n_terms = as.integer(s$enr_topn %||% 15))
      }
    }
    list(annotated = annotated, feat = feat, ga = ga,
         go = go, kegg = kegg, great = great, fig = fig)
  })
  if (!chunk$ok) {
    return(list(status = "ERROR", msg = map_error(chunk$error, "enrich", s),
                msgs = chunk$msgs, result = NULL, elapsed_ms = now_ms() - t0))
  }
  parts <- chunk$value

  # AI in its own capture: a missing key/client must not kill the tables
  md <- NULL
  ai_warns <- character(0)
  if (isTRUE(s$enr_ai)) {
    ai_chunk <- capture_msgs({
      ggMod::interpret_enrichment(
        annotated = parts$annotated, feature_enrichment = parts$feat,
        gene_assignment = parts$ga, go_results = parts$go,
        kegg_results = parts$kegg, great_results = parts$great,
        top_n = s$enr_topn,
        provider = if (nzchar(s$enr_ai_provider %||% "")) s$enr_ai_provider else NULL,
        model = if (nzchar(s$enr_ai_model %||% "")) s$enr_ai_model else NULL)
    })
    if (ai_chunk$ok) {
      md <- ai_chunk$value
    } else {
      ai_warns <- paste0("AI interpretation failed: ",
                         conditionMessage(ai_chunk$error))
      if (identical(display, "ai")) {
        return(list(status = "ERROR",
                    msg = map_error(ai_chunk$error, "enrich", s),
                    msgs = c(chunk$msgs, ai_chunk$msgs), result = NULL,
                    elapsed_ms = now_ms() - t0))
      }
    }
  }

  result <- switch(display,
    features = list(kind = "table",
      object = if (is.null(parts$feat)) data.frame(
        note = "no background supplied - feature enrichment skipped") else parts$feat),
    genes   = list(kind = "table", object = parts$ga$targets),
    go      = list(kind = "table", object = as.data.frame(parts$go %||% data.frame(
                 note = "GO enrichment not requested or no terms"))),
    kegg    = list(kind = "table", object = as.data.frame(parts$kegg %||% data.frame(
                 note = "KEGG enrichment not requested or no terms"))),
    great   = list(kind = "table", object = as.data.frame(parts$great %||% data.frame(
                 note = "GREAT not requested or returned no terms"))),
    dotplot =, barplot =, lollipop = {
      if (is.null(parts$fig)) list(kind = "table", object = data.frame(
        note = paste0(display,
                      " needs a GO/KEGG/GREAT result - tick one above and re-run")))
      else list(kind = "plot", object = parts$fig,
                attrs = c(w = attr(parts$fig, "width") %||% 8,
                          h = attr(parts$fig, "height") %||% 5))
    },
    ai      = list(kind = "md", object = md %||% "AI interpretation not requested"),
    stop("unknown enr_display: ", display))
  if (identical(display, "ai") && is.null(md)) {
    result$object <- "AI interpretation not requested (tick 'AI interpret' and re-run)"
  }

  list(status = "OK", result = result,
       msgs = chunk$msgs, warns = c(chunk$warns, ai_warns),
       msg = sprintf("[OK] %d region(s) annotated, %d target gene(s)",
                     nrow(parts$annotated), nrow(parts$ga$targets)),
       elapsed_ms = now_ms() - t0)
}

# The "AI plan" result view: orchestrate instead of analyse. The inventory is
# the plan-files list (plus regions/gtf when set), the goal comes from the
# goal box. An AI failure (no key / no client / offline) degrades to the local
# heuristic plan instead of an error, so the view always returns something.
.run_enrich_plan <- function(s, t0) {
  goal <- trimws(s$enr_goal %||% "")
  if (!nzchar(goal)) {
    return(list(status = "INVALID", result = NULL, elapsed_ms = now_ms() - t0,
      msg = "[STATUS: INVALID] AI plan needs a goal - type the biological question into the Goal box"))
  }
  files <- unique(c(paths_of(s$enr_plan_files), paths_of(s$enr_regions),
                     paths_of(s$enr_gtf)))
  if (length(files) == 0L) {
    return(list(status = "NO_INPUT", result = NULL, elapsed_ms = now_ms() - t0,
      msg = "[STATUS: NO_INPUT] AI plan needs data files - list them under Plan data (left panel)"))
  }
  chunk <- capture_msgs({
    ggMod::plan_analysis(
      inventory = files, goal = goal,
      species = if (nzchar(s$enr_species %||% "")) s$enr_species else NULL,
      genome  = if (nzchar(s$enr_genome %||% "")) s$enr_genome else NULL,
      provider = if (nzchar(s$enr_ai_provider %||% "")) s$enr_ai_provider else NULL,
      model = if (nzchar(s$enr_ai_model %||% "")) s$enr_ai_model else NULL,
      verbose = FALSE)
  })
  if (chunk$ok) {
    plan <- chunk$value
    return(list(status = "OK",
      result = list(kind = "md", object = attr(plan, "md")),
      msgs = chunk$msgs,
      msg = sprintf("[OK] %s plan: %d step(s)%s",
                    attr(plan, "source") %||% "ai", length(plan$steps),
                    if (identical(attr(plan, "source"), "ai")) "" else
                      " (local heuristic - no AI key reachable)"),
      elapsed_ms = now_ms() - t0))
  }
  # degrade to the heuristic plan, never a dead end
  hchunk <- capture_msgs({
    ggMod::plan_analysis(inventory = files, goal = goal, ai = FALSE,
      species = if (nzchar(s$enr_species %||% "")) s$enr_species else NULL,
      genome  = if (nzchar(s$enr_genome %||% "")) s$enr_genome else NULL,
      verbose = FALSE)
  })
  if (!hchunk$ok) {
    return(list(status = "ERROR", result = NULL,
      msg = map_error(hchunk$error, "enrich", s), msgs = chunk$msgs,
      elapsed_ms = now_ms() - t0))
  }
  plan <- hchunk$value
  list(status = "OK",
    result = list(kind = "md", object = attr(plan, "md")),
    msgs = c(chunk$msgs, hchunk$msgs),
    warns = paste0("AI plan failed (", conditionMessage(chunk$error),
                   ") - served the local heuristic plan"),
    msg = sprintf("[OK] heuristic plan: %d step(s) (AI call failed)",
                  length(plan$steps)),
    elapsed_ms = now_ms() - t0)
}

# --- QC ------------------------------------------------------------------

run_qc <- function(s) {
  t0 <- now_ms()
  v <- validate_mode_inputs("qc", s)
  if (v$status != "OK") {
    return(list(status = v$status, msg = v$msg, result = NULL,
                elapsed_ms = now_ms() - t0))
  }
  # multi-sample QC: every BAM parsed separately and stacked with a `sample`
  # column via combine_mod_data(); a single BAM skips the combine step.
  # qc_labels (comma-separated) renames the samples in the reader stack (or the
  # plot-level sample_labels when combined); qc_colors (comma-separated,
  # optionally name = value) overrides the Set1 sample palette.
  qc_bams <- split_csv(s$qc_bam)
  qc_labels <- if (nzchar(s$qc_labels %||% "")) split_csv(s$qc_labels) else
    .qc_sample_labels(qc_bams)
  qc_colors <- split_csv(s$qc_colors %||% "")
  if (length(qc_colors) && length(qc_labels) &&
      length(qc_colors) != length(qc_labels) &&
      !any(grepl("=", qc_colors))) {
    return(list(status = "ERROR",
                msg = paste0("qc_colors: ", length(qc_colors), " colour(s) for ",
                             length(qc_labels), " sample(s) — give one per sample, ",
                             "or named 'sample = colour' pairs"),
                result = NULL, elapsed_ms = now_ms() - t0))
  }
  qc_region <- .qc_region_tokens(s$qc_region %||% "")
  # single opacity knob for every QC figure layer; mod_colors overrides the
  # composition donut palette (named mod = colour pairs, comma-separated)
  qc_alpha <- s$qc_alpha %||% 1
  if (!is.numeric(qc_alpha) || length(qc_alpha) != 1L ||
      is.na(qc_alpha) || qc_alpha < 0 || qc_alpha > 1) {
    return(list(status = "ERROR",
                msg = "qc_alpha must be a single number in [0, 1]",
                result = NULL, elapsed_ms = now_ms() - t0))
  }
  qc_mc <- NULL
  if (nzchar(s$qc_mod_colors %||% "")) {
    qc_mc <- .qc_named_colors(s$qc_mod_colors)
    if (is.null(qc_mc)) {
      return(list(status = "ERROR",
                  msg = "qc_mod_colors: give 'mod = colour' pairs, comma-separated",
                  result = NULL, elapsed_ms = now_ms() - t0))
    }
  }
  qc_sc <- NULL
  if (length(qc_colors)) {
    qc_sc <- qc_sample_palette(qc_labels)
    if (any(grepl("=", qc_colors))) {
      kv <- sub("^\\s*(.*?)\\s*=.*$", "\\1", qc_colors)
      val <- sub("^.*=\\s*", "", qc_colors)
      missing <- setdiff(kv, qc_labels)
      if (length(missing)) {
        return(list(status = "ERROR",
                    msg = paste0("qc_colors names unknown sample(s): ",
                                 paste(missing, collapse = ", "),
                                 " — known: ", paste(qc_labels, collapse = ", ")),
                    result = NULL, elapsed_ms = now_ms() - t0))
      }
      qc_sc[kv] <- val
    } else {
      qc_sc <- qc_sample_palette(qc_colors)
    }
  } else if (length(qc_bams) > 1L) {
    qc_sc <- qc_sample_palette(qc_labels)
  }
  chunk <- capture_msgs({
    if (length(qc_bams) > 1L) {
      mods <- lapply(qc_bams, function(b) {
        if (isTRUE(s$rna_mode)) {
          ggMod::read_rna_bam(b, region = qc_region,
            max_reads = s$max_reads, verbose = FALSE)
        } else {
          ggMod::read_mod_bam(b, region = qc_region,
            max_reads = s$max_reads, verbose = FALSE)
        }
      })
      names(mods) <- qc_labels
      md <- ggMod::combine_mod_data(mods)
    } else {
      md <- if (isTRUE(s$rna_mode)) {
        ggMod::read_rna_bam(qc_bams[1], region = qc_region,
                            max_reads = s$max_reads, verbose = FALSE)
      } else {
        ggMod::read_mod_bam(qc_bams[1], region = qc_region,
                            max_reads = s$max_reads, verbose = FALSE)
      }
    }
    if (is.null(md) || nrow(md) == 0) {
      stop("No modification data found in BAM file")
    }
    # figure labels must follow the assay: RNA data keeps m6A/m5C even when
    # the frame was read in a DNA-named path
    qc_rna <- isTRUE(s$rna_mode)
    # named per-region grouping for the frequency figure
    qc_grp <- .qc_group_pairs(s$qc_groups %||% "")
    plot <- switch(s$qc_plot,
      "composition" = ggMod::plot_summary_composite(md, type = "composition",
                       sample_colors = qc_sc, sample_alpha = qc_alpha,
                       mod_colors = qc_mc, RNA_mode = qc_rna),
      "genomic"     = ggMod::plot_summary_composite(md, type = "genomic",
                       chrom = if (nzchar(s$qc_chrom %||% "")) s$qc_chrom else NULL,
                       bin_width = s$bin_width, sample_colors = qc_sc,
                       sample_alpha = qc_alpha, RNA_mode = qc_rna),
      "frequency"   = if (!is.null(qc_grp)) {
                ggMod::plot_mod_frequency(md,
                       calls_show = .qc_calls_tokens(s$qc_calls_show),
                       group_by = "region", regions = qc_grp,
                       sample_colors = qc_sc, sample_alpha = qc_alpha,
                       RNA_mode = qc_rna)
              } else {
                ggMod::plot_mod_frequency(md,
                       calls_show = .qc_calls_tokens(s$qc_calls_show),
                       sample_colors = qc_sc, sample_alpha = qc_alpha,
                       RNA_mode = qc_rna)
              },

      "density"     = ggMod::plot_mod_density(md, sample_colors = qc_sc,
                       sample_alpha = qc_alpha, RNA_mode = qc_rna),
      "landscape"   = ggMod::plot_mod_landscape(md, bin_width = s$bin_width,
                       sample_colors = qc_sc, sample_alpha = qc_alpha,
                       RNA_mode = qc_rna),
      "metagene"    = ggMod::plot_metagene(md, sample_colors = qc_sc,
                       sample_alpha = qc_alpha, RNA_mode = qc_rna),
      stop("Unknown QC plot type")
    )
    plot
  })
  if (!chunk$ok) {
    return(list(status = "ERROR", msg = map_error(chunk$error, "qc", s),
                msgs = chunk$msgs, result = NULL, elapsed_ms = now_ms() - t0))
  }
  p <- chunk$value
  kind <- if (inherits(p, "grob") || inherits(p, "gTree") || inherits(p, "gList")) "grob" else "plot"
  attrs <- if (kind == "plot") c(w = attr(p, "width") %||% 12, h = attr(p, "height") %||% 8)
           else c(w = 12, h = 9)
  return(list(status = "OK",
    result = list(kind = kind, object = p, attrs = attrs),
    msgs = chunk$msgs, warns = chunk$warns,
    msg = sprintf("[OK] QC '%s' - %d sample(s), max_reads=%d%s", s$qc_plot,
                  length(qc_bams), s$max_reads,
                  if (length(qc_region)) paste0(", region=", paste(qc_region, collapse = ", ")) else ""),
    elapsed_ms = now_ms() - t0))
}

# ---------------------------------------------------------------------------
# 5. Sample colors / small resolvers
# ---------------------------------------------------------------------------

# Parse the qc_calls_show text field into a valid calls_show vector: comma
# or space separated, "all" allowed; empty -> NULL (the function default).
# Unknown tokens are dropped with a warning instead of erroring the run.
# Named per-region grouping pairs for the frequency figure:
# "gapdh=chr7:73600000-73760000, tubulin=chr7:..." -> named character vector.
# NULL when unset (the per-chromosome default). Malformed pairs fail loudly —
# a silently dropped region would silently merge back into a chromosome.
.qc_group_pairs <- function(x) {
  tok <- trimws(strsplit(x %||% "", ",\\s*")[[1]])
  tok <- tok[nzchar(tok)]
  if (!length(tok)) return(NULL)
  parts <- strsplit(tok, "=", fixed = TRUE)
  bad <- tok[vapply(parts, function(p) length(p) != 2L ||
                      !grepl("^[^:]+:[0-9]+-[0-9]+$", trimws(p[2])), logical(1))]
  if (length(bad)) {
    stop("qc groups: malformed entry '", bad[1],
         "' -- use Label=chr:start-end, comma-separated")
  }
  stats::setNames(
    vapply(parts, function(p) trimws(p[2]), character(1)),
    vapply(parts, function(p) trimws(p[1]), character(1)))
}

# Generated-code fragment for per-region grouping: nothing when unset
.qc_groups_code <- function(x) {
  pairs <- .qc_group_pairs(x)
  if (is.null(pairs)) return("")
  paste0(", group_by = \"region\", regions = c(",
         paste(paste0("\"", names(pairs), "\" = \"", unname(pairs), "\""),
               collapse = ", "), ")")
}

.qc_calls_tokens <- function(x) {
  tok <- trimws(strsplit(x %||% "", ",\\s*|\\s+")[[1]])
  tok <- tolower(tok[nzchar(tok)])
  if (!length(tok)) return(NULL)
  bad <- setdiff(tok, c("all", "modified", "canonical", "ambiguous"))
  if (length(bad)) {
    warning("ignoring unknown call class(es): ", paste(bad, collapse = ", "),
            " — valid: all, modified, canonical, ambiguous")
    tok <- setdiff(tok, bad)
  }
  if (!length(tok)) return(NULL)
  if (length(tok) > 1L) tok <- tok[tok != "all"]
  unique(tok)
}

# Render calls_show as R source (quoted tokens)
.qc_calls_r <- function(x) {
  tok <- .qc_calls_tokens(x)
  if (length(tok) == 1L) paste0("\"", tok, "\"") else
    paste0("c(", paste0("\"", tok, "\"", collapse = ", "), ")")
}

# Parse a qc_mod_colors text field ('5mC = #ff7f0e, 6mA = red') into a named
# colour vector; NULL when nothing parses. Values are checked with col2rgb.
.qc_named_colors <- function(x) {
  pairs <- trimws(strsplit(x %||% "", ",")[[1]])
  pairs <- pairs[nzchar(pairs)]
  if (!length(pairs) || !all(grepl("=", pairs))) return(NULL)
  kv <- sub("^\\s*(.*?)\\s*=.*$", "\\1", pairs)
  val <- trimws(sub("^.*=\\s*", "", pairs))
  ok <- vapply(val, function(v) {
    r <- tryCatch(col2rgb(v), error = function(e) NULL)
    !is.null(r)
  }, logical(1))
  if (!all(ok)) return(NULL)
  vals <- val
  names(vals) <- kv
  vals
}

resolve_sample_colors <- function(s) {
  if (identical(s$color_preset, "default") || is.null(s$color_preset)) return(NULL)
  n <- length(s$bam_files %||% character(0))
  if (n == 0) return(NULL)
  ggMod::palette_colors(s$color_preset, n)
}

# ---------------------------------------------------------------------------
# 6. Native R code generation (live-synced bottom console)
# ---------------------------------------------------------------------------

qq <- function(x) paste0('"', x, '"')

# GTF argument for the code preview: an explicit path prints as-is, a built-in
# genome prints as the resolver call, so the generated script works on any
# machine that has the annotation cached (or can download it).
gtf_code <- function(s) {
  if (nzchar(s$gtf_file %||% "")) return(paste0("gtf_file = ", qq(s$gtf_file)))
  if (nzchar(s$genome %||% ""))
    return(paste0("gtf_file = ggMod::annotation_path(", qq(s$genome), ")"))
  NULL
}

build_locus_code <- function(s) {
  args <- c(
    if (length(s$bam_files) == 1) paste0("bam_files = ", qq(s$bam_files))
    else paste0("bam_files = c(", paste(qq(s$bam_files), collapse = ", "), ")"),
    # C/T substitution is a flag on the BAM list, so
    # the flagged paths are printed as a subset of the same bam_files vector
    if (length(split_csv(s$ct_files %||% "")))
      paste0("ctbam_files = c(",
             paste(qq(split_csv(s$ct_files)), collapse = ", "), ")"),
    if (length(split_csv(s$ag_files %||% "")))
      paste0("agbam_files = c(",
             paste(qq(split_csv(s$ag_files)), collapse = ", "), ")"),
    paste0("region = ", qq(s$region)),
    gtf_code(s),
    if (length(split_csv(s$gene_biotype)) == 1)
      paste0("gene_biotype = ", qq(s$gene_biotype))
    else if (length(split_csv(s$gene_biotype)) > 1)
      paste0("gene_biotype = c(", paste(qq(split_csv(s$gene_biotype)), collapse = ", "), ")"),
    if (nzchar(s$exclude_genes %||% ""))
      paste0("exclude_genes = ", qq(trimws(s$exclude_genes))),
    if (nzchar(s$mods %||% "")) paste0("mods = ", qq(s$mods)),
    if (isTRUE(s$rna_mode)) "RNA_mode = TRUE",
    paste0("meth_thresh = ", s$meth_thresh),
    paste0("can_thresh = ", s$can_thresh),
    paste0("min_mapq = ", s$min_mapq),
    if (!identical(split_csv(s$read_flags %||% ""), "primary"))
      paste0("read_flags = c(", paste(qq(split_csv(s$read_flags)), collapse = ", "), ")"),
    if (identical(s$merge_mates %||% TRUE, FALSE)) "merge_mates = FALSE",
    if (!identical(as.integer(s$min_mods_calls %||% 0L), 0L))
      paste0("min_mods_calls = ", as.integer(s$min_mods_calls)),
    if (nzchar(s$ref_fasta %||% "")) paste0("ref_fasta = ", qq(s$ref_fasta)),
    if (nzchar(s$motif %||% "")) paste0("motif = ", qq(s$motif)),
    if (!is.null(s$motif_size) && nzchar(as.character(s$motif_size)))
      paste0("motif_size = ", as.integer(s$motif_size)),
    paste0("smooth_func = ", qq(s$smooth_func)),
    if (is.null(s$smooth_window_size) || is.na(s$smooth_window_size))
      "smooth_window_size = NULL" else
      paste0("smooth_window_size = ", s$smooth_window_size),
    paste0("smooth_bin_size = ", s$smooth_bin_size %||% 1L),
    if (!identical(s$utr_height_ratio %||% 0.5, 0.5))
      paste0("utr_height_ratio = ", s$utr_height_ratio),
    paste0("theme = ", qq(s$theme)),
    if (!isTRUE(s$show_gene)) "show_gene_panel = FALSE",
    if (!isTRUE(s$show_smoothed)) "show_meth_smooth = FALSE",
    if (isTRUE(s$show_smoothed) && isTRUE(s$rna_mode))
      "show_meth_smooth = TRUE",   # RNA default is off; make re-runs faithful
    if (!isTRUE(s$show_read)) "show_read_lines = FALSE",
    if (!isTRUE(s$show_canonical)) "show_canonical = FALSE",
    if (isTRUE(s$show_ambiguous)) "show_ambiguous = TRUE",
    if (!isTRUE(s$exon_filter)) "Exon_filter = FALSE",
    if (!isTRUE(s$show_link)) "show_mod_link = FALSE",
    if (isTRUE(s$show_mod_prob)) "show_mod_prob = TRUE",
    if (isTRUE(s$show_mod_prob) && length(num_or_null(s$mod_prob_size)))
      paste0("mod_prob_size = ", s$mod_prob_size),
    if (isTRUE(s$show_mod_prob) && length(csv_or_null(s$mod_prob_color)))
      paste0("mod_prob_color = c(",
             paste(qq(split_csv(s$mod_prob_color)), collapse = ", "), ")"),
    if (isTRUE(s$show_mod_prob) && length(num_or_null(s$mod_prob_alpha)))
      paste0("mod_prob_alpha = ", s$mod_prob_alpha),
    if (isTRUE(s$show_mod_prob) && length(str_or_null(s$mod_prob_label)))
      paste0("mod_prob_label = ", qq(s$mod_prob_label)),
    if (isTRUE(s$show_meth_heatmap)) "show_meth_heatmap = TRUE",
    if (isTRUE(s$show_meth_heatmap) && length(csv_or_null(s$meth_ht_color)))
      paste0("meth_ht_color = c(",
             paste(qq(split_csv(s$meth_ht_color)), collapse = ", "), ")"),
    if (isTRUE(s$show_meth_heatmap) && length(num_pair_or_null(s$meth_ht_range)))
      paste0("meth_ht_range = c(",
             paste(num_pair_or_null(s$meth_ht_range), collapse = ", "), ")"),
    if (isTRUE(s$show_coverage)) "show_coverage = TRUE",
    # RNA figures draw the coverage band by default; an unchecked Coverage
    # pill has to say so explicitly or a re-run would bring the band back.
    if (isTRUE(s$rna_mode) && !isTRUE(s$show_coverage)) "RNA_coverage = FALSE",
    # NA state = "unset": only forward an explicit TRUE/FALSE, and the numeric
    # styling only when they differ from the library defaults
    if (identical(s$show_mod_freq, FALSE)) "Show_mod_freq = FALSE"
    else if (isTRUE(s$show_mod_freq)) "Show_mod_freq = TRUE",
    if (!identical(s$show_mod_freq, FALSE) &&
        !identical(as.integer(s$freq_mincalls %||% 5L), 5L))
      paste0("Freq_mincalls = ", as.integer(s$freq_mincalls)),
    if (!identical(s$show_mod_freq, FALSE) &&
        !identical(s$freq_linewidth %||% 0.4, 0.4))
      paste0("Freq_linewidth = ", s$freq_linewidth),
    if (!identical(s$show_mod_freq, FALSE) &&
        length(num_or_null(s$freq_barwidth)))
      paste0("Freq_barwidth = ", num_or_null(s$freq_barwidth)),
    if (!identical(s$show_mod_freq, FALSE) &&
        !identical(s$freq_alpha %||% 0.85, 0.85))
      paste0("Freq_alpha = ", s$freq_alpha),
    if (!identical(s$show_mod_freq, FALSE) &&
        length(str_or_null(s$freq_style)))
      paste0("Freq_style = ", qq(s$freq_style)),
    if (!identical(s$show_mod_freq, FALSE) &&
        length(str_or_null(s$freq_color_by)))
      paste0("Freq_color_by = ", qq(s$freq_color_by)),
    # NA = unset (library defaults: TRUE in RNA, FALSE in DNA); an explicit
    # value is emitted whenever it differs from the resolved RNA default —
    # a plain FALSE in RNA mode needs `Read_splice = FALSE` to hold.
    if (!is.na(s$read_splice %||% NA) &&
        !identical(isTRUE(s$read_splice), isTRUE(s$rna_mode)))
      paste0("Read_splice = ", isTRUE(s$read_splice)),
    if (!identical(s$color_preset, "default"))
      paste0("bam_colors = ggMod::palette_colors(", qqq(s$color_preset), ", ",
             length(s$bam_files), ")")
  )
  paste0("p <- ggMod::plot_locus(\n  ",
         paste(args, collapse = ",\n  "), "\n)")
}

build_bigwig_code <- function(s) {
  args <- c(
    if (length(s$bw_files) == 1) paste0("bw_files = ", qq(s$bw_files))
    else paste0("bw_files = c(", paste(qq(s$bw_files), collapse = ", "), ")"),
    paste0("region = ", qq(s$region)),
    if (nzchar(s$bw_labels %||% ""))
      paste0("bw_labels = c(", paste(qq(strsplit(s$bw_labels, ",")[[1]]), collapse = ", "), ")"),
    if (nzchar(s$bw_colors %||% ""))
      paste0("bw_colors = c(", paste(qq(strsplit(s$bw_colors, ",")[[1]]), collapse = ", "), ")"),
    if (is.list(s$ylim) && length(s$ylim))
      paste0("ylim = list(", paste(vapply(names(s$ylim), function(n)
        paste0(qq(n), " = c(", s$ylim[[n]][1], ", ", s$ylim[[n]][2], ")"),
        character(1)), collapse = ", "), ")"),
    if (!identical(s$bw_alpha %||% 0.7, 0.7)) paste0("bw_alpha = ", s$bw_alpha),
    if (!identical(s$baseline_width %||% 0.3, 0.3))
      paste0("baseline_width = ", s$baseline_width),
    if (isTRUE(s$back_color)) paste0("back_color = TRUE, back_alpha = ",
                                     s$back_alpha %||% 0.15),
    if (nzchar(s$highlight_region %||% ""))
      paste0("highlight_region = c(",
             paste(qq(split_csv(s$highlight_region)), collapse = ", "),
             "), highlight_color = ", qq(s$highlight_color %||% "#FFE066"),
             ", highlight_alpha = ", s$highlight_alpha %||% 0.25),
    gtf_code(s),
    if (length(split_csv(s$gene_biotype)) == 1)
      paste0("gene_biotype = ", qq(s$gene_biotype))
    else if (length(split_csv(s$gene_biotype)) > 1)
      paste0("gene_biotype = c(", paste(qq(split_csv(s$gene_biotype)), collapse = ", "), ")"),
    if (nzchar(s$exclude_genes %||% ""))
      paste0("exclude_genes = ", qq(trimws(s$exclude_genes))),
    paste0("theme = ", qq(s$theme)),
    if (isTRUE(s$heatmap)) "bw_ht = TRUE",
    paste0("y_scale = ", qq(s$y_scale)),
    if (!identical(s$utr_height_ratio %||% 0.5, 0.5))
      paste0("utr_height_ratio = ", s$utr_height_ratio),
    if (!isTRUE(s$show_gene_track)) "show_gene_track = FALSE",
    if (length(paths_of(s$bed_files)))
      paste0("bed_files = c(", paste(qq(paths_of(s$bed_files)), collapse = ", "), ")"),
    if (nzchar(s$bed_labels %||% ""))
      paste0("bed_labels = c(", paste(qq(strsplit(s$bed_labels, ",")[[1]]), collapse = ", "), ")"),
    if (nzchar(s$bed_colors %||% ""))
      paste0("bed_colors = c(", paste(qq(strsplit(s$bed_colors, ",")[[1]]), collapse = ", "), ")"),
    if (!identical(s$bed_height %||% 0.1, 0.1)) paste0("bed_height = ", s$bed_height),
    if (!identical(s$bed_space %||% 0.2, 0.2)) paste0("bed_space = ", s$bed_space),
    if (length(paths_of(s$link_files)))
      paste0("link_files = c(", paste(qq(paths_of(s$link_files)), collapse = ", "), ")"),
    if (nzchar(s$link_labels %||% ""))
      paste0("link_labels = c(", paste(qq(strsplit(s$link_labels, ",")[[1]]), collapse = ", "), ")"),
    if (nzchar(s$link_colors %||% ""))
      paste0("link_colors = c(", paste(qq(strsplit(s$link_colors, ",")[[1]]), collapse = ", "), ")"),
    if (!identical(s$link_color_col %||% "value", "value"))
      paste0("link_color_col = ", qq(s$link_color_col)),
    if (nzchar(s$link_palette %||% ""))
      paste0("link_palette = c(", paste(qq(strsplit(s$link_palette, ",")[[1]]), collapse = ", "), ")"),
    if (!identical(s$link_linewidth %||% 0.5, 0.5))
      paste0("link_linewidth = ", s$link_linewidth),
    if (!identical(s$link_linetype %||% "solid", "solid"))
      paste0("link_linetype = ", qq(s$link_linetype)),
    if (!identical(s$link_arc_height %||% 0.5, 0.5))
      paste0("link_arc_height = ", s$link_arc_height),
    if (!identical(s$link_space %||% 0.2, 0.2)) paste0("link_space = ", s$link_space),
    if (nzchar(s$ht_matrix %||% ""))
      paste0("ht_matrix = ggMod::read_expr_matrix(", qq(s$ht_matrix), ")"),
    if (nzchar(s$ht_color %||% ""))
      paste0("ht_color = c(", paste(qq(strsplit(s$ht_color, ",")[[1]]), collapse = ", "), ")"),
    if (nzchar(s$ht_range %||% ""))
      paste0("ht_color_range = c(", s$ht_range, ")"),
    if (!identical(s$ht_scale %||% "row", "row"))
      paste0("ht_scale = ", qq(s$ht_scale)),
    if (!identical(s$ht_pos %||% "right", "right"))
      paste0("ht_pos = ", qq(s$ht_pos))
  )
  paste0("p <- ggMod::plot_bigwig(\n  ",
         paste(args, collapse = ",\n  "), "\n)")
}

build_circos_code <- function(s) {
  ylim <- suppressWarnings(as.numeric(s$ylim %||% NA))
  bin <- suppressWarnings(as.numeric(s$bin_size %||% NA))
  args <- c(
    # cir_bw_files is a comma-joined string in the state, so the vector test
    # has to run on paths_of() - the old length() check always saw one string
    # and emitted the whole list as a single (non-existent) path.
    if (length(paths_of(s$cir_bw_files)) == 1)
      paste0("bw_files = ", qq(paths_of(s$cir_bw_files)))
    else paste0("bw_files = c(",
                paste(qq(paths_of(s$cir_bw_files)), collapse = ", "), ")"),
    paste0("region = ", qq(s$region)),
    gtf_code(s),
    if (nzchar(s$cir_labels %||% ""))
      paste0("bw_labels = c(", paste(qq(split_csv(s$cir_labels)), collapse = ", "), ")"),
    if (nzchar(s$cir_colors %||% ""))
      paste0("bw_colors = c(", paste(qq(split_csv(s$cir_colors)), collapse = ", "), ")"),
    paste0("y_scale = ", qq(s$y_scale)),
    if (!is.na(ylim)) paste0("ylim = ", ylim),
    if (!is.na(bin)) paste0("binSize = ", bin),
    if (!identical(s$ring_type %||% "histogram", "histogram"))
      paste0("ring_type = ", qq(s$ring_type)),
    if (!identical(s$ring_gap %||% 0.4, 0.4)) paste0("ring_gap = ", s$ring_gap),
    if (!identical(s$ring_width %||% 1.2, 1.2)) paste0("ring_width = ", s$ring_width),
    if (!identical(s$ring_alpha %||% 0.9, 0.9)) paste0("ring_alpha = ", s$ring_alpha),
    if (!identical(s$ring_linewidth %||% 0.5, 0.5))
      paste0("ring_linewidth = ", s$ring_linewidth),
    if (!isTRUE(s$show_ylim)) "show_ylim = FALSE",
    if (!isTRUE(s$gene_ring_show)) "gene_ring_show = FALSE",
    if (nzchar(s$gene_name %||% ""))
      paste0("gene_name = c(", paste(qq(split_csv(s$gene_name)), collapse = ", "), ")"),
    if (length(paths_of(s$bed_files)))
      paste0("bed_files = c(", paste(qq(paths_of(s$bed_files)), collapse = ", "), ")"),
    if (nzchar(s$bed_labels %||% ""))
      paste0("bed_labels = c(", paste(qq(split_csv(s$bed_labels)), collapse = ", "), ")"),
    if (nzchar(s$bed_colors %||% ""))
      paste0("bed_colors = c(", paste(qq(split_csv(s$bed_colors)), collapse = ", "), ")"),
    paste0("theme = ", qq(s$theme %||% "void")),
    if (!identical(s$base_size %||% 10, 10)) paste0("base_size = ", s$base_size),
    paste0("width = ", s$width %||% 8),
    paste0("height = ", s$height %||% 8)
  )
  paste0("p <- ggMod::plot_circos_bigwig(\n  ",
         paste(args, collapse = ",\n  "), "\n)")
}

qc_sample_palette <- function(labels) {
  n <- max(length(labels), 1L)
  # palette_colors("Set1", n) inlined — palette_colors() is internal
  cols <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00",
            "#FFFF33", "#A65628", "#F781BF", "#999999")
  if (n <= length(cols)) cols <- cols[seq_len(n)] else {
    cols <- grDevices::colorRampPalette(cols)(n)
  }
  if (length(labels)) names(cols) <- labels
  cols
}

# Split the QC region field into trimmed, non-empty tokens (the reader's
# parse_region_bounds() accepts comma-separated chr:start-end strings).
.qc_region_tokens <- function(x) {
  toks <- if (nzchar(x %||% "")) trimws(strsplit(x, ",")[[1]]) else character(0)
  toks[nzchar(toks)]
}

# Compact sample names from QC BAM paths (mirrors ggMod:::.compact_sample_labels:
# Mouse_NC_dorado_..._sort.bam -> Mouse_NC). Falls back to the full basenames
# when the trim would merge distinct samples. A user-supplied comma-separated
# list (s$qc_labels) overrides it entirely.
.qc_sample_labels <- function(paths) {
  paths <- paths[!is.na(paths) & nzchar(paths)]
  if (length(paths) == 0) return(character(0))
  base <- sub("\\.[^.]+$", "", basename(paths))
  if (length(base) == 1) return(base)
  trim_side <- function(ts, from_start) {
    repeat {
      if (any(lengths(ts) <= 1L)) break
      edge <- vapply(ts, function(x) if (from_start) x[1L] else x[length(x)], "")
      if (length(unique(edge)) != 1L || !nzchar(edge[1L])) break
      ts <- lapply(ts, function(x) if (from_start) x[-1L] else x[-length(x)])
    }
    ts
  }
  toks <- trim_side(trim_side(strsplit(base, "[._ -]+"), TRUE), FALSE)
  short <- vapply(toks, paste, "", collapse = "_")
  if (any(!nzchar(short)) || length(unique(short)) < length(unique(base))) {
    short <- base
  }
  short
}

build_qc_code <- function(s) {
  bams <- split_csv(s$qc_bam)
  labels <- if (nzchar(s$qc_labels %||% "")) split_csv(s$qc_labels) else
    .qc_sample_labels(bams)
  colors <- split_csv(s$qc_colors %||% "")
  rna <- isTRUE(s$rna_mode)
  reader <- if (rna) "read_rna_bam" else "read_mod_bam"
  region <- .qc_region_tokens(s$qc_region %||% "")
  region_arg <- if (length(region))
    paste0("region = ", qq(paste0(gsub(" ", "", region), collapse = ","))) else ""
  head <- c(
    paste0("bams <- c(",
           paste(paste0(qq(bams)), collapse = ", "), ")"),
    if (length(bams) > 1L)
      paste0("names(bams) <- c(",
             paste(paste0("\"", labels, "\""), collapse = ", "), ")")
    else character(0),
    paste0("mods <- lapply(bams, function(b) ggMod::", reader,
           "(b, ", region_arg,
           if (nzchar(region_arg)) ", ", "max_reads = ", s$max_reads, "))")
  )
  multi <- length(bams) > 1L
  # named colours only: an unnamed palette would match positionally and
  # scramble when the sample order changes (same trap as the library's
  # qc_sample_colors()); named pairs survive reorderings and partial overrides
  sc_pairs <- if (length(colors) && any(grepl("=", colors))) {
    kv <- trimws(sub("\\s*=.*$", "", colors))
    val <- trimws(sub("^.*=", "", colors))
    paste0("c(", paste(paste0("\"", kv, "\" = \"", val, "\""), collapse = ", "), ")")
  } else if (length(colors)) {
    paste0("qc_sample_palette(c(",
           paste(paste0("\"", colors, "\""), collapse = ", "), "))")
  } else character(0)
  sc_expr <- if (length(sc_pairs))
    paste0("sample_colors = ", sc_pairs) else
    if (multi) "sample_colors = qc_sample_palette(names(bams))" else ""
  alpha <- s$qc_alpha %||% 1
  al_expr <- if (!identical(as.numeric(alpha), 1))
    paste0("sample_alpha = ", as.numeric(alpha)) else ""
  mc <- .qc_named_colors(s$qc_mod_colors %||% "")
  mc_expr <- if (length(mc)) {
    paste0("mod_colors = c(",
           paste(paste0('\"', names(mc), '\" = \"', unname(mc), '\"'), collapse = ", "), ")")
  } else ""
  # generated code must reproduce what the session actually ran
  rna_expr <- if (isTRUE(s$rna_mode)) "RNA_mode = TRUE" else ""
  join_args <- function(...) {
    parts <- c(...)
    parts <- parts[nzchar(parts)]
    if (!length(parts)) "" else paste0(", ", paste(parts, collapse = ", "))
  }
  plot_call <- switch(s$qc_plot,
    "composition" = paste0("ggMod::plot_summary_composite(md, type = \"composition\"",
                           join_args(sc_expr, al_expr, mc_expr), ")"),
    "genomic"     = paste0("ggMod::plot_summary_composite(md, type = \"genomic\"",
                           if (nzchar(s$qc_chrom %||% ""))
                             paste0(", chrom = ", qq(s$qc_chrom)) else "",
                           ", bin_width = ", s$bin_width,
                           join_args(sc_expr, al_expr, rna_expr), ")"),
    "frequency"   = paste0("ggMod::plot_mod_frequency(md, sample = \"facet\"",
                           if (nzchar(s$qc_calls_show %||% "") &&
                             !identical(.qc_calls_tokens(s$qc_calls_show), "modified"))
                             paste0(", calls_show = ",
                                    .qc_calls_r(s$qc_calls_show)) else "",
                           .qc_groups_code(s$qc_groups),
                           join_args(sc_expr, al_expr, rna_expr), ")"),
    "density"     = paste0("ggMod::plot_mod_density(md",
                           join_args(sc_expr, al_expr, rna_expr), ")"),
    "landscape"   = paste0("ggMod::plot_mod_landscape(md, bin_width = ",
                           s$bin_width, join_args(sc_expr, al_expr, rna_expr), ")"),
    "metagene"    = paste0("ggMod::plot_metagene(md",
                           join_args(sc_expr, al_expr, rna_expr), ")"),
    stop("Unknown QC plot type")
  )
  combine <- if (multi) "md <- ggMod::combine_mod_data(mods)\n" else
    "md <- mods[[1]]\n"
  pal <- if (multi || length(colors))
    c("",
      "qc_sample_palette <- function(labels) {",
      "  cols <- c(\"#E41A1C\", \"#377EB8\", \"#4DAF4A\", \"#984EA3\", \"#FF7F00\",",
      "            \"#FFFF33\", \"#A65628\", \"#F781BF\", \"#999999\")",
      "  if (length(labels) <= length(cols)) cols <- cols[seq_along(labels)]",
      "  names(cols) <- labels",
      "  cols",
      "}")
  else character(0)
  c(head, combine, pal, paste0("p <- ", plot_call))
}

build_enrich_code <- function(s) {
  # the plan view orchestrates instead of analysing - one call, no chain
  if (identical(s$enr_display %||% "", "plan")) {
    files <- unique(c(paths_of(s$enr_plan_files), paths_of(s$enr_regions),
                      paths_of(s$enr_gtf)))
    return(paste0(
      "plan <- ggMod::plan_analysis(inventory = ",
      if (length(files)) paste0("c(",
        paste(qq(files), collapse = ", "), ")") else "NULL",
      ", goal = ", qq(trimws(s$enr_goal %||% "")),
      ")\n",
      "md <- attr(plan, \"md\")\n"))
  }
  paste0(
    "annot <- ggMod::annotate_regions(", qq(s$enr_regions),
    ", gtf_file = ", qq(s$enr_gtf),
    if (nzchar(s$enr_cpg %||% "")) paste0(", cpg_file = ", qq(s$enr_cpg)) else "",
    ")\n",
    if (nzchar(s$enr_bg %||% ""))
      paste0("bg <- ggMod::annotate_regions(", qq(s$enr_bg),
             ", gtf_file = ", qq(s$enr_gtf), ")\n",
             "enr <- ggMod::enrich_features(annot, bg)\n") else "",
    "ga <- ggMod::assign_region_genes(", qq(s$enr_regions),
    ", gtf_file = ", qq(s$enr_gtf),
    ", upstream_kb = ", s$enr_upkb,
    ", downstream_kb = ", s$enr_downkb,
    if (nzchar(s$enr_bg %||% "")) paste0(", background = ", qq(s$enr_bg)) else "",
    ")\n",
    if (isTRUE(s$enr_go))
      paste0("go <- ggMod::enrich_go(ga$targets, universe = ga$universe$gene_id,",
             " species = ", qq(s$enr_species), ")\n") else "",
    if (isTRUE(s$enr_kegg))
      paste0("kegg <- ggMod::enrich_kegg(ga$targets, universe = ga$universe$gene_id,",
             " species = ", qq(s$enr_species), ")\n") else "",
    if (isTRUE(s$enr_great))
      paste0("great <- ggMod::enrich_great(", qq(s$enr_regions),
             ", species = ", qq(s$enr_genome), ")\n") else "",
    if (s$enr_display %in% c("dotplot", "barplot", "lollipop")) {
      fig_src <- if (isTRUE(s$enr_go)) "go" else if (isTRUE(s$enr_kegg)) "kegg" else
        if (isTRUE(s$enr_great)) "great" else "go"
      terms_arg <- if (nzchar(s$enr_terms %||% ""))
        paste0(", terms = c(",
               paste(paste0("\"", split_csv(s$enr_terms), "\""), collapse = ", "),
               ")") else ""
      paste0("p <- ggMod::plot_enrich_", s$enr_display, "(", fig_src,
             ", n_terms = ", s$enr_topn %||% 15, terms_arg, ")\n")
    } else "",
    if (isTRUE(s$enr_ai))
      paste0("md <- ggMod::interpret_enrichment(annotated = annot,",
             " feature_enrichment = ", if (nzchar(s$enr_bg %||% "")) "enr" else "NULL",
             ", gene_assignment = ga)\n") else ""
  )
}

build_multiomics_code <- function(s) {
  # Reads-block settings ride along inside locus_args, exactly as the run does.
  locus_args <- c(
    if (nzchar(s$mods %||% "")) paste0("mods = ", qq(s$mods)),
    if (isTRUE(s$rna_mode)) "RNA_mode = TRUE",
    paste0("meth_thresh = ", s$meth_thresh),
    paste0("can_thresh = ", s$can_thresh),
    if (!identical(as.numeric(s$min_mapq %||% 0), 0))
      paste0("min_mapq = ", s$min_mapq),
    if (!identical(split_csv(s$read_flags %||% ""), "primary"))
      paste0("read_flags = c(", paste(qq(split_csv(s$read_flags)), collapse = ", "), ")"),
    if (identical(s$merge_mates %||% TRUE, FALSE)) "merge_mates = FALSE",
    if (!identical(as.integer(s$min_mods_calls %||% 0L), 0L))
      paste0("min_mods_calls = ", as.integer(s$min_mods_calls)),
    if (length(split_csv(s$ct_files %||% "")))
      paste0("ctbam_files = c(",
             paste(qq(split_csv(s$ct_files)), collapse = ", "), ")"),
    if (length(split_csv(s$ag_files %||% "")))
      paste0("agbam_files = c(",
             paste(qq(split_csv(s$ag_files)), collapse = ", "), ")"),
    if (!identical(s$color_preset, "default"))
      paste0("bam_colors = ggMod::palette_colors(", qqq(s$color_preset), ", ",
             length(s$bam_files), ")")
  )
  # reads-block theme rides inside locus_args (the top-level theme= is
  # deprecated); only emitted when off the classic default
  if (!identical(s$locus_theme %||% "classic", "classic"))
    locus_args <- c(locus_args, paste0("theme = ", qq(s$locus_theme)))
  args <- c(
    if (length(s$bam_files) == 1) paste0("bam_files = ", qq(s$bam_files))
    else if (length(s$bam_files) > 1)
      paste0("bam_files = c(", paste(qq(s$bam_files), collapse = ", "), ")"),
    if (length(paths_of(s$bw_files)))
      paste0("bw_files = c(", paste(qq(paths_of(s$bw_files)), collapse = ", "), ")"),
    paste0("region = ", qq(s$region)),
    gtf_code(s),
    if (nzchar(s$cytoband_file %||% ""))
      paste0("cytoband_file = ", qq(s$cytoband_file)),
    paste0("chr_axis = ", qq(s$chr_axis %||% "default")),
    paste0("x_axis = ", qq(s$x_axis %||% "bottom")),
    if (!identical(as.numeric(s$bw_height_ratio %||% 1), 1))
      paste0("bw_height_ratio = ", s$bw_height_ratio),
    if (isTRUE(s$raster_reads)) "raster_reads = TRUE",
    # one theme per block: the signal block's rides inside bw_args, the
    # reads block's joins the locus_args list assembled above
    if (!identical(s$bw_theme %||% "bw", "bw"))
      paste0("bw_args = list(theme = ", qq(s$bw_theme), ")"),
    if (length(locus_args))
      paste0("locus_args = list(", paste(locus_args, collapse = ", "), ")")
  )
  paste0("p <- ggMod::plot_multiomics(\n  ",
         paste(args, collapse = ",\n  "), "\n)")
}

build_code <- function(mode, s) {
  switch(mode,
    "locus"      = build_locus_code(s),
    "multiomics" = build_multiomics_code(s),
    "bigwig"     = build_bigwig_code(s),
    "circos"     = build_circos_code(s),
    "qc"         = paste(build_qc_code(s), collapse = "\n"),
    "enrich"     = build_enrich_code(s),
    "# select a mode"
  )
}

# ---------------------------------------------------------------------------
# 8. Per-mode default configuration (seeded into inputs and fallbacks)
# ---------------------------------------------------------------------------

default_state <- function() {
  # Fields start EMPTY: no implicit test-data loading (explicit loads go
  # through the Examples modal, see example_state() below).
  list(
    locus = list(
      bam_files = "", gtf_file = "", genome = "hg38",
      annot_mode = "builtin", annot_source = "", annot_version = "",
      cytoband_file = "", chr_axis = "default",
      ref_fasta = "", motif = "", motif_size = "",
      ct_files = "",
      ag_files = "",
      mods = "5mC", rna_mode = FALSE,
      meth_thresh = 0.8, can_thresh = 0.8, min_mapq = 0L,
      smooth_func = "hanning", smooth_window_size = NA_real_,
      smooth_bin_size = 1L,
      utr_height_ratio = 0.5,
      theme = "classic", color_preset = "default",
      show_gene = TRUE, show_smoothed = TRUE, show_read = TRUE,
      show_canonical = TRUE, show_link = TRUE, show_coverage = FALSE,
      show_ambiguous = FALSE, exon_filter = TRUE,
      show_mod_freq = NA, freq_mincalls = 5L, freq_linewidth = 0.4,
      freq_barwidth = NA_real_,
      freq_alpha = 0.85, freq_style = "", freq_color_by = "",
      read_splice = NA, read_flags = "primary", merge_mates = TRUE,
      min_mods_calls = 0L,
      show_mod_prob = FALSE, mod_prob_size = NA_real_, mod_prob_color = "",
      mod_prob_alpha = NA_real_, mod_prob_label = "",
      show_meth_heatmap = FALSE, meth_ht_color = "", meth_ht_range = ""
    ),
    multiomics = list(
      bam_files = "", bw_files = "", gtf_file = "", genome = "hg38",
      annot_mode = "builtin", annot_source = "", annot_version = "",
      cytoband_file = "", chr_axis = "default",
      x_axis = "bottom", bw_height_ratio = 1, raster_reads = FALSE,
      mods = "5mC", rna_mode = FALSE,
      meth_thresh = 0.8, can_thresh = 0.8, min_mapq = 0L, ct_files = "",
      ag_files = "",
      read_flags = "primary", merge_mates = TRUE, min_mods_calls = 0L,
      color_preset = "default",
      # one theme per block (gxh 26-9-26): signal "bw", reads "classic"
      bw_theme = "bw", locus_theme = "classic"
    ),
    bigwig = list(
      bw_files = "", bw_labels = "", bw_colors = "",
      gtf_file = "", genome = "hg38", theme = "classic", heatmap = FALSE,
      annot_mode = "builtin", annot_source = "", annot_version = "",
      cytoband_file = "", chr_axis = "default",
      y_scale = "free", show_gene_track = TRUE, show_ylim = TRUE,
      utr_height_ratio = 0.5, bin_size = NA_real_,
      # per-file slots (name / colour / y window) keyed by file basename
      track_cfg = list(),
      # shared look
      bw_alpha = 0.7, baseline_width = 0.3,
      back_color = FALSE, back_alpha = 0.15,
      highlight_region = "", highlight_color = "#FFE066", highlight_alpha = 0.25,
      bed_files = "", bed_labels = "", bed_colors = "",
      bed_height = 0.1, bed_space = 0.2,
      link_files = "", link_labels = "", link_colors = "",
      link_color_col = "value", link_palette = "", link_linewidth = 0.5,
      link_linetype = "solid", link_arc_height = 0.5, link_space = 0.2,
      ht_matrix = "", ht_color = "", ht_range = "", ht_scale = "row",
      ht_pos = "right"
    ),
    enrich = list(
      enr_regions = "", enr_gtf = "", enr_cpg = "", enr_bg = "",
      enr_display = "features", enr_upkb = 5, enr_downkb = 1, enr_topn = 15,
      enr_species = "", enr_genome = "mm10",
      enr_go = FALSE, enr_kegg = FALSE, enr_great = FALSE, enr_ai = FALSE,
      enr_ai_provider = "anthropic", enr_ai_model = "", enr_terms = "",
      enr_goal = "", enr_plan_files = ""
    ),
    qc = list(
      qc_bam = "", max_reads = 20000L, qc_plot = "genomic",
      qc_chrom = "", bin_width = 1e5, rna_mode = FALSE,
      qc_labels = "", qc_colors = "", qc_alpha = 1, qc_mod_colors = "",
      # indexed region restriction for the BAM scan: empty = whole chromosome
      # (the old genome-wide behaviour), otherwise one or more chr:start-end
      qc_region = "",
      # which call classes the frequency figure counts: empty = modified (the
      # function default); all / modified / canonical / ambiguous
      qc_calls_show = "",
      # named per-region grouping for the frequency figure: empty = the
      # per-chromosome default; Label=chr:start-end pairs otherwise
      qc_groups = ""
    ),
    circos = list(
      cir_bw_files = "", cir_labels = "", cir_colors = "",
      gtf_file = "", genome = "hg38",
      annot_mode = "builtin", annot_source = "", annot_version = "",
      y_scale = "free", ylim = NA_real_, bin_size = NA_real_,
      ring_type = "histogram", ring_gap = 0.4, ring_width = 1.2,
      ring_alpha = 0.9, ring_linewidth = 0.5,
      show_ylim = TRUE, gene_ring_show = TRUE, gene_name = "",
      bed_files = "", bed_labels = "", bed_colors = "",
      theme = "void", base_size = 10, width = 8, height = 8
    )
  )
}

#' Fixture-seeded state for the Examples modal (explicit load only — the app
#' itself starts with empty fields).
example_state <- function(m) {
  s <- default_state()[[m]]
  # Paths point at the FINAL test dataset (AGENTS.md, "Test Data"): the mouse
  # H3K4me3 bigWigs + peaks, the mouse chrM coverage rings, the ONT dorado
  # heredity-cancer barcodes and the PacBio Revio movies + sawfish VCFs.
  # `annot_mode = "custom"` is required for a fixture GTF: the built-in branch
  # resolves the genome's downloaded annotation instead of this path.
  if (m == "locus") {
    s$bam_files <- test_fixture("human", "ont_dorado",
                                "barcode13_dorado_2.1.2_5mC_5hmC_6mA_hg38_chr2_13_17_sort.bam")
    s$gtf_file <- test_fixture("human", "gtf",
                               "Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz")
    s$annot_mode <- "custom"
    s$mods <- "5mC"
    s$region <- "chr17:31278000-31338000"
  } else if (m == "bigwig") {
    s$bw_files <- c(
      test_fixture("mouse", "bigwig", "GSE242515_H3K4me3.RS2.merged.ext150.bigWig"),
      test_fixture("mouse", "bigwig", "GSE242515_H3K4me3.RS4.merged.ext150.bigWig"))
    s$bw_labels <- "RS2,RS4"
    s$gtf_file <- test_fixture("mouse", "gtf", "mm10_ensembl_full.gtf.bgz.gz")
    s$annot_mode <- "custom"
    s$genome <- "mm10"
    s$region <- "chr8:85000000-86000000"
  } else if (m == "multiomics") {
    # The final dataset has no bigWig that shares a species + window with a
    # BAM, so the example loads the reads block only (plot_multiomics() takes
    # either block alone); point bw_files at a bigWig to add the signal block.
    s$bam_files <- test_fixture("human", "ont_dorado",
                                "barcode13_dorado_2.1.2_5mC_5hmC_6mA_hg38_chr2_13_17_sort.bam")
    s$gtf_file <- test_fixture("human", "gtf",
                               "Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz")
    s$annot_mode <- "custom"
    s$mods <- "5mC"
    s$region <- "chr17:31278000-31338000"
  } else if (m == "qc") {
    # One BAM is enough; the region restriction keeps the scan to the 60 kb
    # walkthrough instead of the whole chr17 subset.
    s$qc_bam <- test_fixture("human", "ont_dorado",
                             "barcode13_dorado_2.1.2_5mC_5hmC_6mA_hg38_chr2_13_17_sort.bam")
    s$qc_region <- "chr17:31278000-31338000"
    s$qc_plot <- "genomic"
    s$max_reads <- 5000L
  } else if (m == "enrich") {
    s$enr_gtf <- test_fixture("human", "gtf",
                              "Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz")
    # demo regions (bundle-only): 20 narrow tiles over the chr17 walkthrough so
    # the annotate/enrich chain has input on a fresh deploy (no test/ dataset)
    demo_bed <- file.path(launch_dir(), "demo_enrich_regions.bed")
    if (file.exists(demo_bed)) s$enr_regions <- demo_bed
  } else if (m == "circos") {
    # mouse chrM coverage, six strand-specific tracks (NC/Treat1/Treat2 x fwd/rev)
    s$genome <- "mm10"
    base <- test_fixture("mouse", "chrm")
    if (nzchar(base) && dir.exists(base)) {
      ws <- sort(list.files(base, pattern = "\\.(bw|bigwig)$", full.names = TRUE))
      s$cir_bw_files <- paste(ws, collapse = ", ")
      s$cir_labels <- paste(sub("\\.(bw|bigwig)$", "", basename(ws)), collapse = ", ")
      s$region <- "chrM:1-16299"
    }
    s$gtf_file <- test_fixture("mouse", "gtf", "mm10_ensembl_full.gtf.bgz.gz")
    s$annot_mode <- "custom"
    bg <- test_fixture("mouse", "bed", "mm10_chrM_GATC_locate.bed")
    if (nzchar(bg)) s$bed_files <- bg
  }
  s
}

# ---------------------------------------------------------------------------
# 7. Plot rendering / export
# ---------------------------------------------------------------------------

draw_plot <- function(x) {
  if (inherits(x, "grob") || inherits(x, "gTree") || inherits(x, "gList")) {
    grid::grid.draw(x)
  } else if (inherits(x, "ggplot")) {
    print(x)
  } else if (inherits(x, "patchwork")) {
    print(x)
  } else {
    stop("Unknown plot object of class ", paste(class(x), collapse = "/"))
  }
}

export_plot_file <- function(result, ext, dir, stem,
                             width = NULL, height = NULL,
                             dpi = NULL, bg = NULL) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  file <- file.path(dir, paste0(stem, ".", ext))
  w <- as.numeric(width) %||% result$attrs[["w"]] %||% 10
  h <- as.numeric(height) %||% result$attrs[["h"]] %||% 6
  if (is.na(w) || w <= 0) w <- result$attrs[["w"]] %||% 10
  if (is.na(h) || h <= 0) h <- result$attrs[["h"]] %||% 6
  res <- as.integer(dpi) %||% 300L
  bgc <- bg %||% "white"
  obj <- result$object
  ok <- capture_msgs({
    if (result$kind == "grob") {
      if (identical(ext, "png")) {
        grDevices::png(file, width = w, height = h, units = "in",
                       res = res, bg = bgc)
        grid::grid.draw(obj)
        grDevices::dev.off()
      } else {
        ggplot2::ggsave(file, plot = obj, width = w, height = h,
                        bg = bgc, limitsize = FALSE)
      }
    } else if (identical(ext, "png")) {
      ggplot2::ggsave(file, plot = obj, width = w, height = h,
                      dpi = res, bg = bgc, limitsize = FALSE)
    } else {
      ggplot2::ggsave(file, plot = obj, width = w, height = h,
                      bg = bgc, limitsize = FALSE)
    }
  })
  if (!ok$ok) {
    stop(conditionMessage(ok$error))
  }
  file
}
