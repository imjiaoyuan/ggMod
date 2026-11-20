# Suppress R CMD check NOTES for ggplot2 NSE (data.frame column names in aes())
utils::globalVariables(c(
  "chr", "count", "fraction", "freq", "label_pos",
  "n_reads", "n_types", "pos_mb", "probability",
  "rel_bin", "scaled_y", "se", "ymax", "ymin", "yplot",
  "combo", "seg_key", "description", "hjust", "label_y", "mod", "pct",
  "prob_bin", "pvalue", "vtype", "x", "y"
))

MOD_CONSTANTS <- new.env(parent = emptyenv())

# Unified modification registry, keyed by the SAM/MM mod-code token exactly as it
# appears in BAM MM tags and bedMethyl column 4 — single-letter codes ("m","a",…)
# AND numeric ChEBI IDs ("21839","17596",…). Covers dorado DNA (5mC/5hmC/4mC/6mA)
# + RNA (m5C/m6A/inosine/pseU/2OmeC/2OmeA/2OmeG/2OmeU) plus the wider SAM spec set.
#
# NOTE on ambiguity: the letter codes "a" and "m" are DNA/RNA-shared — A+a is 6mA
# in DNA (ChEBI 28871) but m6A in RNA (ChEBI 17891). MOD_NAMES stores the DNA name
# (this is what is pushed to the C layer); the RNA name lives in RNA_NAMES and is
# selected by rna_mode via mod_code_to_name(). Numeric ChEBI codes are unambiguous.
MOD_CONSTANTS$MOD_NAMES <- c(
  m  = "5mC",
  h  = "5hmC",
  f  = "5fC",
  c  = "5caC",
  g  = "5hmU",
  e  = "5fU",
  b  = "5caU",
  a  = "6mA",
  o  = "8oxoG",
  n  = "Xao",
  `21839` = "4mC",
  `17596` = "Inosine",
  `17802` = "pseU",
  `19228` = "2OmeC",
  `69426` = "2OmeA",
  `19229` = "2OmeG",
  `19227` = "2OmeU"
)

# RNA display names (only the DNA/RNA-ambiguous letter codes differ; numeric codes
# share the same canonical name in both modes)
MOD_CONSTANTS$RNA_NAMES <- c(
  m  = "m5C",
  a  = "m6A",
  `17596` = "Inosine",
  `17802` = "pseU",
  `19228` = "2OmeC",
  `69426` = "2OmeA",
  `19229` = "2OmeG",
  `19227` = "2OmeU"
)

# Reverse lookup: any user-facing name OR raw code token -> canonical code token.
# Lets mods = "m6A" / "pseU" / "Inosine" / "5mC" / "6mA" / "4mC" / "21839" all resolve.
MOD_CONSTANTS$NAME_TO_CODE <- c(
  m = "m", h = "h", f = "f", c = "c", g = "g", e = "e", b = "b",
  a = "a", o = "o", n = "n",
  `21839` = "21839", `17596` = "17596", `17802` = "17802",
  `19228` = "19228", `69426` = "69426", `19229` = "19229", `19227` = "19227",
  `5mC` = "m", `5hmC` = "h", `5fC` = "f", `5caC` = "c",
  `5hmU` = "g", `5fU` = "e", `5caU` = "b", `6mA` = "a",
  `8oxoG` = "o", `Xao` = "n", `4mC` = "21839",
  `m5C` = "m", `m6A` = "a",
  # Numeric ChEBI forms of the DNA codes: modkit writes letters for DNA by
  # default, but files exported from other tools carry the ChEBI IDs, and
  # users copy those IDs into `mods` (gxh 26-9-10).
  `27551` = "m", `76792` = "h", `76794` = "f", `76793` = "c",
  `28871` = "a",
  `Inosine` = "17596", `inosine` = "17596",
  `pseU` = "17802", `PseU` = "17802",
  `2OmeC` = "19228", `2OmeA` = "69426", `2OmeG` = "19229", `2OmeU` = "19227"
)

MOD_CONSTANTS$MOD_BASE <- c(
  m = "C", h = "C", f = "C", c = "C",
  g = "T", e = "T", b = "T",
  a = "A",
  o = "G",
  n = "N",
  `21839` = "C",
  `17596` = "A", `17802` = "T",
  `19228` = "C", `69426` = "A", `19229` = "G", `19227` = "T"
)

MOD_CONSTANTS$MOD_CHEBI <- c(
  m  = "27551",
  h  = "76792",
  f  = "76794",
  c  = "76793",
  g  = "16964",
  e  = "80961",
  b  = "17477",
  a  = "28871",
  o  = "44605",
  n  = "18107",
  `21839` = "21839",
  `17596` = "17596",
  `17802` = "17802",
  `19228` = "19228",
  `69426` = "69426",
  `19229` = "19229",
  `19227` = "19227"
)

MOD_CONSTANTS$MOD_COLORS <- c(
  `5mC` = "#E69F00", # orange
  `5hmC` = "#56B4E9", # sky blue
  `5fC` = "#009E73", # bluish green
  `5caC` = "#F0E442", # yellow
  `5hmU` = "#0072B2", # blue
  `5fU` = "#D55E00", # vermillion
  `5caU` = "#CC79A7", # reddish purple
  `6mA` = "#E41A1C", # red
  `8oxoG` = "#984EA3", # purple
  `Xao` = "#999999", # grey
  `4mC` = "#F0E442", # yellow
  `Inosine` = "#009E73", # bluish green
  `pseU` = "#CC79A7", # reddish purple
  `2OmeC` = "#56B4E9", # sky blue
  `2OmeA` = "#0072B2", # blue
  `2OmeG` = "#D55E00", # vermillion
  `2OmeU` = "#882255"  # dark reddish purple
)

MOD_CONSTANTS$TRACK_COLORS <- c(
  coverage     = "#374151",
  modification = "#E41A1C",
  unmodified   = "#9CA3AF"
)

MOD_NAMES <- MOD_CONSTANTS$MOD_NAMES
MOD_BASE <- MOD_CONSTANTS$MOD_BASE
MOD_CHEBI <- MOD_CONSTANTS$MOD_CHEBI
MOD_COLORS <- MOD_CONSTANTS$MOD_COLORS
TRACK_COLORS <- MOD_CONSTANTS$TRACK_COLORS
RNA_NAMES <- MOD_CONSTANTS$RNA_NAMES
NAME_TO_CODE <- MOD_CONSTANTS$NAME_TO_CODE

# Accessible-chromatin style colours (read_newstyle = TRUE)
CHROMATIN_COLORS <- c(
  meth   = "#DC267F",
  unmeth = "#648FFF"
)


#' Get full modification name from code
#' @param code Single-letter modification code (e.g., "m", "h", "a")
#' @return Full modification name (e.g., "5mC", "5hmC", "6mA")
#' @keywords internal
mod_name <- function(code) {
  unname(MOD_CONSTANTS$MOD_NAMES[code])
}

#' Get canonical base for a modification code
#' @param code Single-letter modification code
#' @return Canonical base letter
#' @keywords internal
mod_base <- function(code) {
  unname(MOD_CONSTANTS$MOD_BASE[code])
}

#' Get color for a modification type
#' @param mod Modification name (e.g., "5mC") or code (e.g., "m")
#' @return Hex color string
#' @keywords internal
mod_color <- function(mod) {
  stopifnot(length(mod) == 1L, !is.na(mod))
  if (nchar(mod) == 1L) mod <- mod_name(mod)
  if (mod %in% names(MOD_CONSTANTS$MOD_COLORS)) {
    return(unname(MOD_CONSTANTS$MOD_COLORS[mod]))
  }
  return("#999999")
}

# --- Unified registry resolvers (used by BAM / bedMethyl / RNA paths) ---------

#' Resolve a mod-code token to its display name, DNA- or RNA-aware.
#'
#' @param code Mod-code token as found in MM tags / bedMethyl column 4
#'   (single-letter "m"/"a" or numeric ChEBI "17596"). Vectorised.
#' @param rna_mode If TRUE, DNA/RNA-ambiguous letter codes ("a","m") resolve to
#'   their RNA name (m6A/m5C); numeric codes are unchanged.
#' @return Display name (NA if code is unknown)
#' @keywords internal
mod_code_to_name <- function(code, rna_mode = FALSE) {
  if (rna_mode) {
    rna <- MOD_CONSTANTS$RNA_NAMES[code]
    have <- !is.na(rna)
    out <- ifelse(have, rna, MOD_CONSTANTS$MOD_NAMES[code])
    return(unname(out))
  }
  unname(MOD_CONSTANTS$MOD_NAMES[code])
}

#' Resolve any user-facing name or raw code to its canonical code token.
#' @param name A mod name ("m6A","pseU","5mC","4mC") or raw code ("a","17802")
#' @return Canonical code token (NA if unknown). Vectorised.
#' @keywords internal
mod_name_to_code <- function(name) {
  unname(MOD_CONSTANTS$NAME_TO_CODE[name])
}

#' Normalize user-supplied `mods` values to canonical display names.
#'
#' Accepts canonical names ("5mC","6mA","m6A"), raw SAM/MM codes ("m","a",
#' "21839") and registered synonyms ("PseU","inosine"), case-insensitively —
#' a wrong-case token like "6ma" would otherwise filter out everything and
#' render an empty plot. Unknown tokens warn (listing the valid names) and
#' pass through unchanged.
#'
#' @param mods Modification names or raw SAM/MM codes (vectorised).
#' @param rna_mode Logical; resolve shared letter codes to their RNA display
#'   names (`m6A`, `m5C`) instead of the DNA names (`6mA`, `5mC`).
#' @return Character vector of canonical display names; unknown tokens are
#'   returned unchanged.
#' @keywords internal
canonical_mod_names <- function(mods, rna_mode = FALSE) {
  if (is.null(mods)) return(NULL)
  lut <- MOD_CONSTANTS$NAME_TO_CODE
  idx <- match(tolower(mods), tolower(names(lut)))
  ok <- !is.na(idx)
  out <- character(length(mods))
  out[ok] <- mod_code_to_name(unname(lut[idx[ok]]), rna_mode = rna_mode)
  out[!ok] <- mods[!ok]
  if (any(!ok)) {
    warning("Unknown modification name(s): ",
            paste(mods[!ok], collapse = ", "),
            "\n  DNA names:  ", paste(sort(unique(MOD_CONSTANTS$MOD_NAMES)), collapse = ", "),
            "\n  RNA names:  ", paste(sort(unique(MOD_CONSTANTS$RNA_NAMES)), collapse = ", "))
  }
  out
}

#' Format chromosome names consistently
#' @param x Character vector of chromosome names
#' @return Cleaned chromosome names
#' @keywords internal
clean_chrom <- function(x) {
  x <- sub("^chr", "", x)
  x
}

#' Sort chromosomes in natural order
#' @param x Character vector of chromosome names
#' @return Factor with levels in natural order
#' @keywords internal
chrom_factor <- function(x) {
  nums <- suppressWarnings(as.integer(clean_chrom(x)))
  chr_order <- unique(x[order(ifelse(is.na(nums), 999L, nums), x)])
  factor(x, levels = chr_order)
}


#' Create a modcalls object
#'
#' @param df A data.frame with required columns
#' @return A data.frame with class c("modcalls", "data.frame")
#' @keywords internal
new_modcalls <- function(df) {
  class(df) <- c("modcalls", "data.frame")
  df
}

#' Create a modpos object
#'
#' @param df A data.frame with required columns
#' @return A data.frame with class c("modpos", "data.frame")
#' @keywords internal
new_modpos <- function(df) {
  class(df) <- c("modpos", "data.frame")
  df
}

# Shape mapping for multi-mod display (all marks are black, differentiated by shape)
# 5mC=circle(19), 6mA=triangle(17), 5hmC=square(15), etc.
MOD_SHAPES <- c(
  `5mC`  = 19L,  # filled circle
  `5hmC` = 15L,  # filled square
  `5fC`  = 18L,  # filled diamond
  `5caC` = 17L,  # filled triangle
  `5hmU` = 15L,  # filled square
  `5fU`  = 18L,  # filled diamond
  `5caU` = 17L,  # filled triangle
  `6mA`  = 17L,  # filled triangle
  `8oxoG` = 23L, # filled diamond
  `Xao`  = 4L,   # x
  `4mC`  = 17L,  # filled triangle
  `Inosine` = 18L,
  `pseU`    = 15L,
  `2OmeC` = 19L, `2OmeA` = 17L, `2OmeG` = 18L, `2OmeU` = 15L
)

# RNA modification shapes
RNA_MOD_SHAPES <- c(
  m5C     = 19L,
  m6A     = 17L,
  Inosine = 18L,
  pseU    = 15L,
  `2OmeC` = 19L,
  `2OmeA` = 17L,
  `2OmeG` = 18L,
  `2OmeU` = 15L
)

# RNA modification colours (Okabe-Ito accessible palette, same family as
# MOD_COLORS; m6A mirrors 6mA red, m5C mirrors 5mC orange for recognition).
RNA_MOD_COLORS <- c(
  m5C     = "#E69F00", # orange
  m6A     = "#E41A1C", # red
  Inosine = "#009E73", # bluish green
  pseU    = "#CC79A7", # reddish purple
  `2OmeC` = "#56B4E9", # sky blue
  `2OmeA` = "#0072B2", # blue
  `2OmeG` = "#D55E00", # vermillion
  `2OmeU` = "#882255"  # dark reddish purple
)

# Null-coalescing operator
`%||%` <- function(x, y) if (is.null(x)) y else x

# Default sample labels from BAM path basenames (basename is vectorised)
default_labels <- function(bam_paths) basename(bam_paths)

# Species → Bioconductor org.*.eg.db package for optional GO/KEGG enrichment.
# Pure lookup table: nothing here is a ggMod dependency; enrich_go()/enrich_kegg()
# probe availability at runtime and stop with a manual install hint when absent.
SPECIES_ORG_DB <- c(
  mouse     = "org.Mm.eg.db",
  human     = "org.Hs.eg.db",
  rat       = "org.Rn.eg.db",
  zebrafish = "org.Dr.eg.db",
  fly       = "org.Dm.eg.db",
  worm      = "org.Ce.eg.db",
  chicken   = "org.Gg.eg.db",
  pig       = "org.Ss.eg.db",
  cow       = "org.Bt.eg.db",
  dog       = "org.Cf.eg.db",
  rice      = "org.Os.eg.db",
  arabidopsis = "org.At.tair.db"
)

# Species -> KEGG organism code for enrich_kegg()
SPECIES_KEGG_CODE <- c(
  mouse = "mmu", human = "hsa", rat = "rno", zebrafish = "dre",
  fly = "dme", worm = "cel", chicken = "gga", pig = "ssc",
  cow = "bta", dog = "cfa", rice = "osa", arabidopsis = "ath"
)

# Package load hook: initialise C-layer mod_code → mod_name mapping
.onLoad <- function(libname, pkgname) {
  dna_codes <- names(MOD_CONSTANTS$MOD_NAMES)
  dna_names <- unname(MOD_CONSTANTS$MOD_NAMES)
  set_mod_mapping(dna_codes, dna_names)
}

# Genomic-regions container: the common currency of the DMR downstream chain
# (annotate -> assign -> enrich -> plot). A validated chrom/start/end
# data.frame - NOT a new storage format; the class tag only lets functions
# accept `regions` inputs directly without re-validating at every hop.

#' Create a regions object
#'
#' Wraps an already-validated chrom/start/end table as a \code{regions}
#' object. Column order is normalised to \code{region_id, chrom, start, end}
#' first, any extra columns ride along after them.
#'
#' @param df A data.frame with \code{region_id, chrom, start, end} columns.
#' @return A data.frame with class \code{c("regions", "data.frame")}.
#' @seealso \code{\link{as_regions}}
#' @export
new_regions <- function(df) {
  stopifnot(is.data.frame(df),
            all(c("region_id", "chrom", "start", "end") %in% names(df)))
  df <- df[, unique(c("region_id", "chrom", "start", "end", names(df))),
           drop = FALSE]
  class(df) <- c("regions", "data.frame")
  df
}

#' Coerce input into a regions object
#'
#' The accepted currency of the annotation/enrichment chain: a BED/TSV file
#' path, a data.frame with \code{chrom/start/end} (or \code{chr/start/end},
#' or the \code{seg_chrom/seg_start/seg_end} columns of
#' \code{dmr_test()}/\code{run_segmeth()} output), or an existing
#' \code{regions} object (returned as-is, possibly re-deduplicated).
#' Coordinates are validated (1-based inclusive), rows ordered by
#' (chrom, start), and duplicated coordinates collapsed - a long
#' \code{dmr_test()} table carries one row per modification, and downstream
#' annotation wants one row per region.
#'
#' @param x File path (BED or headered TSV), data.frame, or regions object.
#' @param dedupe Collapse duplicated \code{chrom/start/end} rows.
#' @return A \code{regions} object: data.frame with columns
#'   \code{region_id, chrom, start, end} (extra input columns follow).
#' @seealso \code{\link{annotate_regions}}, \code{\link{assign_region_genes}}
#' @export
#' @examples
#' \dontrun{
#' regs <- as_regions("dmrs.bed")          # BED path
#' regs <- as_regions(dmr_test_output)     # dmr_test() long table
#' annotate_regions(regs, gtf_file = gtf)  # the class feeds straight in
#' }
as_regions <- function(x, dedupe = TRUE) {
  if (inherits(x, "regions")) {
    if (!dedupe) return(x)
    keep <- !duplicated(x[c("chrom", "start", "end")])
    return(new_regions(x[keep, , drop = FALSE]))
  }
  if (is.character(x) && length(x) == 1L) {
    # Files go through the annotation-chain sniffer; its canonical 4-column
    # output is already region_id-lead and validated.
    return(new_regions(coerce_regions(x, dedupe = dedupe)))
  }
  if (!is.data.frame(x)) stop("regions must be a data.frame or a file path")

  # data.frame branch: same column resolution as coerce_regions() but extra
  # columns ride along, and rows get the documented (chrom, start) order.
  has_seg   <- all(c("seg_chrom", "seg_start", "seg_end") %in% names(x))
  has_plain <- all(c("chrom", "start", "end") %in% names(x))
  has_chr   <- all(c("chr", "start", "end") %in% names(x))
  if (!has_seg && !has_plain && !has_chr) {
    stop("regions needs chrom/start/end columns (or seg_chrom/seg_start/",
         "seg_end as in dmr_test()/run_segmeth() output, or a BED file)")
  }
  if (has_seg) {
    chrom <- x$seg_chrom; start <- x$seg_start; end <- x$seg_end
  } else if (has_plain) {
    chrom <- x$chrom; start <- x$start; end <- x$end
  } else {
    chrom <- x$chr; start <- x$start; end <- x$end
  }
  id_col <- intersect(c("region_id", "seg_id", "seg_name", "name", "label"),
                      names(x))
  region_id <- if (length(id_col) > 0L) as.character(x[[id_col[1]]]) else
    paste0(chrom, ":", start, "-", end)
  start <- as.integer(start); end <- as.integer(end)
  if (anyNA(start) || anyNA(end) || any(start < 1L) || any(end < start)) {
    stop("invalid region coordinates: start must be >= 1 and <= end")
  }
  # Re-key every remaining column onto the resolved 4-column core so notes,
  # q-values, strand etc. follow their region through the chain.
  used <- c("chr", "chrom", "seg_chrom", "seg_start", "seg_end",
            "start", "end", id_col)
  extra <- x[, setdiff(names(x), used), drop = FALSE]
  out <- data.frame(region_id = region_id, chrom = as.character(chrom),
                    start = start, end = end, extra, stringsAsFactors = FALSE)
  if (dedupe) out <- out[!duplicated(out[c("chrom", "start", "end")]),
                         , drop = FALSE]
  if (nrow(out) == 0L) stop("no regions to annotate")
  out <- out[order(out$chrom, out$start), , drop = FALSE]
  rownames(out) <- NULL
  new_regions(out)
}
