# =============================================================================
# Genome annotation registry: built-in catalogue, download, cache, resolution
# =============================================================================
#
# The webui offers a "Select Genome Annotation" picker (built-in / downloaded /
# custom GTF) and the CLI mirrors it with `ggMod.R annotation list|install`.
# Everything funnels through this file:
#
#   annotation_registry()  the catalogue (one row per genome x source x version)
#   list_annotations()     catalogue joined with the local cache -> status table
#   install_annotation()   download + index into the cache
#   annotation_path()      genome -> cached GTF path (NULL when absent)
#
# Coordinates matter twice here: the GTF decides which genes render, and the
# cytoband table decides whether chr_axis = "ideogram" draws anything. Both are
# keyed by the genome build, so the webui sets both from one dropdown.

#' Resolve the annotation cache root
#'
#' Honours \code{GG_MOD_ANNOTATION_DIR} first (CI, shared installs), then the
#' user-level cache dir from \code{tools::R_user_dir()} — never the package
#' install, which is read-only and wiped on reinstall.
#'
#' @return Directory path (not necessarily existing).
#' @keywords internal
annotation_cache_dir <- function() {
  env <- Sys.getenv("GG_MOD_ANNOTATION_DIR")
  if (nzchar(env)) return(path.expand(env))
  file.path(tools::R_user_dir("ggMod", which = "cache"), "annotations")
}

# UCSC cytoBand tables are keyed by the UCSC assembly name, which is what the
# genome id already is for the assemblies we ship.
.annotation_cytoband_base <- "https://hgdownload.soe.ucsc.edu/goldenPath"

#' Built-in annotation catalogue
#'
#' One row per selectable annotation. GTFs come from GENCODE (human/mouse, the
#' main long-read references) or Ensembl (everything else); \code{default}
#' marks the entry a bare genome id resolves to.
#'
#' @return data.frame of catalogue entries.
#' @keywords internal
annotation_registry <- function() {
  g <- function(genome, assembly, species, common, source, version, released,
                url, size_mb, type = "gtf", default = TRUE) {
    data.frame(genome = genome, assembly = assembly, species = species,
               common = common, source = source, version = version,
               released = released, url = url, size_mb = size_mb,
               type = type, default = default, stringsAsFactors = FALSE)
  }
  rbind(
    # ---- human ----
    g("hg38", "GRCh38", "Homo sapiens", "Human", "GENCODE", "v49", "2025-01",
      "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.annotation.gtf.gz",
      90),
    g("hg38", "GRCh38", "Homo sapiens", "Human", "Ensembl", "115", "2025-09",
      "https://ftp.ensembl.org/pub/release-115/gtf/homo_sapiens/Homo_sapiens.GRCh38.115.gtf.gz",
      100, default = FALSE),
    g("hg19", "GRCh37", "Homo sapiens", "Human", "GENCODE", "v49lift37", "2025-01",
      "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/GRCh37_mapping/gencode.v49lift37.annotation.gtf.gz",
      115),
    g("hg19", "GRCh37", "Homo sapiens", "Human", "Ensembl", "87", "2016-12",
      "https://ftp.ensembl.org/pub/grch37/release-87/gtf/homo_sapiens/Homo_sapiens.GRCh37.87.gtf.gz",
      60, default = FALSE),
    # ---- mouse ----
    g("mm10", "GRCm38", "Mus musculus", "Mouse", "GENCODE", "vM25", "2020-08",
      "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.annotation.gtf.gz",
      28),
    g("mm10", "GRCm38", "Mus musculus", "Mouse", "Ensembl", "102", "2020-11",
      "https://ftp.ensembl.org/pub/release-102/gtf/mus_musculus/Mus_musculus.GRCm38.102.gtf.gz",
      32, default = FALSE),
    g("mm39", "GRCm39", "Mus musculus", "Mouse", "GENCODE", "vM39", "2025-08",
      "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M39/gencode.vM39.annotation.gtf.gz",
      88),
    g("mm39", "GRCm39", "Mus musculus", "Mouse", "Ensembl", "115", "2025-09",
      "https://ftp.ensembl.org/pub/release-115/gtf/mus_musculus/Mus_musculus.GRCm39.115.gtf.gz",
      40, default = FALSE),
    # ---- other model animals ----
    g("danRer11", "GRCz11", "Danio rerio", "Zebrafish", "Ensembl", "115", "2025-09",
      "https://ftp.ensembl.org/pub/release-115/gtf/danio_rerio/Danio_rerio.GRCz11.115.gtf.gz",
      18),
    g("dm6", "BDGP6.54", "Drosophila melanogaster", "Fruit fly", "Ensembl", "115", "2025-09",
      "https://ftp.ensembl.org/pub/release-115/gtf/drosophila_melanogaster/Drosophila_melanogaster.BDGP6.54.115.gtf.gz",
      12),
    g("ce11", "WBcel235", "Caenorhabditis elegans", "Nematode", "Ensembl", "115", "2025-09",
      "https://ftp.ensembl.org/pub/release-115/gtf/caenorhabditis_elegans/Caenorhabditis_elegans.WBcel235.115.gtf.gz",
      9),
    g("rn7", "mRatBN7.2", "Rattus norvegicus", "Rat", "Ensembl", "112", "2024-05",
      "https://ftp.ensembl.org/pub/release-112/gtf/rattus_norvegicus/Rattus_norvegicus.mRatBN7.2.112.gtf.gz",
      22),
    g("galGal6", "GRCg7b", "Gallus gallus", "Chicken", "Ensembl", "115", "2025-09",
      "https://ftp.ensembl.org/pub/release-115/gtf/gallus_gallus/Gallus_gallus.bGalGal1.mat.broiler.GRCg7b.115.gtf.gz",
      18),
    g("R64-1-1", "R64-1-1", "Saccharomyces cerevisiae", "Yeast", "Ensembl", "115", "2025-09",
      "https://ftp.ensembl.org/pub/release-115/gtf/saccharomyces_cerevisiae/Saccharomyces_cerevisiae.R64-1-1.115.gtf.gz",
      1),
    # ---- plants ----
    g("TAIR10", "TAIR10", "Arabidopsis thaliana", "Thale cress", "Ensembl Plants", "60", "2025-08",
      "https://ftp.ebi.ac.uk/ensemblgenomes/pub/plants/release-60/gtf/arabidopsis_thaliana/Arabidopsis_thaliana.TAIR10.60.gtf.gz",
      11),
    g("IRGSP-1.0", "IRGSP-1.0", "Oryza sativa", "Rice", "Ensembl Plants", "60", "2025-08",
      "https://ftp.ebi.ac.uk/ensemblgenomes/pub/plants/release-60/gtf/oryza_sativa/Oryza_sativa.IRGSP-1.0.60.gtf.gz",
      8),
    g("Zm-B73-NAM-5.0", "Zm-B73-REFERENCE-NAM-5.0", "Zea mays", "Maize",
      "Ensembl Plants", "60", "2025-08",
      "https://ftp.ebi.ac.uk/ensemblgenomes/pub/plants/release-60/gtf/zea_mays/Zea_mays.Zm-B73-REFERENCE-NAM-5.0.60.gtf.gz",
      25),
    g("SL3.0", "SL3.0", "Solanum lycopersicum", "Tomato", "Ensembl Plants", "60", "2025-08",
      "https://ftp.ebi.ac.uk/ensemblgenomes/pub/plants/release-60/gtf/solanum_lycopersicum/Solanum_lycopersicum.SL3.0.60.gtf.gz",
      7),
    g("PN40024.v4", "PN40024.v4", "Vitis vinifera", "Grape", "Ensembl Plants", "60", "2025-08",
      "https://ftp.ebi.ac.uk/ensemblgenomes/pub/plants/release-60/gtf/vitis_vinifera/Vitis_vinifera.PN40024.v4.60.gtf.gz",
      15),
    g("Pop_tri_v4", "Pop_tri_v4", "Populus trichocarpa", "Poplar", "Ensembl Plants", "60", "2025-08",
      "https://ftp.ebi.ac.uk/ensemblgenomes/pub/plants/release-60/gtf/populus_trichocarpa/Populus_trichocarpa.Pop_tri_v4.60.gtf.gz",
      18),
    g("Glycine_max_v2.1", "Glycine_max_v2.1", "Glycine max", "Soybean",
      "Ensembl Plants", "60", "2025-08",
      "https://ftp.ebi.ac.uk/ensemblgenomes/pub/plants/release-60/gtf/glycine_max/Glycine_max.Glycine_max_v2.1.60.gtf.gz",
      17),
    g("MorexV3", "MorexV3_pseudomolecules_assembly", "Hordeum vulgare", "Barley",
      "Ensembl Plants", "60", "2025-08",
      "https://ftp.ebi.ac.uk/ensemblgenomes/pub/plants/release-60/gtf/hordeum_vulgare/Hordeum_vulgare.MorexV3_pseudomolecules_assembly.60.gtf.gz",
      20),
    g("IWGSC", "IWGSC", "Triticum aestivum", "Wheat", "Ensembl Plants", "60", "2025-08",
      "https://ftp.ebi.ac.uk/ensemblgenomes/pub/plants/release-60/gtf/triticum_aestivum/Triticum_aestivum.IWGSC.60.gtf.gz",
      27),
    # ---- cytoband tables (for chr_axis = "ideogram") ----
    g("hg38", "GRCh38", "Homo sapiens", "Human", "UCSC", "cytoBand", "",
      paste0(.annotation_cytoband_base, "/hg38/database/cytoBand.txt.gz"),
      0.02, type = "cytoband", default = FALSE),
    g("hg19", "GRCh37", "Homo sapiens", "Human", "UCSC", "cytoBand", "",
      paste0(.annotation_cytoband_base, "/hg19/database/cytoBand.txt.gz"),
      0.02, type = "cytoband", default = FALSE),
    g("mm10", "GRCm38", "Mus musculus", "Mouse", "UCSC", "cytoBand", "",
      paste0(.annotation_cytoband_base, "/mm10/database/cytoBand.txt.gz"),
      0.02, type = "cytoband", default = FALSE),
    g("mm39", "GRCm39", "Mus musculus", "Mouse", "UCSC", "cytoBand", "",
      paste0(.annotation_cytoband_base, "/mm39/database/cytoBand.txt.gz"),
      0.02, type = "cytoband", default = FALSE),
    g("dm6", "BDGP6", "Drosophila melanogaster", "Fruit fly", "UCSC", "cytoBand", "",
      paste0(.annotation_cytoband_base, "/dm6/database/cytoBand.txt.gz"),
      0.06, type = "cytoband", default = FALSE)
  )
}

# Genome ids a user can hand to the pickers, most-used first: the webui build
# dropdown and the CLI both read this so the ordering stays consistent.
annotation_genomes <- function() {
  reg <- annotation_registry()
  reg <- reg[reg$type == "gtf", , drop = FALSE]
  ord <- c("hg38", "hg19", "mm10", "mm39", "danRer11", "dm6", "ce11", "rn7",
           "galGal6", "R64-1-1", "TAIR10", "IRGSP-1.0", "Zm-B73-NAM-5.0",
           "SL3.0", "PN40024.v4", "Pop_tri_v4", "Glycine_max_v2.1", "MorexV3",
           "IWGSC")
  unique(c(intersect(ord, reg$genome), setdiff(reg$genome, ord)))
}

# Cached file name for one catalogue row: the version is part of the name so
# several versions of the same genome can coexist in one directory.
.annotation_file <- function(row) {
  v <- if (nzchar(row$version)) row$version else "current"
  if (identical(row$type, "cytoband")) {
    sprintf("%s_%s_%s.txt.gz", row$genome, row$source, v)
  } else {
    sprintf("%s_%s_%s.gtf.gz", row$genome, row$source, v)
  }
}

.annotation_row_dir <- function(genome) file.path(annotation_cache_dir(), genome)

#' Cached path for one catalogue row (whether or not it exists)
#' @keywords internal
.annotation_cache_path <- function(row) {
  file.path(.annotation_row_dir(row$genome), .annotation_file(row))
}

#' Pick the catalogue row matching a genome, optionally a source/version
#'
#' @param genome Genome id (e.g. \code{"hg38"}).
#' @param source Optional annotation source ("GENCODE", "Ensembl", ...).
#' @param version Optional version string.
#' @param type "gtf" (default) or "cytoband".
#' @return A one-row data.frame, or NULL when nothing matches.
#' @keywords internal
resolve_annotation_row <- function(genome, source = NULL, version = NULL,
                                   type = "gtf") {
  reg <- annotation_registry()
  hit <- reg[reg$genome == genome & reg$type == type, , drop = FALSE]
  if (!is.null(source) && nzchar(source)) {
    hit <- hit[tolower(hit$source) == tolower(source), , drop = FALSE]
  }
  if (!is.null(version) && nzchar(version)) {
    hit <- hit[tolower(hit$version) == tolower(version), , drop = FALSE]
  }
  if (nrow(hit) == 0L) return(NULL)
  # an explicit source/version wins; otherwise the flagged default
  if (nzchar(source %||% "") || nzchar(version %||% "")) return(hit[1L, , drop = FALSE])
  def <- hit[hit$default, , drop = FALSE]
  if (nrow(def)) def[1L, , drop = FALSE] else hit[1L, , drop = FALSE]
}

#' List built-in annotations and their local status
#'
#' @param genome Restrict to one genome id (NULL = all).
#' @param type "gtf" (default) or "cytoband".
#' @param installed_only Keep only entries already in the cache.
#' @return data.frame with genome, source, version, status, path, size_mb and
#'   a `default` flag marking the preferred source per genome.
#' @export
list_annotations <- function(genome = NULL, type = "gtf", installed_only = FALSE) {
  reg <- annotation_registry()
  reg <- reg[reg$type == type, , drop = FALSE]
  if (!is.null(genome)) reg <- reg[reg$genome %in% genome, , drop = FALSE]
  paths <- vapply(seq_len(nrow(reg)), function(i) .annotation_cache_path(reg[i, , drop = FALSE]),
                  character(1))
  installed <- file.exists(paths)
  out <- data.frame(
    genome   = reg$genome,
    assembly = reg$assembly,
    species  = reg$species,
    source   = reg$source,
    version  = reg$version,
    released = reg$released,
    status   = ifelse(installed, "installed", "not installed"),
    size_mb  = reg$size_mb,
    path     = ifelse(installed, paths, NA_character_),
    default  = reg$default,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  # reorder (genome priority, then source) with the status column travelling
  # along, so `installed_only` can filter afterwards without index gymnastics
  out <- out[order(match(out$genome, annotation_genomes()), out$source), , drop = FALSE]
  if (installed_only) out <- out[out$status == "installed", , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Download and index a built-in annotation
#'
#' Downloads the GTF (or cytoband table) into \code{\link{annotation_cache_dir}}
#' and builds the tabix index, so later runs read the cached file instead of a
#' fresh parse. Idempotent: an already installed annotation is kept unless
#' \code{force = TRUE}.
#'
#' @param genome Genome id, e.g. \code{"hg38"}. See
#'   \code{\link{list_annotations}}.
#' @param source Annotation source ("GENCODE", "Ensembl", "Ensembl Plants",
#'   "UCSC"); NULL picks the catalogue default.
#' @param version Version string; NULL picks the catalogue default.
#' @param type "gtf" (default) or "cytoband".
#' @param force Re-download even when the file is already cached.
#' @param quiet Suppress progress messages.
#' @return The cached file path, invisibly.
#' @examples
#' \dontrun{
#' install_annotation("hg38")
#' install_annotation("mm10", source = "Ensembl")
#' list_annotations()
#' }
#' @export
install_annotation <- function(genome, source = NULL, version = NULL,
                               type = "gtf", force = FALSE, quiet = FALSE) {
  row <- resolve_annotation_row(genome, source, version, type)
  if (is.null(row)) {
    stop("no built-in annotation for genome '", genome, "'",
         if (!is.null(source)) paste0(" (source ", source, ")") else "",
         "; see list_annotations()")
  }
  dest <- .annotation_cache_path(row)
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)

  if (file.exists(dest) && !force) {
    if (!quiet) message("Annotation already installed: ", dest)
  } else {
    if (!quiet) {
      message("Downloading annotation:\n",
              "  Species : ", row$species, "\n",
              "  Genome  : ", row$genome, " / ", row$assembly, "\n",
              "  Source  : ", row$source, "\n",
              "  Version : ", row$version, "\n",
              "  Size    : ~", row$size_mb, " MB (compressed)")
    }
    tmp <- paste0(dest, ".part")
    on.exit(unlink(tmp), add = TRUE)
    # mode="wb" is required on Windows for the binary gzip payload; the libcurl
    # method gives access to https and honours http_proxy.
    utils::download.file(row$url, tmp, mode = "wb", quiet = quiet,
                         method = if (capabilities("libcurl")) "libcurl" else "auto")
    if (!file.exists(tmp) || file.info(tmp)$size == 0) {
      stop("download failed for ", row$url)
    }
    file.rename(tmp, dest)
    if (!quiet) message("  -> ", dest)
  }

  # GENCODE/Ensembl ship plain gzip, not BGZF, so gtf_auto_index() decompresses,
  # coordinate-sorts and re-bgzips before it can build the tabix index. That is
  # a one-off cost per genome; afterwards the cached file serves every query.
  if (identical(row$type, "gtf")) {
    indexed <- gtf_auto_index(dest)
    if (!quiet) message("  Indexed + cached.")
    invisible(indexed)
  } else {
    invisible(dest)
  }
}

#' Resolve a genome id to a cached annotation file
#'
#' @param genome Genome id (e.g. \code{"hg38"}), or an existing file path —
#'   which is returned unchanged so callers can pass either without branching.
#' @param source,version Optional catalogue filters.
#' @param type "gtf" (default) or "cytoband".
#' @param install Download the annotation when it is not cached yet.
#' @return The file path, or NULL when the annotation is absent and
#'   \code{install = FALSE}.
#' @export
annotation_path <- function(genome, source = NULL, version = NULL,
                            type = "gtf", install = FALSE) {
  if (is.null(genome) || !length(genome) || !nzchar(genome)) return(NULL)
  if (file.exists(genome)) return(genome)   # already a path
  row <- resolve_annotation_row(genome, source, version, type)
  if (is.null(row)) return(NULL)
  path <- .annotation_cache_path(row)
  if (file.exists(path)) return(path)
  if (!isTRUE(install)) return(NULL)
  install_annotation(genome, source, version, type)
}

#' Remove a cached built-in annotation
#'
#' @param genome Genome id.
#' @param source,version Optional catalogue filters.
#' @param type "gtf" (default) or "cytoband".
#' @return TRUE when a file was deleted.
#' @export
remove_annotation <- function(genome, source = NULL, version = NULL,
                              type = "gtf") {
  row <- resolve_annotation_row(genome, source, version, type)
  if (is.null(row)) return(FALSE)
  path <- .annotation_cache_path(row)
  if (!file.exists(path)) return(FALSE)
  # drop the bgzip/tabix sidecars the indexer may have produced
  for (extra in c(".tbi", ".csi")) {
    side <- paste0(path, extra)
    if (file.exists(side)) unlink(side)
  }
  unlink(path)
  TRUE
}

#' Built-in annotation catalogue (console view)
#'
#' @param genome Restrict to one genome id.
#' @param installed_only Show only installed annotations.
#' @return The \code{\link{list_annotations}} data.frame, invisibly.
#' @export
print_annotations <- function(genome = NULL, installed_only = FALSE) {
  df <- list_annotations(genome = genome, installed_only = installed_only)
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
  invisible(df)
}
