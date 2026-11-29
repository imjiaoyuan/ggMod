# Input readers, caches and region objects


Generated from source signatures and R help, with curated examples/caveats.
Run examples from the repository root after `source("docs/reference-data.R")`.
That setup reads a bounded local BAM window, creates interval/cache inputs under
`output/docs/reference/`, and defines the variables used below.
Example labels describe prerequisites, not a claim that optional services were tested.

## as_regions

The accepted currency of the annotation/enrichment chain: a BED/TSV file path, a
data.frame with `chrom/start/end` (or `chr/start/end`, or the
`seg_chrom/seg_start/seg_end` columns of `dmr_test()`/`run_segmeth()` output), or an
existing `regions` object (returned as-is, possibly re-deduplicated). Coordinates are
validated (1-based inclusive), rows ordered by (chrom, start), and duplicated coordinates
collapsed - a long `dmr_test()` table carries one row per modification, and downstream
annotation wants one row per region.

Source: [R/const.R](../../R/const.R#L405) · R help: `?as_regions` · [Rd source](../../man/as_regions.Rd)

```r
as_regions(x, dedupe = TRUE)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `x` | `required` | File path (BED or headered TSV), data.frame, or regions object. |
| `dedupe` | `TRUE` | Collapse duplicated `chrom/start/end` rows. |

### Return value

A `regions` object: data.frame with columns `region_id, chrom, start, end` (extra input
columns follow).

### Use and limits

Normalised coordinates are 1-based inclusive. as_regions() validates/coerces user inputs and deduplicates by default; new_regions() wraps already normalised tables.

Direct checks in this function (literal message parts; values may be appended):

- Error: regions must be a data.frame or a file path
- Error: regions needs chrom/start/end columns (or seg_chrom/seg_start/ ... seg_end as in dmr_test()/run_segmeth() output, or a BED file)
- Error: invalid region coordinates: start must be >= 1 and <= end
- Error: no regions to annotate

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
as_regions(region_df)
```

## bigwig_chroms

Returns the chromosome names stored in the bigWig header's B+ tree. Used to reconcile
naming-style mismatches (e.g. Ensembl `"8"` vs UCSC `"chr8"`) before querying signal.

Source: [R/io-bigwig.R](../../R/io-bigwig.R#L59) · R help: `?bigwig_chroms` · [Rd source](../../man/bigwig_chroms.Rd)

```r
bigwig_chroms(bw_file)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `bw_file` | `required` | Path to a bigWig file (.bw or .bigwig). |

### Return value

Character vector of chromosome names (empty when the header has none; an unreadable file
raises an error).

### Use and limits

Reads the chromosome dictionary, not a signal matrix. Use it to inspect names before constructing query windows.

### Example (local)

```r
bigwig_chroms(mouse_bw[1])
```

## calculate_bam_coverage

Pileup depth from the CIGAR-aligned blocks of the reads overlapping a region (depth-track
coverage): every aligned reference block contributes, spliced gaps (CIGAR `N`) and
query-only operations (`I`/`S`/`H`) do not, so an RNA read reports depth over each of its
exons instead of one span at its start.

Source: [R/io-bam-core.R](../../R/io-bam-core.R#L653) · R help: `?calculate_bam_coverage` · [Rd source](../../man/calculate_bam_coverage.Rd)

```r
calculate_bam_coverage(
  bam_path,
  chrom,
  start,
  end,
  n_bins = 500L,
  log = FALSE,
  positions = NULL,
  read_flags = "primary"
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `bam_path` | `required` | Path to indexed BAM file. |
| `chrom` | `required` | Chromosome name. |
| `start` | `required` | Region start (1-based). |
| `end` | `required` | Region end (1-based). |
| `n_bins` | `500L` | Number of bins for coverage profile (default: 500). |
| `log` | `FALSE` | Logical; if TRUE, log2-transform coverage (default: FALSE). |
| `positions` | `NULL` | Positions to report the read depth at instead of the binned profile (`NULL` bins the region). The coverage panel uses them so the track sits on the sites the methylation curve is drawn on. |
| `read_flags` | `"primary"` | Which alignment classes contribute depth - the same vocabulary as [plot_locus()]'s `read_flags` (`"primary"`, `"duplicate"`, `"secondary"`, `"supplementary"`). Default `"primary"` matches the reads panel and `samtools depth`: secondary alignments and duplicates would otherwise inflate the pileup far beyond the reads drawn above it. |

### Return value

A data.frame with columns `pos` and `count` (depth at the bin centre / position), or NULL
if no reads found.

### Use and limits

CIGAR-aware aligned depth includes M/=/X/D and excludes skipped introns/clips. read_flags controls alignment classes; positions supports exact-site depth rather than the default bins.

### Example (local)

```r
calculate_bam_coverage(bam, "chr17", 31278000, 31338000, n_bins = 50)
```

## clear_bedmethyl_cache

Discards all cached bedMethyl reads populated by `read_bedmethyl` (when `cache = TRUE`).
Call this if the underlying `.bedMethyl.gz` files change during a session.

Source: [R/io-bedmethyl.R](../../R/io-bedmethyl.R#L166) · R help: `?clear_bedmethyl_cache` · [Rd source](../../man/clear_bedmethyl_cache.Rd)

```r
clear_bedmethyl_cache()
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| (none) | — | This function has no formal arguments. |

### Return value

Invisible `NULL`.

### Use and limits

Clears this R process's memoised text-reader queries. It does not delete the original input files or the WebUI cache directories.

### Example (synthetic)

```r
clear_bedmethyl_cache()
```

## clear_extract_cache

Discards all cached reads populated by `read_modkit_extract()` (when `cache = TRUE`).
Call this if the underlying extract `.txt.gz` files change during a session.

Source: [R/io-extract.R](../../R/io-extract.R#L272) · R help: `?clear_extract_cache` · [Rd source](../../man/clear_extract_cache.Rd)

```r
clear_extract_cache()
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| (none) | — | This function has no formal arguments. |

### Return value

Invisible `NULL`.

### Use and limits

Clears this R process's memoised text-reader queries. It does not delete the original input files or the WebUI cache directories.

### Example (synthetic)

```r
clear_extract_cache()
```

## layer_bed_annotations

Create a ggplot2 layer for BED annotations

Source: [R/io-bed.R](../../R/io-bed.R#L135) · R help: `?layer_bed_annotations` · [Rd source](../../man/layer_bed_annotations.Rd)

```r
layer_bed_annotations(bed_data, height = 0.8, colors = NULL, show_labels = TRUE, label_size = 3)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `bed_data` | `required` | data.frame from read_bed_annotations() after pack_bed_annotations() |
| `height` | `0.8` | Height of each annotation block in y-units (default: 0.8) |
| `colors` | `NULL` | Named or indexed vector of fill colors |
| `show_labels` | `TRUE` | Show annotation labels (default: TRUE) |
| `label_size` | `3` | Font size for labels |

### Return value

A list of ggplot2 layer objects

### Use and limits

Uses genomic start/end; relative positions are a fallback. Use the same coordinate system as the surrounding panels.

### Example (local)

```r
base_plot + layer_bed_annotations(packed_bed)
```

## load_gtf_genes

Load genes from a GTF file for a genomic region

Source: [R/io-gtf.R](../../R/io-gtf.R#L233) · R help: `?load_gtf_genes` · [Rd source](../../man/load_gtf_genes.Rd)

```r
load_gtf_genes(
  gtf_file,
  chrom,
  region_start,
  region_end,
  genes = NULL,
  transcript_style = "collapse",
  transcript_show = NULL,
  gene_biotype = NULL,
  exclude_genes = NULL
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `gtf_file` | `required` | Path to a .gtf or .gtf.gz file |
| `chrom` | `required` | Chromosome name |
| `region_start` | `required` | Region start (1-based) |
| `region_end` | `required` | Region end (1-based) |
| `genes` | `NULL` | Optional character vector of gene names to keep |
| `transcript_style` | `"collapse"` | `"collapse"` (one merged model per gene, default) or `"expand"` (preserve every transcript/isoform). |
| `transcript_show` | `NULL` | Optional character vector of transcript names to keep in expand mode (`NULL` = all, longest first). Requested names are shown in the given order; if none match, all isoforms are kept with a warning. |
| `gene_biotype` | `NULL` | Optional character vector of gene_biotypes to keep (e.g. `"protein_coding"`); NULL keeps all. |
| `exclude_genes` | `NULL` | Optional regular expression(s) matched against gene_name and gene_id; matching genes are dropped entirely (e.g. `"^Gm[0-9]+$"` hides mouse predicted Gm genes). NULL keeps all. |

### Return value

List of gene entries: id, start, end, strand, exons, cds, and (in expand mode) a
`transcripts` list.

### Use and limits

Can bgzip/index a GTF, requiring write access where conversion is needed. Returns genes with exon/CDS/transcript information; gene_show-style names and transcript IDs are separate selectors.

Direct checks in this function (literal message parts; values may be appended):

- Error: GTF file not found:
- Warning: GTF has no gene_biotype attributes; gene_biotype filter ignored
- Warning: transcript_show matched no transcripts for gene ... ; showing all isoforms

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
load_gtf_genes(gtf, "chr17", 31278000, 31338000)
```

## new_regions

Wraps an already-validated chrom/start/end table as a `regions` object. Column order is
normalised to `region_id, chrom, start, end` first, any extra columns ride along after
them.

Source: [R/const.R](../../R/const.R#L372) · R help: `?new_regions` · [Rd source](../../man/new_regions.Rd)

```r
new_regions(df)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `df` | `required` | A data.frame with `region_id, chrom, start, end` columns. |

### Return value

A data.frame with class `c("regions", "data.frame")`.

### Use and limits

Normalised coordinates are 1-based inclusive. as_regions() validates/coerces user inputs and deduplicates by default; new_regions() wraps already normalised tables.

### Example (local)

```r
new_regions(as_regions(region_df))
```

## pack_bed_annotations

Pack BED annotations to avoid overlapping labels

Source: [R/io-bed.R](../../R/io-bed.R#L104) · R help: `?pack_bed_annotations` · [Rd source](../../man/pack_bed_annotations.Rd)

```r
pack_bed_annotations(bed_data, region_start, padding = 0.7)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `bed_data` | `required` | data.frame from read_bed_annotations() |
| `region_start` | `required` | Region start for relative positioning |
| `padding` | `0.7` | Vertical gap between annotation rows (unused, kept for compat) |

### Return value

Input rows sorted by start, with added ypos (row index), rel_start and rel_end. Genomic
start/end columns are retained.

### Use and limits

Adds ypos/rel_start/rel_end after sorting. padding is retained for compatibility and does not change packing; genomic start/end remain available.

### Example (local)

```r
pack_bed_annotations(bed, 4400000)
```

## read_ag_bam

Reads a BAM file from an A-to-G conversion library (DNA 6mA) and infers 6mA status from
A-to-G substitution patterns. No MM/ML tags are required - the adenines are located at
**reference** `A`/`T` positions (MD tag against the CIGAR) and each molecule is scored on
the adenine it actually carries: the forward molecule at the reference `A` (`A` = 6mA,
`G` = canonical), the reverse molecule at the reference `T` (`T` = 6mA, `C` = canonical).
Because the two conversion directions may sit in separate BAM files, converting in either
direction is auto-detected per read rather than assumed per file.

Source: [R/io-agbam.R](../../R/io-agbam.R#L113) · R help: `?read_ag_bam` · [Rd source](../../man/read_ag_bam.Rd)

```r
read_ag_bam(
  bam_path,
  chroms = NULL,
  region = NULL,
  max_reads = NULL,
  meth_thresh = 0.8,
  can_thresh = 0.8,
  min_qual = 0,
  keep_ambiguous = FALSE,
  min_mapq = 0L,
  sample_labels = NULL,
  verbose = TRUE
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `bam_path` | `required` | Path to the indexed BAM file (.bam + .bai required); a character vector of several paths stacks them into one data.frame with a `sample` factor column, as in read_mod_bam(). |
| `chroms` | `NULL` | Chromosomes to include (NULL = all). |
| `region` | `NULL` | One or more genomic regions `"chr:start-end"`; see `read_mod_bam()`. |
| `max_reads` | `NULL` | Maximum number of reads to process (NULL = all). |
| `meth_thresh` | `0.8` | Modified base probability threshold (default: 0.8). |
| `can_thresh` | `0.8` | Canonical base probability threshold (default: 0.8). |
| `min_qual` | `0` | Minimum base quality score (default: 0, no filter). |
| `keep_ambiguous` | `FALSE` | If TRUE, also keep ambiguous calls (default: FALSE). |
| `min_mapq` | `0L` | Minimum mapping quality; reads below this are dropped at parse time (default 0 = keep all). |
| `sample_labels` | `NULL` | Sample display names, one per path, used when several paths are stacked (NULL = path names or file basenames). |
| `verbose` | `TRUE` | Print progress information. |

### Return value

A data.frame with columns: read_id, chr, pos, strand (the called adenine's strand),
mod_code, mod_name, probability, read_pos, call.

### Use and limits

Requires an indexed A/G conversion alignment with MD tags; missing MD reads are skipped. These probabilities encode converted/retained states. No matching conversion BAM is in the local dataset.

Direct checks in this function (literal message parts; values may be appended):

- Error: BAM file not found:

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (external)

```r
read_ag_bam("sample.conversion.bam", region = "chr1:100000-110000")
```

## read_bed_annotations

Read BED annotations within a genomic region

Source: [R/io-bed.R](../../R/io-bed.R#L14) · R help: `?read_bed_annotations` · [Rd source](../../man/read_bed_annotations.Rd)

```r
read_bed_annotations(path, chrom = NULL, region_start = NULL, region_end = NULL)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `path` | `required` | Path to BED file |
| `chrom` | `NULL` | Chromosome to filter (NULL = all) |
| `region_start` | `NULL` | Start of region (1-based genomic) |
| `region_end` | `NULL` | End of region (1-based genomic) |

### Return value

A data.frame with chrom, start (1-based inclusive), end (1-based inclusive), label,
strand and color; an empty typed frame if no rows overlap.

### Use and limits

Converts BED starts to 1-based coordinates. Returns an empty typed frame when no rows overlap, but stops for a missing file.

Direct checks in this function (literal message parts; values may be appended):

- Error: BED file not found:

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
read_bed_annotations(mouse_peaks[1], "chr1", 4400000, 4700000)
```

## read_bedmethyl

Streams a (plain-gzip) modkit pileup bedMethyl file and returns per-position modification
counts filtered to a chromosome/region and modification type(s). Parsing happens in C
(`C_parse_bedmethyl_lines`); R streams the `.gz` in chunks and stops early once past the
region, so memory stays bounded even on multi-GB whole-chromosome files.

Source: [R/io-bedmethyl.R](../../R/io-bedmethyl.R#L100) · R help: `?read_bedmethyl` · [Rd source](../../man/read_bedmethyl.Rd)

```r
read_bedmethyl(
  path,
  chrom,
  start,
  end,
  mods = NULL,
  min_coverage = 1L,
  chunk_size = 100000L,
  cache = TRUE,
  RNA_mode = FALSE,
  ...
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `path` | `required` | Path to a modkit pileup `bedMethyl.gz` file. |
| `chrom` | `required` | Chromosome name (e.g. "chr1"). "1" and "chr1" are both matched. |
| `start` | `required` | Region start (1-based). |
| `end` | `required` | Region end (1-based). |
| `mods` | `NULL` | Optional character vector of mod types to keep, by name or code: DNA (`"5mC"`,`"5hmC"`,`"4mC"`,`"6mA"`), RNA (`"m6A"`,`"m5C"`,`"Inosine"`, `"pseU"`,`"2OmeC"`), or raw code (`"m"`,`"a"`,`"17802"`). NULL = all. |
| `min_coverage` | `1L` | Minimum `valid_coverage` to keep a position (default 1). |
| `chunk_size` | `100000L` | Lines read per stream chunk (default 100000). |
| `cache` | `TRUE` | If `TRUE` (default), memoise the broad read per file+region so repeated calls skip re-streaming. See `clear_bedmethyl_cache`. |
| `RNA_mode` | `FALSE` | If TRUE, the DNA/RNA-ambiguous codes `a`/`m` display as their RNA names (`m6A`/`m5C`); numeric codes are unchanged. Forwarded from [plot_locus()] when `-rna`/`RNA_mode = TRUE`. |
| `...` | `forwarded arguments` | Deprecated RNA-family spellings (`rna_mode` etc.) still arrive here and redirect to the capitalised name with a warning; anything else is reported as an unknown argument. |

### Return value

A data.frame (class `c("modpos","data.frame")`) with columns: `chr, pos, mod_name,
n_modified, n_canonical, n_total, meth_frac, coverage`.  Empty (0-row) data.frame if
nothing matches.

### Use and limits

Consumes modkit extended bedMethyl. Valid-coverage denominators can include other mods/implicit canonical calls. It cannot reconstruct raw reads or reapply MAPQ thresholds.

Additional R help details:

To avoid re-streaming the same multi-GB `.gz` on repeated calls (e.g. plotting several
mods over the same region), the broadest parsed read (all mods, `min_coverage = 1`) is
memoised per `(path, chrom, start, end)` in `clear_bedmethyl_cache`; each call then
re-filters by `mods` / `min_coverage` from the cached frame. Set `cache = FALSE` to
bypass.

bedMethyl is per-position aggregate data: it carries no per-read information, so it
cannot drive read-alignment panels (use a BAM / `.modcalls` source for those).

Column 4 (`name`) holds a mod code: a single-letter code (`m`=5mC, `h`=5hmC, `a`=6mA/m6A)
or a numeric ChEBI ID (`17596`=Inosine, `17802`=pseU, `19228`=2OmeC, …) for RNA mods;
older modkit wrote `code,motif,offset`, also handled. `meth_frac` is derived from
`percent_modified / 100`.

Direct checks in this function (literal message parts; values may be appended):

- Error: bedMethyl file not found:
- Error: Invalid region: start= ... end=
- Warning: ` ... ` is deprecated; use ` ... `.
- Warning: Ignoring unknown read_bedmethyl argument(s):

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (external)

```r
read_bedmethyl("sample.bedMethyl.gz", "chr17", 31278000, 31338000, mods = "5mC")
```

## read_bigwig

Reads binned mean signal from a bigWig file for the specified region. Uses the package's
own C parser (no external dependencies beyond standard C libraries).

Source: [R/io-bigwig.R](../../R/io-bigwig.R#L23) · R help: `?read_bigwig` · [Rd source](../../man/read_bigwig.Rd)

```r
read_bigwig(bw_file, chrom, start, end, bins = NULL)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `bw_file` | `required` | Path to a bigWig file (.bw or .bigwig). |
| `chrom` | `required` | Chromosome name (e.g. `"chr10"`). |
| `start` | `required` | Region start (1-based). |
| `end` | `required` | Region end (1-based). |
| `bins` | `NULL` | Number of bins across the region (default: region width divided by `bin_width`, clamped to [1, 100000]). |

### Return value

A data.frame with columns `start`, `end`, `score`, or `NULL` if no data.

### Use and limits

Accepts one bigWig path per call. bins requests aggregation for the queried window; chromosome naming is reconciled against the file dictionary.

### Example (local)

```r
read_bigwig(mouse_bw[1], "chr8", 85000000, 86000000, bins = 20)
```

## read_ct_bam

Reads a BAM file generated from bisulfite-converted sequencing (WGBS, EM-seq, etc.) and
infers 5mC methylation status from C-to-T conversion patterns. No MM/ML tags are required
— the cytosines are located at **reference** CpG dinucleotides (MD tag against the CIGAR)
and each molecule is scored on the cytosine it actually carries: top-strand molecules at
the reference `C` (`C` = methylated, `T` = converted), bottom-strand molecules at the
complementary cytosine paired with the reference `G` (`G` = methylated, `A` = converted).
The molecule class is decided per read from its conversion direction, so both strands
contribute calls and neither is misread as permanently methylated. Reads without an MD
tag are skipped: without it a reference CpG cannot be identified, and treating any read
C-followed-by-G as a CpG would count the (common) unmethylated TpG context as data.

Source: [R/io-ctbam.R](../../R/io-ctbam.R#L122) · R help: `?read_ct_bam` · [Rd source](../../man/read_ct_bam.Rd)

```r
read_ct_bam(
  bam_path,
  chroms = NULL,
  region = NULL,
  max_reads = NULL,
  meth_thresh = 0.8,
  can_thresh = 0.8,
  min_qual = 0,
  keep_ambiguous = FALSE,
  min_mapq = 0L,
  sample_labels = NULL,
  verbose = TRUE
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `bam_path` | `required` | Path to the indexed BAM file (.bam + .bai required); a character vector of several paths stacks them into one data.frame with a `sample` factor column, as in read_mod_bam(). |
| `chroms` | `NULL` | Chromosomes to include (NULL = all). |
| `region` | `NULL` | One or more genomic regions `"chr:start-end"`; see `read_mod_bam()`. |
| `max_reads` | `NULL` | Maximum number of reads to process (NULL = all). |
| `meth_thresh` | `0.8` | Modified base probability threshold (default: 0.8). |
| `can_thresh` | `0.8` | Canonical base probability threshold (default: 0.8). |
| `min_qual` | `0` | Minimum base quality score (default: 0, no filter). |
| `keep_ambiguous` | `FALSE` | If TRUE, also keep ambiguous calls (default: FALSE). |
| `min_mapq` | `0L` | Minimum mapping quality; reads below this are dropped at parse time (default 0 = keep all). |
| `sample_labels` | `NULL` | Sample display names, one per path, used when several paths are stacked (NULL = path names or file basenames). |
| `verbose` | `TRUE` | Print progress information. |

### Return value

A data.frame with columns: read_id, chr, pos, strand (the called cytosine's strand),
mod_code, mod_name, probability, read_pos, call.

### Use and limits

Requires an indexed C/T conversion alignment with MD tags; missing MD reads are skipped. These probabilities encode converted/retained states. No matching conversion BAM is in the local dataset.

Direct checks in this function (literal message parts; values may be appended):

- Error: BAM file not found:

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (external)

```r
read_ct_bam("sample.conversion.bam", region = "chr1:100000-110000")
```

## read_cytoband

Reads a UCSC `cytoBand.txt` file (5 tab-separated columns: chrom, chromStart, chromEnd,
band name, gieStain) and returns the bands of one chromosome as 1-based inclusive
coordinates. Plain and gzip/bgzip compressed files are read transparently. Naming styles
are bridged automatically (a `"chr1"` query matches `"1"` rows and vice versa). Download
per assembly from UCSC, e.g.
`https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/cytoBand.txt.gz`. Mitochondrial
chromosomes carry no cytobands and return NULL.

Source: [R/io-bed.R](../../R/io-bed.R#L68) · R help: `?read_cytoband` · [Rd source](../../man/read_cytoband.Rd)

```r
read_cytoband(path, chrom = NULL)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `path` | `required` | Path to cytoBand.txt or cytoBand.txt.gz. |
| `chrom` | `NULL` | Chromosome to keep (NULL = all chromosomes). |

### Return value

data.frame with columns chrom, start (1-based), end (1-based, inclusive), name, gieStain;
NULL when the chromosome has no bands.

### Use and limits

Converts UCSC 0-based bands to 1-based coordinates; returns NULL for an absent chromosome. Without acen rows no centromere is inferred.

Direct checks in this function (literal message parts; values may be appended):

- Error: Cytoband file not found:
- Error: Cytoband file must have 5 columns:

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
read_cytoband("test/human/cytoband/hg38.cytoBand.txt.gz", "chr17")
```

## read_expr_matrix

Tab- or comma-delimited table with a header; the first column is used as row names when
it is non-numeric (sample/gene ids). Row or column names must match `bw_labels` —
`build_bigwig_ht_panel()` detects the orientation. Feeds `ht_matrix` in `plot_bigwig`.

Source: [R/io-parse.R](../../R/io-parse.R#L54) · R help: `?read_expr_matrix` · [Rd source](../../man/read_expr_matrix.Rd)

```r
read_expr_matrix(path)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `path` | `required` | Path to a .tsv/.txt/.csv file. |

### Return value

A data.frame with row names.

### Use and limits

Requires a rectangular user-supplied TSV/CSV matrix with suitable sample/feature labels. The curated dataset has no expression matrix.

Direct checks in this function (literal message parts; values may be appended):

- Error: Expression matrix file not found:

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (external)

```r
read_expr_matrix("sample.expression.tsv")
```

## read_mod_bam

Reads nanopore BAM MM/ML tags and returns per-call modification data. For C/T
substitution data (EM-seq), set `ct_bam = TRUE`.

Source: [R/io-dna-bam.R](../../R/io-dna-bam.R#L39) · R help: `?read_mod_bam` · [Rd source](../../man/read_mod_bam.Rd)

```r
read_mod_bam(
  bam_path,
  chroms = NULL,
  region = NULL,
  max_reads = NULL,
  meth_thresh = 0.8,
  can_thresh = 0.8,
  ct_bam = FALSE,
  mods = NULL,
  keep_ambiguous = FALSE,
  min_mapq = 0L,
  duplex = c("all", "duplex", "simplex"),
  sample_labels = NULL,
  verbose = TRUE
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `bam_path` | `required` | Path to the BAM file; a character vector of several paths stacks them into one data.frame with a `sample` factor column (sample names from the paths' names or file basenames), ready for the multi-sample QC plots |
| `chroms` | `NULL` | Chromosomes to include (NULL = all) |
| `region` | `NULL` | One or more genomic regions "chr:start-end" (comma-separated in one string or a character vector; thousands separators tolerated). Restricts the scan to the indexed region(s) - far lighter on memory than whole-chromosome `chroms` scans of large BAMs. Takes precedence over `chroms` on a chromosome listed in both. |
| `max_reads` | `NULL` | Maximum number of reads to process (NULL = all) |
| `meth_thresh` | `0.8` | Modified base probability threshold (default: 0.8). |
| `can_thresh` | `0.8` | Canonical base probability threshold (default: 0.8). |
| `ct_bam` | `FALSE` | If TRUE, parse as C/T substitution data (no MM/ML tags needed) |
| `mods` | `NULL` | Optional character vector of modification types to keep (NULL = all) |
| `keep_ambiguous` | `FALSE` | If TRUE, also keep ambiguous calls (default: FALSE) |
| `min_mapq` | `0L` | Minimum mapping quality; reads below this are dropped at parse time (default 0 = keep all). Honored here because .modcalls replay cannot re-apply it. |
| `duplex` | `c("all", "duplex", "simplex")` | Dorado duplex read selection via the `dx` tag: "all" (default), "duplex" (dx == 1 only) or "simplex" (everything else). No effect on BAMs without the tag. |
| `sample_labels` | `NULL` | Sample display names, one per path, used when several paths are stacked (NULL = path names or file basenames) |
| `verbose` | `TRUE` | Print progress information |

### Return value

A data.frame with columns: read_id, chr, pos, strand, read_pos, mod_name, call,
probability, mod_code

### Use and limits

Region selection fetches alignments, so returned calls can extend beyond the window. max_reads limits the processed alignments. Multiple paths add sample labels.

Direct checks in this function (literal message parts; values may be appended):

- Error: BAM file not found:

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
read_mod_bam(bam, region = region, mods = "5mC", max_reads = 200)
```

## read_modcalls

Read per-call modification data from .modcalls directory

Source: [R/io-modcalls.R](../../R/io-modcalls.R#L71) · R help: `?read_modcalls` · [Rd source](../../man/read_modcalls.Rd)

```r
read_modcalls(path, chrom = NULL, start = NULL, end = NULL)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `path` | `required` | Path to .modcalls directory |
| `chrom` | `NULL` | Chromosome name (NULL = all) |
| `start` | `NULL` | Genomic start position (1-based, NULL = all) |
| `end` | `NULL` | Genomic end position (1-based, NULL = all) |

### Return value

A data.frame with chr, read_id, pos, mod_name, call, probability, read_pos and strand.
Region access requires chrom/start/end together.

### Use and limits

Give chrom/start/end together for tabix range access. File-loading paths read the stored values; they do not recreate discarded read-level evidence.

Direct checks in this function (literal message parts; values may be appended):

- Error: Chromosome ... not found in
- Error: No .tsv.gz files found in

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
read_modcalls(modcalls_path, "chr17", 31278000, 31280000)
```

## read_modkit_dmr

Parses the output of `modkit dmr pair` / `modkit dmr multi` (regions mode or single-site
mode — both share the first 14 columns) into a tidy long data.frame: one row per region x
modification, with per-sample counts, modified fractions and modkit's statistics carried
through. Coordinates are converted to 1-based inclusive, matching the rest of the
package.

Source: [R/io-dmr.R](../../R/io-dmr.R#L120) · R help: `?read_modkit_dmr` · [Rd source](../../man/read_modkit_dmr.Rd)

```r
read_modkit_dmr(path, mods = NULL, min_effect = 0.1, alpha = 0.05)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `path` | `required` | Path to a modkit dmr output file (plain or gzipped; the `--header` variant and the headerless default are both accepted). |
| `mods` | `NULL` | Optional character vector of modification names/codes to keep (e.g. `"5mC"`); NULL = all modification codes found. |
| `min_effect` | `0.1` | Minimum absolute effect size (fraction-modified difference) for the `significant` flag. |
| `alpha` | `0.05` | Threshold for the `significant` flag: MAP p-value cut on single-site files, score-ranking cut (see above) on regions files. |

### Return value

A data.frame with columns `region_id, chrom, start, end, name, strand, mod, counts1,
total1, frac1, counts2, total2, frac2, diff_frac, score, cohen_h, cohen_h_low,
cohen_h_high, significant` (plus `map_pvalue`/`padj` on single-site files); attributes
`sample1`/`sample2` carry the two sample names.

### Use and limits

Use the matching modkit output format. Region scores and segments are not ordinary adjusted p-values; preserve source attributes when plotting.

Additional R help details:

Per-region count strings (`"h:12,m:45"`) are expanded into one row per modification code,
so 5mC and 5hmC can be filtered, tested and coloured independently — the same per-mod
long format `dmr_test()` emits. `mods` accepts display names ("5mC") or raw code tokens
("m", "27551"); unmatched codes `stop()` with the valid list.

The result carries `chrom`/`start`/`end` in the layout `coerce_regions()` consumes, so a
modkit dmr table drops straight into `annotate_regions()`, `enrich_features()` and
`interpret_enrichment()` — the same pipeline a `dmr_test()` result follows.

Significance: single-site files carry a MAP-based p-value — BH-adjusted over unique sites
and flagged at `alpha`. Regions mode carries NO p-value (the `score` column is an
uncalibrated likelihood ratio), so `significant` flags `score >= qnorm(1 - alpha)` AND
`abs(diff_frac) >= min_effect`; treat it as a ranking cut, not a p-value. modkit effect
sizes are fraction-modified differences, hence the 0.1 default (not the log2OR-scale 1 of
`dmr_test()`).

Direct checks in this function (literal message parts; values may be appended):

- Error: modkit dmr file not found:
- Error: no records in modkit dmr file:
- Error: inconsistent field count in modkit dmr file: ... (found ... ); was --header used on a file written without it?
- Error: header/field mismatch in modkit dmr file: ... (header has ... columns, records have ... )
- Error: unknown modification type(s): ... . Known:
- Error: no rows match mods = ' ... ' in ... ; codes present:

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (external)

```r
read_modkit_dmr("sample.modkit.tsv")
```

## read_modkit_extract

Streams a (plain-gzip) `modkit extract calls` file and returns per-read modification
calls filtered to a chromosome/region and modification type(s). Parsing happens in C
(`C_parse_extract_calls_lines`) with column positions resolved from the header by name,
so column-order changes across modkit versions are tolerated. C streams the entire file
and retains only rows in the requested region; extract rows need not be
coordinate-sorted.

Source: [R/io-extract.R](../../R/io-extract.R#L102) · R help: `?read_modkit_extract` · [Rd source](../../man/read_modkit_extract.Rd)

```r
read_modkit_extract(
  path,
  chrom,
  start,
  end,
  mods = NULL,
  meth_thresh = 0.8,
  can_thresh = 0.8,
  cache = TRUE,
  RNA_mode = FALSE,
  ...,
  keep_ambiguous = FALSE
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `path` | `required` | Path to a `modkit extract calls` `.txt.gz` file. |
| `chrom` | `required` | Chromosome name (e.g. "chr1"). "1" and "chr1" are both matched. |
| `start` | `required` | Region start (1-based). |
| `end` | `required` | Region end (1-based). |
| `mods` | `NULL` | Optional character vector of mod types to keep, by name or code (`"5mC"`, `"5hmC"`, `"6mA"`, ... or `"m"`, `"h"`, `"a"`). NULL = all mods present in the file. |
| `meth_thresh` | `0.8` | Probability at or above which a mod-code call counts as modified. A scalar or a named vector keyed by modification name. |
| `can_thresh` | `0.8` | Probability at or above which the complementary call counts as canonical (code rows: `call_prob <= 1 - can_thresh`; canonical rows and competing modifications: `call_prob >= can_thresh`). A scalar or a named vector keyed by modification name. |
| `cache` | `TRUE` | If `TRUE` (default), memoise the broad read per file+region. |
| `RNA_mode` | `FALSE` | If TRUE, the DNA/RNA-ambiguous codes `a`/`m` display as their RNA names (`m6A`/`m5C`). Forwarded from [plot_locus()]. |
| `...` | `forwarded arguments` | Deprecated RNA-family spellings (`rna_mode` etc.) still arrive here and redirect to the capitalised name with a warning; anything else is reported as an unknown argument. |
| `keep_ambiguous` | `FALSE` | If TRUE, keep between-threshold calls as `call == "ambiguous"` instead of dropping them. Forwarded from [plot_locus()] when `show_ambiguous = TRUE`. |

### Return value

A list with `reads` (data.frame: `id, start, end, n_mods, flag`, spans in 1-based genomic
coordinates), `meth` (data.frame: `id, pos, call, mod_name, probability, mod_code`, the
same shape [read_modcalls_region()] returns) and `n_reads` (integer). `probability` is on
the modification scale (0-1): code rows retain `call_prob`, while canonical and
competing-code rows use `1 - call_prob`, an upper bound on the target modification
probability, not a recovered probability.

### Use and limits

Returns a locus list rather than a raw call data.frame. Winning-state probabilities provide bounds for competing mods; implicit/inferred rows are excluded from explicit-call plots.

Additional R help details:

Each output row of the extract file is the TOP call for a (read, position): `call_code`
is the winning mod code (`m`/`h`/`a`, numeric ChEBI, ...) or `"-"` for canonical, and
`call_prob` is the probability of that call — P(mod) for code rows, P(canonical) for
`"-"` rows. Classification follows the BAM path: code rows with `call_prob >=
meth_thresh` become `"modified"`, `<= 1 - can_thresh` become `"canonical"`. A confident
canonical row is expanded to every requested modification of its `canonical_base`. A
confident competing modification of that base is also a negative call for the target
modification. Thus 5mC and 5hmC each have their own denominator; requesting another
modification does not change an existing mod's counts. Ambiguous calls (probability
between `1 - can_thresh` and `meth_thresh`) are dropped by default to mirror BAM's
`keep_ambiguous = FALSE` path. Each (read, position, modification) occurs at most once.
Implicit canonical rows (`inferred = true`) are excluded, matching the explicit MM/ML
calls used by the BAM reader.

Read backbones come from the file's own `alignment_start`/`alignment_end` (0-based,
half-open end), so unlike a `.modcalls` directory the spans are true alignments, not
first/last-call approximations.

The broadest parsed read (all rows in region, unclassified) is memoised per `(path,
chrom, start, end)` in `clear_extract_cache`; each call re-filters by `mods` / thresholds
from the cached frame. Set `cache = FALSE` to bypass.

Direct checks in this function (literal message parts; values may be appended):

- Error: modkit extract file not found:
- Error: Invalid region: start= ... end=
- Warning: ` ... ` is deprecated; use ` ... `.
- Warning: Ignoring unknown read_modkit_extract argument(s):

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (external)

```r
read_modkit_extract("sample.extract.tsv.gz", "chr17", 31278000, 31338000, mods = "5mC")
```

## read_modkit_segments

Parses the HMM segmentation BED (chrom/start/end/state/score/n_sites + per-sample
counts/percent/effect/cohen columns) written by `modkit dmr pair --segment` into a tidy
data.frame. Coordinates convert to 1-based inclusive. Rows in state "different" are the
DMRs (`is_dmr`).

Source: [R/io-dmr.R](../../R/io-dmr.R#L389) · R help: `?read_modkit_segments` · [Rd source](../../man/read_modkit_segments.Rd)

```r
read_modkit_segments(path)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `path` | `required` | Path to the segments BED. |

### Return value

data.frame with `region_id, chrom, start, end, state, score, n_sites, frac1, frac2,
diff_frac, effect_size, cohen_h, cohen_h_low, cohen_h_high, is_dmr`.

### Use and limits

Use the matching modkit output format. Region scores and segments are not ordinary adjusted p-values; preserve source attributes when plotting.

Direct checks in this function (literal message parts; values may be appended):

- Error: modkit segments file not found:
- Error: no records in modkit segments file:
- Error: inconsistent field count in modkit segments file: ... (found ... )

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (external)

```r
read_modkit_segments("sample.modkit.tsv")
```

## read_modpos

Read per-position summary data from .modpos directory

Source: [R/io-modpos.R](../../R/io-modpos.R#L139) · R help: `?read_modpos` · [Rd source](../../man/read_modpos.Rd)

```r
read_modpos(path, chrom = NULL, start = NULL, end = NULL)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `path` | `required` | Path to .modpos directory |
| `chrom` | `NULL` | Chromosome name (NULL = all) |
| `start` | `NULL` | Genomic start position (1-based, NULL = all) |
| `end` | `NULL` | Genomic end position (1-based, NULL = all) |

### Return value

A data.frame with chr, pos, mod_name, n_modified, n_canonical, n_total and meth_frac.
Stored fractions are returned without recomputation.

### Use and limits

Give chrom/start/end together for tabix range access. File-loading paths read the stored values; they do not recreate discarded read-level evidence.

Direct checks in this function (literal message parts; values may be appended):

- Error: Chromosome ... not found in
- Error: No .tsv.gz files found in

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
read_modpos(modpos_path, "chr17", 31278000, 31280000)
```

## read_rna_bam

Reads nanopore RNA BAM MM/ML tags and returns per-call modification data with
RNA-specific naming.  When a GTF file is provided, modification calls are filtered to
exon regions.

Source: [R/io-rna-bam.R](../../R/io-rna-bam.R#L51) · R help: `?read_rna_bam` · [Rd source](../../man/read_rna_bam.Rd)

```r
read_rna_bam(
  bam_path,
  chroms = NULL,
  region = NULL,
  max_reads = NULL,
  meth_thresh = 0.8,
  can_thresh = 0.8,
  mods = NULL,
  keep_ambiguous = FALSE,
  min_mapq = 0L,
  duplex = c("all", "duplex", "simplex"),
  sample_labels = NULL,
  gtf_file = NULL,
  Exon_filter = TRUE,
  ...,
  verbose = TRUE
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `bam_path` | `required` | Path to the BAM file; a character vector of several paths stacks them into one data.frame with a `sample` factor column, as in read_mod_bam(). |
| `chroms` | `NULL` | Chromosomes to include (NULL = all) |
| `region` | `NULL` | One or more genomic regions `"chr:start-end"`; see `read_mod_bam()`. |
| `max_reads` | `NULL` | Maximum number of reads to process (NULL = all) |
| `meth_thresh` | `0.8` | Modified base probability threshold (default: 0.8). |
| `can_thresh` | `0.8` | Canonical base probability threshold (default: 0.8). |
| `mods` | `NULL` | Optional character vector of modification types to keep (NULL = all) |
| `keep_ambiguous` | `FALSE` | If TRUE, also keep ambiguous calls (default: FALSE) |
| `min_mapq` | `0L` | Minimum mapping quality; reads below this are dropped at parse time (default 0 = keep all). Honored here because .modcalls replay cannot re-apply it. |
| `duplex` | `c("all", "duplex", "simplex")` | Dorado duplex read selection via the `dx` tag: "all" (default), "duplex" (dx == 1 only) or "simplex" (everything else). No effect on BAMs without the tag. |
| `sample_labels` | `NULL` | Sample display names, one per path, used when several paths are stacked (NULL = path names or file basenames) |
| `gtf_file` | `NULL` | Optional GTF/GFF file for exon filtering. |
| `Exon_filter` | `TRUE` | If TRUE and `gtf_file` is provided, keep only modifications that fall within annotated exons. |
| `...` | `forwarded arguments` | Deprecated RNA-family spellings (`rna_mode` etc.) still arrive here and redirect to the capitalised name with a warning; anything else is reported as an unknown argument. |
| `verbose` | `TRUE` | Print progress information |

### Return value

A data.frame with columns: read_id, chr, pos, strand, read_pos, mod_name, call,
probability, mod_code

### Use and limits

Requires a real RNA modification BAM. The RNA naming mode and exon filtering do not establish assay identity; no RNA BAM is in the curated local dataset.

Direct checks in this function (literal message parts; values may be appended):

- Error: BAM file not found:
- Warning: ` ... ` is deprecated; use ` ... `.
- Warning: Ignoring unknown read_rna_bam argument(s):

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (external)

```r
read_rna_bam("sample.rna.bam", region = "chr1:100000-110000", gtf_file = "genes.gtf.gz")
```

## summarize_mod_positions

Summarize modification data by genomic position

Source: [R/io-modpos.R](../../R/io-modpos.R#L14) · R help: `?summarize_mod_positions` · [Rd source](../../man/summarize_mod_positions.Rd)

```r
summarize_mod_positions(mod_data, bin_width = NULL)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `mod_data` | `required` | data.frame from read_mod_bam() |
| `bin_width` | `NULL` | Bin size in base pairs for aggregation (NULL = per-base) |

### Return value

A data.frame grouped by chromosome, position/bin and modification, with `n_calls`,
`n_mod`, `n_reads`, `mean_prob`, `total_calls` and `mod_fraction`. `total_calls` sums
calls across modification types at a position; `mod_fraction` is `n_calls / total_calls`,
not the methylated fraction. For calls excluding ambiguous states, compute methylation as
`n_mod / n_calls`.  Empty input returns an empty summary without the optional `n_mod`
column.

### Use and limits

n_mod counts modified calls. mod_fraction is n_calls / total_calls across mod types; compute n_mod / n_calls for methylation after excluding ambiguous calls.

### Example (local)

```r
summarize_mod_positions(md5, bin_width = 1000)
```

## write_modcalls

Write per-call modification data to .modcalls directory

Source: [R/io-modcalls.R](../../R/io-modcalls.R#L9) · R help: `?write_modcalls` · [Rd source](../../man/write_modcalls.Rd)

```r
write_modcalls(x, path)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `x` | `required` | A data.frame with chr, read_id, pos, mod_name, call, probability, read_pos and strand. Coordinates are 1-based. |
| `path` | `required` | Output directory path (e.g., "Control.modcalls") |

### Return value

Invisibly returns the path

### Use and limits

Creates/overwrites chromosome files and metadata. Prefer a fresh directory for each sample to avoid retaining unrelated old chromosomes. Stored call rows do not preserve the full BAM alignment/CIGAR.

Direct checks in this function (literal message parts; values may be appended):

- Error: write_modcalls: 'chr' column is required

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
write_modcalls(md5, file.path(ref_output, "written.modcalls"))
```

## write_modpos

Write per-position summary data to .modpos directory

Source: [R/io-modpos.R](../../R/io-modpos.R#L68) · R help: `?write_modpos` · [Rd source](../../man/write_modpos.Rd)

```r
write_modpos(x, path)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `x` | `required` | A per-position data.frame with chr, pos, mod_name and explicit n_modified/n_canonical counts, or a summarize_mod_positions() result. |
| `path` | `required` | Output directory path (e.g., "Control.modpos") |

### Return value

Invisibly returns the path

### Use and limits

Creates/overwrites chromosome files and metadata. Prefer a fresh directory for each sample to avoid retaining unrelated old chromosomes. Supply meth_frac explicitly; the legacy mod_fraction fallback is not methylation frequency.

Additional R help details:

When passing a `summarize_mod_positions()` result, supply a `meth_frac` column explicitly
(`n_mod / n_calls` for calls with ambiguous states excluded). The legacy fallback copies
`mod_fraction`, which represents the share of calls assigned to a modification type, not
its methylated fraction. Explicit `n_modified`/`n_canonical` inputs should likewise
include `meth_frac = n_modified / (n_modified + n_canonical)`.

### Example (local)

```r
write_modpos(mp, file.path(ref_output, "written.modpos"))
```
