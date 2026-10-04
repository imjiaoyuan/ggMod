# ggMod

ggMod renders **base-modification landscapes from nanopore long-read data**:
per-read methylation locus plots, interval aggregation (DMR-style), genome-wide
bedMethyl/DSS export, a multi-track bigWig browser and a QC suite, all built
on ggplot2's layered grammar so every figure stays a normal `ggplot` object.
It replicates [](https://github.com//) in
R/ggplot2 and extends it with RNA-modification mode, modkit text inputs, VCF
variant highlighting, haplotype/strand splitting and a composable layer API.
The heavy loops (MM/ML parsing, CIGAR mapping, interval packing, aggregation,
bigWig decoding) run in a C backend linked against R with **no Rcpp and no
external C dependencies beyond zlib**.

```
BAM (MM/ML)  RNA BAM  C/T BAM  bedMethyl  modkit extract      bigWig  GTF  BED  VCF
     \          |        |        |            |                  \     |    /
      read_mod_bam / read_rna_bam / read_ct_bam / read_bedmethyl /
                     / read_modkit_extract
                    |
   per-call data.frame (read_id, chr, pos, strand, mod_name, probability, call)
                    |
        .modcalls / .modpos (bgzip+tabix, extract once use many times)
                    |
     plot_locus   run_segmeth -> segplot/scatter/heatmap/...   write_wgmeth
     plot_bigwig  QC suite  plot_metagene_genes  custom_mod_plot + layer_*()
```

## Contents

- [Installation](#installation)
- [Input data](#input-data)
- [Reading modification data](#reading-modification-data)
- [Call classification, thresholds and motifs](#call-classification-thresholds-and-motifs)
- [Mod-space and smoothing transforms](#mod-space-and-smoothing-transforms)
- [Aggregation and statistics](#aggregation-and-statistics)
- [Region annotation and DMR enrichment](#region-annotation-and-dmr-enrichment)
- [Per-read locus plots — `plot_locus()`](#per-read-locus-plots--plot_locus)
- [bigWig browser — `plot_bigwig()`](#bigwig-browser--plot_bigwig)
- [Interval-based analysis plots](#interval-based-analysis-plots)
- [QC plots](#qc-plots)
- [Gene-body metagene — `plot_metagene_genes()` / `plot_metagene_heatmap()`](#gene-body-metagene--plot_metagene_genes--plot_metagene_heatmap)
- [Composable layer API](#composable-layer-api)
- [Output file formats](#output-file-formats)
- [Plot semantics](#plot-semantics)
- [Performance](#performance)
- [Command-line interface](#command-line-interface)
- [Web interface](#web-interface)
- [Development](#development)
- [License](#license)

## Installation

Install the latest tagged release (recommended):

```r
pak::pak("imjiaoyuan/ggMod@*release")
# or
remotes::install_github("imjiaoyuan/ggMod@*release")
```

`@*release` resolves to the newest git tag automatically, so the command
above keeps installing the current stable version. For the development
version instead (latest `main`, unreleased):

```r
pak::pak("imjiaoyuan/ggMod")
```

A specific older release, by tag or by the archived source tarball:

```r
pak::pak("imjiaoyuan/ggMod@v0.1.0")                    # from the git tag
install.packages(
  "https://github.com/imjiaoyuan/ggMod/releases/download/v0.1.0/ggMod_0.1.0.tar.gz",
  repos = NULL, type = "source"
)
```

Every release page
(<https://github.com/imjiaoyuan/ggMod/releases>) carries its source tarball,
so past versions stay installable even after later refactors.

Dependencies come from CRAN/Bioconductor: `ggplot2 (>= 4.0.0)`, `patchwork`,
`Rsamtools`, `GenomicRanges`, `IRanges`, `S4Vectors`, `scales`; `testthat`
(Suggests) for the test suite. The C backend compiles on install — it needs
only a C compiler and zlib (`Makevars`: `PKG_LIBS = -lz`).

BAM files need an index (`.bai`, or `.csi` for large genomes —
`samtools index --csi in.bam`). GTF/GFF files are auto-bgzipped and tabix-indexed
on first use if needed. The install bundles the Shiny web interface
(`run_webui()`, see [Web interface](#web-interface)).

## Input data

### Modification names and registry

Every reader and plot shares one registry (`const.R`) keyed by the SAM/MM
mod-code token, and you select types with display names via `mods =`. The
names are case-sensitive canonical tokens in the readers; `plot_locus()`
additionally resolves them case-insensitively and accepts raw SAM codes
(`"m"`, `"a"`, `"21839"`) and synonyms (`"Inosine"`, `"pseU"`, `"m6A"`) —
so `mods = "6mA"`, `"6ma"`, `"a"` and `"m6A"` all resolve, and an unknown
name warns with the valid list instead of silently plotting nothing:

- DNA: `5mC 5hmC 5fC 5caC 5hmU 5fU 5caU 6mA 8oxoG Xao 4mC Inosine pseU 2OmeC 2OmeA 2OmeG 2OmeU`
- RNA (`rna_mode = TRUE`; ambiguous letter codes flip meaning): `m6A m5C Inosine pseU 2OmeC 2OmeA 2OmeG 2OmeU`

The single-letter codes `a`/`m` are DNA/RNA-shared: A+a is 6mA in DNA but
m6A in RNA, C+m is 5mC in DNA but m5C in RNA — `rna_mode` decides which
name you see. Numeric ChEBI codes (`21839` = 4mC, `17596` = Inosine,
`17802` = pseU, `19228`/`69426`/`19229`/`19227` = 2OmeC/A/G/U) are
unambiguous. In RNA mode the smoothed panel is off by default — RNA
modifications are discrete sites, so per-read marks draw directly and a
smoothed frequency curve would be misleading (DNA plots keep it; pass
`show_meth_smooth = TRUE` to force it back on).

The full registry table (MM token, ChEBI id, reference base), the
dual-threshold call classification and what the locus "marks" counter
includes are documented in [docs/modifications.md](docs/modifications.md).

### DNA modification BAMs (MM/ML tags)

Dorado/guppy basecalls with `MM`/`ML` tags: `MM` lists per-strand modification
deltas relative to the canonical base (e.g. `C+m` = 5mC on C), `ML` carries
the per-call probability scaled 0–255. Both tags are parsed in C
(`modparse.c`) in one pass per chunk; calls are classified immediately (see
[Plot semantics](#plot-semantics)) so the returned data.frame already carries
a `call` column. `mods = c("5mC", "5hmC")` filters by modification type —
mod codes are resolved through the unified registry in `const.R`, and
unregistered codes are silently dropped on the C path, so new mod types must
be registered there first.

### RNA modification BAMs

Same MM/ML format, different naming: `A+a` becomes `m6A` (not `6mA`), `C+m`
becomes `m5C`, plus `Inosine`, `pseU`, `2OmeC`. `rna_mode = TRUE` (or
`read_rna_bam()`) switches naming, colours, and enables exon-only filtering
via `gtf_file` (RNA reads align across introns, so calls inside introns are
dropped before plotting).

### C/T substitution BAMs (WGBS / EM-seq)

Bisulfite/EM-seq alignments without MM/ML: cytosines are located on the
**reference** — the read position must align to a reference C with a reference
G immediately 3' of it (the MD tag is decoded against the CIGAR, as
 does) — and the query base then gives the state: T = canonical,
C = modified. Reads without an MD tag are skipped. `read_ct_bam()` applies
`min_qual` base-quality filtering.

### modkit bedMethyl (pileup)

`ont-modkit pileup` output, `.bedMethyl.gz`: per-position aggregate counts.
Reads/mod-link/raw-probability panels are impossible (no per-read data) —
smooth, coverage and gene panels render normally. `read_bedmethyl()` streams
the file in C and caches region queries.

### modkit extract calls

`ont-modkit extract` per-read output, `.txt.gz` (~300 MB per sample
uncompressed): true alignment spans plus per-read calls. A complete read-level
source on its own, or paired 1:1 with `--bedMethyl` files so the reads panel
comes from extract while smooth/coverage tracks stay on pileup coordinates.
Streamed in C (`C_scan_extract_file`), never `readLines()`.

### Annotation inputs

GTF/GFF (gene models, tabix-indexed), BED3+ (interval tracks, highlights),
bigWig (signal tracks, decoded natively by `bigwig.c` — no rtracklayer), VCF
(variant highlighting, per-sample or shared), and UCSC `cytoBand.txt.gz`
(ideogram chromosome axis, a few KB per assembly from
`hgdownload.soe.ucsc.edu/goldenPath/<assembly>/database/`). Chromosome-name
mismatches such as `8` vs `chr8` are reconciled automatically against the
file's own sequence list.

## Reading modification data

All readers return the same per-call data.frame shape, which every downstream
function accepts:

```r
library(ggMod)

bam <- "MCF7_ATCC.modification_tags.caps_MM_ML.bam"   # dorado MM/ML BAM
md <- read_mod_bam(bam, chroms = "chr19", max_reads = 2000, verbose = FALSE)
```

```text
cols: read_id, chr, pos, strand, mod_code, mod_name, probability, read_pos, call

                               read_id   chr      pos strand mod_code mod_name
1 3b224f5a-494c-467d-a72e-51ab6c62eb7c chr19 55756437      +        m      5mC
2 3b224f5a-494c-467d-a72e-51ab6c62eb7c chr19 55756686      +        m      5mC
3 3b224f5a-494c-467d-a72e-51ab6c62eb7c chr19 55756764      +        m      5mC
4 3b224f5a-494c-467d-a72e-51ab6c62eb7c chr19 55756839      +        m      5mC
  probability read_pos      call
1  0.01757812      306 canonical
2  0.04101562      555 canonical
3  0.09570312      633 canonical
4  0.08398438      708 canonical
```

`read_mod_bam()` scans the BAM in chunks (`Rsamtools::scanBam`), converts
`seq` to character, and hands each chunk to one C call that parses MM/ML,
classifies with the dual threshold, filters by `mods`/`duplex`, and maps
read coordinates to genomic coordinates through the CIGAR — the same batch
pattern used everywhere in the package.

| Argument | Default | Meaning / implementation |
|---|---|---|
| `bam_path` | — | BAM file path (`.bai`/`.csi` index required) |
| `chroms` | `NULL` | Restrict to these chromosomes (passed to `ScanBamParam`; `NULL` = all) |
| `max_reads` | `NULL` | Stop after this many reads — quick exploration on deep BAMs |
| `ct_bam` | `FALSE` | Parse as C/T substitution data (no MM/ML needed) |
| `mods` | `NULL` | Keep only these modification types (`NULL` = all found) |
| `meth_thresh` | `0.8` | Probability ≥ threshold → `modified` (classification in C) |
| `can_thresh` | `0.8` | Probability ≤ `1 - can_thresh` → `canonical` |
| `keep_ambiguous` | `FALSE` | Keep calls between the two thresholds as `ambiguous` |
| `duplex` | `"all"` | Dorado `dx` tag selection: `"duplex"` (dx == 1) or `"simplex"` |
| `verbose` | `TRUE` | Progress messages |

`read_rna_bam()` takes the same arguments plus `gtf_file` and
`exon_filter = TRUE` (keep only exon calls), and renames mods to RNA
conventions:

```r
rna <- read_rna_bam("UHRR_barcode02_reads.bam", chroms = "chr20",
                    max_reads = 2000, mods = "m6A", verbose = FALSE)
```

```text
cols: read_id, chr, pos, strand, mod_code, mod_name, probability, read_pos, call

                               read_id   chr    pos strand mod_code mod_name
1 d4f2119b-b5b0-44a5-bbb6-201b4c42d5f8 chr20 276158      -        a      m6A
2 d4f2119b-b5b0-44a5-bbb6-201b4c42d5f8 chr20 276067      -        a      m6A
3 d4f2119b-b5b0-44a5-bbb6-201b4c42d5f8 chr20 276064      -        a      m6A
  probability read_pos      call
1 0.025390625      616 canonical
2 0.009765625      531 canonical
3 0.169921875      528 canonical
```

`read_ct_bam()` reads C/T substitution BAMs (same args plus `min_qual`):

```r
ct <- read_ct_bam("NA12878.EMSEQ.GAPDH.bam", chroms = "chr12",
                  max_reads = 1000, verbose = FALSE)
```

```text
cols: read_id, chr, pos, strand, mod_code, mod_name, probability, read_pos, call

                read_id   chr     pos strand mod_code mod_name probability
1 SRR10532144.205508158 chr12 6517076      -        m      5mC       5e-08
2 SRR10532144.205508158 chr12 6517093      -        m      5mC       5e-08
3 SRR10532144.205508158 chr12 6517096      -        m      5mC       5e-08
  read_pos      call
1        6 canonical
2       23 canonical
3       26 canonical
```

### modkit text inputs

```r
pileup <- read_bedmethyl("Mouse_NC_...modkit_pileup_bedMethyl.gz",
                         "chr16", 23884573, 23895958, mods = "5mC")
```

```text
    chr      pos mod_name n_modified n_canonical n_total meth_frac coverage
1 chr16 23884573      5mC          0          22      22         0       22
2 chr16 23884574      5mC          0          22      22         0       22
3 chr16 23884575      5mC          0          22      22         0       22
```

`min_coverage` drops low-depth positions; `cache = TRUE` memoizes region
queries (`clear_bedmethyl_cache()` frees them). `read_modkit_extract()`
returns a **list** with per-read spans and per-call methylation:

```r
ext <- read_modkit_extract("Mouse_NC_...modkit_extract_calls_txt.gz",
                           "chr16", 23884573, 23895958, mods = "5mC")
```

```text
names: reads, meth, n_reads  n_reads: 160

$reads:
                                    id    start      end n_mods flag
1 4f82f922-9744-44f6-ba28-c82885a51a45 23855090 23892767   1741   16
2 3ac13640-85ba-4807-9d8c-9c8e28aa9be6 23870927 23884962     89   16
3 66d80fdd-501b-4c15-bea2-aeca6ee1c8a8 23872088 23887949    700   16

$meth cols: id, pos, call, mod_name, probability, mod_code
                                    id      pos     call mod_name probability
1 4f82f922-9744-44f6-ba28-c82885a51a45 23884614 modified      5mC   0.8417969
2 4f82f922-9744-44f6-ba28-c82885a51a45 23884646 modified      5mC   0.9902344
3 4f82f922-9744-44f6-ba28-c82885a51a45 23884675 modified      5mC   0.9941404
```

`$reads` carries the true alignment span (`start`/`end` from the extract
file), `n_mods` per read and the SAM `flag`; `$meth` is the per-call frame
fed to the reads/smooth panels. Files are streamed in C; queries are cached
per file+region (`clear_extract_cache()`).

### `.modcalls` / `.modpos` intermediates

Extract once, plot many times: `write_modcalls()` stores the per-call frame
as a bgzip+tabix directory (one `chrN.tsv.gz` + `.tbi` per chromosome),
`read_modcalls()` reads a region back through tabix random access:

```r
write_modcalls(md, "output/example.modcalls")
y <- read_modcalls("output/example.modcalls", "chr19", 56172382, 56187168)
```

The `.modcalls` directory is also a first-class input to `plot_locus()`:
pass the directory path as `modcalls` instead of `bam_files` and the plot
re-renders from the stored calls without touching the BAM — thresholds and
aesthetics can be re-tuned at plot speed. The same directory the WebUI
leaves under `output/webui_cache/` works the same way:

```r
# first run: extract from BAM once
md <- read_mod_bam(bam, "chr19", 56172382, 56187168)
write_modcalls(md, "output/gapdh.modcalls")
# later runs: re-plot from the extraction, no BAM needed
plot_locus(modcalls_dir = "output/gapdh.modcalls", region = "chr19:56172382-56187168")
```

```text
wrote output/example.modcalls ; read back 7336 rows

    chr                              read_id      pos mod_name     call
1 chr19 caa1d55f-e7c2-4556-bc97-7fc3a3a9fcb2 56172450      5mC modified
2 chr19 45e00fc9-0bdb-44dd-bc66-caae2bd07969 56172450      5mC modified
3 chr19 0d84ac04-d2d1-415d-ac20-39784601d9c4 56172450      5mC modified
  probability read_pos strand
1   0.9902344    38301      +
2   0.9316406    35097      +
3   0.9433594    29513      +
```

`summarize_mod_positions()` aggregates per genomic position (optionally in
`bin_width` bins), `write_modpos()` / `read_modpos()` round-trip the
per-position form the same way:

```r
mp <- summarize_mod_positions(md, bin_width = NULL)
write_modpos(mp, "output/example.modpos")
read_modpos("output/example.modpos", "chr19", 56172382, 56187168)
```

```text
cols: chr, pos, mod_name, n_modified, n_canonical, n_total, meth_frac

    chr      pos mod_name n_modified n_canonical n_total meth_frac
1 chr19 56172450      5mC          8           3      11         1
2 chr19 56172451      5mC          8           1       9         1
3 chr19 56172486      5mC         11           0      11         1
```

### Annotation readers

`load_gtf_genes()` returns one entry per gene with exon/CDS tables and the
transcript list (used by every gene track):

```r
genes <- load_gtf_genes("Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz",
                        "chr19", 56172382, 56187168)
```

```text
1 genes; first entry:

List of 10
 $ id             : chr "GALP"
 $ gene_id        : chr "ENSG00000197487"
 $ gene_name      : chr "GALP"
 $ start          : int 56176020
 $ end            : int 56185775
 $ strand         : chr "+"
 $ exons          :'data.frame':  6 obs. of  2 variables:
 $ cds            :'data.frame':  5 obs. of  2 variables:
 $ transcript_name: chr "GALP-201"
 $ transcripts    :List of 3
```

`transcript_style = "expand"` keeps one labelled entry per transcript;
`transcript_show` selects specific isoforms by name; `gene_biotype` filters
(e.g. `c("protein_coding", "lncRNA")`), and `exclude_genes` drops
name/id regex matches entirely (e.g. `"^Gm[0-9]+$"` for the mouse predicted
genes biotype filtering can't catch). `read_bed_annotations()` loads a
BED3+ track into a labelled frame (`chrom, start, end, label, strand, color`),
`read_bigwig()` decodes a region natively:

```r
read_bed_annotations("MCF7.example.segments.bed", "chr19", 56172382, 56187168)
read_bigwig(mouse_bw, "chr8", 105535000, 105650000, bins = 5)
```

```text
      start       end    score
1 105535000 105558000 4.654425
2 105558000 105581000 8.552591
3 105581000 105604000 4.816567
```

## Call classification, thresholds and motifs

The dual-threshold scheme is the package-wide contract:

```r
d <- data.frame(probability = c(0.05, 0.5, 0.82, 0.93, 0.19))
classify_calls(d, meth_thresh = 0.8, can_thresh = 0.8)
```

```text
  probability      call
1        0.05 canonical
2        0.50 ambiguous
3        0.82  modified
4        0.93  modified
5        0.19 canonical
```

`probability >= meth_thresh` → `modified`, `probability <= 1 - can_thresh` →
`canonical`, between → `ambiguous` (kept only with `keep_ambiguous = TRUE`).
Classification runs in C (`transform.c`) on the raw ML integer scale, so
there is no float round-trip at the boundary.

`auto_threshold()` estimates both thresholds from the data instead:
kernel-density antimode between the canonical and modified probability
peaks (`method = "density"`), or a quantile heuristic; `min_sep` keeps the
two thresholds from collapsing onto each other:

```r
auto_threshold(md$probability)   # on ~10k sampled calls
```

```text
$meth_thresh
[1] 0.6048924

$can_thresh
[1] 0.5951076
```

`filter_by_read()` drops whole reads by per-read call count and modified
fraction (modified = +1, canonical = −1, ambiguous = 0, computed in C):

```r
y <- filter_by_read(md, min_calls = 10, min_frac = 0.05, max_frac = 0.95)
```

```text
612273 calls -> 599795 calls after per-read filtering
```

### Motifs

`resolve_motif()` maps named presets and IUPAC degenerate letters;
`expand_motif()` enumerates the literal k-mers (`"DRACH"` → 18 5-mers);
`find_motif_sites()` locates motif positions in a sequence;
`check_motif()` verifies a set of genomic positions against an indexed
reference FASTA (one bulk `scanFa` call; reverse-strand positions are shifted
by `motif_size - 1` following the convention):

```r
mouse_ref <- "mm10_chr8.fa"
md  <- read_mod_bam(mouse_nc, chroms = "chr8", max_reads = 2000, verbose = FALSE)
m   <- md[md$pos >= 105535000 & md$pos <= 105650000, ]
table(check_motif(mouse_ref, "chr8", m$pos, "CG", is_reverse = m$strand == "-"))
```

```text
FALSE  TRUE
81039 30022
```

A path or an `FaFile` both work; `scanFa` reads lazily so the `FaFile` does
not need to be `open()`ed first. IUPAC motifs accept full expansion
(`"CG"`, `"CHG"`, `"DRACH"`, …) via `expand_motif()` under the hood.

## Mod-space and smoothing transforms

Mod-space compresses genomic coordinates to the rank of *called* positions
so sparse modification landscapes fill the plot width (its key
idea;  et al. 2022):

```r
pos     <- sort(sample(56172382:56187168, 5000))
map     <- build_mod_space_map(pos)   # genomic <-> mod-space lookup table
spacing <- auto_mod_space(map)        # stride to stay under max_ticks
subsample_mod_space(map, spacing)     # the thinned tick frame
mod_to_genomic(1, map)                # inverse lookup for axis labels
```

```text
map rows: 5000  -> auto_mod_space spacing: 4
subsample_mod_space keeps 1250 ticks
```

`to_mod_space(positions)` is the plain dense-rank converter.
`auto_mod_space()` returns the stride (not a thinned table — apply it with
`subsample_mod_space()`); with ≤ `max_ticks` (default 1200) positions the
stride is 1, i.e. no thinning.

Smoothing uses windowed sliding averages over mod-space positions:

```r
w <- generate_window(11, "hanning")   # also hamming / bartlett / blackman / flat
y <- smooth_np(x, 11, "hanning")      # smooth a numeric series
```

```text
hanning(11): 0.00 0.02 0.07 0.13 0.18 0.20 0.18 0.13 0.07 0.02 0.00
smooth_np: first 5 raw   0.04  0.12 -0.07 -0.39  0.12
           first 5 smooth -0.00 -0.02 -0.00  0.03  0.09
```

`slide_window()` runs the window over a call-code table (modified = +1,
canonical = −1) producing per-window fractions — this is the engine behind
`plot_locus()`'s smoothed panel, whose default `smooth_window_size = NULL`
auto-scales via `auto_smooth_window_size()` (0.0167 × the number of mod-space
positions + 18, as  auto-sets its `--smoothwindowsize`).
`mask_meth_frac()` blanks low-coverage values:

```r
mask_meth_frac(c(50, 3, 0), cutoff = 20)
```

```text
[1] 50 NA NA
```

## Aggregation and statistics

`run_segmeth()` aggregates per-call data over BED intervals — every
modification call counts only in the interval containing its genomic
position, while reads overlap-assign to each interval they span:

```r
segs <- run_segmeth(c(bam_atcc, bam_ecacc), "MCF7.example.segments.bed",
                    mods = "5mC", labels = c("ATCC", "ECACC"),
                    verbose = FALSE)
```

```text
cols: seg_id, seg_chrom, seg_start, seg_end, seg_name, seg_strand,
      ATCC_5mC_meth_calls, ATCC_5mC_unmeth_calls, ATCC_5mC_no_calls,
      ATCC_5mC_readcount, ATCC_5mC_methfrac, ECACC_5mC_meth_calls, ...

                   seg_id seg_chrom seg_strand ATCC_5mC_readcount
1 chr19:56722083-56723082     chr19                            21
2 chr19:56710083-56711082     chr19                            20
3 chr19:57486083-57487082     chr19                            24
```

| Argument | Default | Meaning / implementation |
|---|---|---|
| `bam_paths` | — | BAM files, one per sample |
| `intervals_bed` | — | BED3+ (chrom, start, end, name, strand) |
| `labels` | `NULL` | Sample labels (default: file basenames) |
| `mods` | `NULL` | Modification types to include (names like `"5mC"`, letter codes like `"m"`, or ChEBI IDs like `"27551"` — all spellings of the same mod match, including in bedMethyl column 4) |
| `meth_thresh`, `can_thresh` | `0.8` | Dual-threshold classification at read time |
| `max_reads` | `NULL` | Cap reads per BAM |
| `predict_dmr` | `FALSE` | GMM bimodality DMR prediction per interval (see below) |
| `dmr_minreads` | `8` | Min reads per group for DMR calling |
| `dmr_minratio` | `0.05` | Min group size ratio |
| `dmr_maxoverlap` | `0.15` | Max GMM component overlap fraction |
| `dmr_mindiff` | `0.3` | Min raw difference between component means |
| `pairwise_test` | `FALSE` | Run Fisher-exact two-sample test per interval |
| `rna_mode`, `gtf_file` | `FALSE`, `NULL` | RNA naming + exon-only filtering |

Intervals within `gap = 1000` bp are merged into one `scanBam` query
(`merge_interval_ranges()`) and split back afterwards — N index lookups
become M ≪ N. With `predict_dmr = TRUE`, per-read methylation fractions per
interval are fitted with a 1-D Gaussian mixture (`mixmodel_gmm`, EM in C) and
an interval is a predicted DMR when the components separate on all of
`minreads`/`minratio`/`maxoverlap`/`mindiff`. `write_segmeth(segs, path)`
dumps the TSV.

`write_wgmeth()` walks a whole BAM and writes per-site (or `window`-binned)
aggregate methylation:

```r
write_wgmeth(bam, mods = "5mC", chroms = "chr19", min_coverage = 3,
             output_path = "output/wgmeth_example.bedmethyl")
```

```text
chrom  start      end    mod_name n_valid n_mod meth_frac
chr19  55775817 55775818 5mC      3       0     0
chr19  55776065 55776066 5mC      3       3     1
chr19  55776103 55776104 5mC      3       3     1
```

`format = "dss"` emits DSS-ready columns instead (chr, pos, N, X). Returns
the data.frame invisibly.

### Statistics

`dmr_test()` — two-sample Fisher exact (batched in C) with effect sizes:

```r
dm <- dmr_test(segs, sample1 = "ATCC", sample2 = "ECACC",
               mods = "5mC", min_calls = 5)
```

```text
cols: seg_id, seg_chrom, seg_start, seg_end, seg_name, seg_strand, mod,
      meth1, total1, meth2, total2, frac1, frac2, diff_frac, log2or,
      pvalue, padj, significant

                   seg_id seg_chrom seg_start  seg_end seg_name mod meth1 total1
1 chr19:56722083-56723082     chr19  56722083 56723082      LOW 5mC    10    119
2 chr19:56710083-56711082     chr19  56710083 56711082      LOW 5mC     3     81
3 chr19:57486083-57487082     chr19  57486083 57487082      LOW 5mC     1     42
4 chr19:55826083-55827082     chr19  55826083 55827082      LOW 5mC     4    113
  meth2 total2      frac1      frac2   diff_frac    log2or      pvalue
1     4    161 0.08403361 0.02484472  0.05918889  1.746813 2.892938e-02
2     9     88 0.03703704 0.10227273 -0.06523569 -1.422310 1.357241e-01
3    21     52 0.02380952 0.40384615 -0.38003663 -4.239062 5.724615e-06
4    12     91 0.03539823 0.13186813 -0.09646990 -1.935835 1.638897e-02
        padj significant
1 5.133873e-02       FALSE
2 1.988632e-01       FALSE
3 2.096929e-05        TRUE
4 3.118738e-02        TRUE
```

Each mod type is tested independently (5mC and 5hmC get separate rows);
`padj_method` (default BH), `alpha` and `min_effect` (log2 odds ratio)
control the `significant` flag.

`ks_test_meth()` / `ks_test_segmeth()` — two-sample Kolmogorov–Smirnov in C
(statistic matches `stats::ks.test`; p-value asymptotic):

```r
a <- segs$ATCC_5mC_methfrac[segs$ATCC_5mC_meth_calls >= 5]
b <- segs$ECACC_5mC_methfrac[segs$ECACC_5mC_meth_calls >= 5]
ks_test_meth(a, b)                       # two numeric vectors
ks_test_segmeth(segs, "ATCC", "ECACC")   # per mod on a segmeth frame
```

```text
$statistic
[1] 0.1548093
$pvalue
[1] 0
$n1
[1] 1968
$n2
[1] 1950

  mod statistic pvalue   n1   n2
1 5mC    0.1475      0 2000 2000
```

`summarize_read_mods()` counts per read (in C) and aggregates per mod:

```r
s <- summarize_read_mods(md)   # optionally file = "per_read.tsv" for the TSV
```

```text
$summary:
  mod n_reads reads_with_mod frac_reads_with_mod mean_calls_per_read
1 5mC    2776           2606           0.9387608            220.5594

$reads cols: read_id, mod, n_modified, n_canonical, n_ambiguous, meth_frac
                               read_id mod n_modified n_canonical n_ambiguous
1 00093e2d-04c6-4132-b1ed-394ce711a726 5mC         13          11           0
2 00096b73-7e64-4dd5-a083-e36e023923e9 5mC        360         417           0
  meth_frac
1 0.5416667
2 0.4633205
```

`methylation_entropy()` computes methylation entropy over k-CpG haplotype
blocks (Shannon entropy of the 2^k methylation patterns, C kernel):

```r
e <- methylation_entropy(md, k = 4L)   # by_strand = TRUE splits +/-
```

```text
cols: pos, n_reads, entropy, entropy_norm

       pos n_reads entropy entropy_norm
1 55756437       1       0            0
2 55756686       1       0            0
3 55756764       1       0            0
4 55756839       1       0            0
```

`by_strand = TRUE` splits +/− strands into separate blocks.

## Region annotation and DMR enrichment

Once you have a set of differential regions, the native post-processing chain
answers "where do they sit and what are they near": region-annotation
annotation, hypergeometric feature enrichment, GREAT-style gene assignment
and an optional AI interpretation. Everything in this section runs on the
same GTF you already use for gene tracks, plus an optional UCSC CpG-island
BED; no annotation database is required.

```r
# annotate a dmr_test() result (or any BED): nearest gene, signed TSS
# distance, feature class and CpG context per region
annot <- annotate_regions(dmr_res, gtf_file = gtf,
                          cpg_file = "cpgIslandExt.bed")
summarize_region_features(annot)          # feature/CpG distribution

# feature enrichment: DMRs vs the assayed background (annotate the
# background with identical parameters — the universe is your call)
bg <- annotate_regions(all_intervals, gtf_file = gtf,
                       cpg_file = "cpgIslandExt.bed")
enr <- enrich_features(annot, bg)

# gene assignment: every gene whose [TSS−5kb, TES+1kb] window (transcript
# orientation) contains a region; targets + background universe
ga <- assign_region_genes(dmr_res, gtf_file = gtf, background = all_intervals)
```

Long-format inputs like `dmr_test()` output (one row per interval and
modification) are deduplicated to unique regions automatically; pass
`dedupe = FALSE` for per-row annotation. `feature` follows the region annotator
precedence (Promoter > 5'UTR > 3'UTR > Exon > Intron > Downstream > Distal
Intergenic) with strand-aware promoter windows (`tss_up`/`tss_down`, default
−2000/+200), and `cpg_context` classifies Island / N_Shore / S_Shore /
N_Shelf / S_Shelf / Open Sea with `cpg_dist` to the nearest island.

GO, KEGG and GREAT enrichment are optional extensions: they activate only
when clusterProfiler (plus the species' org.*.eg.db) or rGREAT happen to be
installed, and otherwise stop with the exact manual install command — none
of them is a ggMod dependency and nothing is ever auto-installed.

```r
ego  <- enrich_go(ga$targets, universe = ga$universe, species = "mouse")
ekegg <- enrich_kegg(ga$targets, universe = ga$universe, species = "mouse")
gr   <- enrich_great(dmr_res, species = "mm10")   # online GREAT, needs rGREAT

# one-shot: assign -> enrich -> standard dotplot + barplot figure
p <- plot_enrichment(dmr_res, background = all_regions, gtf_file = gtf,
                     method = "go", species = "mouse")
save_plot(p, "enrichment.pdf")                    # raw object: attr(p, "enrichment")
```

`interpret_enrichment()` bundles the tables above into one capped prompt and
returns a markdown interpretation from a single non-streaming LLM call. It
speaks the Anthropic Messages API or any OpenAI-compatible endpoint, and uses
whichever HTTP client is already on the system (httr2, httr, or curl +
jsonlite). Only summary statistics leave the machine, and a privacy notice
prints before every call.

### Configuring the AI endpoint

The API key is deliberately read from environment variables only — never from
a CLI flag or a webui field — so it cannot leak into shell history or logs.
Resolution order: explicit function argument > environment variable > default.

| Variable | Purpose | Default |
|----------|---------|---------|
| `GG_MOD_AI_API_KEY` | API key; the generic key, honoured for both providers | none, required |
| `GG_MOD_AI_PROVIDER` | `anthropic` or `openai` | `anthropic` |
| `GG_MOD_AI_BASE_URL` | API endpoint (proxies / OpenAI-compatible services) | the provider's official URL |
| `GG_MOD_AI_MODEL` | Model name | `claude-opus-5` / `gpt-4o` |

When `GG_MOD_AI_API_KEY` is unset, the provider-native `ANTHROPIC_API_KEY`
or `OPENAI_API_KEY` is used as fallback, so an existing official key works
without extra setup.

The persistent place for these is `~/.Renviron` (one `NAME=value` per line;
`usethis::edit_r_environ()` opens it); restart the R session afterwards, or
call `readRenviron("~/.Renviron")`. For a single session,
`Sys.setenv(GG_MOD_AI_API_KEY = "sk-...")` also works, and
`interpret_enrichment(..., api_key = "sk-...")` passes one ad hoc without
touching the environment.

```bash
# Anthropic official (defaults need nothing but the key)
GG_MOD_AI_API_KEY=sk-ant-xxxxxx

# OpenAI official
GG_MOD_AI_PROVIDER=openai
GG_MOD_AI_API_KEY=sk-xxxxxx

# Any OpenAI-compatible service: provider + base URL + its model name
# (example: DeepSeek)
GG_MOD_AI_PROVIDER=openai
GG_MOD_AI_BASE_URL=https://api.deepseek.com
GG_MOD_AI_MODEL=deepseek-chat
GG_MOD_AI_API_KEY=sk-xxxxxx
```

Verify the endpoint with a one-line call before feeding it a real analysis:

```r
ai_complete("Reply with exactly the word: ok", max_tokens = 64)
# $content == "ok" means the key and endpoint work; a missing key errors
# with the exact variable names to set
```

In the web interface the Provider and Model fields mirror
`--ai-provider` / `--ai-model`; the key still comes from the environment
only.

```r
md <- interpret_enrichment(annotated = annot, feature_enrichment = enr,
                           gene_assignment = ga,
                           extra_context = "hypothalamus, 2 reps")
writeLines(md, "interpretation.md")
```

The CLI wraps the whole chain: `annotate` writes one TSV, `enrich` fans out
into `<stem>_feature_enrichment.tsv`, `_gene_targets.tsv`, `_go.tsv`,
`_kegg.tsv`, `_great.tsv` and `_interpretation.md` (only the pieces you ask
for), and accepts the previous annotate TSV as input so the annotation step
runs once.

```bash
Rscript ggMod.R annotate dmr.bed --gtf mm10.gtf.gz --cpg cpgIslandExt.bed \
  --output annotated.tsv
Rscript ggMod.R enrich annotated.tsv --gtf mm10.gtf.gz \
  --background bg_intervals.bed --go --species mouse --ai \
  --output enrich_run
```

## Per-read locus plots — `plot_locus()`

The locus plot is a stack of up to six panels over one genomic region:
gene model, per-read marks, mod-space link, raw probabilities, smoothed
methylation fraction and coverage. Reads are packed by an interval-packing
algorithm in C (`pack.c`) so overlapping reads stack without gaps.

```r
p <- plot_locus("MCF7_ATCC.modification_tags.caps_MM_ML.bam",
                region = "chr19:56172382-56187168",
                mods = "5mC", bam_labels = "MCF7",
                gtf_file = "Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz")
save_plot(p, "locus.pdf")
```

![locus-basic](docs/assets/locus-basic.webp)

Multiple samples stack in the reads panel and get one smoothed line each:

```r
p <- plot_locus(c(mouse_nc, mouse_ptfe), region = "chr8:105535000-105650000",
                mods = "5mC", bam_labels = c("NC", "PTFE_400"),
                bam_colors = c("#1F77B4", "#D62728"))
```

![locus-two-samples](docs/assets/locus-two-samples.webp)

`show_canonical = TRUE` adds hollow marks for canonical calls
(same size as modified marks, per convention):

```r
p <- plot_locus(bam, region = region, mods = "5mC", bam_labels = "MCF7",
                gtf_file = gtf, show_canonical = TRUE)
```

![locus-canonical](docs/assets/locus-canonical.webp)

`show_mod_prob = TRUE` inserts the raw-probability panel (per-call dot whose
colour rides a blue→red probability ramp, height = the call's ML
probability, over labelled 0–1 axis ticks):

```r
p <- plot_locus(bam, region = region, mods = "5mC", bam_labels = "MCF7",
                gtf_file = gtf, show_mod_prob = TRUE)
```

![locus-rawstat](docs/assets/locus-rawstat.webp)

`split_strand = TRUE` splits each sample into `+_`/`-_` virtual samples —
reads panel and smoothed lines both double:

```r
p <- plot_locus(bam, region = region, mods = "5mC", bam_labels = "MCF7",
                gtf_file = gtf, split_strand = TRUE)
```

![locus-split-strand](docs/assets/locus-split-strand.webp)

`show_meth_heatmap = TRUE` renders the smoothed panel as a per-sample tile
heatmap instead of lines:

```r
p <- plot_locus(bam, region = region, mods = "5mC", bam_labels = "MCF7",
                gtf_file = gtf, show_meth_heatmap = TRUE)
```

![locus-heatmap](docs/assets/locus-heatmap.webp)

`coverage_bams` adds a coverage track at the bottom of the figure (it
defaults to the sample BAMs, so `show_coverage = TRUE` alone is enough;
`coverage_ylim_log = TRUE` log-scales it):

```r
p <- plot_locus(bam, region = region, mods = "5mC", bam_labels = "MCF7", gtf_file = gtf,
                coverage_bams = bam, show_coverage = TRUE, coverage_ylim_log = TRUE)
```

![locus-coverage](docs/assets/locus-coverage.webp)

`ref_fasta` + `motif` verify each call against the reference before
plotting — here a dorado all-context 5mC model filtered to CpG:

```r
p <- plot_locus(mouse_nc, region = "chr8:105535000-105650000", mods = "5mC",
                bam_labels = "NC", ref_fasta = "mm10_chr8.fa", motif = "CG")
```

![locus-motif](docs/assets/locus-motif.webp)

`phased = TRUE` splits reads by the `HP` tag into haplotype groups
(scanned by `scan_phased_bam()`; `include_unphased`, `phase_labels`,
`phase_colors` control the display, `show_phasediff` draws the
pointwise HP1 − HP2 difference band):

```r
p <- plot_locus(bam, region = region, mods = "5mC", bam_labels = "MCF7",
                gtf_file = gtf, phased = TRUE)
```

![locus-phased](docs/assets/locus-phased.webp)

C/T substitution BAMs go through `ctbam_files` (EM-seq/WGBS, no MM/ML). The
cytosines come from the reference (MD tag), and each read is scored on the
cytosine its own strand carries — reference `C` for top-strand molecules
(`C`/`T`), the complementary cytosine paired with the reference `G` for
bottom-strand ones (`G`/`A`) — so both strands contribute calls and an
unmethylated CpG island is not read as half methylated.

It is a flag on the sample list rather than a second list, the way
its `--ctbam` marks one of the `-b/--bam` inputs: a path that is
already in `bam_files` keeps its position, label and colour, and simply gets
the reference-based mapping. A path that is not in `bam_files` is appended, so
the older separate-list call still works:

```r
# one of two samples is EM-seq
p <- plot_locus(bam_files = c("sample1.bam", "NA12878.EMSEQ.GAPDH.bam"),
                ctbam_files = "NA12878.EMSEQ.GAPDH.bam",
                region = "chr12:6532000-6550000", mods = "5mC",
                bam_labels = c("sample1", "NA12878 EM-seq"), gtf_file = gtf)

# the whole list is EM-seq
p <- plot_locus(ctbam_files = "NA12878.EMSEQ.GAPDH.bam",
                region = "chr12:6532000-6550000", mods = "5mC",
                bam_labels = "NA12878 EM-seq", gtf_file = gtf)
```

![locus-ct](docs/assets/locus-ct.webp)

RNA mode (`rna_mode = TRUE`) reads via `read_rna_bam()` — m6A/m5C naming,
exon-only filtering with a GTF:

```r
p <- plot_locus("UHRR_barcode02_reads.bam", region = "chr12:6534000-6544000",
                rna_mode = TRUE, mods = "m6A", bam_labels = "UHRR", gtf_file = gtf)
```

![locus-rna](docs/assets/locus-rna.webp)

modkit extract files are a complete read-level source — per-read marks come
from `$meth`, read backbones from the true alignment spans in `$reads`:

```r
p <- plot_locus(extract_files = c(ext_nc, ext_t1, ext_t2),
                region = "chr16:23884573-23895958",
                mods = "5mC", bam_labels = c("NC", "Treat1", "Treat2"))
```

![locus-extract](docs/assets/locus-extract.webp)

…or paired with `bedmethyl_files` so smooth/coverage tracks come from the
pileup while the reads panel stays per-read (lengths must match, a single
file is recycled):

```r
p <- plot_locus(extract_files = c(ext_nc, ext_t1, ext_t2),
                bedmethyl_files = c(pile_nc, pile_t1, pile_t2),
                region = "chr16:23884573-23895958",
                mods = "5mC", bam_labels = c("NC", "Treat1", "Treat2"))
```

![locus-extract-pileup](docs/assets/locus-extract-pileup.webp)

### `plot_locus()` parameter reference

Read-level inputs are mutually exclusive: **one** of `bam_files` /
`ctbam_files` / `modcalls` / `extract_files`, plus optional
`bedmethyl_files` (pairs with `extract_files`, or alone for aggregate-only
plots). `region = "chr:start-end"` (1-based, inclusive).

**Input and filtering**

| Argument | Default | Meaning / implementation |
|---|---|---|
| `mods` | `NULL` | Mod types to display; `NULL` = all found |
| `mod_colors` | `NULL` | Named per-modification colours, e.g. `c("5mC" = "#E69F00", "6mA" = "#0072B2")`; `NULL` = built-in palette (also colours the multi-mod read marks) |
| `meth_thresh`, `can_thresh` | `0.8` | Dual-threshold classification; calls between them are ambiguous, drawn as gray reads-panel dots when `show_ambiguous = TRUE` and never counted in statistics. A single value applies to every mod; a case-insensitive **named** vector (`c("5mC" = 0.8, "6mA" = 0.3)`) gives each modification its own bar — the C classifier then runs at the loosest value and each call is re-labelled from its probability in R |
| `exon_filter` | `TRUE` | With `rna_mode` + `gtf_file`, keep only calls inside annotated exons; `FALSE` keeps intronic calls too (gene track unaffected) |
| `min_mapq` | `0` | Drop reads with MAPQ below this |
| `min_mods_calls` | `NULL` | Per-read call-count filter (`filter_by_read`) |
| `min_mods_frac`, `max_mods_frac` | `NULL` | Per-read modified-fraction bounds |
| `duplex` | `"all"` | Dorado `dx` tag selection: `"duplex"`/`"simplex"` |
| `x_axis_limits` | `NULL` | X-window `c(min, max)`; all layers pre-filter to it **before packing** (never rely on `coord_cartesian` clipping) |

**Read panel**

| Argument | Default | Meaning / implementation |
|---|---|---|
| `show_mod_align` | `TRUE` | Show the reads panel (`FALSE` hides it entirely) |
| `show_read_lines` | `TRUE` | Read backbone lines (`geom_segment` per read) |
| `read_linewidth`, `read_line_alpha`, `read_line_type` | `0.7`, `0.55`, `"solid"` | Backbone style |
| `read_line_color` | `NULL` | Backbone colour override; `NULL` = per-sample palette |
| `show_canonical` | `TRUE` | Draw canonical (hollow) marks |
| `show_ambiguous` | `FALSE` | Draw between-threshold calls as small gray dots; display-only, never enters statistics (opt-in since 26-9-10) |
| `ambig_shape`, `ambig_color`, `ambig_size`, `ambig_alpha` | `NULL`, `"#999999"`, `NULL`, `0.5` | Ambiguous mark style (`NULL` shape = pch 19, `NULL` size = canonical size) |
| `read_marker_shape` | `"circle"` | Global mark shape family (`"triangle"`, `"square"`, `"diamond"`): modified marks take the filled variant, canonical the hollow one (19/1, 17/2, 15/0, 18/5) |
| `meth_shape`, `unmeth_shape` | `NULL` | Exact pch override (integer 0-25 or name); `NULL` = follow the `read_marker_shape` family |
| `read_marker_size` | `NULL` | Mark size anchor in mm (auto-scales with rows when `NULL`); the filled modified dot is 0.55× it, the hollow canonical mark 0.65× |
| `max_reads` | `NULL` | Cap reads drawn per sample, leftmost first; the smoothed/coverage panels always use the full read set |
| `read_marker_alpha` | `1` | Mark transparency |
| `meth_fill`, `meth_color` | `NULL`, `"#000000"` | Modified mark fill/colour; fill `NULL` follows `meth_color` |
| `meth_size`, `meth_alpha` | `NULL` | Modified mark size/transparency; `NULL` follows `read_marker_size` × 0.55 / `read_marker_alpha` |
| `unmeth_fill`, `unmeth_size`, `unmeth_alpha` | `NA`, `NULL`, `0.45` | Canonical mark style (`NA` = hollow; `unmeth_size` `NULL` = 0.65 × `read_marker_size`) |
| `unmeth_color` | `NULL` | Single colour for all canonical marks (overrides the per-sample edge colour) |
| `reads_mask` | `NULL` | Comma intervals `"start-end,..."` to grey out |
| `read_newstyle` | `FALSE` | Accessible two-colour mode (magenta/blue, colour-blind safe) |
| `newstyle_mark_size`, `newstyle_mark_alpha`, `newstyle_meth_fill`, `newstyle_unmeth_fill`, `newstyle_meth_shape`, `newstyle_unmeth_shape` | see signature | Mark size/transparency, per-class fills and exact pch overrides for `read_newstyle` mode (the shapes otherwise follow `read_marker_shape`) |

Sample labels are not drawn: the `sample_box`/`sample_label_*` arguments are
gone (26-9-10), and the sample legend under the figure carries the names.

**Smoothed panel**

| Argument | Default | Meaning / implementation |
|---|---|---|
| `show_meth_smooth` | `TRUE` | Draw the smoothed fraction panel |
| `show_meth_heatmap` | `FALSE` | Tile heatmap instead of lines |
| `meth_ht_color`, `meth_ht_range` | `NULL`, `c(0, 1)` | Heatmap ramp colours and the value range it spans; `meth_ht_range = c(0, 0.2)` is the fix for a low-methylation track whose differences the default 0–1 range flattens away |
| `smooth_window_size` | `NULL` (auto) | Main smoothing-strength knob: window in mod-space positions (bp bin width on the bedMethyl path); `NULL` = `auto_smooth_window_size()` = `0.0167 * sites + 18` (forced even), the same auto rule  uses, so the window is a fixed fraction of the called sites rather than a fixed genomic span; smoothing skips when the window reaches the data length. Jittery curve: double this first; sparse mods (6mA) want 200-500, dense CpG tracks ~30-60 |
| `smooth_window_step` | `1` | Spacing of window centres (point density only, never smoothing strength); `size/2` = 50% overlap, `size` = non-overlapping |
| `smooth_func` | `"hanning"` | Kernel convolved over the per-window `mod/(mod+can)` fractions: `hamming`/`bartlett`/`blackman`/`flat` (moving average, closest to its single-stage equal-weight average) |
| `smooth_line_alpha`, `smooth_linewidth` | `1`, `1` | Line style |
| `mask_cutoff` | `1` | Min reads per position before the fraction is drawn (`mask_meth_frac`) |
| `nomask` | `FALSE` | Disable low-coverage masking |
| `min_mods_coverage` | `0` | Min calls per mod-space position |
| `max_mask_frac` | `NULL` | Reject a sample window whose masked fraction exceeds this |
| `meth_ylim` | `NULL` | Frequency panel y-range `c(min, max)` like `plot_bigwig`; `NULL` = 0 to data max, negatives buy headroom. Ticks + labels span the full window including both endpoints (`c(0, 0.6)` prints 0.00 and 0.60); `NULL` rounds the top to 0.1 |
| `meth_smooth_csv` | `NULL` | Export the smoothed data as CSV |

**Panels**

| Argument | Default | Meaning / implementation |
|---|---|---|
| `show_mod_link` | `TRUE` | Mod-space link panel (diagonals from reads to smooth) |
| `show_mod_prob` | `FALSE` | Raw probability panel: one dot per call (height = ML probability, alpha tracks it) over labelled 0/0.5/1 axis ticks; dot colour rides a diverging blue (0) → red (1) ramp so the value reads from colour too (`raw_color` on `panel_raw_prob()` reverts to a flat colour) |
| `mod_prob_label` | `NULL` | Raw panel y-label (`NULL` = `"LLR/Prob"`) |
| `mod_prob_size` | `NULL` | Dot size in the probability panel (`NULL` = 0.6) |
| `mod_prob_color` | `NULL` | Dot colour: one flat colour, or a ramp for length >= 2 (`c("blue", "white", "red")` maps probability 0 → 1 across it). `NULL` keeps the built-in diverging blue (0) → red (1) ramp |
| `mod_prob_alpha` | `NULL` | Dot transparency; `NULL` maps the probability itself onto alpha |
| `coverage_bams` | `NULL` | Coverage BAM(s); `NULL` = the sample BAMs (so `show_coverage = TRUE` alone is enough) |
| `show_coverage` | `FALSE` | Opt in to the coverage panel (drawn at the bottom of the figure since 26-9-10) |
| `coverage_ylim_log` | `FALSE` | Log-transform coverage |
| `coverage_nbins` | `500` | Number of coverage bins (`calculate_bam_coverage`); counts bins, not bases |
| `coverage_smooth` | `3` | Centred moving-average width over the coverage counts; raw per-bin counts at `coverage_nbins = 500` render as a sawtooth, `0`/`FALSE` turns smoothing off, larger values give the -style envelope (points are averaged, never dropped) |
| `coverage_ylim` | `NULL` | Coverage y-range `c(min, max)`; a single value sets the lower bound and the top follows the data (replaces `coverage_ymin`/`coverage_ymax`). The panel draws a left tick ladder (gridline + tick + label) over the visible range, like the frequency panel |
| `coverage_linetype`, `coverage_linewidth` | `"solid"`, `0.4` | Coverage line style; colour always follows the sample |
| `panel_ratios` | `NULL` | Relative panel heights in canonical order (gene, reads, mod-link, raw-stat, smooth, coverage) counting only the panels shown; 0.25 in per unit, gaps fixed. Fewer values than shown panels warns and keeps the defaults. Data-driven defaults render at double height (26-9-10: smooth bands read as thin ribbons at single height); explicit vectors pass through untouched |
| `panel_label_size` | `3.5` | In-panel text size |

**Gene model** (browser-style: continuous backbone, directional arrows, thick
CDS, thin UTR — UTR = exon \ CDS via `IRanges::setdiff`)

| Argument | Default | Meaning / implementation |
|---|---|---|
| `show_gene_panel`, `gtf_file` | `TRUE`, `NULL` | Gene panel; GTF auto-indexed on first use |
| `gene_show` | `NULL` | Keep only these gene names (the filter list; not a switch) |
| `transcript_style` | `"collapse"` | `"expand"` shows one labelled row per isoform |
| `transcript_show` | `NULL` | Transcript names to keep in expand mode (all by default) |
| `gene_label` | `"gene_name"` | `gene_id`/`transcript_name`/`none` (`none` also hides the isoform labels expand mode draws) |
| `gene_biotype` | `NULL` | Filter by GTF `gene_biotype` |
| `exclude_genes` | `NULL` | Drop genes whose name/id matches these regex patterns (e.g. `"^Gm[0-9]+$"` hides mouse predicted genes, which biotype filtering can't remove — many are `protein_coding`) |
| `gene_label_size` | `NULL` | Auto-fits the gene-panel row height; set a mm size to override |
| `gene_palette` | `"browser"` | Per-gene fill palette (blue browser-style default) |
| `gene_color` | `NULL` | Named vector `c(Gene = "#RRGGBB", ...)`; names match the GTF genes **and** the BED row labels (a `--bed` track labelled like a gene is recoloured too) |
| `exon_height`, `utr_height_ratio` | `0.6`, `0.5` | CDS height = `exon_height` × row height; UTR = `utr_height_ratio` × CDS (auto-raised for hairline rows) |
| `exon_color` | `NULL` | Exon fill colour (`NULL` = gene palette; no outline is drawn); `gene_color` wins over the palette for named genes |
| `exon_color_by` | `NULL` | Map `gene_name`/`gene_id`/`transcript_name` to per-gene/transcript colours |
| `exon_color_palette` | `NULL` | Palette for `exon_color_by`; `NULL` follows `gene_palette` |
| `intron_width`, `intron_color`, `intron_linetype` | `0.5`, `NULL`, `"solid"` | Backbone style |
| `arrow_size`, `arrow_color`, `arrow_type` | `1`, `NULL`, `"open"` | Strand chevrons; `arrow_size` is the overall scale (height and depth, open stroke width follows); `"closed"` = filled; `arrow_color` overrides the the genome browser white-on-CDS behaviour |
| `arrow_height_ratio` | `0.1` | Chevron height as a fraction of the CDS block |
| `hide_gene_labels` | `FALSE` | Hide gene names |

**Annotations and highlights**

| Argument | Default | Meaning / implementation |
|---|---|---|
| `bed_file` | `NULL` | BED3+ annotation track (`layer_bed_annotations`), drawn as extra rows inside the gene/BED panel |
| `bed_label` | `TRUE` | Draw the BED row labels |
| `highlight_regions` | `NULL` | Regions to shade: a character vector of `"chr:start-end"`/`"start-end"` (or comma-separated in one string), a BED path, or `list(c(s,e),...)` |
| `highlight_color`, `highlight_alpha` | `"#FFE066"`, `0.25` | Highlight style (colour vector recycled across regions) |
| `highlight` | `NULL` | Deprecated alias for `highlight_regions` (appended with a warning); named formal only so old scripts do not die on R prefix-matching |

**Variants and phasing**

| Argument | Default | Meaning / implementation |
|---|---|---|
| `vcf_file` | `NULL` | VCF(s): one per sample or a single shared file (recycled); SNVs render as coloured triangles (`check_variant` on read sequence) |
| `splitvar` | `NULL` | Variant ID splitting reads into ref/alt virtual samples |
| `variant_palette`, `variant_size` | `"Set1"`, `4` | Variant marker style |
| `phased` | `FALSE` | Split reads by `HP` tag |
| `phase_colors` | `NULL` | HP colour map: named `c(HP1 = …, HP2 = …)`, or `"hp"`/`"sample"` (the old `color_by_hp`/`color_by_phase` values) to use the sample palette; colours read backbones, smooth/coverage curves and the phasediff panel |
| `phased_linewidth` | `1` | Phasediff curve line width |
| `phasediff_ylim` | `NULL` | Phasediff panel y window `c(min, max)`; `NULL` drops the smooth panel's floor by 0.02 so the ≥ 0 difference curve does not sit on the frame (printed ticks start at 0.00) |
| `include_unphased` | `FALSE` | Keep HP=0 reads |
| `phase_labels` | `NULL` | `"HP1=Name1,HP2=Name2"` mapping |
| `show_phasediff` | `FALSE` | Phase-difference curve (the old `phasediff` flag renamed; deprecated alias still accepted with a warning) |
| `ignore_ps` | `FALSE` | Ignore `PS` blocks when grouping |
| `split_strand` | `FALSE` | Split reads/frequency by strand |
| `strand_show` | `"both"` | `"positive"`/`"negative"` shows one strand only (implies `split_strand = TRUE`) |
| `strand_colors` | `NULL` | Strand palette for split mode: two colours (positive, negative), or one to tint only the negative strand |
| `ref_fasta`, `motif`, `motif_size` | `NULL` | Motif verification (`check_motif`; `motif_size` defaults to `nchar(motif)`) |

**Figure output**

| Argument | Default | Meaning / implementation |
|---|---|---|
| `width`, `height` | `NULL` | Inches; `NULL` = auto from the region size and panel count (width capped at 16 in so labels keep their size), attached as attributes for `save_plot()` |
| `theme` | `"classic"` | `bw`/`minimal`/`dark`/`light`/`void`/`nanopre`/`track`/`chrom`; every band draws its own frame, and no axis line is drawn (a theme axis line runs along the panel edge, which the left gutter stretches, so it used to overhang the frames) |
| `x_axis_label`, `x_axis_label_size`, `x_axis_text_size`, `x_axis_text_angle` | see signature | Axis title/tick styling; `x_axis_text_angle` rotates the tick labels |
| `x_axis_breaks` | `NULL` | Tick positions |
| `x_axis_pos` | `"top"` | -style top axis |
| `rna_mode` | `FALSE` | RNA naming + exon filtering |

## bigWig browser — `plot_bigwig()`

Each bigWig becomes a horizontal ribbon track with its own y-scale, optional
gene track below/above, BED peaks and chromatin-link arcs. Decoding is
native (`bigwig.c`, direct binary parse — rtracklayer is not used).

```r
p <- plot_bigwig(c("H3K4me3.L.merge.sort.bigwig", "H3K4me3.mP.merge.sort.bigwig"),
                 region = "chr8:105535000-105650000",
                 gtf_file = "mm10_ensembl_chr8.gtf.gz",
                 bw_labels = c("H3K4me3 L", "H3K4me3 mP"))
```

![bigwig-basic](docs/assets/bigwig-basic.webp)

`bw_ht = TRUE` switches every track to tile heatmaps; the two-colour
gradient (`bw_ht_low`, `bw_ht_high`) is spaced at the signal quantiles
(0/50%/90%/max), because ChIP/mod signal is so right-skewed that a linear
ramp renders the whole background as the lowest colour:

```r
p <- plot_bigwig(mouse_bw, region = "chr8:105535000-105650000",
                 bw_ht = TRUE, bw_labels = c("H3K4me3 L", "H3K4me3 mP"))
```

![bigwig-heatmap](docs/assets/bigwig-heatmap.webp)

Signal is a filled `geom_ribbon` per track; the **only** fill scale is the
manual track palette, and per-track background shading (`back_color`) is
drawn before the ribbon so it cannot hijack that scale. `ylim` clamps every
track to the same window; `y_scale = "fixed"` shares one scale across
tracks. `plot_bigwig_grid()` tiles several regions/genes into a grid:

```r
p <- plot_bigwig_grid(genes = c("Agrp"), gtf_file = "mm10_ensembl_chr8.gtf.gz",
                      bw_files = mouse_bw, bw_labels = c("H3K4me3 L", "H3K4me3 mP"),
                      ncol = 1)
```

![bigwig-grid](docs/assets/bigwig-grid.webp)

RNA modification signal tracks (one mod per track, UHRR direct-RNA sample;
ACTB 3' UTR carries a strong annotated m6A peak, m5C/pseU are flat there):

```r
p <- plot_bigwig(c("UHRR_barcode01.mods.m6A.bw", "UHRR_barcode01.mods.m5C.bw",
                   "UHRR_barcode01.mods.pseU.bw"),
                 region = "chr7:5553000-5560000",
                 bw_labels = c("m6A", "m5C", "pseU"))
```

![bigwig-rna](docs/assets/bigwig-rna.webp)

BED peaks stack as slim per-file rows below the signal tracks, and link
files (loops, peak-to-gene connections) draw one arc row per file. Links
accept plain BED5 — the score column is aliased to `value`, and when the
colour column holds numbers the arcs map onto a signal gradient
(`link_palette`, two colours = low/high) instead of static per-track
colours. The shared `region` governs every panel: overlapping intervals
and loop anchors are kept and clipped at the edges, so nothing spills and
nothing overlapping is silently dropped:

```r
p <- plot_bigwig(mouse_bw, region = "chr8:105535000-105650000",
                 bw_labels = c("H3K4me3 L", "H3K4me3 mP"),
                 bed_files = "peaks.bed", bed_labels = "MACS2",
                 link_files = "loops.bed5", link_labels = "Hi-C",
                 link_color_col = "value",
                 link_palette = c("#2166AC", "#B2182B"))
```

Directional motif sites (e.g. CTCF) render as one chevron row per file, with
bound motifs pointing right (`+`) and reverse-strand motifs pointing left
(`-`):

```r
p <- plot_bigwig(mouse_bw, region = "chr8:105535000-105650000",
                 bw_labels = c("H3K4me3 L", "H3K4me3 mP"),
                 motif_files = "ctcf_motifs.bed6",
                 motif_labels = "CTCF", motif_height = 0.5)
```

When the view widens to a whole chromosome, a chromosome-level axis strip can
top the stack so motif and signal tracks keep their cytogenetic context:
`chr_axis = "ideogram"` draws the whole chromosome and shades its cytobands
from a UCSC `cytoBand.txt.gz` passed as
`cytoband_file` (`read_cytoband()` reads it; the file for your assembly is a
few KB from `hgdownload.soe.ucsc.edu/goldenPath/<assembly>/database/`). The
p and q arms render as two flat-ended blocks whose inner edges taper into
inward-pointing centromere-red tips meeting tip-to-tip at the centromere,
and italic p/q letters on the side opposite the Mb tick labels make the
viewed window's arm readable at a glance; the window itself is marked by a
red frame, kept at a minimum visible width so even a few-kb view stays a
box on a 100+ Mb chromosome. The centromere comes from the assembly's own
`acen` bands; a table without them (mm10, zebrafish) simply has none to
place and renders as one flat band block. An
ideogram without a cytoband file, or for a chromosome that has no bands
(chrM), draws no strip and warns; grid mode ignores the axis entirely:

```r
p <- plot_bigwig(c("UHRR_barcode01.mods.m6A.bw", "UHRR_barcode01.mods.m5C.bw"),
                 region = "chr7:5553000-5560000", bw_labels = c("m6A", "m5C"),
                 chr_axis = "ideogram", cytoband_file = "hg38.cytoBand.txt.gz")
```

![bigwig-chr-axis](docs/assets/bigwig-chr-axis.webp)

An RNA-seq expression matrix can ride along beside the tracks
(`ht_matrix`): rows line up with the signal tracks — one row per
`bw_labels` entry, orientation detected from whichever dimension matches —
values are optionally row z-scored (`ht_scale = "row"`, the default),
clipped to `ht_color_range` on a `ht_color` gradient, and the panel sits
left or right of the stack (`ht_pos`) with its rows aligned to the
ribbons, not stretched over the gene model. `read_expr_matrix()` loads a
plain tsv/csv (first column used as row names when it is non-numeric):

```r
expr <- read_expr_matrix("rnaseq.tsv")           # rows = samples, cols = genes
p <- plot_bigwig(mouse_bw, region = "chr8:105535000-105650000",
                 bw_labels = c("H3K4me3 L", "H3K4me3 mP"),
                 ht_matrix = expr, ht_color = c("#2166AC", "#B2182B"),
                 ht_color_range = c(-2, 0, 2), ht_pos = "right")
```

### `plot_bigwig()` parameter reference

**Tracks and region**

| Argument | Default | Meaning / implementation |
|---|---|---|
| `bw_files` | — | bigWig paths, one track each |
| `region` | `NULL` | The window as a `"chr:start-end"` string (the old `chrom`/`start`/`end` triple is gone; positional string wins) |
| `gene` + `gtf_file` | `NULL` | Resolve region by gene name (`gtf_tag`); `upstream`/`downstream` extend it (ignored when a region is given) |
| `bw_labels`, `bw_colors` | basenames, Set1 | Track labels/fills |
| `bw_order` | `NULL` | Signal-track display order by label (top to bottom) |
| `binSize` | `NULL` | Aggregate to this bin width; `NULL` = finest zoom level |
| `bw_alpha` | `0.7` | Ribbon transparency |
| `ylim`, `y_scale` | `NULL`, `"free"` | Y-window clamp; `"fixed"` shares scale |
| `baseline_width` | `0.3` | y=0 baseline line width |

**Gene track / annotations**

| Argument | Default | Meaning / implementation |
|---|---|---|
| `gtf_file`, `gene_show` | `NULL` | Gene panel; gene-name filter |
| `show_gene_track`, `gene_track_pos` | `TRUE`, `"bottom"` | Panel on/off and position |
| `transcript_style`, `transcript_show`, `gene_biotype`, `exclude_genes` | as `plot_locus` | Same gene-model engine; `transcript_show` accepts `transcript_id` too (UCSC RefSeq GTFs carry no `transcript_name`); gene labels auto-fit the row height |
| `exon_height`, `exon_color`, `exon_color_by`, `exon_color_palette`, `intron_width`, `intron_color`, `intron_linetype`, `arrow_size`, `arrow_color`, `arrow_type`, `arrow_height_ratio`, `utr_height_ratio`, `gene_palette` | as `plot_locus` | Full gene-model styling; `exon_color = NULL` falls back to the `gene_palette` colours |
| `bed_files`, `bed_labels`, `bed_colors`, `bed_order`, `bed_height`, `bed_space`, `bed_label_colors` | `NULL`, basenames, `"black"`, `NULL`, `0.1`, `0.2`, `"black"` | BED peak tracks below the signals, one slim row per file; `bed_order` lists labels top-to-bottom and colours follow their track; rows sit in a black-framed panel aligned to the signal tracks with labels in the shared left gutter |
| `link_files`, `link_labels`, `link_colors`, `link_label_colors`, `link_color_col`, `link_palette`, `link_linewidth`, `link_linetype`, `link_arc_height`, `link_space`, `link_order`, `link_arc_orient` | `NULL`, `link1...`, Set1, `"black"`, `"value"`, green-orange, `0.5`, `"solid"`, `0.5`, `0.2`, `NULL`, `"down"` | Chromatin links: file path(s) / data.frame(s), one arc row per input; arcs are normalized half-ellipses with a fixed apex; `link_order` lists labels top-to-bottom and `link_arc_orient` = `"down"` (arch) or `"up"` (valley); a numeric `link_color_col` (BED5 score aliases to `value`) maps arcs onto the `link_palette` gradient |
| `motif_files`, `motif_labels`, `motif_colors`, `motif_label_colors`, `motif_strand_col`, `motif_height`, `motif_space` | `NULL`, basenames, grey40, `"black"`, `"strand"`, `0.5`, `0.2` | Directional motif tracks: `+` points right and `-` points left; with `motif_strand_col` set and both strands present each file splits into two rows (`+` above `-`, coloured by strand; a named `motif_colors = c("+"=…, "-"=…)` overrides the red/blue default); `motif_strand_col = NULL` keeps one single-colour row per file |
| `ht_matrix`, `ht_color`, `ht_color_range`, `ht_scale`, `ht_pos` | `NULL`, blue-red, `c(-2,0,2)`, `"row"`, `"right"` | RNA-seq expression heatmap beside the tracks; rows align with `bw_labels`; `read_expr_matrix()` loads tsv/csv |
| `highlight_region`, `highlight_color`, `highlight_alpha` | `NULL`, `"#FFE066"`, `0.25` | Shaded intervals |

**Display**

| Argument | Default | Meaning / implementation |
|---|---|---|
| `bw_ht`, `bw_ht_low`, `bw_ht_high` | `FALSE`, `"#FFF7EC"`, `"#1A1A6B"` | Tile mode (diverges entirely from ribbon mode) |
| `chr_axis`, `cytoband_file`, `chr_ticklabels_pos` | `"default"`, `NULL`, `"below"` | Chromosome axis strip on top: `"ideogram"` (whole-chromosome cytoband shading, flat-ended p/q arm blocks with centromere tips meeting tip-to-tip, 4-6 Mb ticks, the viewed window in a red frame; needs UCSC cytoBand via `cytoband_file` — the centromere is drawn only when the table carries `acen` rows, so mm10/zebrafish (no `acen`) render as one flat band block with no centromere; `chr_ticklabels_pos` `"above"`/`"below"`/`"none"`). Ignored in grid mode |
| `back_color`, `back_alpha` | `FALSE`, `0.15` | Alternating per-track shading |
| `bw_label_pos` | `"strip"` | `"inside"` (in-track, positioned by `bw_label_pos_ratio`) or `"none"`; `bw_label_colors` colours labels (per-track vectors supported) |
| `show_ylim`, `ylim_pos_ratio` | `TRUE`, `c(0.01, 0.8)` | Y-range text inside tracks |
| `x_label`, `x_label_pos`, `x_axis_pos`, `x_axis_angle`, `x_axis_breaks` | see signature | Axis chrome; `x_label_pos = "top"` promotes the label to a centred title |
| `grid` | `FALSE` | Panel grid lines |
| `bw_space`, `panel_ratio` | `0.5`, `NULL` | Track spacing (cm) and panel heights |
| `width`, `height`, `base_size`, `theme` | `10`, auto, `10`, `"classic"` | Figure chrome |

**Grid mode** (`plot_bigwig_grid()`): `regions` (strings or a data.frame with
`chrom/start/end/name`) or `genes` + `gtf_file`, `ncol`, `facet_yscale`,
`row_space`/`col_space`, per-region `region_colors`; all other arguments pass
through to `plot_bigwig()`.

Standalone annotation drawers: `plot_bed()` (stacked BED tracks, per-file
`bed_colors` as a palette name or colour vector, optional `region` window) and
`plot_link()` (link arcs from a start/end data.frame or file):

```r
plot_bed("MCF7.example.segments.bed", region = "chr19:56172382-56187168",
         bed_colors = "tab10")
plot_link(data.frame(start = c(56172500, 56175000, 56179000),
                     end   = c(56184000, 56187000, 56186000)),
          curvature = 0.6)
```

![bed-track](docs/assets/bed-track.webp)

![link-arcs](docs/assets/link-arcs.webp)

## Interval-based analysis plots

All of these consume the `run_segmeth()` data.frame.

`plot_segplot()` — per-interval methylation by category; four geometry
families via `type =`:

```r
plot_segplot(segs, type = "strip")     # also "violin", "ridge", "combined"
```

![segplot-strip](docs/assets/segplot-strip.webp)

![segplot-violin](docs/assets/segplot-violin.webp)

![segplot-ridge](docs/assets/segplot-ridge.webp)

![segplot-combined](docs/assets/segplot-combined.webp)

`categories` maps BED names to groups (else the name column is used);
`group_by_annotation = TRUE` facets by the fourth BED column;
`min_calls`/`min_reads` drop thin intervals.

`plot_scatter()` — sample-vs-sample methylation scatter with DMR highlight,
density contour and loess trend (`show_density`, `show_smooth`):

```r
plot_scatter(segs, sampleA = "ATCC", sampleB = "ECACC")
```

![scatter](docs/assets/scatter.webp)

`plot_meth_heatmap()` — samples × intervals tile matrix with optional
hierarchical clustering on either axis (`cluster_samples`,
`cluster_intervals`):

```r
plot_meth_heatmap(segs, cluster_intervals = TRUE)
```

![meth-heatmap](docs/assets/meth-heatmap.webp)

`plot_correlation()` — sample-sample correlation matrix (Pearson/Spearman):

```r
plot_correlation(segs, method = "pearson")
```

![correlation](docs/assets/correlation.webp)

`plot_haplotype()` — allele-specific methylation scatter between two
haplotypes (or any two samples); `asm_threshold` flags ASM candidate
intervals:

```r
plot_haplotype(segs_atcc, segs_ecacc, label_a = "MCF7 ATCC", label_b = "MCF7 ECACC")
```

![haplotype](docs/assets/haplotype.webp)

`plot_scoredist()` — the probability-score histogram per sample, the direct
visual check for threshold choice (reads a BAM directly, `n_sample` calls
sampled):

```r
plot_scoredist(c(bam_atcc, bam_ecacc), labels = c("ATCC", "ECACC"))
```

![scoredist](docs/assets/scoredist.webp)

`plot_composite()` — transposable-element composite profile: matches motif
positions in a target reference (`teref_fasta`), maps reads, and smooths
modification over the aligned element bodies (GMM/`lenfrac` filter for
full-length elements):

```r
plot_composite(bam, segdata_bed, ref_fasta, teref_fasta, motif = "CG", mod = "5mC")
```

![composite](docs/assets/composite.webp)

`plot_circos()` — circular per-read layout for a whole region:

```r
plot_circos(bam, region = "chr19:56160000-56200000", mods = "5mC", gtf_file = gtf)
```

![circos](docs/assets/circos.webp)

When the data is aggregate signal rather than per-read calls, `plot_circos_bigwig()` stacks one ring per bigWig inside a per-gene-coloured annotation ring. The classic use case is strand-specific coverage over the mitochondrial genome: pass the four strand bigwigs with forward tracks in blue and reverse in red, and the first file becomes the outermost ring with bars anchored at each ring's inner edge and growing outward (away from the centre) while later files stack inward.

```r
plot_circos_bigwig(c(nc_fwd, nc_rev, treat_fwd, treat_rev),
  region = "chrM:1-16299",
  bw_labels = c("NC fwd", "NC rev", "Treat1 fwd", "Treat1 rev"),
  bw_colors = c("#3B6FB6", "#D64550", "#3B6FB6", "#D64550"),
  gtf_file = mm10_gtf)
```

Track labels stack down the centre of the circle in the track colours by default (`bw_label_pos = "center"`; the row pitch scales with the label size, so a bigger `base_size` spaces the rows instead of letting them collide, and a stack too deep for the disc shrinks the font down to a legibility floor); `bw_label_pos = "radial"` moves them into each ring's own free channel at the region start angle instead, `"none"` drops them, and `bw_label_colors` decouples label colour from track colour. Every label is drawn inside a channel that holds no graphics — the `ring_gap` after its ring, the `gene_ring_gap` for the outermost ring, the `bed_ring_gap` for the BED label — so text never sits on a ring: a deep channel stacks the range text under the label, a shallow one puts them side by side, and a tighter one shrinks them (below 60 percent the label is parked outside the stack instead, and the radial limit grows to hold it). Range text quotes the ring's scaled window, so `ylim = c(0, 1)` reads `[0-1]` rather than the data maximum the ring was scaled from. Gene names stay horizontal and upright outside the ring, each docked at the smallest radius where its whole text box clears the figure: horizontal text near the 3 and 9 o'clock spokes is pushed outward by half its width (a leader tick ties it back to the gene block, stopping short of the glyphs), while labels near the top and bottom sit close to the ring. Rings normalise to their own maximum so each fills its width, which makes shape comparisons easy but hides absolute differences; `y_scale = "fixed"` rescales every ring by the global maximum instead, and `ylim` caps or windows scores before either (a length-1 value caps at `c(0, ylim)`, `c(0, 1)` is an authoritative window). For smoother rings switch `ring_type` to `"line"`, and when a track is finer than the plot needs, `binSize` re-aggregates it in bases. The geometry is fully exposed: `inner_radius` anchors the innermost ring, `ring_width` is how far bars may grow outward from each ring's inner edge, and `ring_gap` separates consecutive rings, so a dense stack can be spread with `ring_gap = 0.8` without touching the data. `bw_order` lists ring labels in display order (first = outermost), `show_ylim` (default TRUE) prints each ring's visible y-range as `[low-high]`, and `back_color`/`back_alpha` shade each signal ring's band (off by default): `back_color = TRUE` tints every ring in its own track colour, a single colour tints them all, and a vector gives one colour per ring (recycled in display order, or matched by name against `bw_labels`), and `base_size` scales all text. A ring's geometry is set with `ring_type`/`ring_alpha`/`ring_linewidth`, and the gene ring with `gene_name`/`gene_ring_show`/`gene_ring_color`/`gene_ring_palette`. Gene fills come from `gene_ring_palette` per gene (or a single `gene_ring_color`), genes narrower than 1.5 percent of the region skip their labels to keep a 37-gene mito genome readable, and UCSC `chrM` coordinates pick up Ensembl `MT` records automatically. Region strings should use the true chromosome span, because bigWig headers can over-declare mito lengths and a query running past the data silently drops to coarser zoom bins.

Motif sites marked in a BED file get their own ring innermost, inside every signal ring, which is how a Dam/GATC experiment reads at a glance — the amber ticks sit under the signal and show where the enzyme could act:

```r
plot_circos_bigwig(c(treat_fwd, treat_rev),
  region = "chrM:1-16299",
  bw_labels = c("GATC fwd", "GATC rev"),
  gtf_file = mm10_gtf,
  bed_files = "mm10_chrM_GATC_locate.bed", bed_labels = "GATC")
```

`bed_files` takes one or more BED files; `bed_ring_width`/`bed_ring_gap` place the ring relative to `inner_radius`, and `bed_ring_bg` (default light grey) is the band the ticks sit on (`NULL` draws ticks only). `bed_colors` sets the tick colour per file (default amber), and the `bed_labels` join the radial label slot when `bw_label_pos = "radial"`; `bed_order` reorders lanes and `bed_linewidth` sets the tick outline. Intervals narrower than 0.4 percent of the region — every 3 bp `GATC` site on a 16 kb mito genome — are widened about their midpoint to a visible tick, so single sites never drop below one pixel, while wider intervals (peaks, callable regions) keep their true extent. `show_bed = FALSE` suppresses the ring.

Directional motif sites on a linear axis (e.g. CTCF) are drawn by
`plot_motif()` — `+` points right, `-` points left, and by default the two
strands split into separate rows:

```r
plot_motif("ctcf_motifs.bed6", region = "chr19:56170000-56200000",
           motif_labels = "CTCF", motif_strand = "both",
           motif_colors = c("+" = "#E41A1C", "-" = "#377EB8"))
```

## QC plots

QC functions take the per-call data.frame from any reader and return plain
ggplot objects, so checks are assembled into composite figures with
`arrange_plots()` (a patchwork wrapper taking `ncol`/`nrow`/`design`/
`widths`/`heights`) rather than inspected one by one. The composition-side
checks — calls per chromosome (`plot_mod_frequency`), probability density
per mod (`plot_mod_density`), call-class composition
(`plot_mod_composition`), mod co-occurrence within reads
(`plot_cooccurrence`):

```r
md <- read_mod_bam(bam, chroms = "chr19", max_reads = 4000, verbose = FALSE)

p1 <- plot_mod_frequency(md, top_n = 8)
p2 <- plot_mod_density(md)
p3 <- plot_mod_composition(md)
p4 <- plot_cooccurrence(md)
qc_comp <- arrange_plots(list(p1, p2, p3, p4), ncol = 2)
```

![qc-panel-composition](docs/assets/qc-panel-composition.webp)

The genomic-side checks — genome-wide fraction landscape
(`plot_mod_landscape`, `bin_width` bins), fraction along a region with a
loess trend (`plot_genome_track`), and calls along a normalized read axis
(`plot_metagene`):

```r
g1 <- plot_mod_landscape(md, bin_width = 1e5)
g2 <- plot_genome_track(md, "chr19", 56172382, 56187168)
g3 <- plot_metagene(md, n_bins = 50)
qc_gen <- arrange_plots(list(g1, g2, g3), ncol = 2)
```

![qc-panel-genomic](docs/assets/qc-panel-genomic.webp)

`plot_summary_composite()` builds the same two composites in one call and
writes them as PDFs (`QC_composition.pdf`, `QC_genomic.pdf` in
`output_dir`; pass `chrom`/`bin_width` through for the genomic side):

```r
plot_summary_composite(md, type = "composition", output_dir = "qc")
plot_summary_composite(md, type = "genomic",    output_dir = "qc")
```

![qc-summary-composition](docs/assets/qc-summary-composition.webp)

![qc-summary-genomic](docs/assets/qc-summary-genomic.webp)

### Multi-sample QC and themes

`combine_mod_data()` stacks several per-call data.frames into one with a
`sample` factor column (named arguments name the samples; positional frames
become Sample1..SampleN). The BAM readers accept the vector directly too:
`read_mod_bam(c(NC = "nc.bam", Treat1 = "t1.bam", Treat2 = "t2.bam"))`
returns the same stacked frame (named paths name the samples; bare paths use
the file basename), so `combine_mod_data()` is only needed to merge frames
from different readers. Every QC plot function switches to per-sample
comparison when that column carries more than one level: frequency bars
dodge/stack/facet per sample, density overlays one density per sample,
landscape/genome-track/metagene draw one coloured line per sample, and
co-occurrence bars sit side by side with per-sample fractions. Sample colours
map BY NAME via `sample_colors` (default `palette_colors("Set1", n)`), and
every QC function takes `theme = "classic"` (framed panels) with `bw`,
`minimal`, `dark`, `void`, … accepted as well:

```r
comb <- combine_mod_data(
  NC     = read_mod_bam(bam_nc,     max_reads = 4000, verbose = FALSE),
  Treat1 = read_mod_bam(bam_treat1, max_reads = 4000, verbose = FALSE),
  Treat2 = read_mod_bam(bam_treat2, max_reads = 4000, verbose = FALSE)
)

plot_mod_frequency(comb, sample = "facet")              # one panel per sample
plot_mod_density(comb)                                   # overlaid densities
plot_mod_landscape(comb, bin_width = 2e6)                # per-sample lines
plot_cooccurrence(comb)                                  # dodged per sample
plot_mod_density(comb, theme = "bw")                    # switch theme
```

## Gene-body metagene — `plot_metagene_genes()` / `plot_metagene_heatmap()`

Aggregates calls over gene bodies scaled to [0,1] with fixed-bp flanks;
bin assignment runs in C (`C_metagene_bins`), minus-strand genes are flipped
so the 5' flank always sits left. Bins below `min_reads` carry `NA`
fractions. X is relative: upstream [−1,0), body [0,1], downstream (1,2],
with breaks at the TSS/TES.

```r
rna_md <- read_rna_bam("UHRR_barcode02_reads.bam", chroms = "chr20",
                       max_reads = 30000, verbose = FALSE)
genes <- load_gtf_genes(gtf, "chr20", 10200000, 10400000)
p <- plot_metagene_genes(rna_md, genes, chrom = "chr20", mod = "m6A")
```

![metagene-genes](docs/assets/metagene-genes.webp)

`genes` is the `load_gtf_genes()` list or a data.frame with
`chrom/start/end/strand`; `upstream`/`downstream` (2000 bp each), `n_bins`
(40), `flank_bins` (20), `min_reads`, ribbon `alpha`/`linewidth`.

The per-gene heatmap companion keeps one tile row per gene instead
of averaging them all away: `plot_metagene_heatmap()` bins every gene
separately in C (`C_metagene_bins_matrix`, the per-gene sibling of the
aggregating counter), draws the pooled mean profile on top, and orders
rows by hierarchical clustering of the pooled fractions (NA rows follow in
genomic order). Samples arrive as a named list or a named vector of
`.modcalls` directories and render as side-by-side facets sharing one row
order.

```r
p <- plot_metagene_heatmap(md, genes = genes, chrom = "chr20", mod = "m6A")
p <- plot_metagene_heatmap(c(NC = nc_dir, PTFE = ptfe_dir),   # .modcalls dirs
                           gtf_file = gtf, chrom = "chr8", mod = "5mC",
                           cluster_rows = TRUE, max_rows = 2000L)
```

Rows cap at `max_rows` (2000) before clustering because `dist()` is
O(n²); for more than ~1000 genes prefer a PNG output over PDF. Gene names
label the rows up to `gene_label_max` (60). The CLI mode wraps it over
`.modcalls` directories:

```bash
Rscript ggMod.R metagene nc_dir,ptfe_dir --gtf mm10.gtf.gz --chrom chr8 \
  --mods 5mC --output metagene.pdf
```

## Composable layer API

`plot_locus()` is a fixed layout; the layer API builds custom figures.
`custom_mod_plot(mod_data, chrom, start, end)` returns a bare ggplot with
read segments and mod marks already drawn, then you add layers with `+`:

```r
genes <- load_gtf_genes(gtf, "chr19", 56172382, 56187168)
p <- custom_mod_plot(md, "chr19", 56172382, 56187168) +
  layer_gene_model(genes, y_position = -2) +
  theme_nanopre()
```

![layers-custom](docs/assets/layers-custom.webp)

| Layer | Data contract | Draws |
|---|---|---|
| `layer_read_segments(data)` | `prepare_per_read_data()$reads` (`id,start,end,ypos,yplot`) | read backbones |
| `layer_mod_marks(data)` | `prepare_per_read_data()$mods` (`read_id,pos,call,mod_name,probability,yplot`) | per-call marks; `color_by = "mod"/"sample"` |
| `layer_frequency_track(data)` | `create_frequency_data()` bins | raw frequency line |
| `layer_smoothed_frequency(smooth_data)` | `slide_window()` output | smoothed fraction line |
| `layer_smoothed_heatmap(smooth_data, y_base, y_top)` | smoothed per-sample grid | fraction heatmap |
| `layer_raw_probability(data)` | per-call frame with `probability` | probability tile gradient |
| `layer_coverage(coverage_data)` | `calculate_bam_coverage()` output | coverage bar |
| `layer_gene_model(gene_data)` | `load_gtf_genes()` list | the genome browser gene model (same engine as `panel_genes`) |
| `layer_mod_link(link_data)` | `build_mod_space_link_data()` | genomic↔mod-space ticks |
| `layer_bed_annotations(bed_data)` | `read_bed_annotations()` | BED blocks in genomic coordinates |

`prepare_per_read_data(mod_data, chrom, start, end, max_reads)` runs the
read packing in one C call and returns `list(reads, mods, n_reads,
n_rows)`; `panel_reads()`, `panel_smooth()`, `panel_genes()`,
`panel_coverage()`, `panel_mod_link()`, `panel_raw_prob()` are the
pre-built panels `plot_locus()` itself uses, also composable.
Themes: `theme_nanopre()`, `theme_track()`, `theme_chrom()` (all via
`theme_ggmod(type =)`); save with `save_plot(p, file)` which reads the
attached width/height attributes.

## Output file formats

- **`.modcalls`** — bgzip+tabix directory of per-call TSVs
  (`chrN.tsv.gz` + `.tbi`), written by `write_modcalls()`.
- **`.modpos`** — same layout for per-position aggregates
  (`write_modpos()`); columns `chr, pos, mod_name, n_modified,
  n_canonical, n_total, meth_frac`.
- **segmeth TSV** — the `run_segmeth()` frame as written by
  `write_segmeth()`: `seg_*` keys plus `<sample>_<mod>_meth_calls`,
  `_unmeth_calls`, `_no_calls`, `_readcount`, `_methfrac` per sample×mod.
- **bedMethyl** — `chrom start end mod_name n_valid n_mod meth_frac`
  (1-based, inclusive); `write_wgmeth(format = "bedmethyl")`.
- **DSS** — `chr pos N X` per site; `write_wgmeth(format = "dss")`.

## Plot semantics

- **Dual thresholds.** `probability >= meth_thresh` → modified;
  `probability <= 1 - can_thresh` → canonical; between → ambiguous.
  Ambiguous calls are drawn as small gray dots in the reads panel
  (`show_ambiguous = TRUE` by default, `--no-ambiguous` to hide) and are
  always excluded from smoothed statistics, mod-space layout and masking;
  readers drop them unless called with `keep_ambiguous = TRUE`.
  Defaults 0.8/0.8. `auto_threshold()` estimates both from the score
  distribution.
- **Circular signal rings.** `plot_circos_bigwig()` stacks one ring per
  bigWig, bars growing outward from each ring's inner edge, and scales each
  ring to its own maximum unless `y_scale = "fixed"` imposes the global
  one; `ylim` clamps beforehand. A `bed_files` ring of motif ticks sits
  innermost, inside the signal stack. UCSC `chrM` queries resolve Ensembl
  `MT` GTF records automatically.
- **Mod-space.** Genomic coordinates compress to the dense rank of called
  positions; the link panel maps between the two axes. Mod-space positions
  beyond `max_ticks` are thinned by a constant stride
  (`auto_mod_space` → `subsample_mod_space`).
- **Read packing.** Reads are interval-packed in C: a read lands on the
  first row whose last read ends before it starts; row count drives the
  auto plot height.
- **Smoothing.** Windowed mean of ±1 call codes over mod-space positions,
  five window functions, auto window size; positions below `mask_cutoff`
  reads are masked to `NA` (not zero) unless `nomask = TRUE`.
- **Segmeth counting is per-call, not per-read.** Each modification call
  counts only in the interval containing its genomic position; reads still
  overlap-assign to every interval they span. Breaking this inflates
  counts ~N×.
- **Coordinates are genomic everywhere.** Layers that draw in
  region-relative coordinates are converted back before plotting; mixing
  the two once expanded a locus x-scale to full-chromosome length.
- **Gene models.** browser-style — continuous backbone, directional arrows,
  thick CDS rectangles, thin UTRs (UTR = exon \ CDS). Spans come from the
  GTF `gene`/`transcript` records, not from the exons visible in the
  window: a gene clipped at a view edge keeps its backbone running to the
  edge and its label clamped inside, exactly like a genome browser.
  `arrow_size` scales the strand chevrons overall (height, depth and —
  for the hollow default — stroke width), and `plot_locus()` and
  `plot_bigwig()` expose the same gene-model styling parameters.
- **Legends sit at the bottom** of the whole figure, never hidden.
  Modified marks are filled, canonical marks same-size hollow.
- **Themes** blank `axis.line` so `panel.border` frames every panel
  (`theme_classic` would otherwise draw a conflicting y-axis line).

## Performance

The C batch architecture keeps R out of inner loops. Measured on the MCF7
chr19 test BAM (2,776 reads, 612,273 calls): `read_mod_bam()` 2.4 s,
`write_wgmeth()` over the same BAM (61,645 bedMethyl rows at
`min_coverage = 3`) 1.6 s, a single-sample `plot_locus()` with GTF gene
model (48 reads, 7,336 marks, 29 packed rows) 0.5 s. A ~300 MB gz modkit
extract file streams in C at 10.8 s for the first region query and 0.11 s
afterwards (per file+region cache). bigWig decode is a direct binary parse
with no rtracklayer round-trip.

## Command-line interface

Every function above is reachable from the CLI,
`Rscript ggMod.R [subcommand]`, with four modes — default locus
(`plot_locus`), `segmeth`, `wgmeth` and `bigwig`. Flags map 1:1 onto
function parameters in kebab-case (`--smooth-window-size` ↔
`smooth_window_size`; the two camelCase exceptions are `--bedMethyl` and
`--extractCalls`). See `Rscript ggMod.R --help` and
[docs/cli-reference.md](docs/cli-reference.md) for the full flag tables.

## Web interface

The Shiny app bundled inside the package drives the installed ggMod library
in-process, with no CLI round-trips or subprocesses, so parameter changes
re-render in a couple of seconds. It covers the four everyday modes: locus,
bigwig, segmeth and QC. The workbench layout is a top bar for region and
execution, a plot canvas, a collapsible inspector for per-mode parameters,
and a console that live-generates the equivalent R call, so anything you
build in the browser can be copied into a script.

After installing ggMod, start it with one call, no source checkout needed:

```r
ggMod::run_webui()         # serves on port 8790 and opens the browser
```

In RStudio the app is also one click away under Addins → Start ggMod WebUI.
The interface ships inside the package (`inst/webui/` in a source checkout),
and `shiny` and `DT` are app dependencies, checked at launch with an
install hint when missing. If port 8790 is already taken the launcher walks
forward to the next free port; `GG_MOD_WEBUI_PORT` and `GG_MOD_WEBUI_HOST`
override the defaults, and `run_webui(host =, port =, launch.browser =)`
covers the rest (over SSH, forward the port first, e.g.
`ssh -L 8790:localhost:8790`, and open the URL in your own browser). From a
source checkout the same app also runs via `Rscript inst/webui/app.R`,
`shiny::runApp("inst/webui")`, or by opening `inst/webui/app.R` in RStudio
and pressing Run App. The app loads the installed ggMod, so reinstall the
package before testing R changes against it.

## Development

```sh
R CMD INSTALL .                # required after C changes (load_all won't recompile)
Rscript -e 'devtools::load_all(); testthat::test_dir("tests/testthat/")'
Rscript tests/run_test.R       # declarative driver over test/ data → output/
Rscript docs/regenerate_assets.R   # rebuild every figure in this README
```

Layout:

```
R/          44 modules: const, io-*, mod-*, proc-*, calc-*, pl-*, xfm-*, cli
src/        21 C files + 3 headers (Rinternals/.Call, zlib only)
            modparse transform pack aggregate bigwig gtf extract cigar ...
man/        roxygenized .Rd pages
tests/      testthat suite + run_test.R driver
docs/       this README's figures (regenerate_assets.R) + deeper guides
test/       ~42 GB gitignored fixture data (human GRCh38, mouse mm10)
```

Adding a C function touches three files: the implementation (PROTECT
everything; `Rf_error()` for fatal), registration in `src/init.c`, and the
R wrapper in `R/RcppExports.R`. New mods must be registered in
`R/const.R`'s unified registry — unregistered codes are silently dropped
on the C path. `NAMESPACE` is maintained by hand: new exports need both the
roxygen `@export` and the `export()` line.

## License

MIT
