# Input data and readers

One reader call per input chemistry turns files into one shared per-call table
(`read_id`, `chr`, `pos`, `strand`, `mod_name`, `probability`, `call`); every
plot and every analysis in this package consumes that table. This page lists
the supported formats, shows each reader's return shape on the curated data,
and documents the classification, motif and mod-space machinery shared by all
of them. The input files needed per workflow mode are tabulated in [data
requirements](data-requirements.md); classification semantics live in [plot
semantics](formats-semantics.md#plot-semantics).

## Which reader for your file

| You have | Use | Returns |
|---|---|---|
| ONT basecalls with `MM`/`ML` tags (dorado/guppy) | `read_mod_bam()` | per-call data.frame |
| RNA-modification ONT BAMs | `read_rna_bam()` | per-call data.frame (RNA names, optional exon filter) |
| WGBS / EM-seq BAMs (C/T substitutions) | `read_ct_bam()` | per-call data.frame |
| A-to-G conversion BAMs (6mA) | `read_ag_bam()` | per-call data.frame |
| `ont-modkit pileup` bedMethyl | `read_bedmethyl()` | per-position data.frame |
| `ont-modkit extract` per-read calls | `read_modkit_extract()` | list of `reads` + `meth` |
| A `.modcalls`/`.modpos` cache directory | `read_modcalls()` / `read_modpos()`, or `modcalls_dir =` | per-call / per-position |
| GTF/GFF gene models | `load_gtf_genes()` | gene list with exon/CDS tables |
| BED3+ track | `read_bed_annotations()` | labelled interval frame |
| bigWig signal | `read_bigwig()` | binned signal frame |
| VCF variants | pass `vcf_file =` to `plot_locus()` | variant strip in the figure |
| UCSC cytoBand | pass `cytoband_file =` | ideogram chromosome axis |

## Input formats

### Modification names and registry

Every reader and plot shares one registry (`const.R`) keyed by the SAM/MM
mod-code token; you select types with display names via `mods =`. The names
are case-sensitive canonical tokens in the readers; `plot_locus()` additionally
resolves them case-insensitively and accepts raw SAM codes (`"m"`, `"a"`,
`"21839"`) and synonyms (`"Inosine"`, `"pseU"`, `"m6A"`). So `mods = "6mA"`,
`"6ma"`, `"a"` and `"m6A"` all resolve, and an unknown name warns with the
valid list instead of silently plotting nothing:

- DNA: `5mC 5hmC 5fC 5caC 5hmU 5fU 5caU 6mA 8oxoG Xao 4mC Inosine pseU 2OmeC 2OmeA 2OmeG 2OmeU`
- RNA (`RNA_mode = TRUE`; ambiguous letter codes flip meaning): `m6A m5C Inosine pseU 2OmeC 2OmeA 2OmeG 2OmeU`

The single-letter codes `a`/`m` are DNA/RNA-shared: `A+a` is 6mA in DNA but
m6A in RNA, `C+m` is 5mC in DNA but m5C in RNA; `RNA_mode` decides which name
you see. Numeric ChEBI codes (`21839` = 4mC, `17596` = Inosine, `17802` =
pseU, `19228`/`69426`/`19229`/`19227` = 2OmeC/A/G/U) are unambiguous. In RNA
mode the smoothed panel is off by default: RNA modifications are discrete
sites, so per-read marks draw directly and a smoothed frequency curve would
be misleading. DNA plots keep the curve; pass `show_meth_smooth = TRUE` to
force it back on in RNA mode.

The full registry table (MM token, ChEBI id, reference base), the
dual-threshold call classification and what the locus "marks" counter includes
are documented in [modifications.md](modifications.md).

### DNA modification BAMs (MM/ML tags)

Dorado/guppy basecalls carry two tags. `MM` lists per-strand modification
deltas relative to the canonical base (e.g. `C+m` = 5mC on C); `ML` carries
the per-call probability scaled 0–255. Both are parsed in C (`modparse.c`) in
one pass per chunk, and calls are classified immediately (see [plot
semantics](formats-semantics.md#plot-semantics)), so the returned data.frame
already has its `call` column. `mods = c("5mC", "5hmC")` filters by
modification type through the unified registry. Unregistered codes are
silently dropped on the C path, so new mod types must be registered in
`const.R` first.

### RNA modification BAMs

Same MM/ML format, different naming: `A+a` becomes `m6A` (not `6mA`), `C+m`
becomes `m5C`, plus `Inosine`, `pseU`, `2OmeC`. `RNA_mode = TRUE` (or simply
`read_rna_bam()`) switches naming and colours, and enables exon-only
filtering via `gtf_file`: RNA reads align across introns, so calls inside
introns are dropped before plotting.

### C/T substitution BAMs (WGBS / EM-seq)

Bisulfite/EM-seq alignments have no MM/ML tags; the reader reconstructs
methylation states from substitutions instead. Cytosines are located on the
**reference**: the read position must align to a reference C with a reference
G immediately 3' of it (the MD tag is decoded against the CIGAR). The query
base then gives the state: T = canonical, C = modified. Reads without an MD
tag are skipped. `read_ct_bam()` applies `min_qual` base-quality filtering.

### A/G substitution BAMs (6mA)

A-to-G conversion libraries (e.g. `hisat2 --base-change A,G`) read 6mA the
way bisulfite reads 5mC: a modified adenine is not converted (`A` =
modified), an unmodified one is (`G` = canonical). Adenines are located on
the **reference** from the MD tag decoded against the CIGAR; the query base
at the adenine gives the state. There is no CpG-style dinucleotide
requirement — every reference `A` is a candidate site.

A non-directional library puts both molecule classes in one BAM, so the
class is decided per read from the direction its conversions run: a forward
molecule carries its adenine at the reference `A` (`A`/`G`), a reverse
molecule at the reference `T` (`T`/`C`). Calls are always reported as `6mA`
with the called adenine's strand (`+` at reference `A`, `-` at reference
`T`), so a one-strand `..._forward` / `..._reverse` file contributes only its
own strand. Reads without an MD tag are skipped; `read_ag_bam()` applies
`min_qual` base-quality filtering.

### modkit bedMethyl (pileup)

`ont-modkit pileup` output (`.bedMethyl.gz`) holds per-position aggregate
counts — no per-read data. The reads/mod-link/raw-probability panels are
therefore impossible from this input, while smooth, coverage and gene panels
render normally. `read_bedmethyl()` streams the file in C and caches region
queries.

`plot_locus()` sums counts for the same site before applying its site-rank
smoother. `smooth_window_size` is a kernel length in sites on every input
path, and `smooth_func` selects the kernel. For optional genomic binning use
`smooth_bin_size` (bp, default 1); counts are pooled before calculating the
fraction. Both the line and `meth_smooth_csv` use these smoothed values.
Pileup's valid coverage includes other modifications and implicit canonical
bases. Its probabilities, implicit-call flags and read MAPQ values are no
longer available, so ggMod cannot reapply read-level filters to the aggregate.

### modkit extract calls

`ont-modkit extract` per-read output (`.txt.gz`, ~300 MB per sample
uncompressed) carries true alignment spans plus per-read calls. It is a
complete read-level source on its own, or pairs 1:1 with `--bedMethyl` files
so the reads panel comes from extract while smooth/coverage tracks stay on
pileup coordinates. Streamed in C (`C_scan_extract_file`), never
`readLines()`.

`extract calls` records the winning state and its probability, not every
modification's probability. A confident canonical C supports both 5mC and
5hmC as negative calls; a confident 5mC winner is also negative evidence for
5hmC, and vice versa. Counts for a modification therefore do not depend on
which other modifications were requested. Negative calls carry
`1 - call_prob` as a probability upper bound and are not reclassified as
exact probabilities. Explicit-call plots exclude `inferred = true` rows,
matching the BAM path; pileup retains those implicit canonical counts. Exact
BAM probabilities and read-level filters cannot all be recovered from
winning-call extract output.

### Annotation inputs

GTF/GFF (gene models, tabix-indexed), BED3+ (interval tracks, highlights),
bigWig (signal tracks, decoded natively by `bigwig.c`, no rtracklayer), VCF
(variant highlighting, per-sample or shared), and UCSC `cytoBand.txt.gz`
(ideogram chromosome axis, a few KB per assembly from
`hgdownload.soe.ucsc.edu/goldenPath/<assembly>/database/`). Chromosome-name
mismatches such as `8` vs `chr8` are reconciled automatically against the
file's own sequence list.

## Reading modification data

Read-level readers return the shared per-call data.frame;
`read_bedmethyl()` returns per-position aggregates; `read_modkit_extract()`
returns a locus list with reads and calls. The examples below show each
return shape.

Run from the repository root after `source("docs/example-data.R")` to define
these local paths and shared variables (see [curated test
data](test-data.md)). Generic `sample*.bam` and other unmatched filenames
require your own data.

```r
library(ggMod)

bam <- "test/human/ont_dorado/barcode13_dorado_2.1.2_5mC_5hmC_6mA_hg38_chr2_13_17_sort.bam"   # ONT MM/ML BAM
md <- read_mod_bam(bam, region = "chr17:31278000-31338000",
                   mods = "5mC", verbose = FALSE)
```

```text
                              read_id   chr      pos strand mod_code mod_name
 467394c1-2758-434d-bcce-d77899819035 chr17 31279471      -        m      5mC
 467394c1-2758-434d-bcce-d77899819035 chr17 31279458      -        m      5mC
 467394c1-2758-434d-bcce-d77899819035 chr17 31279371      -        m      5mC
 probability read_pos      call
  0.99414062    10135  modified
  0.05273438    10122 canonical
  0.06445312    10034 canonical
```

`region` selects overlapping alignments for scanning; returned calls may
extend beyond the requested interval because full reads are parsed. Subset
`pos` when exporting an exact window. Plotting functions clip their displayed
data.

`read_mod_bam()` scans the BAM in chunks (`Rsamtools::scanBam`), converts
`seq` to character, and hands each chunk to one C call that parses MM/ML,
classifies with the dual threshold, filters by `mods`/`duplex`, and maps read
coordinates to genomic coordinates through the CIGAR — the same batch pattern
used everywhere in the package.

| Argument | Default | Meaning / implementation |
|---|---|---|
| `bam_path` | (none) | BAM file path (`.bai`/`.csi` index required) |
| `chroms` | `NULL` | Restrict to these chromosomes (passed to `ScanBamParam`; `NULL` = all) |
| `region` | `NULL` | One or more `chr:start-end` windows (comma-separated in one string or a character vector; thousands separators tolerated) bounding an indexed `bamWhich` scan — the light way to read gene-sized windows out of a large BAM. Disjoint windows stay separate (calls between two windows on one chromosome are not read); overlapping windows collapse. Takes precedence over `chroms` on a chromosome listed in both. Reads spanning the window edge keep their out-of-window calls (BAM queries are read-granular). |
| `max_reads` | `NULL` | Stop after this many reads, quick exploration on deep BAMs |
| `ct_bam` | `FALSE` | Parse as C/T substitution data (no MM/ML needed) |
| `mods` | `NULL` | Keep only these modification types (`NULL` = all found) |
| `meth_thresh` | `0.8` | Probability ≥ threshold → `modified` (classification in C) |
| `can_thresh` | `0.8` | Probability ≤ `1 - can_thresh` → `canonical` |
| `keep_ambiguous` | `FALSE` | Keep calls between the two thresholds as `ambiguous` |
| `duplex` | `"all"` | Dorado `dx` tag selection: `"duplex"` (dx == 1) or `"simplex"` |
| `verbose` | `TRUE` | Progress messages |

`read_rna_bam()` takes the same arguments plus `gtf_file` and `Exon_filter =
TRUE` (keep only exon calls), and renames mods to RNA conventions:

```r
rna <- read_rna_bam("sample1_rna.bam", chroms = "chr20",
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
ct <- read_ct_bam("sample1_emseq.bam", chroms = "chr12",
                  max_reads = 1000, verbose = FALSE)
```

`read_ag_bam()` reads A/G substitution BAMs the same way (returns `6mA`
calls):

```r
ag <- read_ag_bam("sample1_6mA_AtoG_forward.bam", chroms = "chrM",
                  max_reads = 1000, verbose = FALSE)
```

```text
cols: read_id, chr, pos, strand, mod_code, mod_name, probability, read_pos, call

                                   read_id  chr pos strand mod_code mod_name
1 LH00543:223:22KHV3LT4:8:1102:50913:12346 chrM   2      +        a      6mA
2 LH00543:223:22KHV3LT4:8:1102:50913:12346 chrM   5      +        a      6mA
3 LH00543:223:22KHV3LT4:8:1102:50913:12346 chrM   7      +        a      6mA
   probability read_pos      call
1 2.505936e-08        3 canonical
2 2.505936e-08        6 canonical
3 2.505936e-08        8 canonical
```

### modkit text inputs

```r
pileup <- read_bedmethyl("sample1_pileup.bedMethyl.gz",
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
ext <- read_modkit_extract("sample1_extract.txt.gz",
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
y <- read_modcalls("output/example.modcalls", "chr17", 31278000, 31280000)
```

The `.modcalls` directory is also a first-class input to `plot_locus()`: pass
the directory path as `modcalls_dir` instead of `bam_files` and the plot
re-renders from the stored calls without touching the BAM; thresholds and
aesthetics can be re-tuned at plot speed. The same directory the WebUI leaves
under `output/webui_cache/` works the same way:

```r
# first run: extract from BAM once
md <- read_mod_bam(bam, region = "chr17:31278000-31338000", mods = "5mC")
write_modcalls(md, "output/ont.modcalls")
# later runs: re-plot from the extraction, no BAM needed
plot_locus(modcalls_dir = "output/ont.modcalls", region = "chr17:31278000-31338000")
```

```text
   chr                              read_id      pos mod_name      call
 chr17 15cb68ee-d32f-488f-8cca-f2bc6818d652 31278000      5mC canonical
 chr17 fc39e939-813b-4fdd-8e6e-390e8f56b733 31278000      5mC canonical
 chr17 af491386-cfc7-478e-b7f8-2538a193a4f8 31278000      5mC canonical
 probability read_pos strand
  0.16992188     3226      -
  0.14648438     3164      -
  0.04882812     2236      -
```

`summarize_mod_positions()` aggregates per genomic position (optionally in
`bin_width` bins). Its `n_mod` counts modified calls, `n_calls` counts input
calls, and `mod_fraction = n_calls / total_calls` is the share of calls
assigned to that modification type across types at the site. It is not
methylation frequency. Before `write_modpos()`, set `meth_frac` explicitly as
below (using calls without ambiguous states); the writer's legacy fallback
otherwise copies `mod_fraction`. `read_modpos()` then returns the stored
per-position columns:

```r
mp <- summarize_mod_positions(md, bin_width = NULL)
mp$meth_frac <- with(mp, ifelse(n_calls > 0, n_mod / n_calls, NA_real_))
write_modpos(mp, "output/example.modpos")
read_modpos("output/example.modpos", "chr17", 31278000, 31280000)
```

```text
   chr      pos mod_name n_modified n_canonical n_total meth_frac
 chr17 31278000      5mC          0           4       4         0
 chr17 31278002      5mC          0           2       2         0
 chr17 31278003      5mC          0           5       5         0
```

### Annotation readers

`load_gtf_genes()` returns one entry per gene with exon/CDS tables and the
transcript list (used by every gene track):

```r
genes <- load_gtf_genes("test/human/gtf/Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz",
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
(e.g. `c("protein_coding", "lncRNA")`), and `exclude_genes` drops name/id
regex matches entirely (e.g. `"^Gm[0-9]+$"` for the mouse predicted genes
biotype filtering can't catch). `read_bed_annotations()` loads a BED3+ track
into a labelled frame (`chrom, start, end, label, strand, color`),
`read_bigwig()` decodes a region natively:

```r
read_bed_annotations("test/mouse/bed/GSE242515_H3K4me3_RS2_peaks.bed", "chr1", 4400000, 4700000)
read_bigwig(mouse_bw[1], "chr8", 85000000, 86000000, bins = 5)
```

```text
    start      end    score
 85000000 85200000 7.100716
 85200000 85400000 5.943580
 85400000 85600000 6.403778
 85600000 85800000 2.212797
 85800000 86000000 4.413465
```

## Call classification, thresholds and motifs

The dual-threshold scheme is the package-wide contract. The standalone
`classify_calls`, `auto_threshold`, `filter_by_read` and `check_motif` helpers
are internal functions, so advanced examples below use `ggMod:::` explicitly.
They are not stable public APIs; readers and `plot_locus()` normally apply
the corresponding operations through their public parameters.

```r
d <- data.frame(probability = c(0.05, 0.5, 0.82, 0.93, 0.19))
ggMod:::classify_calls(d, meth_thresh = 0.8, can_thresh = 0.8)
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
kernel-density antimode between the canonical and modified probability peaks
(`method = "density"`), or a quantile heuristic; `min_sep` keeps the two
thresholds from collapsing onto each other:

```r
ggMod:::auto_threshold(md$probability)   # on ~10k sampled calls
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
y <- ggMod:::filter_by_read(md, min_calls = 10, min_frac = 0.05, max_frac = 0.95)
```

```text
612273 calls -> 599795 calls after per-read filtering
```

### Motifs

`resolve_motif()` maps named presets and IUPAC degenerate letters;
`expand_motif()` enumerates the literal k-mers (`"DRACH"` → 18 5-mers);
`find_motif_sites()` locates motif positions in a sequence; `check_motif()`
verifies a set of genomic positions against an indexed reference FASTA (one
bulk `scanFa` call; reverse-strand positions are shifted by
`motif_size - 1`):

```r
# `ref` = path to an indexed FASTA for the assembly (not shipped with test/)
ref <- "hg38_chr17.fa"
md <- read_mod_bam(bam, region = region, mods = "5mC", verbose = FALSE)
table(ggMod:::check_motif(ref, "chr17", md$pos, "CG", is_reverse = md$strand == "-"))
```

A path or an `FaFile` both work; `scanFa` reads lazily so the `FaFile` does
not need to be `open()`ed first. IUPAC motifs accept full expansion (`"CG"`,
`"CHG"`, `"DRACH"`, …) via `expand_motif()` under the hood.

## Mod-space and smoothing transforms

Mod-space compresses genomic coordinates to the rank of *called* positions so
sparse modification landscapes fill the plot width:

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
`auto_mod_space()` returns the stride (not a thinned table, apply it with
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
canonical = −1) producing per-window fractions; this is the engine behind
`plot_locus()`'s smoothed panel, whose default `smooth_window_size = NULL`
auto-scales via `auto_smooth_window_size()` (0.0167 × the number of mod-space
positions + 18, forced even). `mask_meth_frac()` blanks low-coverage values:

```r
mask_meth_frac(c(50, 3, 0), cutoff = 20)
```

```text
[1] 50 NA NA
```

### Lower-level helpers and compatibility

`bigwig_chroms()` reads a bigWig's chromosome dictionary;
`pack_bed_annotations()` assigns non-overlapping annotation rows.
`new_modcalls()` / `new_modpos()` tag and validate tables before cache
writing. Prefer explicit `read_mod_bam()` → `write_modcalls()` →
`summarize_mod_positions()` calls to the deprecated `run_pipeline()` wrapper.
`plot_locus_dna()` and `plot_locus_rna()` are convenience wrappers;
`plot_locus(RNA_mode = ...)` exposes the shared API.
