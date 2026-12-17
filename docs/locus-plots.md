# Per-read locus plots

`plot_locus()` is the figure this package is built around: one genomic window,
one row per read, every modification call marked, and aggregate bands
(smoothed frequency, coverage) underneath on the same x axis. Use it when the
question is which reads carry what, where — split by sample, strand, haplotype
or variant allele. The generated parameter tables live in
[reference/locus.md](reference/locus.md); the curated tables at the bottom of
this page collect implementation caveats that the reference does not carry.

## Read the figure

The figure is a stack of up to nine panels over one region; only the panels
the data and switches ask for are drawn. Top to bottom:

| Panel | Shows | Reading |
|---|---|---|
| Gene model | genes from the GTF, browser style | context; a gene clipped at a view edge keeps its backbone running to the edge |
| Variant strip | VCF records above the reads (one row per sample; HP1/HP2 rows when phased) | which allele each read may carry |
| Reads | one row per read; filled marks = called modification, hollow = canonical, gray dots = ambiguous (`show_ambiguous`) | methylation per molecule; backbone colour = sample |
| Mod link | thin connectors from each called site down to the lower bands | the bridge between genomic and mod-space x axes; every connector ends on the curve point it describes |
| Raw probability | one dot per call, height = ML probability | the confidence behind each mark |
| Smoothed | per-site modified fraction, window-averaged | the methylation profile; masked low-coverage sites are `NA`, not zero |
| Mod frequency | per-site bars/spikes/heatmap | the same fraction unsmoothed |
| Coverage | CIGAR-aware depth | how much evidence backs the bands |
| Phasediff | pointwise HP1 − HP2 difference | allele-specific methylation |

One x position is the same genomic base in every panel; below the link fan
the x axis is mod space (the rank of called sites), so dense CpG stretches
get the width they deserve.

## How reads are packed

Reads are packed by an interval-packing algorithm in C (`pack.c`): they are
sorted by alignment start, then placed on the first row whose previous read
ends before the new one starts (first-fit), so overlapping reads stack without
gaps. Row 1 is the bottom row and samples stack bottom-up (sample 1 lowest).

Before packing, three opt-out-able prefilters trim the reads panel: duplicate/secondary/supplementary records are dropped (`read_flags = "primary"`), a read pair's records merge into one fragment row spanning min(start)..max(end) (`merge_mates = FALSE` draws every record on its own row), and `min_mapq` (default 0) drops low-quality alignments. `min_mods_calls` (default 0, keep every read) additionally hides reads carrying fewer modification calls than the threshold; `min_mods_calls = 1` drops zero-call backbones that would burn a packing row without carrying per-read information. With uniform short-read data (EM-seq/WGBS ~100 bp reads at even coverage) the prefilters change the texture: fragments are on average longer (a pair spans the insert) and the panel reads as irregularly stacked molecules instead of uniform horizontal stripes. Reads are NOT ordered by methylation, strand or any biological state.

The examples use the repository's test dataset (the same files the package's figures were rendered from): the ONT
dorado hereditary-cancer barcodes (`barcode13/14_..._hg38_chr2_13_17_sort.bam`,
window `chr17:31278000-31338000`) and the PacBio HG002 Revio movies
(`m84009_250920_065744_s3...` = Use1, `pb_hg002_use2...` = Use2, window
`chr19:56779437-56871371`). Other file names stand for your own data.

Run from the repository root after `source("docs/example-data.R")` to define
these local paths and shared variables (see [curated test data](test-data.md)).
Generic `sample*.bam` and other unmatched filenames require your own data.

```r
p <- plot_locus("test/human/ont_dorado/barcode13_dorado_2.1.2_5mC_5hmC_6mA_hg38_chr2_13_17_sort.bam",
                region = "chr17:31278000-31338000",
                mods = "5mC", bam_labels = "barcode13",
                gtf_file = "test/human/gtf/Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz")
save_plot(p, "locus.pdf")
```

![locus-basic](assets/locus-basic.webp)

Multiple samples stack in the reads panel and get one smoothed line each:

```r
p <- plot_locus(c(ont_b13, ont_b14), region = "chr17:31278000-31338000",
                mods = "5mC", bam_labels = c("barcode13", "barcode14"),
                bam_colors = c("#1F77B4", "#D62728"))
```

![locus-two-samples](assets/locus-two-samples.webp)

`show_canonical = TRUE` adds hollow marks for canonical calls (same size as modified marks):

```r
p <- plot_locus(bam, region = region, mods = "5mC", bam_labels = "barcode13",
                gtf_file = gtf, show_canonical = TRUE)
```

![locus-canonical](assets/locus-canonical.webp)

`show_mod_prob = TRUE` inserts the raw-probability panel (per-call dot whose colour rides a blue→red probability ramp, height = the call's ML probability, over labelled 0-1 axis ticks):

```r
p <- plot_locus(bam, region = region, mods = "5mC", bam_labels = "barcode13",
                gtf_file = gtf, show_mod_prob = TRUE)
```

![locus-rawstat](assets/locus-rawstat.webp)

`split_strand = TRUE` splits each sample into `+_`/`-_` virtual samples, reads panel and smoothed lines both double:

```r
p <- plot_locus(bam, region = region, mods = "5mC", bam_labels = "barcode13",
                gtf_file = gtf, split_strand = TRUE)
```

![locus-split-strand](assets/locus-split-strand.webp)

`show_meth_heatmap = TRUE` renders the smoothed panel as a per-sample tile heatmap instead of lines:

```r
p <- plot_locus(bam, region = region, mods = "5mC", bam_labels = "barcode13",
                gtf_file = gtf, show_meth_heatmap = TRUE)
```

![locus-heatmap](assets/locus-heatmap.webp)

`show_coverage = TRUE` adds a coverage track at the bottom of the figure: a pileup
computed from each read's **CIGAR-aligned blocks** (so a spliced RNA read covers each
of its exons, an intron stays empty, and soft-clips stop at the aligned start). It
defaults to the sample BAMs, so `coverage_bams` is only needed for separate files;
`coverage_ylim = c(min, max)` sets the depth window and `coverage_ylim_log = TRUE`
log-scales it:

```r
p <- plot_locus(bam, region = region, mods = "5mC", bam_labels = "barcode13", gtf_file = gtf,
                show_coverage = TRUE, coverage_ylim = c(0, 200))
```

![locus-coverage](assets/locus-coverage.webp)

`ref_fasta` + `motif` verify each call against the reference before plotting, here a dorado all-context 5mC model filtered to CpG (IUPAC motifs such as `"CHG"` work too, with `motif_size`). The indexed reference FASTA is user-supplied — no genome FASTA ships with the test dataset:

```r
p <- plot_locus(bam, region = region, mods = "5mC", bam_labels = "barcode13",
                ref_fasta = "hg38_chr17.fa", motif = "CG")
```

![locus-motif](assets/locus-motif.webp)

`show_phased = TRUE` splits reads by the `HP` tag into haplotype groups (scanned by `scan_phased_bam()`; `show_unphased`, `phase_labels`, `phase_colors` control the display, `show_phasediff` draws the pointwise HP1 − HP2 difference band, and `show_phaseset = TRUE` additionally keys groups on the `PS` phase-set tag so same-HP reads from different phase blocks stay apart):

```r
p <- plot_locus(use1_bam, region = "chr19:56779437-56871371", mods = "5mC",
                bam_labels = "Use1", gtf_file = gtf, show_phased = TRUE,
                show_phasediff = TRUE, phase_labels = "1:Father,2:Mother")
```

![locus-phased](assets/locus-phased.webp)

`vcf_file` annotates the reads with the variants that fall in the window: a strip
above the reads band carries one row per sample (SNV/INDEL markers by type, or
HP1/HP2 rows once `show_phased` is on). A single shared VCF is recycled across
samples; pass a vector to give every sample its own file:

```r
p <- plot_locus(use1_bam, region = "chr19:56779437-56871371", mods = "5mC",
                bam_labels = "Use1", gtf_file = gtf, vcf_file = use1_vcf)

# one VCF per sample + type filter + named shapes/palette
p <- plot_locus(c(use1_bam, use2_bam), region = "chr19:56779437-56871371",
                mods = "5mC", bam_labels = c("Use1", "Use2"),
                vcf_file = c(use1_vcf, use2_vcf),
                variant_type = c("SNV", "INDEL"),
                variant_shape = c(SNV = 17, INDEL = "inverted-triangle"),
                variant_palette = c(SNV = "#377EB8", INDEL = "#E41A1C"))
```

![variant-strip](assets/variant-strip.webp)

`variant_split = "<variant ID>"` splits reads into ref/alt virtual samples at one
recorded variant; the sawfish calls in the test data carry `VID = "."`, so
the per-sample VCF figure above is the multi-sample case. Structural-variant VCFs
(DEL/INS/DUP) are not part of the curated local data; the strip renders them the same way
when you pass one (`variant_type = "DEL"` etc.).

C/T substitution BAMs go through `ctbam_files` (EM-seq/WGBS, no MM/ML). The cytosines come from the reference (MD tag), and each read is scored on the cytosine its own strand carries, reference `C` for top-strand molecules (`C`/`T`), the complementary cytosine paired with the reference `G` for bottom-strand ones (`G`/`A`), so both strands contribute calls and an unmethylated CpG island is not read as half methylated. Scoring both strands from the reference keeps every molecule in the window: an unmethylated bottom-strand CpG contributes its own call instead of being read as permanently methylated the way a top-strand-only mapping would.

It is a flag on the sample list rather than a second list: a path that is already in `bam_files` keeps its position, label and colour, and simply gets the reference-based mapping. A path that is not in `bam_files` is appended, so the older separate-list call still works:

```r
# one of two samples is EM-seq
p <- plot_locus(bam_files = c("sample1.bam", "sample1_emseq.bam"),
                ctbam_files = "sample1_emseq.bam",
                region = region, mods = "5mC",
                bam_labels = c("sample1", "EM-seq"), gtf_file = gtf)

# the whole list is EM-seq
p <- plot_locus(ctbam_files = "sample1_emseq.bam",
                region = region, mods = "5mC",
                bam_labels = "EM-seq", gtf_file = gtf)
```

![locus-ct](assets/locus-ct.webp)

A/G substitution BAMs go through `agbam_files` (6mA, no MM/ML). Adenines come from the reference (MD tag); the state is read off the adenine the molecule carries, forward molecules at the reference `A` (`A` = 6mA, `G` = canonical) and reverse molecules at the reference `T` (`T` = 6mA, `C` = canonical), the class decided per read. There is no dinucleotide requirement -- every reference `A`/`T` is a candidate -- and calls are always reported as `6mA`, so a one-strand `..._forward` / `..._reverse` file contributes only its own strand. Same flag-on-the-sample-list handling as `ctbam_files`:

```r
p <- plot_locus(agbam_files = c("6mA_fwd.bam", "6mA_rev.bam"),
                region = "chrM:2500-3500", mods = "6mA",
                bam_labels = c("6mA fwd (A>G)", "6mA rev (T>C)"))
```

`plot_locus_6ma()` (added 26-10-13) is the one-line entry point for this
chemistry: it fills in `mods = "6mA"`, `show_meth_smooth = FALSE` (6mA is a
discrete, sparse mark) and `show_mod_prob = TRUE` (the per-call probability
panel shows the confidence behind each call), all overridable:

```r
p <- plot_locus_6ma(c("6mA_fwd.bam", "6mA_rev.bam"), "chrM:2500-3500",
                    bam_labels = c("6mA fwd (A>G)", "6mA rev (T>C)"))
```

RNA mode (`RNA_mode = TRUE`) reads via `read_rna_bam()`, m6A/m5C naming, exon-only filtering with a GTF:

```r
p <- plot_locus("sample1_rna.bam", region = "chr12:6534000-6544000",
                RNA_mode = TRUE, mods = "m6A", bam_labels = "sample1", gtf_file = gtf)
```

![locus-rna](assets/locus-rna.webp)

The RNA figure draws a CIGAR-aware coverage band (depth from the aligned blocks, exons only when a GTF is given) at the bottom by default; `RNA_coverage = FALSE` drops it and `RNA_cov_ylim = c(min, max)` sets its shared depth window (falls back to `coverage_ylim`).

modkit extract files are a complete read-level source, per-read marks come from `$meth`, read backbones from the true alignment spans in `$reads`:

```r
p <- plot_locus(extract_files = c("NC_extract.txt.gz", "Treat1_extract.txt.gz",
                                 "Treat2_extract.txt.gz"),
                region = region, mods = "5mC",
                bam_labels = c("NC", "Treat1", "Treat2"))
```

![locus-extract](assets/locus-extract.webp)

…or paired with `bedmethyl_files` so smooth/coverage tracks come from the pileup while the reads panel stays per-read (lengths must match, a single file is recycled):

```r
p <- plot_locus(extract_files = c("NC_extract.txt.gz", "Treat1_extract.txt.gz",
                                 "Treat2_extract.txt.gz"),
                bedmethyl_files = c("NC_pileup.gz", "Treat1_pileup.gz",
                                    "Treat2_pileup.gz"),
                region = region, mods = "5mC",
                bam_labels = c("NC", "Treat1", "Treat2"))
```

![locus-extract-pileup](assets/locus-extract-pileup.webp)

### `plot_locus()` parameter reference

Read-level inputs are mutually exclusive: **one** source family: BAMs (`bam_files`, with per-file `ctbam_files` / `agbam_files` conversion flags), `modcalls_dir`, or `extract_files`, plus optional `bedmethyl_files` (pairs with `extract_files`, or alone for aggregate-only plots). `region = "chr:start-end"` (1-based, inclusive).

**Input and filtering**

| Argument | Default | Meaning / implementation |
|---|---|---|
| `bam_files`, `region` | `NULL` | Indexed BAM path(s) and 1-based inclusive window; see the shared local setup above |
| `ctbam_files`, `agbam_files` | `NULL` | Per-file chemistry flags within the BAM family; C/T and A/G flags cannot select the same file |
| `modcalls_dir` | `NULL` | Cached per-read `.modcalls` directory; `modcalls` is an accepted compatibility alias |
| `extract_files`, `bedmethyl_files` | `NULL` | modkit per-read extract / aggregate pileup files; extract can pair with pileup, and pileup can run alone |
| `bam_labels`, `bam_colors` | `NULL` | Sample labels and backbone colours; defaults derive from paths and the sample palette |
| `mods` | `NULL` | Mod types to display; `NULL` = all found |
| `mod_colors` | `NULL` | Named per-modification colours, e.g. `c("5mC" = "#E69F00", "6mA" = "#0072B2")`; `NULL` = built-in palette (also colours the multi-mod read marks) |
| `meth_thresh`, `can_thresh` | `0.8` | Dual-threshold classification; calls between them are ambiguous, drawn as gray reads-panel dots when `show_ambiguous = TRUE` and never counted in statistics. A single value applies to every mod; a case-insensitive **named** vector (`c("5mC" = 0.8, "6mA" = 0.3)`) gives each modification its own bar, the C classifier then runs at the loosest value and each call is re-labelled from its probability in R |
| `Exon_filter` | `TRUE` | With `RNA_mode` + `gtf_file`, keep only calls inside annotated exons; `FALSE` keeps intronic calls too (gene track unaffected) |
| `min_mapq` | `0` | Drop reads with MAPQ below this |
| `read_flags` | `"primary"` | Alignment classes kept in the reads panel: any of `"primary"`, `"duplicate"`, `"secondary"`, `"supplementary"`. Duplicates and secondary/supplementary records repeat the same molecule and would stack near-identical rows |
| `merge_mates` | `TRUE` | Merge a read pair's records into one fragment row spanning min(start)..max(end); `FALSE` draws every alignment record on its own row |
| `min_mods_calls` | `0` | Reads with fewer modification calls in the window than this are hidden from the reads panel entirely (1 hides zero-call backbones; 0 keeps every read) |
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
| `max_reads` | `NULL` | Cap reads drawn per sample, drawn uniformly at random over the sample's reads; the smoothed/coverage panels always use the full read set |
| `read_marker_alpha` | `1` | Mark transparency |
| `meth_fill`, `meth_color` | `NULL`, `"#000000"` | Modified mark fill/colour; fill `NULL` follows `meth_color` |
| `meth_size`, `meth_alpha` | `NULL` | Modified mark size/transparency; `NULL` follows `read_marker_size` × 0.55 / `read_marker_alpha` |
| `unmeth_fill`, `unmeth_size`, `unmeth_alpha` | `NA`, `NULL`, `0.45` | Canonical mark style (`NA` = hollow; `unmeth_size` `NULL` = 0.65 × `read_marker_size`) |
| `unmeth_color` | `NULL` | Single colour for all canonical marks (overrides the per-sample edge colour) |
| `reads_mask` | `NULL` | Comma intervals `"start-end,..."` to grey out |
| `read_newstyle` | `FALSE` | Accessible two-colour mode (magenta/blue, colour-blind safe) |
| `newstyle_mark_size`, `newstyle_mark_alpha`, `newstyle_meth_fill`, `newstyle_unmeth_fill`, `newstyle_meth_shape`, `newstyle_unmeth_shape` | see signature | Mark size/transparency, per-class fills and exact pch overrides for `read_newstyle` mode (the shapes otherwise follow `read_marker_shape`) |
| `Read_splice` | `NULL` | Spliced exon-block backbones; auto-enabled in RNA mode, off in DNA |
| `raster_reads`, `raster_dpi` | `FALSE`, `300` | Rasterise read marks/backbones inside vector exports; other panels and labels stay vector |

Sample labels are not drawn: the `sample_box`/`sample_label_*` arguments are gone (26-9-10), and the sample legend under the figure carries the names.

**Per-site frequency panel**

| Argument | Default | Meaning / implementation |
|---|---|---|
| `Show_mod_freq` | `NULL` | Auto-on in RNA mode; opt in explicitly in DNA mode |
| `Freq_mincalls` | `5L` | Minimum modified + canonical calls per sample/mod/site; `0` or `NULL` keeps every site |
| `Freq_style` | `NULL` (bar) | `"bar"`, `"spike"` or `"heatmap"`; retired `"line"` warns and resolves to bars |
| `Freq_barwidth` | `NULL` (auto) | Bar thickness in points, independent of genomic span; `Freq_linewidth` does not size rectangles |
| `Freq_linewidth`, `Freq_alpha` | `0.4`, `0.85` | Stem stroke width and transparency |
| `Freq_color_by` | `NULL` | Auto sample colours for one mod, registry colours for multiple mods; override with `"sample"` or `"mod"` |
| `Freq_ylim` | `NULL` | Shared frequency y-window, falling back to the smooth band window (normally 0–1) |
| `Freq_ht_color`, `Freq_ht_range` | `NULL`, `NULL` (auto p90 ceiling at 0.05 granularity) | Heatmap fill gradient and authoritative colour limits |

Heatmap and bar styles use the same per-site modified-call fraction. Heatmap cells
stop at neighbouring site midpoints and are capped in width to keep missing gaps
blank; they do not overwrite adjacent sites. Values outside `Freq_ht_range` use
the nearest endpoint colour. Keep `c(0, 1)` to compare absolute fractions; narrowing
to `c(0, 0.1)` saturates every value at or above 0.1 at the high colour.
`Freq_style = "spike"` draws stems with width controlled by `Freq_linewidth` (mm);
bar thickness is controlled by `Freq_barwidth` (points). Their heights are identical,
so the styles can look similar at small display sizes.

Sites are independent measurements; no curve interpolates across missing sites.
RNA mode stacks one lane per sample/mod with in-frame range labels. Its coverage
lanes use the same exon-filtered window and a shared depth scale.

**Smoothed panel**

| Argument | Default | Meaning / implementation |
|---|---|---|
| `show_meth_smooth` | `TRUE` | Draw the smoothed fraction panel |
| `show_meth_heatmap` | `FALSE` | Tile heatmap instead of lines |
| `meth_ht_color`, `meth_ht_range` | `NULL`, `c(0, 1)` | Heatmap ramp colours and the value range it spans; `meth_ht_range = c(0, 0.2)` is the fix for a low-methylation track whose differences the default 0-1 range flattens away |
| `smooth_window_size` | `NULL` (auto) | Kernel length in called sites on BAM, extract and bedMethyl paths; `NULL` = `auto_smooth_window_size()` = `0.0167 * sites + 18` (forced even). Smoothing skips when the window reaches the data length. Jittery curve: double this first |
| `smooth_bin_size` | `1` | Optional bedMethyl genomic bin width in bp before smoothing. Default keeps each position. Counts are summed within bins; the kernel length then counts bins. This replaces the old use of `smooth_window_size` as a bp bin width for bedMethyl |
| `smooth_window_step` | `1` | Spacing of window centres (point density only, never smoothing strength); `size/2` = 50% overlap, `size` = non-overlapping |
| `smooth_func` | `"hanning"` | Kernel convolved over the per-window `mod/(mod+can)` fractions: `hamming`/`bartlett`/`blackman`/`flat` (plain equal-weight moving average) |
| `smooth_line_alpha`, `smooth_linewidth` | `1`, `1` | Line style |
| `mask_cutoff` | `1` | Min reads per position before the fraction is drawn (`mask_meth_frac`) |
| `nomask` | `FALSE` | Disable low-coverage masking |
| `min_mods_coverage` | `0` | Min calls per mod-space position |
| `max_mask_frac` | `NULL` | Reject a sample window whose masked fraction exceeds this |
| `meth_ylim` | `NULL` | Frequency panel y-range `c(min, max)` like `plot_bigwig`; `NULL` = 0 to data max, negatives buy headroom. Ticks + labels span the full window including both endpoints (`c(0, 0.6)` prints 0.00 and 0.60); `NULL` rounds the top to 0.1 |
| `meth_smooth_csv` | `NULL` | Export the smoothed data as CSV |

All inputs use the selected `smooth_func` kernel. bedMethyl uses
`n_modified / n_total` from stored counts, including other modifications in
valid coverage; it does not reapply `meth_thresh`/`can_thresh` or MAPQ filters.
Generating pileup with `--filter-threshold 0.8` matches a 0.8 winning-call
threshold, while `--no-filtering` disables filtering (it is not the default
estimated threshold). Pileup includes implicit canonical bases, whereas BAM
and extract plots use explicit calls. Shared smoothing parameters therefore
do not guarantee equal frequencies between these sources.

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
| `show_coverage` | `FALSE` | Opt in to the coverage panel (drawn at the bottom of the figure since 26-9-10); in RNA mode the band is on by default and `RNA_coverage` switches it |
| `RNA_coverage` | `NULL` | **RNA only** - draw the RNA coverage band (`NULL` = `TRUE` in RNA mode, ignored + warns in DNA). The band used to come along with the frequency panel implicitly, so `show_coverage = FALSE` could not turn it off |
| `RNA_cov_ylim` | `NULL` | **RNA only** - depth window `c(min, max)` of the RNA coverage band (one shared scale for every per-sample track); falls back to `coverage_ylim` |
| `coverage_ylim_log` | `FALSE` | Log-transform coverage |
| `coverage_nbins` | `500` | Number of coverage bins (`calculate_bam_coverage`); counts bins, not bases. The depth behind it is CIGAR-aware (`M`/`=`/`X`/`D` blocks), so a spliced RNA read covers each of its exons instead of one `POS + query-length` span |
| `coverage_smooth` | `3` | Centred moving-average width over the coverage counts; raw per-bin counts at `coverage_nbins = 500` render as a sawtooth, `0`/`FALSE` turns smoothing off, larger values give a smoother envelope (points are averaged, never dropped) |
| `coverage_ylim` | `NULL` | Coverage y-range `c(min, max)`; a single value sets the lower bound and the top follows the data (replaces `coverage_ymin`/`coverage_ymax`). The panel draws a left tick ladder (gridline + tick + label) over the visible range, like the frequency panel |
| `coverage_style` | `NULL` | `"bar"` (one filled bar per bin: a covered exon reads as a solid block, introns stay empty) or `"line"` (continuous envelope; in RNA it samples the same grid and breaks at the exon edges). `NULL` picks by assay: `"bar"` in RNA mode, `"line"` in DNA |
| `coverage_linetype`, `coverage_linewidth` | `"solid"`, `1` | Coverage line style; colour always follows the sample |
| `panel_ratios` | `NULL` | Relative panel heights in canonical order (gene, variants, reads, mod-link, raw-prob, smooth, freq, coverage, phasediff) counting only the panels shown; 0.25 in per unit, gaps fixed. Fewer values than shown panels warns and keeps the defaults. Data-driven defaults render at double height (26-9-10: smooth bands read as thin ribbons at single height); explicit vectors pass through untouched |
| `panel_label_size` | `3.5` | In-panel text size |

**Gene model** (genome-browser style: continuous backbone, directional arrows, thick CDS, thin UTR, UTR = exon \ CDS via `IRanges::setdiff`)

| Argument | Default | Meaning / implementation |
|---|---|---|
| `show_gene_panel`, `gtf_file` | `TRUE`, `NULL` | Gene panel; GTF auto-indexed on first use |
| `gene_show` | `NULL` | Keep only these gene names (the filter list; not a switch) |
| `transcript_style` | `"collapse"` | `"expand"` shows one labelled row per isoform |
| `transcript_show` | `NULL` | Transcript names (or IDs when names are absent) to keep in expand mode (all by default) |
| `gene_label` | `"gene_name"` | `gene_id`/`transcript_name`/`none` (`none` also hides the isoform labels expand mode draws) |
| `gene_biotype` | `NULL` | Filter by GTF `gene_biotype` |
| `exclude_genes` | `NULL` | Drop genes whose name/id matches these regex patterns (e.g. `"^Gm[0-9]+$"` hides mouse predicted genes, which biotype filtering can't remove, many are `protein_coding`) |
| `gene_label_size` | `NULL` | Auto-fits the gene-panel row height; set a mm size to override |
| `gene_palette` | `"browser"` | Per-gene fill palette (blue browser-style default) |
| `gene_color` | `NULL` | Named vector `c(Gene = "#RRGGBB", ...)`; names match the GTF genes **and** the BED row labels (a `--bed` track labelled like a gene is recoloured too) |
| `exon_height`, `utr_height_ratio` | `0.6`, `0.5` | CDS height = `exon_height` × row height; UTR = `utr_height_ratio` × CDS (auto-raised for hairline rows) |
| `exon_color` | `NULL` | Exon fill colour (`NULL` = gene palette; no outline is drawn); `gene_color` wins over the palette for named genes |
| `exon_color_by` | `NULL` | Map `gene_name`/`gene_id`/`transcript_name` to per-gene/transcript colours |
| `exon_color_palette` | `NULL` | Palette for `exon_color_by`; `NULL` follows `gene_palette` |
| `intron_width`, `intron_color`, `intron_linetype` | `0.5`, `NULL`, `"solid"` | Backbone style |
| `arrow_size`, `arrow_color`, `arrow_type` | `1`, `NULL`, `"open"` | Strand chevrons; `arrow_size` is the overall scale (height and depth, open stroke width follows); `"closed"` = filled; `arrow_color` overrides the white-on-CDS default |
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
| `vcf_file` | `NULL` | VCF(s): one per sample or a single shared file (recycled); renders the variant strip above the reads band |
| `variant_type` | `NULL` | Keep only these types (case-insensitive): `"SNV"`, `"INDEL"`, or SVTYPE values `"DEL"`, `"DUP"`, `"INS"`, `"INV"`, `"BND"` |
| `variant_shape`, `variant_palette` | `25`, `"Set1"` | Marker pch per type (named vector) and colours (palette name, named or positional vector; in phased figures key it by `HP1`/`HP2`) |
| `variant_size` | `4` | Marker size |
| `variant_split` | `NULL` | Variant **ID** splitting reads into ref/alt virtual samples (needs a VCF whose records carry an ID) |
| `show_phased` | `FALSE` | Split reads by `HP` tag. Renamed from `phased`; the old spelling cannot resolve (R partial-matching: it prefixes `phased_linewidth`/`phasediff_ylim`) and errors before the deprecation handler |
| `phase_labels` | `NULL` | `"HP1=Name1,HP2=Name2"` mapping |
| `phase_colors` | `NULL` | HP colour map: named `c(HP1 = …, HP2 = …)`, or `"hp"`/`"sample"` (the old `color_by_hp`/`color_by_phase` values) to use the sample palette; colours read backbones, smooth/coverage curves and the phasediff panel |
| `phased_linewidth` | `1` | Phasediff curve line width |
| `show_phasediff` | `FALSE` | Phase-difference curve (the old `phasediff` flag renamed; deprecated alias still accepted with a warning) |
| `phasediff_ylim` | `NULL` | Phasediff panel y window `c(min, max)`; `NULL` drops the smooth panel's floor by 0.02 so the ≥ 0 difference curve does not sit on the frame (printed ticks start at 0.00) |
| `show_phaseset` | `FALSE` | Group by the `PS` (phase set) tag as well as HP: same-HP reads from different phase blocks stay in separate groups (the old `ignore_ps` spelling is an inverted deprecated alias) |
| `show_unphased` | `FALSE` | Keep HP=0 reads (the old `include_unphased` spelling is a deprecated alias) |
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
| `gutter_labels` | `TRUE` | Draw left-gutter panel names and numeric labels |
| `chr_axis`, `cytoband_file`, `chr_ticklabels_pos` | `"default"`, `NULL`, `"below"` | Optional `"ideogram"` strip using assembly-matched cytobands; tick labels may be `"above"`, `"below"`, `"none"` |
| `x_axis_breaks` | `NULL` | Tick positions |
| `x_axis_pos` | `"top"` | Top axis |
| `RNA_mode` | `FALSE` | RNA naming + exon filtering |

`.return_panels` is a composition hook used internally by `plot_multiomics()`; use the public composer for integrated figures.
