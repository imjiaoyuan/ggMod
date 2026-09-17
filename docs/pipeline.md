# A Guided Tour of ggMod

End-to-end walkthrough of a typical ggMod workflow, from BAM to figure. Every function name and signature below is current; for full parameter lists see the function help (`?plot_locus`, `?plot_bigwig`, …) or [modules.md](modules.md).

## Setup

```r
library(ggMod)
bam <- "sample.bam"                 # long-read BAM with MM/ML tags, indexed (.bai)
region <- "chr8:105535000-105650000"
```

All positions are 1-based. BAM must carry MM/ML tags (dorado/guppy) or be C/T substitution data; it must be indexed.

## 1. Read modification calls

```r
md <- read_mod_bam(bam, mods = "5mC", verbose = TRUE)
# data.frame: read_id, chr, pos, strand, read_pos, mod_code, mod_name,
#             probability, call ("modified"/"canonical"/"ambiguous")
```

RNA BAMs use the same MM/ML format but different naming — `read_rna_bam()` remaps codes (e.g. `A+a` → `m6A`) and can filter calls to exons when a GTF is supplied. C/T substitution (WGBS/EM-seq) uses `read_ct_bam()`.

## 2. Quality control

`plot_summary_composite()` writes the two dashboard figures (composition + genomic) to a directory:

```r
plot_summary_composite(md, type = "composition", output_dir = "qc")
plot_summary_composite(md, type = "genomic",    output_dir = "qc")
```

![Composition dashboard](assets/qc_summary_composition.webp)
![Genomic dashboard](assets/qc_summary_genomic.webp)

The individual QC functions behind them — `plot_mod_frequency()`, `plot_mod_density()`, `plot_mod_composition()`, `plot_mod_landscape()`, `plot_genome_track()`, `plot_metagene()`, `plot_cooccurrence()`, `plot_correlation()` — are also exported for standalone use.

## 3. Extract once, use many times

For repeated plotting, write the per-call data to `.modcalls` (per-position summary to `.modpos`) once, then read by tabix random access:

```r
write_modcalls(md, "sample.modcalls")
write_modpos(summarize_mod_positions(md), "sample.modpos")

# later — no BAM re-read:
p <- plot_locus(character(0), region, modcalls = "sample.modcalls", mods = "5mC")
```

## 4. The locus plot

`plot_locus()` renders the 6-panel per-read figure (gene model, reads with mod marks, mod-space link, raw probabilities, smoothed methylation, coverage). It returns a ggplot with `width`/`height` attributes — save with `save_plot()`.

```r
p <- plot_locus(bam, region = region, mods = "5mC", gtf_file = "genes.gtf.gz")
save_plot(p, "locus.pdf")
```

![Single-sample locus](assets/01_locus_mouse_nc.webp)

Common variations:

```r
plot_locus(c(bam1, bam2), region = region, mods = "5mC", bam_labels = c("ctl","treat"))   # multi-sample
plot_locus(bam, region, mods = "5mC", show_canonical = TRUE)                 # canonical marks
plot_locus(bam, region, mods = "5mC", show_raw_stat = TRUE)                  # raw probability
plot_locus(bam, region, mods = "5mC", coverage_bams = bam, show_coverage = TRUE)  # coverage track
plot_locus(bam, region = region, mods = "5mC", gtf_file = "genes.gtf.gz", genes = "VAV1")
```

![Two samples](assets/02_locus_mouse_two.webp)
![Canonical marks](assets/12_locus_canonical.webp)
![Raw probability panel](assets/13_locus_rawstat.webp)
![Coverage track](assets/15_locus_coverage.webp)
![Gene-filtered](assets/14_locus_gene_vav1.webp)

### Filtering

- **Dual threshold**: `meth_thresh` (default 0.8) → modified; `prob ≤ 1 − can_thresh` → canonical; between → ambiguous (dropped). `auto_threshold()` finds the antimode from the probability density.
- **Motif**: `ref_fasta = "mm10.fa", motif = "CG"` keeps only CpG-context calls.
- **Variants**: `variants = "snps.vcf.gz"` marks SNVs; `splitvar = "id"` splits reads into ref/alt samples.

### Mod-space & smoothing

Non-modification positions are dense-rank compressed (`to_mod_space()`) for compact views; the smoothed track uses a sliding window (`slide_window()` + `smooth_np()`) with one of five window functions (Hanning default). Window size auto-scales via `auto_smooth_window_size(n)`.

## 5. Segmeth — interval aggregation

```r
segs <- run_segmeth(c(bam1, bam2), "intervals.bed", mods = "5mC",
                    labels = c("ctl","treat"))
write_segmeth(segs, "segmeth.tsv")
```

Counts are **per-call, position-based** — each modification call is counted in the single interval containing its genomic position, so reads spanning several intervals contribute correctly. `predict_dmr = TRUE` fits a 2-component GMM per interval (batched in C) and flags differentially methylated regions.

Downstream plots consume the segmeth table:

```r
plot_segplot(segs, type = "strip")        # also "violin", "ridge"
plot_meth_heatmap(segs, cluster_intervals = TRUE)
plot_scatter(segs)                        # pairwise sample comparison
```

![Segplot strip](assets/06_segplot.webp)
![Segplot violin](assets/07_segplot_violin.webp)
![Heatmap](assets/05_heatmap.webp)
![Scatter](assets/04_scatter.webp)

## 6. Score distribution

```r
plot_scoredist(c(bam1, bam2), mods = "5mC", labels = c("ctl","treat"))
```

![Score distribution](assets/08_scoredist.webp)

## 7. Genome-wide output

```r
write_wgmeth(bam, output_path = "wg.tsv", mods = "5mC", format = "bedmethyl")
# format = "dss" for DSS-compatible output
```

## 8. BigWig browser

`plot_bigwig()` renders multi-track signal (facet per file) with optional gene track, BED peaks, chromatin links, heatmap mode, and highlights. `plot_bigwig_grid()` aligns multiple regions/genes side by side.

```r
plot_bigwig(c("s1.bw","s2.bw"), "chr17", 50277393, 50295620,
            labels = c("s1","s2"), gtf_file = "genes.gtf.gz")

plot_bigwig_grid(genes = c("RAD23A","BRCA1"), gtf_file = "genes.gtf.gz",
                 bw_files = c("s1.bw","s2.bw"), ncol = 2)
```

## 9. The layer extension interface

For custom layouts, `custom_mod_plot()` composes layers with `+`, ggplot2-style:

```r
md <- read_mod_bam(bam, mods = "5mC")
custom_mod_plot(md, chrom, start, end) +
  layer_read_segments() +
  layer_mod_marks() +
  layer_frequency_track() +
  theme_nanopre()
```

Ten `layer_*()` functions and six `panel_*()` functions are available (see [modules.md](modules.md)). Plot objects carry `width`/`height` attributes — save with `save_plot(p, "out.pdf")`.

## CLI

Everything above is also available at the command line via `ggMod.R` — see [cli-reference.md](cli-reference.md) for the 4 modes (locus / segmeth / wgmeth / bigwig) and all flags.
