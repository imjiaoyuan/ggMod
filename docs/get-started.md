# Getting started with ggMod

ggMod renders base-modification landscapes from long-read sequencing data with ggplot2: per-read methylation locus plots, interval aggregation and DMR testing, genome-wide methylation export, a multi-track bigWig browser, QC composites and circular layouts. Every figure is a normal `ggplot` object, and the heavy loops (MM/ML tag parsing, CIGAR mapping, interval packing, bigWig decoding) run in a C backend with no dependencies beyond zlib.

## Who this package is for

- You sequenced DNA with nanopore (dorado/guppy) or PacBio and want to see methylation per read over a locus — which reads carry what, where, split by strand, haplotype or variant allele.
- You have two or more conditions (barcodes, treatments, haplotypes) and want interval-level methylation, statistical testing and annotation/enrichment of the differences.
- You want methylation reads side by side with aggregate signal (bigWig tracks, peak BEDs, motifs) in one aligned genome-browser figure.

## The typical workflow

1. Read: one reader call per input chemistry turns BAM/text inputs into one shared per-call table (`read_id`, `chr`, `pos`, `strand`, `mod_name`, `probability`, `call`).
2. Cache (optional): `write_modcalls()` / `write_modpos()` store the calls as bgzip+tabix directories so later plotting needs no BAM.
3. Plot or aggregate: locus figures per read, `run_segmeth()` per interval, `write_wgmeth()` genome-wide, or one of the QC/browser/circular layouts.
4. Analyse: DMR testing, KS tests, region annotation, feature/GO/GREAT enrichment, optional AI interpretation.

## Installation

R 4.1 or later, a C compiler and zlib; the C backend compiles on install. BAMs need a `.bai`/`.csi` index.

```r
pak::pak("imjiaoyuan/ggMod@*release")                 # latest tagged release
pak::pak("imjiaoyuan/ggMod")                          # latest source (main)
pak::pak("imjiaoyuan/ggMod@v0.1.3")                   # a specific release tag

remotes::install_github("imjiaoyuan/ggMod@*release")   # same, without pak
remotes::install_github("imjiaoyuan/ggMod")            # latest source (main)
remotes::install_github("imjiaoyuan/ggMod@v0.1.3")     # a specific release tag
```

Or from a source checkout: `git clone https://github.com/imjiaoyuan/ggMod.git && cd ggMod && R CMD INSTALL --clean .`

The Shiny interface needs two optional packages: `install.packages(c("shiny", "DT"))`.

## Run the examples

Every snippet below runs on the curated local dataset; `docs/example-data.R` defines the paths and shared variables, and [curated local test data](test-data.md) documents each file. Run from the repository root.

```r
source("docs/example-data.R")
```

## First figure: a per-read locus

```r
p <- plot_locus(bam, region = region, mods = "5mC",
                gtf_file = gtf, max_reads = 80)
save_plot(p, "output/docs/getting-started-locus.pdf")
```

![A per-read methylation locus over the ONT chr17 walkthrough window](assets/locus-basic.webp)

Read the figure top to bottom: the ideogram and gene model give the genomic context, the reads panel draws one row per read (filled marks = called 5mC, hollow = canonical cytosine), and the lower bands show the smoothed per-site frequency, raw read probability and coverage. Everything shares one genomic x axis, so a column is a genomic position in every band. The full panel, phasing, strand-splitting and styling surface is documented in [locus plots](locus-plots.md).

## Compare samples and call DMRs

Multiple BAM paths become a multi-sample figure with one row block per sample:

```r
plot_locus(c(ont_b13, ont_b14), region = region, mods = "5mC",
           bam_labels = c("barcode13", "barcode14"))
```

![Two ONT barcodes stacked in one locus figure](assets/locus-two-samples.webp)

For interval-level comparison, aggregate over a BED of intervals (1-kb bins over the walkthrough window below) and test:

```r
segs <- run_segmeth(c(ont_b13, ont_b14), "intervals.bed", mods = "5mC",
                    labels = c("sample1", "sample2"))
dm <- dmr_test(segs, exper = "sample1", control = "sample2", mods = "5mC")
plot_dmr_volcano(dm)
```

![Volcano of per-interval methylation differences between the two barcodes](assets/dmr-volcano.webp)

Each point is one interval: effect size (log2 fraction ratio by default; `logfc_col = "log2or"` selects the odds ratio) against significance, with the not-significant cloud drawn grey so the figure cannot be misread as all-DMR. The three blue intervals separate far enough to pass the BH gate at this depth; most windows do not, and the grey cloud says so honestly. `dmr_test()` output also feeds `plot_dmr_heatmap()` (row-standardised up/down matrix), `plot_meth_scatter()` (control on x, exper on y) and the annotation/enrichment chain; see [aggregation and statistics](analysis.md) and [interval plots](other-plots.md#interval-based-analysis-plots).

## Aggregate methylation per interval

The same `run_segmeth()` table drives the interval figures — per-interval distributions, sample-vs-sample scatter and clustered heatmaps:

```r
plot_meth_heatmap(segs, cluster_intervals = TRUE)
```

![Samples by intervals methylation heatmap](assets/meth-heatmap.webp)

## Browse bigWig signal

Any number of signal tracks stack in one browser with genes, BED intervals, motifs and an ideogram chromosome axis:

```r
plot_bigwig(mouse_bw, region = "chr8:85000000-86000000",
            gtf_file = mouse_gtf, bw_labels = c("RS2", "RS4"))
```

![Multi-track bigWig browser over the mouse H3K4me3 tracks](assets/bigwig-basic.webp)

Filled ribbons carry the signal, genes draw in browser style, and peak BEDs, motif markers and link arcs attach as additional panels. Heatmap mode, the ideogram axis and small-multiple grids are covered in [the bigWig browser](bigwig-browser.md).

## Combine signal and reads in one figure

`plot_multiomics()` composes the bigWig and locus engines over one shared window; either block may also run alone:

```r
plot_multiomics(bam_files = bam, region = region, gtf_file = gtf,
                locus_args = list(mods = "5mC", max_reads = 80))
```

![MultiOmics composition with the locus block on the curated data](assets/multiomics-reads.webp)

With matched signal and reads (one assembly, one window) the figure adds the signal block above the reads; parameter ownership is described in [the MultiOmics browser](multiomics.md).

## Check the data before trusting it

QC takes any per-call table and returns two composite figures (composition side and genomic side):

```r
md <- read_mod_bam(bam, region = region, verbose = FALSE)
plot_summary_composite(md, type = "composition")
```

![QC composition composite: call classes, probability density, co-occurrence](assets/qc-summary-composition.webp)

The probability histogram doubles as the direct check for `meth_thresh`/`can_thresh` threshold choice. The full QC set lives in [other plots](other-plots.md#qc-plots).

## Gene-body methylation profiles

Aggregate modification frequency over gene bodies, flanks included, one curve or one heatmap row per gene:

```r
write_modcalls(md, "output/docs/getting-started.modcalls")
plot_metagene_heatmap("output/docs/getting-started.modcalls",
                      gtf_file = gtf, chrom = "chr17")
```

![Per-gene gene-body methylation heatmap](assets/metagene-heatmap.webp)

Gene rows bin from 2 kb upstream of the TSS to 2 kb downstream of the TES. The profile-curve variant and the per-gene heatmap are both in [other plots](other-plots.md#gene-body-metagene).

## Whole-genome layout

Circular layouts stack one ring per signal track (or one arc per read) around the chromosome:

```r
plot_circos_bigwig(chrm_bw, region = "chrM:1-16299",
                   bw_labels = c("NC fwd", "NC rev", "Treat1 fwd", "Treat1 rev"),
                   gtf_file = mouse_gtf)
```

![Strand-specific mitochondrial coverage rings](assets/circos-chrm.webp)

Bars anchor at each ring's inner edge and grow outward; the GATC motif sites ride the innermost BED ring when passed. See [circular layouts](other-plots.md#circular-layouts).

## Phased reads and variants

Haplotype-tagged BAMs and phased VCFs split reads into HP1/HP2 blocks and draw a variant strip above the reads:

```r
plot_locus(use1_bam, region = pb_region, mods = "5mC",
           show_phased = TRUE, vcf_file = use1_vcf)
```

![Phased PacBio locus with haplotype blocks and a variant strip](assets/locus-phased.webp)

## Drive it from natural language

`ggmod_agent()` runs a minimal tool loop inside your R session: give it a
request, and it finds the input files, calls the allow-listed ggMod functions
and saves the figures. Store an OpenAI-compatible endpoint once, then ask; the
returned result object lists the saved files and can be continued with
`resume =`:

```r
ggmod_ai_setup(api_key = "sk-...", base_url = "https://api.deepseek.com/v1",
               model = "deepseek-chat")            # once, writes ~/.config/R/ggMod/ai.conf
res <- ggmod_agent("plot 5mC at chr17:31278000-31338000 for the ONT barcodes under test/human/ont_dorado")
res$artifacts                                      # saved PNG paths
ggmod_agent("export the same figure as PDF", resume = res)
```

The model only sees four meta tools (`ggmod_catalog`, `ggmod_help`,
`ggmod_call`, `ggmod_find`) and loads function signatures on demand; execution
goes through the same allow-list, validation and artifact path as the MCP
server. Endpoint setup, arguments, limits and troubleshooting:
[agent mode](agent.md).

## Where to go next

- [Curated local test data](test-data.md): every file used above, runnable walkthroughs.
- [Input data and readers](input-data.md): supported chemistries and the `.modcalls`/`.modpos` caches.
- [Locus plots](locus-plots.md) / [bigWig browser](bigwig-browser.md) / [MultiOmics](multiomics.md): the three visual workhorses in depth.
- [Aggregation and statistics](analysis.md): segmeth, DMR, annotation, enrichment, AI interpretation.
- [Other plots](other-plots.md): interval figures, QC, metagene, the `layer_*()` API.
- [Output formats and plot semantics](formats-semantics.md): what every function writes and how every figure is drawn.
- [CLI reference](cli-reference.md): every figure above has a CLI mode.
- [Agent mode](agent.md) / [MCP server](../inst/mcp/README.md): natural-language requests inside an R session, and the JSON-RPC server for external AI clients; both drive the same installed library.
- [WebUI](../inst/webui/README.md): browser-style interactive use.
- [Function reference](reference/README.md): one card per exported function.
