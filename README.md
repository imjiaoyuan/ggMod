# ggMod

ggMod renders **base-modification landscapes from nanopore long-read data**: per-read methylation locus plots, interval aggregation (DMR-style), genome-wide bedMethyl/DSS export, a multi-track bigWig browser and a QC suite, all built on ggplot2's layered grammar so every figure stays a normal `ggplot` object. Beyond DNA methylation it supports RNA-modification mode, modkit text inputs, VCF variant highlighting, haplotype/strand splitting and a composable layer API. The heavy loops (MM/ML parsing, CIGAR mapping, interval packing, aggregation, bigWig decoding) run in a C backend linked against R with **no Rcpp and no external C dependencies beyond zlib**.

## Pipeline

```
read_mod_bam()         <- MM/ML BAM         dorado/guppy DNA mod calls
read_rna_bam()         <- RNA BAM           m6A / m5C / pseU ...
read_ct_bam()          <- WGBS/EM-seq BAM   C/T substitution calls
read_ag_bam()          <- A/G conv. BAM    6mA substitution calls
read_bedmethyl()       <- modkit pileup     per-position aggregates
read_modkit_extract()  <- modkit extract    per-read text calls
        |
        v   one shared per-call data.frame:
            read_id, chr, pos, strand, mod_name, probability, call
        |
        v   write_modcalls() / write_modpos()
            .modcalls / .modpos (bgzip + tabix):
            extract once, re-plot many times, no BAM needed
        |
        +-> plot_locus()           per-read locus plots: phasing, RNA mode, variants
        +-> run_segmeth()          interval aggregation: segplot / scatter / heatmap / DMR
        +-> write_wgmeth()         genome-wide bedMethyl + DSS tables
        +-> plot_bigwig()          multi-track browser: genes, BED, links, motifs
        +-> QC suite               composition + genomic composites
        +-> plot_metagene_genes()  gene-body metagene heatmaps
        +-> custom_mod_plot()      composable layer_*() / panel_*() API

side inputs: bigWig - GTF/GFF - BED - VCF - cytoband (tracks and annotation)
```

## Install

From GitHub (R >= 4.1, a C compiler and zlib; the C backend compiles on install):

```r
pak::pak("imjiaoyuan/ggMod@*release")   # latest tagged release (recommended)
pak::pak("imjiaoyuan/ggMod")            # development version (main)
```

Past releases stay installable from their tags or the archived tarballs on the [releases page](https://github.com/imjiaoyuan/ggMod/releases). BAM files need an index (`.bai`, or `.csi` for large genomes, `samtools index --csi in.bam`). GTF/GFF are auto-bgzipped and tabix-indexed on first use. The install bundles the Shiny web interface (`run_webui()`).

## Quick start

```r
library(ggMod)

# per-read 5mC locus plot from a dorado MM/ML BAM
bam <- "MCF7_ATCC.modification_tags.caps_MM_ML.bam"
md  <- read_mod_bam(bam, chroms = "chr19", max_reads = 2000, verbose = FALSE)
p   <- plot_locus(bam_files = bam, region = "chr19:56172382-56187168",
                  gtf_file = "Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz")
save_plot(p, "locus.pdf")
```

The same plot from the command line:

```sh
Rscript ggMod.R sample.bam chr19:56172382-56187168 --gtf genes.gtf.gz \
  --mods 5mC --smooth-func hanning --output locus.pdf
```

And the same plot from the bundled web interface:

```sh
Rscript -e 'ggMod::run_webui()'   # Shiny workbench, port 8790
```

## How To Use

Read the docs under [`docs/`](docs/):

* [Documentation index](docs/README.md): overview of every page
* [Data requirements](docs/data-requirements.md): input files needed for each mode
* [Input data and readers](docs/input-data.md): supported formats, the reader API, `.modcalls`/`.modpos` intermediates, classification, motifs, mod-space transforms
* [Aggregation and statistics](docs/analysis.md): segmeth, DMR testing, KS tests, per-read summaries, methylation entropy, region annotation and enrichment
* [Locus plots](docs/locus-plots.md): `plot_locus()` in depth, every panel, phasing, RNA mode, the full parameter reference
* [bigWig browser](docs/bigwig-browser.md): `plot_bigwig()` tracks, heatmaps, BED/link/motif panels, ideogram axis, the full parameter reference
* [Other plots](docs/other-plots.md): interval analyses, QC composites, metagene, the composable layer API
* [Output formats and plot semantics](docs/formats-semantics.md): file formats, classification rules, performance notes
* [Modification types](docs/modifications.md): the mod registry, name spelling, dual-threshold classification, the "marks" counter
* [CLI reference](docs/cli-reference.md): all 8 CLI modes with every flag and default
* [CLI, WebUI and development](docs/cli-webui-dev.md): command line, Shiny web interface, development notes

Function-level help lives in R: `?plot_locus`, `?plot_bigwig`, `?run_segmeth`.
