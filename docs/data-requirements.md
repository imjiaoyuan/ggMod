# Data Requirements

Required input files for each CLI mode. ✓ = required, ○ = optional.

## Locus (default mode)

```
Rscript ggMod.R sample.bam chr8:105535000-105650000
```

| Req | File | Format | Notes |
|-----|------|--------|-------|
| ✓ | BAM | `.bam` + `.bai` | Long-read nanopore/PacBio with MM/ML tags (dorado/guppy) |
| ○ | CT BAM | `.bam` + `.bai` | Short-read WGBS/EM-seq, C/T substitution (`--ctbams`) |
| ○ | AG BAM | `.bam` + `.bai` | Short-read A/G conversion (6mA), `--agbams` |
| ○ | GTF | `.gtf` / `.gtf.gz` | Gene structure (`--gtf`; auto-detected in cwd) |
| ○ | Reference FASTA | `.fa` + `.fai` | Motif filtering (`--ref --motif CG`) |
| ○ | VCF | `.vcf.gz` + `.tbi` | Variant markers / allele split (`--variants`, `--variant-split`) |
| ○ | BED | BED3+ | Annotation track (`--bed`) or highlight regions (`--highlight-region`, a `chr:start-end` list or a BED path) |

## Segmeth

```
Rscript ggMod.R segmeth sample.bam --intervals intervals.bed
```

| Req | File | Format | Notes |
|-----|------|--------|-------|
| ✓ | BAM | `.bam` + `.bai` | Long-read, with MM/ML tags |
| ✓ | Intervals BED | BED3+ | `chrom start end [name]`, tab-separated |

## Wgmeth

```
Rscript ggMod.R wgmeth sample.bam --output wgmeth.tsv
```

| Req | File | Format | Notes |
|-----|------|--------|-------|
| ✓ | BAM | `.bam` + `.bai` | Long-read, with MM/ML tags |

## Bigwig

```
Rscript ggMod.R bigwig sample1.bw,sample2.bw chr1:1000000-2000000
```

| Req | File | Format | Notes |
|-----|------|--------|-------|
| ✓ | bigWig | `.bw` / `.bigWig` | Signal tracks |
| ○ | GTF | `.gtf.gz` + `.tbi` | Gene track (`--gtf`) |
| ○ | BED | BED3+ | Peak track (`--bed`) |
| ○ | link data | BED-like / data.frame | Chromatin loops (R API: `link_files=` in `plot_bigwig`; BED5 score column maps to the `value` signal) |
| ○ | cytoBand | `cytoBand.txt.gz` | UCSC cytoband table for `--chr-axis ideogram`; a few KB per assembly from `https://hgdownload.soe.ucsc.edu/goldenPath/<assembly>/database/cytoBand.txt.gz`. Acen bands drive the p/q arm split (flat-ended blocks, centromere tips meeting tip-to-tip); a table with no `acen` rows has no centromere to place and renders one flat band block (mm10, zebrafish). `--chr-axis arrow` was removed; a file-less or bandless chromosome (chrM) draws no strip |

## Library-only functions

Accessible via `library(ggMod)` but not as CLI subcommands:

| Function | Description |
|----------|-------------|
| `plot_bigwig_grid()` | Multi-region / multi-gene bigWig grid |
| `plot_bed()` | BED track visualisation |
| `plot_link()` | Curved chromatin-link arcs |
| `plot_composite()` | Composite TE methylation profile |
| `plot_segplot()` | Segmeth strip / violin / ridge |
| `plot_scoredist()` | Modification probability density |
| `plot_scatter()` | Pairwise sample comparison |
| `plot_meth_heatmap()` | Interval × sample heatmap + clustering |
| `plot_haplotype()` | Allele-specific methylation comparison |
| `plot_circos()` | Circular methylation plot |
| `plot_mod_*()`, `plot_genome_track()`, `plot_metagene()`, … | QC plots |

## Preparation checklist

1. **BAM index**, every BAM needs `.bai`: `samtools index file.bam`
2. **FASTA index**, reference genomes need `.fai`: `samtools faidx genome.fa`
3. **VCF index**, bgzip + tabix: `bgzip file.vcf && tabix -p vcf file.vcf.gz`
4. **GTF**, `load_gtf_genes()` auto-bgzips+indexes; a pre-indexed `.gtf.gz` is read directly
5. **MM/ML tags**, modification calls live in these BAM tags (dorado/guppy). Without them, long-read methylation analysis is not possible, use C/T substitution mode (`--ctbams`) for short-read WGBS/EM-seq instead.
