# Curated local test data

The repository's local `test/` directory is the curated dataset used by the manual
driver and WebUI examples. It is gitignored and excluded from the R package;
installing ggMod does not install these files. Run the examples from the repository
root. These existing files need no download or rearrangement.

| Group | Local directory | Build / example window | Uses |
|---|---|---|---|
| ONT dorado barcodes 13/14/15 | `test/human/ont_dorado/` | hg38, `chr17:31278000-31338000`; BAM subsets also contain chr2/chr13 | 5mC/5hmC/6mA, multi-sample locus, motifs, summaries |
| PacBio HG002 Use1/Use2 | `test/human/pacbio/`, `test/human/vcf/` | hg38, `chr19:56779437-56871371` | HP/PS groups and phased small variants |
| GSE242515 H3K4me3 RS2/RS4/RS8 | `test/mouse/bigwig/`, `test/mouse/bed/` | mm10, signal `chr8:85000000-86000000`; peaks `chr1:4400000-4700000` | Signal browser, peak tracks, grids |
| Strand-specific NC/Treat1/Treat2 coverage | `test/mouse/chrm/`, `test/mouse/bed/mm10_chrM_GATC_locate.bed` | mm10, `chrM:1-16299` | Circular signal rings and GATC ticks |
| Annotation | `test/{human,mouse}/{gtf,cytoband}/` | Match the organism and assembly | Genes and ideograms |
| Synthetic CTCF coordinates | `test/mouse/motif/DAZL_CTCF_motif.txt` | mm10, `chr17:50277393-50295620` | Directional motif rendering; these are illustrative sites |
| ONT direct-RNA HG002/UHRR barcodes 01/02 | `test/human/rna/`, `test/human/rna/bigwig/` | hg38, `chr12:6536684-6537996` (GAPDH); ACTB/TUBA1A/`chr12` windows | RNA mod calls (`read_rna_bam()`), exon-only tracks, RNA coverage |
| PA-1 XIST locus (hs1/T2T) | `test/human/xist/` | hs1, chrX XIST locus | Bulk RNA-seq, H3K27me3/H3K4me3 CUT&TAG and Iso-Seq signal, ONT chrX mod BAM |

The mouse annotation is the full mm10 Ensembl GTF (`mm10_ensembl_full.gtf.bgz.gz`,
binary-indexed for region queries) and serves every mm10 window. The mm10 cytoband
table has no `acen` bands, so its ideogram has no inferred centromere. The hs1
assembly ships as `hs1.fa.gz` (bgzip) with `.fai` + `.gzi`, so it works directly as
`ref_fasta`. No hg38/mm10 reference FASTA ships with the dataset: `ref_fasta` +
`motif` context filtering (and the `locus-motif` figure) expects your own indexed
FASTA for those assemblies.

## Shared setup and first plot

```r
source("docs/example-data.R")
p <- plot_locus(bam, region = region, mods = "5mC", gtf_file = gtf, max_reads = 80)
save_plot(p, "output/docs/locus.pdf")
```

The setup defines `bam`, `region`, `gtf`, `ont_b13`/`ont_b14`/`ont_b15`,
`use1_bam`/`use2_bam`, `use1_vcf`/`use2_vcf`, `pb_region`, `mouse_bw` (RS2/RS4),
`mouse_gtf`, `mouse_peaks`, `mouse_motif`, `chrm_bw`,
`chrm_gatc` and `chrm_bed`. It checks paths and creates `output/docs/`.

## Interval analysis from the existing BAMs

Create an analysis BED in the output directory; the original dataset stays intact.
BED coordinates are 0-based, half-open; R region strings are 1-based, inclusive.

```r
source("docs/example-data.R")
starts <- seq(31278000L, 31337000L, by = 1000L)
intervals <- data.frame("chr17", starts - 1L, starts + 999L,
                        rep(c("A", "B"), length.out = length(starts)))
write.table(intervals, "output/docs/regions.bed", sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE)
segs <- run_segmeth(c(ont_b13, ont_b14), "output/docs/regions.bed",
                    labels = c("sample1", "sample2"), mods = "5mC", verbose = FALSE)
write_segmeth(segs, "output/docs/segmeth.tsv")
dm <- dmr_test(segs, "sample1", "sample2")
save_plot(plot_segplot(segs, type = "strip"), "output/docs/segplot.pdf")
```

These barcodes demonstrate two-sample calls and rendering. They do not establish
a replicated case/control design or biological DMR validation.

## Dataset boundaries and full verification

RNA, C/T and A/G conversion BAMs, modkit extract/pileup, loop files, expression
matrices and TE consensus inputs are user-supplied examples in the guides. They
are not part of this curated dataset. A filename such as `sample1_rna.bam` is a
placeholder, not a missing fixture to recover.

`Rscript tests/run_test.R` exercises the installed package on the curated data and
writes figures/tables to `output/human/` and `output/mouse/`; missing core files
stop the run. `Rscript docs/regenerate_assets.R` refreshes its supported figures
and console snippets. Images for other workflows are retained illustrations;
their presence does not mean their inputs are included locally.

## Per-function examples

`source("docs/reference-data.R")` builds bounded local call tables, interval
summaries, annotation, caches and small synthetic layout inputs for the
[function reference](reference/README.md). It writes only to `output/docs/`.

```sh
Rscript docs/run_reference_examples.R
# Rerun a selected example after editing its documented call:
Rscript docs/run_reference_examples.R plot_link
```

The driver evaluates local/synthetic examples, saves constructed ggplot figures,
and writes `output/docs/reference/example-results.tsv` with return classes,
row counts, warnings and errors. It skips external data, optional/service,
interactive, annotation-cache removal and deprecated full-BAM templates.
A skipped example is not runtime validation. Synthetic loops/duplicated sample
names are layout demonstrations and do not add biological datasets to `test/`.
