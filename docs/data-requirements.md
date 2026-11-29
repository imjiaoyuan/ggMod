# Data requirements

This page is the input checklist per mode: find your workflow below, gather what
its table asks for, and run. The chemistry-level question — which reader for
which file — is answered by the decision table in [input data and
readers](input-data.md#which-reader-for-your-file); format details and return
shapes live on the same page. Use paths from [curated local test
data](test-data.md) for a runnable walkthrough. `sample*` filenames describe
user-supplied data. R region strings are 1-based inclusive; BED input
coordinates are 0-based half-open.

## Locus (default)

Choose one read-level input family, optionally accompanied by aggregate bedMethyl:

| Source | CLI | Requirements |
|---|---|---|
| Modification BAMs | `--bams sample.bam` (or positional BAM list) | Coordinate-sorted BAM with MM/ML and `.bai` or `.csi` |
| C/T or A/G conversion BAMs | `--bams sample.bam --ctbams sample.bam` / `--agbams sample.bam` | Indexed alignment with MD tags; flags select chemistry per file. A path cannot be both C/T and A/G |
| Cached per-read calls | `--modcalls output/sample.modcalls` | Directory created by `write_modcalls()`, with per-chromosome bgzip TSV and tabix indexes |
| modkit extract | `--extractCalls sample.extract.tsv.gz` | Per-read extract calls; mutually exclusive with BAM and `.modcalls` sources |
| Aggregate pileup | `--bedMethyl sample.bedMethyl.gz` | modkit extended bedMethyl; can accompany extract, or run alone without a reads panel |

A BAM is not required for `.modcalls`, extract or aggregate-only plots. `--rna`
selects RNA naming; a matching GTF enables exon-only RNA summaries. Reference
motif filtering needs FASTA + `.fai` and `--ref --motif`; aggregate-only input
has no read strand and warns instead of applying this filter.

Optional tracks: GTF/GFF (`--gtf`), bgzip/indexed VCF (`--variants`), BED
(`--bed`), highlight intervals/BED (`--highlight-region`), separate indexed
coverage BAMs, and UCSC cytoBand (`--cytoband --chr-axis ideogram`).

## Segmeth and wgmeth

| Mode | Required inputs | Output / constraints |
|---|---|---|
| `segmeth` | Indexed MM/ML BAM(s) + BED3+ intervals (`--intervals`) | Interval counts/fractions; labels, thresholds and RNA/GTF filtering optional |
| `wgmeth` | One indexed MM/ML BAM | Seven-column bedMethyl-style summary or DSS TSV; optional chromosome/region/window restriction |

`segmeth` warns and leaves counts at zero for intervals whose scanned reads have
no MM/ML tags. Zero counts are missing evidence, not a measured unmethylated state.
See [analysis](analysis.md) for DMR assumptions and [formats](formats-semantics.md)
for coordinates. `wgmeth`'s seven-column export is not a modkit 18-column pileup.

## Bigwig and multiomics

`bigwig` needs one or more `.bw`/`.bigWig` files and a region or gene + GTF.
Optional inputs are GTF, BED peaks, BED-like link tables, directional motif tables,
expression matrices, highlight intervals and cytoBand. Their formats are described
in [the browser guide](bigwig-browser.md).

`multiomics` needs at least one signal or read block: `--bw`, `--bams`, or a
supported read source forwarded to the locus block. Both blocks share one region
and must use the same organism/build. The curated BAMs are human and signal
bigWigs are mouse, so they must not be combined into a biological comparison.
See [MultiOmics](multiomics.md) for runnable one-block examples and combined setup.

## Annotate and enrich

`annotate` accepts BED3+, a region data.frame/headered TSV, segmeth/DMR output or
modkit DMR tables, plus GTF (custom `--gtf` or a cached genome annotation).
Optional CpG-island BED enables CpG context classification.

`enrich` accepts regions + GTF or a previously annotated table. Feature enrichment
needs an assayed background annotated with identical parameters. GO/KEGG require
clusterProfiler and an organism database; GREAT uses rGREAT. AI interpretation
requires a configured key/provider. These extensions are optional and are not
automatically installed. See [analysis](analysis.md).

## Metagene, recommend and annotation

| Mode | Inputs / configuration |
|---|---|
| `metagene` | `.modcalls` directory/directories + matching GTF; select a chromosome if data spans several, and one modification |
| `recommend` | Data paths/inventory and analysis goal; `--no-ai` works locally without a key, otherwise configure the AI provider |
| `annotation` | `list` needs no data; `install <genome>` downloads into the user cache; `remove <genome>` removes cached annotation |

`annotation_path()` resolves an already cached GTF/cytoband for R scripts; it does
not replace the install step. `list_annotations()` lists supported assemblies.

## Library-only views and preparation

Circos, standalone BED/link/motif tracks, interval plots, QC and composable layers
are R APIs (some also have MCP/WebUI entry points), not separate CLI modes.
See [other plots](other-plots.md) and `?plot_circos_bigwig`, `?plot_mod_frequency`.

- Index coordinate-sorted BAMs: `samtools index sample.bam`, or
  `samtools index --csi sample.bam` for large chromosomes.
- Index FASTA: `samtools faidx genome.fa`.
- Compress/index VCF: `bgzip sample.vcf`, then `tabix -p vcf sample.vcf.gz`.
- GTF loading can bgzip/index a plain GTF; its directory must be writable when
  conversion is needed. Keep annotation build and chromosome naming consistent.
- The local dataset already includes indexes and references. Test-generated
  `.modcalls`, interval BEDs and analysis results belong under `output/`.
