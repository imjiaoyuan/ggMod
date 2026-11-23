# CLI Reference

ggMod has **10 modes** (the default locus plus nine subcommands), run via `Rscript ggMod.R [subcommand] [options]`:

| Mode | Command | Core function |
|------|---------|---------------|
| Locus (default) | `Rscript ggMod.R <bams> <region>` | `plot_locus()` |
| Segmeth | `Rscript ggMod.R segmeth <bams> --intervals BED` | `run_segmeth()` |
| Wgmeth | `Rscript ggMod.R wgmeth <bam>` | `write_wgmeth()` |
| Bigwig | `Rscript ggMod.R bigwig <bws> <region>` | `plot_bigwig()` |
| Annotate | `Rscript ggMod.R annotate <regions> --gtf GTF` | `annotate_regions()` |
| Enrich | `Rscript ggMod.R enrich <regions\|annotated> [options]` | `enrich_features()` + friends |
| Metagene | `Rscript ggMod.R metagene <modcalls_dirs>` | `plot_metagene_heatmap()` |
| MultiOmics | `Rscript ggMod.R multiomics --bams B --bw W <region>` | `plot_multiomics()` |
| Recommend | `Rscript ggMod.R recommend <inputs...>` | `plan_analysis()` |
| Annotation | `Rscript ggMod.R annotation list\|install\|remove [genome]` | `list_annotations()` / `install_annotation()` / `remove_annotation()` |

The generated [complete flag specification](reference/cli.md) lists every mode's
accepted aliases, types, effective defaults and validation constraints.

Run `Rscript ggMod.R --help` or `Rscript ggMod.R <subcommand> --help` for the exhaustive flag list (locus alone has ~100 flags; the tables below cover the commonly used ones). Unrecognised flags and out-of-range values raise an error, not a silent skip.

---

## 1. Locus mode (default)

Per-read methylation visualisation at single-locus resolution; up to nine optional panels.

```bash
Rscript ggMod.R <bam1,bam2,...> <chr:start-end> [options]
Rscript ggMod.R <bam1,bam2,...> --gene NAME --gtf annot.gtf [options]
```

### Input & region

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `<bams>` | str_list | (none) | BAM file(s), comma-separated (positional) |
| `<region>` | str | (none) | `chr:start-end` (positional) |
| `--ctbams` | str_list | (none) | C/T substitution BAM(s) (WGBS/EM-seq); a path also given to `--bams` keeps its position and is only flagged one not listed there is appended. CpG cytosines are located from the MD tag, so reads without MD are skipped. Each molecule is scored on its own cytosine (reference `C` for top-strand, the one paired with the reference `G` for bottom-strand, decided per read), so calls carry `strand = "+"`/`"-"` for the CpG's two cytosines |
| `--agbams` | str_list | (none) | A/G substitution BAM(s) (6mA); same flag-on-the-sample-list handling as `--ctbams`. Adenines are located from the MD tag (reads without MD skipped). Each molecule is scored on the adenine it carries, forward (`A`/`G`) at reference `A` / reverse (`T`/`C`) at reference `T`, class decided per read, so each one-strand `..._forward`/`..._reverse` file contributes only its own strand and calls are reported as `6mA` |
| `--modcalls` | str | (none) | Pre-extracted `.modcalls` directory (tabix access, skips BAM read) |
| `--bedMethyl` | str_list | (none) | modkit pileup `bedMethyl.gz` (per-position aggregate; smooth/coverage tracks, no reads panel) |
| `--extractCalls` | str_list | (none) | modkit `extract calls` `.txt.gz` (per-read; alone = full read-level plot, with `--bedMethyl` = adds reads panel over aggregate tracks) |
| `--rna` | flag | FALSE | RNA mode (m6A/m5C naming + exon filter) |
| `--gene` | str | (none) | Gene name lookup (needs `--gtf`, auto-sets region) |
| `--gtf` | str | auto | GTF/GFF annotation |
| `--bed` | str | (none) | BED annotation track (extra rows inside the gene panel) |
| `--ref` | str | (none) | Reference FASTA (indexed; for `--motif`) |

### Thresholds & filtering

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--mods` | str_list | auto | Modification types (e.g. `5mC,5hmC,6mA`); letter codes (`m`,`h`,`a`) and ChEBI IDs (`27551` = 5mC) both resolve, in `--mods` and in bedMethyl column 4 |
| `--meth-thresh` | named_num_list | 0.8 | `prob ≥` this → modified; `5mC=0.8,6mA=0.3` sets a per-mod bar, a bare number is the global one |
| `--can-thresh` | named_num_list | 0.8 | `prob ≤ 1 − this` → canonical (same named form as `--meth-thresh`) |
| `--min-prob` | num | (none) | Legacy: sets `meth-thresh N, can-thresh 1.0` |
| `--mod-colors` | str_list | auto | Per-mod colours, `5mC=#E69F00,6mA=#0072B2` |
| `--motif` | str | (none) | Reference-context filter, e.g. `CG` (locus mode only, needs `--ref`) |
| `--motif-size` | int | auto | Motif length (default `nchar(motif)`) |
| `--variants` | str | (none) | VCF (`.vcf.gz` + `.tbi`) for variant markers; one per BAM (sample-specific strips) or a single shared file (dedicated Variants band above the reads). SV VCFs (sawfish/sniffles) overlap the window by POS..END |
| `--variant-type` | str_list | all | Keep only these types: `SNV`/`INDEL`/SVTYPE values (`DEL,DUP,INS,INV,BND`), case-insensitive |
| `--variant-split` | str | (none) | Variant ID for sample splitting |
| `--min-mapq` | int | 0 | Minimum mapping quality |
| `--ambiguous` / `--no-ambiguous` | flag | on | Draw between-threshold calls as gray dots (display-only, never counted in statistics) |
| `--no-exon-filter` | neg_flag | off | Disable RNA exon-only mark filtering (`--rna` + `--gtf`; gene track unaffected) |

Dual-threshold filtering:

```
prob ≥ meth-thresh      → "modified"   (filled marks)
prob ≤ 1 − can-thresh   → "canonical"  (open marks)
otherwise               → "ambiguous"  (gray dots; --no-ambiguous drops them;
                                    never counted in statistics)
```

### Display

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--bam-labels` | str_list | filename | Sample labels |
| `--bam-colors` | str_list | auto | Sample colours |
| `--smooth-func` | str | hanning | `hanning`/`hamming`/`bartlett`/`blackman`/`flat` |
| `--smooth-window-size` | int | auto | Smoothing window in **called sites** (mod-space positions; 2-10000). Omitted = `auto_smooth_window_size()` (0.0167 × sites + 18, forced even) |
| `--smooth-bin-size` | int | 1 | Optional bedMethyl genomic bin width in bp before site-rank smoothing; 1 retains each position |
| `--smooth-window-step` | int | 1 | Window-centre spacing (`size/2` = 50% overlap) |
| `--show-mod-prob` / `--no-show-mod-prob` | flag | off | Per-read probability panel (`--raw-stat` / `--no-raw-stat` still accepted) |
| `--no-canonical` | neg_flag | (none) | Hide canonical marks |
| `--amb-shape` | str | (none) | Ambiguous mark shape (name or pch 0-25; default 19) |
| `--amb-color` | str | `#999999` | Ambiguous mark colour |
| `--amb-size` | num | (none) | Ambiguous mark size |
| `--amb-alpha` | num | 0.5 | Ambiguous mark transparency |
| `--mod-link` / `--no-mod-link` | flag | on | Mod-space link panel (ignored in `--rna` mode, the fan is skipped there) |
| `--show-mod-align` / `--no-mod-align` | flag | on | Read alignment panel |
| `--heatmap` / `--no-heatmap` | flag | off | Smoothed heatmap mode |
| `--coverage-bams` | str | sample BAMs | BAM path(s) for the coverage track |
| `--show-coverage` | flag | off | Draw the coverage panel (bottom of the figure); in `--rna` mode one bigwig-style ribbon track per sample on a shared depth scale, on by default |
| `--rna-coverage` / `--no-rna-coverage` | flag | on in `--rna` | Draw/hide the RNA coverage band (ignored in DNA mode, where `--show-coverage` is the switch) |
| `--rna-cov-ylim` | num_list | (none) | RNA coverage band depth window `min,max` (falls back to `--coverage-ylim`) |
| `--log-coverage` | flag | off | Log-scale coverage |
| `--coverage-nbins` | int | 500 | Number of coverage bins |
| `--coverage-ylim` | num_list | (none) | Coverage y range `min,max` (one value = lower bound) |
| `--coverage-linetype` / `--coverage-linewidth` | str / num | solid / 0.4 | Coverage line style |
| `--no-gene` | flag | (none) | Hide gene panel |
| `--read-newstyle` | flag | off | Accessible-chromatin mark colours |
| `--read-marker-size` | num | (none) | Mark size anchor in mm (auto-scales with read density when unset); the filled modified dot is drawn at 0.55× it, the hollow canonical mark at 0.65× |
| `--shape` | str | circle | Mark shape family (`circle`/`triangle`/`square`/`diamond`): modified = filled variant, canonical = hollow |
| `--meth-shape` / `--unmeth-shape` | str | (none) | Exact pch override (name or 0-25) |
| `--meth-fill` / `--meth-color` / `--unmeth-fill` | str | (none) / `#000000` / NA | Mark fill/colour overrides |
| `--unmeth-color` | str | (none) | One colour for all canonical marks |
| `--read-line-type` | str | solid | Read backbone line type (`solid`/`dashed`/`dotted`/`dotdash`/`longdash`/`twodash`) |
| `--raster-reads` / `--no-raster-reads` | flag | off | Rasterise the reads panel (bitmap inside the PDF): identical look, far smaller file for deep data (a 20 MB figure drops to 1-3 MB). Frames, gutters, labels and all other panels stay vector |
| `--raster-dpi` | int | 300 | Resolution for `--raster-reads` (72-1200) |
| `--marker-alpha` / `--unmeth-alpha` | num | 1 / 0.45 | Modified / canonical mark transparency |
| `--meth-size` / `--meth-alpha` | num | (none) | Modified mark size / transparency (unset follows `--read-marker-size` × 0.55 / `--marker-alpha`) |
| `--unmeth-color` | str | (none) | One colour for all canonical marks |
| `--strand-show` | str | both | `both`/`positive`/`negative` (implies `--split-strand`) |
| `--strand-colors` | str_list | (none) | Strand palette for split mode |
| `--meth-ylim` | num_list | (none) | Frequency panel y range `min,max` (ticks include both endpoints; negatives buy headroom) |
| `--x-axis-limits` | num_list | (none) | Zoom x-axis to `start,end` |
| `--x-axis-breaks` / `--x-axis-pos` | str | (none) / top | Tick positions / axis side |
| `--smooth-csv` | str | (none) | Export the smoothed data as CSV |

### Highlight, phasing, output

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--highlight-region` | str | (none) | Highlight regions: `chr:start-end,...` or a BED path |
| `--highlight-color` | str | `#FFE066` | Highlight fill colour (recycled across regions) |
| `--highlight-alpha` | num | 0.25 | Highlight transparency |
| `--phased` | flag | off | Split reads by haplotype (HP tag) |
| `--theme` | str | classic | `classic`/`bw`/`minimal`/`dark`/`light`/`void`/`nanopre`/`track`/`chrom` |
| `--width` / `--height` | num | auto | Plot dimensions (inches; auto caps width at 16 in) |
| `--bed-label` / `--no-bed-label` | flag | on | Draw BED row labels |
| `--svg` | flag | off | SVG output |
| `--output` | str | auto | Output file |

### Gene model

Genome-browser gene track: `arrow_size` scales the strand chevrons overall (height, depth and stroke width); `--gene-palette` doubles as the `--exon-color-by` palette in this mode.

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--transcript-style` | str | collapse | `collapse` (merged per gene) or `expand` (one row per isoform) |
| `--transcript-show` | str_list | all | Isoform names to keep in expand mode (comma-separated) |
| `--gene-label` | str | gene_name | `gene_id`/`transcript_name`/`none` (`none` also hides isoform labels) |
| `--gene-biotype` | str_list | (none) | Keep only these GTF `gene_biotype` values |
| `--exon-height` | num | 0.6 | CDS rectangle height (fraction of row height) |
| `--exon-color` | str | (none) | Exon fill colour |
| `--exon-color-by` | str | (none) | Colour exons by `gene_name`/`gene_id`/`transcript_name` |
| `--utr-height-ratio` | num | 0.5 | UTR height relative to CDS height |
| `--intron-width` / `--intron-color` / `--intron-linetype` | num/str/str | 0.5 / auto / solid | Backbone line width / colour / type |
| `--arrow-size` | num | 1 | Chevron overall scale (0.1-5) |
| `--arrow-color` | str | (auto) | Chevron colour (default: white on CDS, gene colour on introns) |
| `--arrow-type` | str | open | `open` (hollow) or `closed` (filled) |
| `--arrow-height-ratio` | num | 0.1 | Chevron height as a fraction of the CDS block |


### Remaining options

**Advanced**

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--show-phased` | flag | off | Split reads by haplotype (HP tag); `--phased` is a deprecated alias |
| `--show-phaseset` | flag | off | Group by PS (phase set) as well as HP; `--ignore-ps` is a deprecated inverted alias |
| `--show-unphased` | flag | off | Include unphased (HP=0) reads; `--include-unphased` is a deprecated alias |
| `--max-mod-frac` | num | (none) | Max modified fraction per read |
| `--min-calls-per-read` | int | 0 | Min mod calls per read (0 keeps zero-call reads) |
| `--keep-read-flags` | str_list | primary | Alignment classes kept in the reads panel, from primary duplicate secondary supplementary |
| `--no-merge-mates` | flag | off | Draw each alignment record on its own row (skip mate merging) |
| `--min-mod-frac` | num | (none) | Min modified fraction per read |
| `--phase-labels` | str_list | (none) | HP label mapping (HP1=Name1,HP2=Name2) |
| `--phasediff` | flag | off | Show phase difference curve |
| `--phasediff-ylim` | num_list | (none) | Phasediff panel y range c(min,max), e.g. -0.02,0.5 (default adds a 0.02 gap below 0; ticks print from 0) |

**Annotations**

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--exclude-genes` | str_list | (none) | Drop genes whose name/id matches these regex patterns (comma-separated, e.g. ^Gm[0-9]+$) |
| `--gene-color` | str | (none) | Gene-to-color mapping (Gene=#RRGGBB,...) |
| `--gene-label-size` | num | (none) | Gene label font size in mm (default: auto-fit to the gene panel row height) |
| `--genes` | str_list | (none) | Filter genes by name |
| `--hide-gene-labels` | flag | off | Hide gene name labels |

**Basic**

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--panel-ratios` | num_list | (none) | Panel height ratios |
| `--read-alpha` | num | 0.55 | Read transparency |
| `--read-linewidth` | num | 0.7 | Read line width |

**Display**

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--newstyle-meth-fill` | str | #DC267F | Newstyle modified mark fill colour |
| `--newstyle-unmeth-fill` | str | #648FFF | Newstyle canonical mark colour |
| `--no-read-lines` | neg_flag | off | Hide read backbone lines |
| `--read-line-color` | str | (none) | Read backbone colour override (default: per-sample colours) |
| `--reads-mask` | str | (none) | Mask read sub-intervals |
| `--show-read-lines` | flag | on | Draw read backbone lines |
| `--smooth-alpha` | num | 1.0 | Smooth line transparency |
| `--smooth-linewidth` | num | 1.0 | Smooth line width |
| `--unmeth-size` | num | (none) | Unmodified mark size |

**Output**

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--chr-axis` | str | default | Chromosome axis strip on top |
| `--chr-ticklabels-pos` | str | below | Ideogram tick-label position |
| `--cytoband-file` | str | (none) | UCSC cytoBand.txt(.gz) for --chr-axis ideogram |
| `--x-axis-label` | str | (none) | X-axis title |
| `--x-axis-label-size` | num | 10 | X-axis title size |
| `--x-axis-text-angle` | num | 0 | X-axis tick label angle |
| `--x-axis-text-size` | num | 8 | X-axis tick label size |

**Panels**

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--coverage-smooth` | int | 3 | Coverage moving-average width (0 = raw polyline) |
| `--show-mod-freq` | flag | off | Per-mod frequency peak panel (0-1); RNA mode: on by default, one track per (sample, mod) |
| `--freq-mincalls` | int | 5 | Min calls backing a frequency site; lower-count sites are dropped |
| `--freq-linewidth` / `--freq-alpha` | num | 0.4 / 0.85 | Frequency line/stem width / transparency (the `bar` style sizes bars with `--freq-barwidth`) |
| `--freq-barwidth` | num | (none) | Bar thickness in POINTS for `--freq-style bar`; default derives the width from the site pitch (half the median gap, capped at 2% of the view) |
| `--freq-style` | str | auto | Frequency drawing style: `bar` (default - one narrow bar per site, nothing drawn between sites), `spike` (stem per site), or `heatmap` (per-track heat strip; missing sites draw no tile). The old `line` style is retired and resolves to `bar` with a warning |
| `--freq-ylim` | num_list | (none) | Frequency band y window `min,max` shared by every RNA track (relabels the ladder + heatmap colourbar; NULL follows the smooth band's `--meth-ylim`) |
| `--freq-color-by` | str | auto | Frequency line colour: `sample` (single-mod default) or `mod` |
| `--meth-ht-color` | str_list | (none) | Heatmap ramp colours, e.g. blue,white,red |
| `--meth-ht-range` | num_list | (none) | Heatmap colour range c(min,max), e.g. 0,0.3 |
| `--mod-prob-label` | str | (none) | Probability panel y-axis label (`--raw-signal-label` still accepted) |
| `--skip-align-plot` | flag | (none) | [deprecated] Hide the read alignment panel; use --no-mod-align |

**Reads**

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--max-reads` | int | (none) | Cap reads drawn in the reads panel per sample, leftmost first (default: all) |
| `--read-splice` / `--no-read-splice` | flag | auto | Splice-aware read backbones (exon blocks + intron connectors; RNA default). `--no-read-splice` = straight start-to-end backbones (DNA default) |

**Smoothing**

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--canonical` | flag | on | Show unmodified marks |
| `--mask-cutoff` | int | 1 | Min read coverage for smoothed panel |
| `--max-masked-frac` | num | (none) | Max fraction of masked positions per sample |
| `--min-calls` | int | 0 | Min calls per mod-space position |
| `--no-smoothed` | neg_flag | (none) | Hide smoothed meth panel |
| `--nomask` | flag | off | Skip low-coverage masking |
| `--show-canonical` | flag | on | Show unmodified marks |
| `--smoothed` | flag | (none) | Show smoothed meth panel (default: on for DNA, off with --rna) |

**Variants**

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--duplex` | str | all | Dorado duplex read selection (all/duplex/simplex) |
| `--variant-type` | str_list | all | Keep only these variant types (`SNV`/`INDEL`/`DEL`/`DUP`/`INS`/`INV`/`BND`), case-insensitive |
| `--variant-shape` | str_list | 25 | Marker pch per type: a single pch or `TYPE=pch` pairs (`DEL=25,INS=17`); accepts pch integers or circle/triangle/square/diamond/inverted-triangle |
| `--variant-palette` | str | Set1 | Variant marker colours by type: palette name or `TYPE=color` pairs (`DEL=#E41A1C,DUP=#377EB8`) |
| `--variant-size` | num | 4 | Size of variant markers |


The CLI has a positive `--show-mod-freq` flag but no `--no-show-mod-freq` flag;
use `plot_locus(show_mod_freq = FALSE)` in R to explicitly disable the RNA default.

### Additional panel styling

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--mod-prob-size` | num | `NULL` | Probability dot size (default 0.6) |
| `--mod-prob-color` | str_list | `NULL` | Probability dot colour(s): one flat colour or a ramp (e.g. blue,white,red) |
| `--mod-prob-alpha` | num | `NULL` | Probability dot transparency (unset = map probability to alpha) |
| `--coverage-style` | str | `NULL` | Coverage draw style: bar (per-bin stems) or line (envelope); default bar in RNA mode, line otherwise |
| `--phase-colors` | str_list | `NULL` | Haplotype colors, positional or HP-keyed (HP1=red,HP2=blue) |
| `--phased-linewidth` | num | `1` | Line width of the phasediff difference curve |

### Examples

```bash
# Basic locus plot
Rscript ggMod.R sample.bam chr17:31278000-31338000 --mods 5mC

# Multi-sample, canonical marks + raw probability panel
Rscript ggMod.R ctl.bam,treat.bam chr17:31278000-31338000 \
    --mods 5mC --no-canonical --show-mod-prob \
    --bam-labels ctl,treat --bam-colors '#1F77B4,#FF7F0E'

# Gene lookup
Rscript ggMod.R sample.bam --gene NF1 --mods 5mC --gtf grch38.gtf

# Gene lookup + CpG motif filter
Rscript ggMod.R sample.bam --gene NF1 --mods 5mC --gtf grch38.gtf --ref grch38.fa --motif CG

# Per-modification thresholds + coverage track
Rscript ggMod.R 6mA.bam chr17:31278000-31338000 --mods 5mC,6mA \
    --meth-thresh 5mC=0.8,6mA=0.3 --mod-colors 5mC=#E69F00,6mA=#0072B2 \
    --show-coverage --gtf grch38.gtf

# RNA mode (splice backbones + freq/coverage tracks per sample; labels sit left of the panel)
Rscript ggMod.R rna.bam chr1:1000-50000 --rna --mods m6A --gtf genes.gtf.gz \
    --freq-style bar --freq-ylim 0,0.6 --show-coverage --coverage-ylim 40

# Variant highlighting (strip above the reads band)
Rscript ggMod.R sample.bam chr19:56779437-56871371 --mods 5mC \
    --variants snps.vcf.gz --variant-split sample1

# Structural variants (sawfish VCF): type filter + per-type shape/colour
Rscript ggMod.R sample.bam chr19:56779437-56871371 --mods 5mC \
    --variants sample.sawfish.vcf.gz \
    --variant-type DEL,DUP,INS \
    --variant-shape DEL=25,DUP=17,INS=15 \
    --variant-palette DEL=#E41A1C,DUP=#377EB8,INS=#4DAF4A
```

---

## 2. Segmeth mode

Aggregates methylation over BED intervals → TSV. Optionally predicts DMRs with a per-interval GMM.

```bash
Rscript ggMod.R segmeth <bam1,bam2,...> --intervals regions.bed [options]
```

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--intervals` | str | (required) | BED3+ intervals (tab-separated) |
| `--mods` | str_list | auto | Modification types |
| `--meth-thresh` / `--can-thresh` | num | 0.8 | Dual thresholds |
| `--min-prob` | num | (none) | Legacy (sets `meth-thresh N, can-thresh 1.0`) |
| `--labels` | str_list | filename | Sample labels |
| `--max-reads` | int | (none) | Cap reads per sample |
| `--min-mapq` | int | 0 | Minimum mapping quality |
| `--predict-dmr` | flag | off | GMM-based DMR prediction |
| `--dmr-minreads` | int | 8 | Min reads per DMR component |
| `--dmr-minratio` | num | 0.05 | Min component-size ratio |
| `--dmr-maxoverlap` | num | 0.15 | Max GMM overlap |
| `--dmr-mindiff` | num | 0.3 | Min methylation difference |
| `--output` | str | auto | Output TSV |

**Output columns**: `seg_id`, `seg_chrom`, `seg_start`, `seg_end`, `seg_name`, `seg_strand`; then per sample×mod: `{sample}_{mod}_meth_calls`, `_unmeth_calls`, `_no_calls`, `_methfrac`, `_readcount`. With `--predict-dmr`: `is_dmr`, `means`, `groups`, `diff`, `cohens_d`, `overlap`, `ratio`.

```bash
Rscript ggMod.R segmeth ctl.bam,treat.bam --intervals regions.bed --mods 5mC --predict-dmr
```

---

### Remaining options

**DMR**

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--pairwise-test` | flag | off | Two-sample DMR test (Fisher exact + effect size, needs 2 BAMs) |

**Input**

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--bams` | str_list | (none) | BAM files (comma-separated) |



## 3. Wgmeth mode

Genome-wide per-site methylation → bedMethyl or DSS.

```bash
Rscript ggMod.R wgmeth <bam> [options]
```

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--mods` | str_list | all | Modification types |
| `--meth-thresh` / `--can-thresh` | num | 0.8 | Dual thresholds |
| `--min-prob` | num | (none) | Legacy (sets `meth-thresh N, can-thresh 1.0`) |
| `--window` | int | 1 | Position binning window |
| `--min-coverage` | int | 1 | Min coverage per site |
| `--chroms` | str_list | all | Chromosomes to process |
| `--dss` | flag | off | DSS format instead of bedMethyl |
| `--output` | str | auto | Output TSV |

**bedMethyl columns**: `chrom`, `start`, `end`, `mod_name`, `n_valid`, `n_mod`, `meth_frac`. `--dss` emits the simplified format used by the DSS R package.

```bash
Rscript ggMod.R wgmeth sample.bam --mods 5mC --chroms chr8 --dss
```

---

### Remaining options

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--bam` | str | (none) | BAM file |



## 4. Bigwig mode

Multi-track bigWig browser with optional gene track, BED peaks, chromatin links, heatmap mode, and highlights.

```bash
Rscript ggMod.R bigwig <bw1,bw2,...> <chr:start-end> [options]
Rscript ggMod.R bigwig --bw bw1.bw --region chr:start-end [options]
Rscript ggMod.R bigwig --bw bw1.bw --gene NAME --gtf annot.gtf [options]
```

### Input & region

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--bw` | str_list | (required) | bigWig file(s) |
| `--region` | str | (none) | `chr:start-end` |
| `--gene` | str | (none) | Gene name lookup (needs `--gtf`) |
| `--gtf` | str | (none) | GTF (bgzip+tabix) |
| `--upstream` / `--downstream` | int | 1000 | Extend beyond gene bounds |
| `--bed` | str_list | (none) | BED peak track(s) |
| `--bed-colors` | str_list | (none) | BED fill colours |
| `--bed-order` | str_list | (none) | BED labels in top-to-bottom display order |
| `--links` | str_list | (none) | Chromatin link/loop tracks (BED5 score → colour) |
| `--link-order` | str_list | (none) | Link labels in top-to-bottom display order |
| `--link-arc-orient` | str | down | Arc opening: `down` (arch) or `up` (valley) |
| `--motif` | str_list | (none) | Directional motif track(s) (BED-like with a strand column; this is the bigwig-mode track, not the locus `--motif` context filter) |
| `--motif-label` | str_list | (none) | Motif track labels |
| `--motif-strand-col` | str | strand | Column holding motif strand (`+`/`-`) |
| `--motif-height` | num | 0.5 | Motif marker size |
| `--motif-space` | num | 0.2 | Gap between motif rows |
| `--motif-color` | str_list | grey40 | Motif marker colour(s) |

### Display

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--bw-labels` | str_list | filename | Track labels |
| `--bw-colors` | str_list | auto | Fill colours |
| `--bw-alpha` | num | 0.7 | Fill transparency (0-1) |
| `--bin-size` | int | auto | Bin size (0 = full resolution) |
| `--ylim` | str_list | auto | Y range `min,max`, or per-track `label:min-max` pairs (unset tracks stay free) |
| `--y-scale` | str | free | `free` (per-track) or `fixed` |
| `--bw-order` | str_list | (none) | Signal-track display order |
| `--x-label` | str | auto | X-axis label |
| `--bw-label-pos` | str | strip | `strip`/`inside`/`none` |
| `--bw-label-colors` | str_list | black | Track label colour(s) |
| `--show-ylim` / `--no-show-ylim` | flag | on | Y-range text inside tracks |
| `--back-color` / `--no-back-color` | flag | off | Per-track background shading |
| `--back-alpha` | num | 0.15 | Background transparency |
| `--baseline-width` | num | 0.3 | y=0 baseline width |
| `--bw-space` | num | 0.5 | Vertical spacing between tracks (cm) |
| `--chr-axis` | str | default | Chromosome axis strip: `default` or `ideogram` (whole chromosome + red frame around the region; needs `--cytoband`) |
| `--cytoband` | str | (none) | UCSC cytoBand.txt(.gz) for the ideogram (the centromere is drawn only from `acen` rows, so a table without them renders one flat band block) |
| `--chr-ticklabels-pos` | str | below | Ideogram tick labels: `below`/`above`/`none` |
| `--panel-ratio` | num_list | (none) | Panel height ratios |

### Highlight, gene, heatmap, output

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--highlight-region` | str_list | (none) | Highlight intervals (`start-end`, comma-sep) |
| `--highlight-color` | str_list | #FFE066 | Highlight colour |
| `--highlight-alpha` | num | 0.25 | Highlight transparency |
| `--show-genes` | str_list | all | Filter genes by name |
| `--no-gene-track` | neg_flag | (none) | Hide gene panel |
| `--gene-track-pos` | str | bottom | `top`/`bottom` |
| `--transcript-style` / `--transcript-show` | str/str_list | collapse / all | Gene-model engine as in locus mode |
| `--gene-biotype` | str_list | (none) | Keep only these GTF `gene_biotype` values |
| `--exon-height` | num | 0.3 | CDS rectangle height (fraction of row height) |
| `--exon-color` | str | (none) | Exon fill colour (`NULL` = gene palette) |
| `--exon-color-by` / `--exon-color-palette` | str | (none) / Set2 | Colour exons by `gene_name`/`gene_id`/`transcript_name` + palette |
| `--utr-height-ratio` | num | 0.5 | UTR height relative to CDS height |
| `--intron-width` / `--intron-color` / `--intron-linetype` | num/str/str | 0.5 / auto / solid | Backbone line width / colour / type |
| `--arrow-size` | num | 1 | Chevron overall scale (0.1-5) |
| `--arrow-color` | str | (auto) | Chevron colour (default: white on CDS, gene colour on introns) |
| `--arrow-type` | str | open | `open` (hollow) or `closed` (filled) |
| `--arrow-height-ratio` | num | 0.1 | Chevron height as a fraction of the CDS block |
| `--bw-ht` | flag | off | Render heatmap tiles instead of bars |
| `--bw-ht-low` / `--bw-ht-high` | str | #FFF7EC / #1A1A6B | Heatmap colour range |
| `--x-axis-angle` | num | 0 | X tick label rotation (degrees) |
| `--x-axis-breaks` | str | (none) | X break interval or comma-sep positions |
| `--theme` | str | classic | Same set as locus mode |
| `--width` / `--height` | num | 10 / auto | Plot dimensions (inches) |
| `--svg` | flag | off | SVG output |
| `--output` | str | auto | Output file |


### Remaining options

**Annotations**

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--bed-height` | num | 0.1 | BED track rectangle height as a fraction of a track row (default 0.1) |
| `--bed-space` | num | 0.2 | Vertical gap between BED track rows (default 0.2) |
| `--exclude-genes` | str_list | (none) | Drop genes whose name/id matches these regex patterns (comma-separated, e.g. ^Gm[0-9]+$) |
| `--ht-color` | str_list | c("#2166AC", "#B2182B") | Expression heatmap gradient colours (low,high) |
| `--ht-color-range` | num_list | c(-2, 0, 2) | Expression heatmap gradient breaks (e.g. -2,0,2) |
| `--ht-matrix` | str | (none) | RNAseq expression matrix file (tsv/csv; row or column names must match track labels) |
| `--ht-pos` | str | right | Expression heatmap placement beside the tracks |
| `--ht-scale` | str | row | Expression heatmap scaling |
| `--link-arc-height` | num | 0.5 | Link arc apex height as a fraction of a track row (default 0.5) |
| `--link-color-col` | str | value | Numeric column for link colour mapping (default: value = BED5 score) |
| `--link-colors` | str_list | (none) | Static colour per link track (comma-separated; default Set1 palette) |
| `--link-labels` | str_list | (none) | Link track labels (comma-separated; default link1,link2,...) |
| `--link-linetype` | str | solid | Link arc line type |
| `--link-linewidth` | num | 0.5 | Link arc line width (default 0.5) |
| `--link-palette` | str_list | (none) | Link signal gradient colours (2 = low,high; >2 = gradientn stops; default green-to-orange) |
| `--link-space` | num | 0.2 | Vertical gap between link track rows (default 0.2) |

**Display**

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--bw-alpha` | num | 0.7 | Fill transparency (0-1) |
| `--bw-colors` | str_list | (none) | Fill colours (comma-separated hex or names) |
| `--bw-labels` | str_list | (none) | Display labels (comma-separated) |
| `--grid` | flag | off | Show panel grid lines (default off: clean background) |
| `--x-axis-pos` | str | bottom | X-axis position: bottom, top, or none |
| `--x-label-pos` | str | bottom | X-axis label position: bottom, top, or none. 'top' promotes the x-label to a centred title and hides the region subtitle |


### Examples

```bash
# Single track
Rscript ggMod.R bigwig H3K4me3.bw chr1:1000000-2000000

# Two tracks + highlight + styling
Rscript ggMod.R bigwig ChIP.bw,Input.bw chr1:1000000-2000000 \
    --labels ChIP,Input --colors '#E41A1C,#377EB8' \
    --highlight-region 1000500-1001500,1001600-1002000 --highlight-color '#FFE066'

# Negative fold-change, fixed y, inside labels
Rscript ggMod.R bigwig foldchange.bw chr1:1000000-2000000 \
    --ylim -3,3 --y-scale fixed --bw-label-pos inside

# Gene track + heatmap mode
Rscript ggMod.R bigwig H3K4me3.bw chr17:50277393-50295620 --gtf genes.gtf.gz
Rscript ggMod.R bigwig H3K4me3.bw chr1:1000000-2000000 --bw-ht --bw-ht-high '#E41A1C'
```

---

## 4b. MultiOmics mode (integrated bigwig + locus)

`plot_multiomics()`: one shared window, fixed top-to-bottom track order, chromosome ideogram, gene models, bigWig signal, BED/link/motif, then the locus read panels (reads, mod-links, raw probability, smoothed frequency, coverage). Assembles a `plot_bigwig()` block and a `plot_locus()` block; reads styling/threshold flags go to the locus block, `--bw-*` signal flags to the bigWig block.

```bash
Rscript ggMod.R multiomics --bams s1.bam,s2.bam --bw t1.bw,t2.bw \
  --gtf annot.gtf --cytoband cytoBand.txt.gz chr19:56150000-56200000 --raster-reads
```

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--bams` / `--bw` | str_list | (none) | Reads block / signal block inputs (at least one required) |
| `--cytoband` | str | (none) | UCSC cytoBand for the ideogram strip |
| `--bw-height-ratio` | num | 1 | Signal-block height multiplier |
| `--x-axis` | str | bottom | Shared coordinate axis side (`bottom`/`top`) |
| `--highlight-region` | str_list | (none) | Highlight interval(s) in BOTH blocks, `chr:start-end,...` or a BED path |
| `--highlight-color` | str_list | `#FFE066` | Highlight fill colour(s), recycled across intervals |
| `--highlight-alpha` | num | 0.25 | Highlight fill transparency (0-1) |
| `--raster-reads`, `--raster-dpi` | flag/int | off / 300 | Rasterise the reads panel (forwarded to the locus block; see locus mode) |
| `--output` | str | auto | Output file |

The mode combines locus and bigwig flags, excluding conflicting options owned by the composer; each accepted flag is routed to its own block (e.g. `--max-reads` → locus, `--y-scale` → bigwig). Shared parameters (`--gtf`, `--cytoband`, region, highlight) apply to both blocks. Each block keeps its own theme, the signal block defaults to `bw` and the reads block to `classic`, set per block via `--bw-theme` (forwarded inside `bw_args`) and the locus `--theme` respectively.

## 5. Annotate mode

Region annotation: nearest gene, signed TSS distance, genomic feature and CpG-island context per region. Native implementation over the GTF (and optional UCSC CpG BED), no annotation database.

```bash
Rscript ggMod.R annotate <regions.bed|dmr.tsv> --gtf GTF [options]
```

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `<regions>` | str | (none) | BED file, `dmr_test()`/segmeth TSV, or chrom/start/end table (positional) |
| `--gtf` | str | (none) | GTF file (required) |
| `--cpg` | str | (none) | UCSC CpG island BED (adds `cpg_context`/`cpg_dist` columns) |
| `--tss-up` / `--tss-down` | int | 2000 / 1000 | Promoter window around the TSS [bp] |
| `--promoter-level` | str | gene | `gene` = one promoter window per gene, `transcript` = one per isoform (widens coverage with alternative TSS) |
| `--shore` / `--shelf` | int | 2000 / 2000 | CpG shore/shelf widths [bp] |
| `--downstream` | int | 2000 | Downstream window past the TES [bp] |
| `--biotype` | str_list | (none) | Gene biotype keep-list |
| `--exclude-genes` | str_list | (none) | Drop genes by name/id regex |
| `--no-dedup` | flag | FALSE | Keep per-mod rows (long `dmr_test()` tables annotate per row) |
| `--output` | str | `annotate_<stem>.tsv` | Output TSV |

Long-format inputs deduplicate to unique regions first. The feature column follows the standard precedence (Promoter > 5'UTR > 3'UTR > Exon > Intron > Downstream > Distal Intergenic); the feature summary also prints to the console. Modkit `dmr` region tables (`modkit dmr -o regions.tsv`, with or without `--header`, bare `a_counts` or sample-prefixed `sampleA_a_counts` columns) are auto-detected and read via `read_modkit_dmr()`. Related library functions: `read_modkit_dmr()` (tidy long table), `read_modkit_segments()` (`--segment` output), `plot_dmr_volcano()` (effect-vs-significance volcano) and `plot_annotation_bar()` (feature-category bars over `summarize_region_features()` output).

---

## 6. Enrich mode

DMR enrichment chain over an annotate TSV or a raw regions file: feature-distribution enrichment, region-to-gene assignment, and optional GO/KEGG/GREAT/AI steps.

```bash
Rscript ggMod.R enrich <annotated.tsv|regions.bed> --gtf GTF \
    [--background bg] [--go --species mouse] [--kegg] [--great --genome mm10] [--ai]
```

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `<input>` | str | (none) | annotate TSV (with `feature` column) or regions BED/TSV (positional) |
| `--gtf` | str | (none) | GTF file; required for raw regions, gene assignment and background annotation |
| `--cpg` | str | (none) | CpG island BED, reused when the background needs annotating |
| `--background` | str | (none) | Background regions (annotate TSV reused as-is; otherwise annotated with the same params) |
| `--no-features` | flag | FALSE | Skip feature-distribution enrichment |
| `--upkb` / `--downkb` | num | 5 / 1 | Gene window beyond TSS/TES [kb] (GREAT basalPlusExt defaults) |
| `--go` / `--kegg` | flag | FALSE | GO / KEGG enrichment (needs clusterProfiler + org db installed) |
| `--ont` | str | BP | GO ontology (`BP`/`MF`/`CC`) |
| `--species` | str | (none) | Species for GO/KEGG (`mouse`, `human`, ...) |
| `--orgdb` | str | (none) | `org.Xx.eg.db` package name (overrides `--species`) |
| `--keytype` | str | auto | Gene id type (`auto`/`ENSEMBL`/`SYMBOL`/`ENTREZID`) |
| `--great` | flag | FALSE | Online GREAT enrichment (needs rGREAT + internet) |
| `--genome` | str | mm10 | GREAT assembly name |
| `--plot` | str | dotplot | Enrichment figure style (`dotplot`/`barplot`/`lollipop`/`none`), drawn next to the TSVs |
| `--terms` | str_list | (none) | Draw only these GO/KEGG terms - IDs or name fragments, case-insensitive regex (comma-separated); empty = top-N by pvalue |
| `--topn` | int | 15 | Top rows per table (also caps the AI prompt) |
| `--ai` | flag | FALSE | AI interpretation of the results |
| `--ai-provider` | str | anthropic | `anthropic` or `openai`; env `GG_MOD_AI_PROVIDER` |
| `--ai-model` | str | claude-opus-5 | Model name; env `GG_MOD_AI_MODEL` |
| `--ai-base-url` | str | (none) | API endpoint; env `GG_MOD_AI_BASE_URL` (OpenAI-compatible services) |
| `--output` | str | `enrich_<stem>` | Output stem for the written files |

Outputs, only the requested ones: `<stem>_feature_enrichment.tsv`, `_gene_targets.tsv`, `_go.tsv`, `_kegg.tsv`, `_great.tsv`, `_<plot-style>.pdf` (`--plot`; the figure prefers the GO result, then KEGG, then GREAT), `_interpretation.md`. Feature enrichment needs `--background` (the assayed space, annotated identically); without it the step is skipped with a message. GO/KEGG/GREAT and the AI call are optional extensions: the needed packages must already be installed.

**AI key configuration**, the key is read from environment variables only (never a flag, so it cannot leak into shell history): `GG_MOD_AI_API_KEY` (generic, both providers; falls back to `ANTHROPIC_API_KEY` / `OPENAI_API_KEY`), `GG_MOD_AI_PROVIDER` (`anthropic` default / `openai`), `GG_MOD_AI_BASE_URL` (for proxies and OpenAI-compatible services such as DeepSeek: `https://api.deepseek.com` + `GG_MOD_AI_MODEL=deepseek-chat`), `GG_MOD_AI_MODEL` (default `claude-opus-5` / `gpt-4o`). Persist them in `~/.Renviron` and restart R; verify with `ggMod::ai_complete("Reply with exactly the word: ok", max_tokens = 64)`.

---

## 7. Metagene mode

Per-gene gene-body metagene heatmap from `.modcalls` directories.

```bash
Rscript ggMod.R metagene <dir1,dir2,...> --gtf GTF --chrom chr [options]
```

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `<dirs>` | str_list | (none) | `.modcalls` directories, comma-separated (positional) |
| `--labels` | str_list | dir basenames | Sample labels (one per directory) |
| `--gtf` | str | (none) | GTF file; genes collected over the data span |
| `--chrom` | str | data's unique chr | Chromosome |
| `--mods` | str | first found | Single mod type |
| `--upstream` / `--downstream` | int | 2000 / 2000 | Flank sizes [bp] |
| `--n-bins` / `--flank-bins` | int | 40 / 20 | Gene-body bins / bins per flank |
| `--min-reads` | int | 1 | Min calls per gene × bin for a tile |
| `--no-cluster` | flag | FALSE | Keep genomic row order (skip `hclust`) |
| `--max-rows` | int | 2000 | Row cap (`dist()` is O(n²)); above it genes truncate in genomic order |
| `--palette` | str | Blues | Fill palette |
| `--output` | str | `metagene_<chrom>.pdf` | Output file; the extension picks the device, PNG advised above ~1000 genes |

---

## 8. Recommend mode

AI/heuristic analysis orchestration: instead of reading finished results, the model (or the
local heuristic, with `--no-ai`) reads the DATA INVENTORY (file paths, sizes, assay labels —
never file contents) plus the analysis GOAL and writes which ggMod functions to run, in what
order, with which arguments — ending in a runnable R script skeleton. One level above
`enrich --ai` (interpretation): that reads finished tables, this plans the analysis.

```bash
Rscript ggMod.R recommend <file1,file2,...> --goal "..." [options]
```

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `<files>` | str_list | (none) | Data inventory, comma-separated paths (positional): BAM/bigWig/GTF/BED/bedMethyl/modkit TSV — kind is guessed from the extension |
| `--goal` | str | (required) | The biological question, one or two sentences |
| `--samples` | str_list | file stems | Sample/condition labels; two or more switch on the DMR branch |
| `--species` | str | (none) | Species (e.g. `mouse`) for GO/KEGG steps |
| `--genome` | str | (none) | Genome build (e.g. `mm10`) |
| `--mods` | str_list | auto | Modification types of interest |
| `--constraints` | str | (none) | Free-text constraints (compute budget, must-include analyses, chromosome subsets) |
| `--no-ai` | flag | off | Skip the LLM: build the deterministic heuristic plan locally (no key needed) |
| `--ai-provider` | str | `GG_MOD_AI_PROVIDER` | `anthropic` \| `openai` |
| `--ai-model` | str | provider default | Override the chat model |
| `--ai-base-url` | str | official endpoint | Proxy/gateway base URL |
| `--output` | str | `plan_<YYYYMMDD>` | Output stem: writes `<stem>_plan.md` (the plan) and `<stem>_plan.R` (the script) |

The AI path uses the same `ai_config()` resolution as `enrich --ai` (key from `GG_MOD_AI_API_KEY`
> `ANTHROPIC_API_KEY`/`OPENAI_API_KEY`); without a key it stops. The model may only recommend
functions from the built-in capability catalogue (unknown names are dropped with a warning),
and it must return strict JSON (strategy/steps/script/caveats); a missing script is synthesised
from the steps it did give. `--no-ai` plans offline: BAMs → QC → locus → segmeth → DMR →
annotate → enrich (when the inventory carries BED intervals and ≥2 samples), bigWigs →
`plot_bigwig()`, bedMethyl pileups → `read_bedmethyl()`.

```bash
# full AI-orchestrated plan (needs GG_MOD_AI_API_KEY)
Rscript ggMod.R recommend ko.bam,wt.bam,genes.gtf.gz,regions.bed \
  --goal "find DMRs between KO and WT" \
  --samples KO,WT --species mouse --genome mm10

# deterministic offline skeleton
Rscript ggMod.R recommend sample.bw --goal "browse H3K4me3 around genes" --no-ai
```

---

## 9. Annotation mode

Built-in genome annotation catalogue: download a GTF or a UCSC cytoBand once into the user cache, then point any other mode at it with `--genome` instead of `--gtf` / `--cytoband`.

```bash
Rscript ggMod.R annotation list [genome] [options]
Rscript ggMod.R annotation install <genome> [options]
Rscript ggMod.R annotation remove <genome>
```

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `<action>` | str | (none) | `list`, `install` or `remove` (positional) |
| `<genome>` | str | all | Assembly name, e.g. `hg38`; optional for `list` |
| `--source` | str | any | Limit to a source: GENCODE, Ensembl, Ensembl Plants, UCSC |
| `--version` | str | any | Limit to a release, e.g. `v49` |
| `--type` | str | gtf | Resource type: `gtf` (gene annotation) or `cytoband` (ideogram axis) |
| `--force` | flag | off | Re-download even when the annotation is already cached |
| `--installed` | flag | off | List only annotations already in the local cache |
| `--path` | flag | off | Print only the cached file path of the selected annotation (use in a command substitution) |

Genomes are downloaded once and reused by every later run, so a GTF is never re-fetched or re-parsed per figure. The cache lives in `GG_MOD_ANNOTATION_DIR` when set, otherwise `tools::R_user_dir("ggMod", "cache")/annotations`.

```bash
# what is available, and what is already cached
Rscript ggMod.R annotation list
Rscript ggMod.R annotation list --installed

# install an assembly's GTF, then use it without a --gtf path
Rscript ggMod.R annotation install hg38
Rscript ggMod.R bigwig bw.bw chr19:56779437-56871371 --genome hg38

# a specific source, and the cytoband table for chr_axis = "ideogram"
Rscript ggMod.R annotation install mm10 --source Ensembl
Rscript ggMod.R annotation install hg38 --type cytoband

# resolve a path for scripting, then drop a stale download
GTF=$(Rscript ggMod.R annotation path hg38)
Rscript ggMod.R annotation remove hg19
```
