# Aggregation and statistics

Per-read plots answer "which reads carry what, where"; this page turns the same
per-call data into condition-level statements: interval methylation and
genome-wide export, two-sample tests (DMR, Kolmogorov–Smirnov), per-read
summaries and entropy, then region annotation, enrichment and the optional AI
layers (interpretation of finished tables, orchestration of a whole analysis).
Everything here consumes the reader output described in [input data and
readers](input-data.md); figures live in [other plots](other-plots.md).

## Aggregate methylation per interval

`run_segmeth()` pools calls over a BED of intervals. The counting rule is
per call, not per read: each modification call contributes only to the interval
containing its genomic position, while a read overlap-assigns to every interval
it spans. A runnable local example is [the interval
walkthrough](test-data.md#interval-analysis-from-the-existing-bams); run it
once before the examples below — it creates `output/docs/regions.bed`.

```r
segs <- run_segmeth(c(ont_b13, ont_b14), "output/docs/regions.bed",
                    mods = "5mC", labels = c("sample1", "sample2"),
                    verbose = FALSE)
```

```text
                  seg_id seg_chrom seg_start  seg_end seg_name seg_strand
 chr17:31278000-31278999     chr17  31278000 31278999        A         NA
 chr17:31279000-31279999     chr17  31279000 31279999        B         NA
 chr17:31280000-31280999     chr17  31280000 31280999        A         NA
 sample1_5mC_meth_calls sample1_5mC_unmeth_calls sample1_5mC_no_calls
                    438                     1303                    0
                    224                     1197                    0
                    505                     1358                    0
 sample1_5mC_readcount sample1_5mC_methfrac sample2_5mC_meth_calls
                    60            0.2515796                    510
                    60            0.1576355                    285
                    59            0.2710682                    735
 sample2_5mC_unmeth_calls sample2_5mC_no_calls sample2_5mC_readcount
                     1720                    0                    73
                     1790                    0                    80
                     1940                    0                    79
 sample2_5mC_methfrac
            0.2286996
            0.1373494
            0.2747664
```

Read the table as one row per interval with a `<sample>_<mod>_*` column block
per sample: call counts (`_meth_calls` / `_unmeth_calls`), reads observed and
the fraction `_methfrac = meth_calls / (meth_calls + unmeth_calls)`. Ambiguous
calls never enter the denominator. `write_segmeth(segs, path)` dumps the TSV.

| Argument | Default | Meaning / implementation |
|---|---|---|
| `bam_paths` | (none) | BAM files, one per sample |
| `intervals_bed` | (none) | BED3+ (chrom, start, end, name, strand) |
| `labels` | `NULL` | Sample labels (default: file basenames) |
| `mods` | `NULL` | Modification types to include (names like `"5mC"`, letter codes like `"m"`, or ChEBI IDs like `"27551"`, all spellings of the same mod match, including in bedMethyl column 4) |
| `meth_thresh`, `can_thresh` | `0.8` | Dual-threshold classification at read time |
| `max_reads` | `NULL` | Cap reads per BAM |
| `predict_dmr` | `FALSE` | GMM bimodality DMR prediction per interval (see below) |
| `dmr_minreads` | `8` | Min reads per group for DMR calling |
| `dmr_minratio` | `0.05` | Min group size ratio |
| `dmr_maxoverlap` | `0.15` | Max GMM component overlap fraction |
| `dmr_mindiff` | `0.3` | Min raw difference between component means |
| `pairwise_test` | `FALSE` | Run Fisher-exact two-sample test per interval |
| `RNA_mode`, `gtf_file` | `FALSE`, `NULL` | RNA naming + exon-only filtering |

Intervals within `gap = 1000` bp are merged into one `scanBam` query
(`merge_interval_ranges()`) and split back afterwards, so N index lookups
become M ≪ N. With `predict_dmr = TRUE`, per-read methylation fractions per
interval are fitted with a 1-D Gaussian mixture (`mixmodel_gmm`, EM in C); an
interval is a predicted DMR when the components separate on all of
`minreads`/`minratio`/`maxoverlap`/`mindiff`. This detects within-interval
bimodality — a different criterion from two-sample significance below.
Intervals whose scanned reads lack MM/ML tags produce a warning and retain
zero counts: these are unobserved calls, not evidence for an unmethylated
state.

## Export genome-wide methylation

`write_wgmeth()` walks a whole BAM and writes per-site (or `window`-binned)
aggregate methylation:

```r
write_wgmeth(bam, mods = "5mC", region = region, min_coverage = 3,
             output_path = "output/wgmeth_example.bedmethyl")
```

```text
 chrom    start      end mod_name n_valid n_mod meth_frac
 chr17 31270213 31270214      5mC       3     0         0
 chr17 31270330 31270331      5mC       3     3         1
 chr17 31270376 31270377      5mC       3     0         0
```

The seven-column bedMethyl-style export uses 0-based half-open coordinates.
It is not modkit's extended pileup format and cannot be passed directly to
`read_bedmethyl()`. `format = "dss"` emits 1-based DSS-ready columns instead
(chr, pos, N, X). Returns the data.frame invisibly.

## Statistics

### DMR testing

`dmr_test()` compares two samples per interval with a Fisher exact test
(batched in C) and attaches effect sizes:

```r
dm <- dmr_test(segs, exper = "sample1", control = "sample2",
               mods = "5mC", min_calls = 5)
```

```text
                  seg_id seg_chrom seg_start  seg_end seg_name seg_strand mod
 chr17:31278000-31278999     chr17  31278000 31278999        A         NA 5mC
 chr17:31279000-31279999     chr17  31279000 31279999        B         NA 5mC
 chr17:31280000-31280999     chr17  31280000 31280999        A         NA 5mC
 chr17:31281000-31281999     chr17  31281000 31281999        B         NA 5mC
 meth1 total1 meth2 total2     frac1     frac2    diff_frac     log2frac
   438   1741   510   2230 0.2515796 0.2286996  0.022880000  0.16998139
   224   1421   285   2075 0.1576355 0.1373494  0.020286070  0.22629798
   505   1863   735   2675 0.2710682 0.2747664 -0.003698186 -0.02650524
   165   1351   227   1800 0.1221318 0.1261111 -0.003979357 -0.05222638
       log2or     pvalue      padj significant  group
 0.18110319 0.09883792 0.3199547       FALSE     ns
 0.23356156 0.09713638 0.3199547       FALSE     ns
-0.02660038 0.78661157 0.9254254       FALSE     ns
-0.05177025 0.74389104 0.9015587       FALSE     ns
```

`exper` is the experimental sample and `control` the reference, so positive
effects mean the experimental sample is more modified. Each modification type
is tested independently (5mC and 5hmC get separate rows). Two effect columns
exist on purpose: `log2frac` is the log2 ratio of modified fractions
(exper/control, smoothed where a fraction is 0) and reads directly; `log2or`
is the log odds ratio of the meth/(1−meth) proportions between groups, which
weights coverage and backs the Fisher test. The
`group` gate is selectable: `pval_col` (`"padj"`/`"pvalue"`, default
`"padj"`) against `pval_cutoff` (0.05) and `logfc_col` (`"log2frac"` /
`"log2or"`, default `"log2frac"`) against `logfc_cutoff` (1 = 2-fold) decide
`significant` and `group` (`up` / `down` / `ns`, NA for untestable
intervals). The old `padj`/`min_effect` names still work as deprecated
aliases.

`dmr_test()` tests predefined intervals using pooled call counts. It does not
discover genome-wide boundaries or model biological replicate dispersion; the
GMM `predict_dmr` switch above answers a different question (within-interval
bimodality).

Two summary figures consume the `dmr_test()` table. `plot_dmr_volcano()`
plots effect against significance; `logfc_col`/`pval_col` select the columns,
`colors` takes an up/down/ns hex vector, and `bg_padj = NULL` by default keeps
the null cloud drawn so the figure cannot be misread as all-DMR.
`plot_dmr_heatmap()` draws one row per DMR with the exper/control columns, up
block above down block (`group_show`); `scale = "row"` (the default)
z-scores each row so contrasts read clearly, `scale = "none"` plots raw
fractions on `meth_range`. Tables taller than 80 rows fall back to an
unlabelled axis; `dmr_labels = c(...)` picks rows by `seg_name`/`seg_id` to
label explicitly (only those rows labelled, the 80-row budget waived).
Rendered from the ONT barcode walkthrough over
1-kb bins:

![DMR volcano over the ONT walkthrough bins](assets/dmr-volcano.webp)

Read the volcano as: x = effect size (log2 fraction ratio by default), y =
−log10 significance, blue points pass both gates, the grey cloud does not.
The heatmap shows the same intervals as rows (up block, then down block) and
the two samples as columns, row-standardised so a strong colour step between
columns is the DMR signal.

![DMR methylation heatmap over the significant bins](assets/dmr-heatmap.webp)

### Kolmogorov–Smirnov tests

`ks_test_meth()` / `ks_test_segmeth()` run a two-sample Kolmogorov–Smirnov
test in C (statistic matches `stats::ks.test`; p-value asymptotic). Use them
to ask whether the whole distribution of per-interval methylation shifted,
complementing the per-interval DMR gate:

```r
a <- segs$sample1_5mC_methfrac[segs$sample1_5mC_meth_calls >= 5]
b <- segs$sample2_5mC_methfrac[segs$sample2_5mC_meth_calls >= 5]
ks_test_meth(a, b)                       # two numeric vectors
ks_test_segmeth(segs, "sample1", "sample2")   # per mod on a segmeth frame
```

The first call filters intervals by modified-call count; the wrapper below
uses its own default inclusion rules, so its sample sizes can differ.

```text
$statistic
[1] 0.1016949

$pvalue
[1] 0.9204425

$n1
[1] 59

$n2
[1] 59

  mod statistic    pvalue n1 n2
1 5mC       0.1 0.9250857 60 60
```

### Per-read summaries and entropy

`summarize_read_mods()` counts calls per read (in C) and aggregates per
modification type — the check for how many reads actually carry the
modification:

```r
md <- read_mod_bam(bam, region = region, mods = "5mC", verbose = FALSE)
s <- summarize_read_mods(md)   # optionally file = "per_read.tsv" for the TSV
```

```text
summary:
 mod n_reads reads_with_mod frac_reads_with_mod mean_calls_per_read
 5mC     716            680           0.9497207            149.0014
reads (first two):
                              read_id mod n_modified n_canonical n_ambiguous
 005124f2-0854-46b9-b4eb-21b4a815c5f7 5mC         57          92           0
 00a2bd14-f35d-436e-8e1f-448b7a3f3a82 5mC         26          57           0
 meth_frac
 0.3825503
 0.3132530
```

`methylation_entropy()` computes methylation entropy over k-CpG haplotype
blocks: the Shannon entropy of the 2^k methylation patterns (C kernel).
Low entropy at sufficient depth means reads agree; high entropy means
stochastic or mixed methylation at neighbouring sites:

```r
e <- methylation_entropy(md, k = 4L)   # by_strand = TRUE splits +/-
```

```text
      pos n_reads entropy entropy_norm
 31269344       1       0            0
 31269346       1       0            0
 31269347       1       0            0
 31269351       1       0            0
```

`by_strand = TRUE` splits +/− strands into separate blocks.

## Region annotation and enrichment

Once a set of differential regions exists, the native post-processing chain
answers "where do they sit and what are they near": gene-feature annotation,
hypergeometric feature enrichment, region-to-gene assignment and an optional
AI interpretation. The chain runs on the same GTF already used for gene
tracks, plus an optional UCSC CpG-island BED; no annotation database is
required.

```r
# annotate a dmr_test() result (or any BED): nearest gene, signed TSS
# distance, feature class and CpG context per region
annot <- annotate_regions(dmr_res, gtf_file = gtf,
                          cpg_file = "cpgIslandExt.bed")
summarize_region_features(annot)          # feature/CpG distribution

# feature enrichment: DMRs vs the assayed background (annotate the
# background with identical parameters; the universe is your call)
bg <- annotate_regions(all_intervals, gtf_file = gtf,
                       cpg_file = "cpgIslandExt.bed")
enr <- enrich_features(annot, bg)

# gene assignment: every gene whose [TSS−5kb, TES+1kb] window (transcript
# orientation) contains a region; targets + background universe
ga <- assign_region_genes(dmr_res, gtf_file = gtf, background = all_intervals)
```

`summarize_region_features()` prints the feature/CpG distribution, and
`plot_annotation_bar()` draws it:

![Region annotation feature and CpG-context bars](assets/annotation-bar.webp)

Long-format inputs like `dmr_test()` output (one row per interval and
modification) are deduplicated to unique regions automatically; pass
`dedupe = FALSE` for per-row annotation. `feature` follows the standard
precedence (Promoter > 5'UTR > 3'UTR > Exon > Intron > Downstream > Distal
Intergenic) with strand-aware promoter windows (`tss_up`/`tss_down`, default
−2000/+1000; `promoter_level = "transcript"` opens one window per isoform
instead of one per gene), and `cpg_context` classifies Island / N_Shore /
S_Shore / N_Shelf / S_Shelf / Open Sea with `cpg_dist` to the nearest island.

Comparing fractions with ChIPseeker: `annotatePeak()` opens its promoter
window per transcript by default (`level = "transcript"`) and its TxDb
annotations carry more transcripts than an Ensembl GTF, so both widen
promoter coverage. Use `promoter_level = "transcript"` — the same semantics —
when comparing numbers against ChIPseeker, and expect the promoter share to
rise accordingly. On a chr2/13/17 hg38 CpG-island set the two levels annotate
~67% (gene) vs ~80% (transcript) of islands as Promoter, bracketing
ChIPseeker's ~70% on the same regions — differences of this size reflect the
annotation level, not a bug. The transcript level also costs several times
the gene-level GTF parse (every isoform is modelled).

GTF parsing is cached per session: the repeated calls of the chain above
(`annotate_regions()` on the DMRs and on the background,
`assign_region_genes()`, `plot_enrichment()`) share one parse per (GTF,
chromosome, promoter level, filters) combination, and a regenerated GTF file
invalidates its cache entries automatically.

GO, KEGG and GREAT enrichment are optional extensions: they activate only
when clusterProfiler (plus the species' org.*.eg.db) or rGREAT happen to be
installed, and otherwise stop with the exact manual install command. None of
them is a ggMod dependency and nothing is ever auto-installed.

```r
ego  <- enrich_go(ga$targets, universe = ga$universe, species = "mouse")
ekegg <- enrich_kegg(ga$targets, universe = ga$universe, species = "mouse")
gr   <- enrich_great(dmr_res, species = "mm10")   # online GREAT, needs rGREAT

# one-shot: assign -> enrich -> standard dotplot + barplot figure
p <- plot_enrichment(dmr_res, background = all_regions, gtf_file = gtf,
                     method = "go", species = "mouse")
save_plot(p, "enrichment.pdf")                    # raw object: attr(p, "enrichment")
```

### Native enrichment visualisations

The `plot_enrich_*()` family redraws the clusterProfiler figures with ggplot2
alone, so the enrichment figure needs no enrichplot. Every function accepts
ANY of: a clusterProfiler/ReactomePA result object, an `enrich_great()`
stacked table, or an `enrich_features()` table (the gene-membership figure
needs the clusterProfiler `geneID` column). Terms are selected by ID **or**
description (both accepted, case-insensitive, regex allowed); `NULL` keeps
the top `n_terms` rows by pvalue:

```r
plot_enrich_dotplot(ego, n_terms = 10)                # bubbles, x = fold enrichment
plot_enrich_dotplot(ego, terms = c("GO:0006354", "translation"))
plot_enrich_barplot(ego, x_metric = "log10p")         # bars over -log10(p)
plot_enrich_lollipop(ego, n_terms = 10)               # stem + tip variant
plot_enrich_genes(ego, n_terms = 8, max_genes = 30)   # term x gene membership grid

# the same functions draw the GREAT / features tables
plot_enrich_dotplot(gr,  x_metric = "log10p", color_by = "padj")
plot_enrich_barplot(enr)
```

The features-table figures below come from 20 narrow tiles in the ONT chr17
window tested against the full window's 1-kb-bin background. Read them as:
dotplot bubbles positioned by `x_metric`, sized by gene ratio (count when the
table carries clusterProfiler geneID counts), filled by significance — the
p-value colour scale maps on -log10(p) (the conventional display), so the
colourbar reads plain numbers (3, 6, 9) where bigger always means more
significant — a term with p = 1e-3 sits exactly on the tick 3 — and the
limits snap to enclosing integers so decade ticks stay inside the window;
barplot/lollipop length encodes `x_metric`; the membership grid shows which
genes drive each term.

![Feature enrichment dotplot](assets/enrich-dotplot.webp)

![Feature enrichment barplot](assets/enrich-barplot.webp)

![Feature enrichment lollipop](assets/enrich-lollipop.webp)

`x_metric` picks the x axis (`"fold"` fold enrichment or `"log10p"`),
`color_by` the fill gradient (`"pvalue"`/`"padj"`), and every figure returns
a plain ggplot with `width`/`height` attributes (save via `save_plot()`).
When clusterProfiler IS installed, its own `enrichplot::dotplot()` /
`cnetplot()` etc. stay usable directly on the object returned by
`plot_enrichment(..., plot = FALSE)`.

### AI interpretation

`interpret_enrichment()` bundles the tables above into one capped prompt and
returns a markdown interpretation from a single LLM call (non-streaming by
default; `stream = TRUE` accumulates SSE deltas through httr2). Transient
failures (network errors, HTTP 408/409/429/5xx) are retried with exponential
backoff via `max_retries`; the answer is checked against the six requested
sections and a warning lists any that are missing. It speaks the Anthropic
Messages API or any OpenAI-compatible endpoint, and uses whichever HTTP client
is already on the system (httr2, httr, or curl + jsonlite). Only summary
statistics leave the machine, and a privacy notice prints before every call.

#### Configuring the AI endpoint

The key never comes from a CLI flag or a webui field, so it cannot leak into
shell history or logs: it resolves from an explicit function argument, an
environment variable, or the user-level config file written by
`ggmod_ai_setup()` (see below). Resolution order: explicit function argument >
environment variable > `ai.conf` > default.

| Variable | Purpose | Default |
|----------|---------|---------|
| `GG_MOD_AI_API_KEY` | API key; the generic key, honoured for both providers | none, required |
| `GG_MOD_AI_PROVIDER` | `anthropic` or `openai` | `anthropic` |
| `GG_MOD_AI_BASE_URL` | API endpoint (proxies / OpenAI-compatible services) | the provider's official URL |
| `GG_MOD_AI_MODEL` | Model name | `claude-sonnet-4-5` / `gpt-4o`; required when `GG_MOD_AI_BASE_URL` is custom (e.g. `deepseek-chat`) |
| `GG_MOD_AI_CONFIG` | Location of the credential file written by `ggmod_ai_setup()` | `tools::R_user_dir("ggMod", "config")/ai.conf` |

When `GG_MOD_AI_API_KEY` is unset, the provider-native `ANTHROPIC_API_KEY` or
`OPENAI_API_KEY` is used as fallback, so an existing official key works
without extra setup.

The simplest persistent setup is the user-level file written by
`ggmod_ai_setup()`, which all AI entry points read after the environment
variables:

```r
ggmod_ai_setup(api_key = "sk-...", base_url = "https://api.deepseek.com/v1",
               model = "deepseek-chat")     # provider = "openai" by default
```

It writes `provider`, `api_key`, `base_url` and `model` to
`~/.config/R/ggMod/ai.conf` with permissions 0600 (path overridable with
`GG_MOD_AI_CONFIG`), replacing the file on each call. `ggmod_agent()` uses the
same resolution — see [agent mode](agent.md#set-up-the-endpoint).

Alternatively keep them in `~/.Renviron` (one `NAME=value` per line;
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

In the web interface the Provider and Model fields mirror `--ai-provider` /
`--ai-model`; the key still comes from the environment only.

```r
md <- interpret_enrichment(annotated = annot, feature_enrichment = enr,
                           gene_assignment = ga,
                           extra_context = "2 reps, treatment vs control")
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

## AI analysis orchestration

One level above interpretation: instead of reading finished result tables,
`plan_analysis()` reads the DATA INVENTORY (file paths, sizes, assay labels —
never file contents) plus the analysis GOAL and orchestrates — which ggMod
functions to run, in what order, with which arguments, ending in a runnable R
script skeleton.

```r
plan <- plan_analysis(
  inventory = list(
    list(path = "ko.bam",  assay = "dna_bam", label = "KO"),
    list(path = "wt.bam",  assay = "dna_bam", label = "WT"),
    list(path = "mm10.gtf.gz", assay = "gtf"),
    list(path = "regions.bed", assay = "bed")),
  goal = "find DMRs between KO and WT",
  samples = c("KO", "WT"), species = "mouse", genome = "mm10")

attr(plan, "source")          # "ai" or "heuristic"
writeLines(attr(plan, "md"), "plan.md")
writeLines(plan$script, "plan.R")   # runnable skeleton: parse -> QC -> locus ->
                                  # segmeth -> DMR -> annotate -> enrich
```

The inventory can also be a plain character vector of paths (kinds are
guessed from extensions); `assay` labels
(`dna_bam`/`rna_bam`/`bedmethyl`/`bigwig`/`gtf`/`bed`/`extract`) sharpen the
recommendation when extensions are ambiguous. The model may only recommend
functions from the built-in capability catalogue (unknown names are dropped
with a warning) and must return strict JSON (strategy/steps/script/caveats);
a missing script is synthesised from the steps it did give.

`ai = FALSE` (CLI `--no-ai`, no key needed) builds the deterministic
heuristic plan locally from the inventory file kinds — the same skeleton the
AI path is asked to improve on. The AI endpoint and key use the same
`ai_config()` resolution as `interpret_enrichment()` above.

The CLI exposes it as `recommend`; the webui enrich tab has an "AI plan" view
(goal box + data-file uploads). On AI failure the webui degrades to the
heuristic plan with a warning instead of erroring.

```bash
Rscript ggMod.R recommend ko.bam,wt.bam,genes.gtf.gz,regions.bed \
  --goal "find DMRs between KO and WT" \
  --samples KO,WT --species mouse --genome mm10
# writes plan_<date>_plan.md + plan_<date>_plan.R (--output overrides the stem)
```

## Region objects and annotation cache

`as_regions()` normalises BED/TSV paths or data.frames into `region_id`,
`chrom`, `start`, `end` (1-based inclusive), deduplicating repeated regions
by default. `new_regions()` constructs that class from an already normalised
data.frame. Use the same genome, coordinate conversion and annotation
settings for targets and their assayed background.

```r
source("docs/example-data.R")
regs <- as_regions(data.frame(chrom = "chr17", start = 31278000L, end = 31338000L))
a <- annotate_regions(regs, gtf_file = gtf)
list_annotations()                    # catalogue and local installation status
# install_annotation("hg38")          # optional download into the user cache
# cached_gtf <- annotation_path("hg38") # resolve an installed annotation
```

`print_annotations()` formats catalogue rows; `annotation_path()` resolves
cached files and does not download them. A custom local GTF needs no
catalogue install.
