# Aggregation and statistics

← Back to the [documentation index](README.md)

## Aggregation and statistics

`run_segmeth()` aggregates per-call data over BED intervals, every modification call counts only in the interval containing its genomic position, while reads overlap-assign to each interval they span:

```r
segs <- run_segmeth(c("sample1.bam", "sample2.bam"), "regions.bed",
                    mods = "5mC", labels = c("sample1", "sample2"),
                    verbose = FALSE)
```

```text
cols: seg_id, seg_chrom, seg_start, seg_end, seg_name, seg_strand,
      sample1_5mC_meth_calls, sample1_5mC_unmeth_calls, sample1_5mC_no_calls,
      sample1_5mC_readcount, sample1_5mC_methfrac, sample2_5mC_meth_calls, ...

                   seg_id seg_chrom seg_strand sample1_5mC_readcount
1 chr19:56722083-56723082     chr19                            21
2 chr19:56710083-56711082     chr19                            20
3 chr19:57486083-57487082     chr19                            24
```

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
| `rna_mode`, `gtf_file` | `FALSE`, `NULL` | RNA naming + exon-only filtering |

Intervals within `gap = 1000` bp are merged into one `scanBam` query (`merge_interval_ranges()`) and split back afterwards, N index lookups become M ≪ N. With `predict_dmr = TRUE`, per-read methylation fractions per interval are fitted with a 1-D Gaussian mixture (`mixmodel_gmm`, EM in C) and an interval is a predicted DMR when the components separate on all of `minreads`/`minratio`/`maxoverlap`/`mindiff`. `write_segmeth(segs, path)` dumps the TSV.

`write_wgmeth()` walks a whole BAM and writes per-site (or `window`-binned) aggregate methylation:

```r
write_wgmeth("sample1.bam", mods = "5mC", chroms = "chr19", min_coverage = 3,
             output_path = "output/wgmeth_example.bedmethyl")
```

```text
chrom  start      end    mod_name n_valid n_mod meth_frac
chr19  55775817 55775818 5mC      3       0     0
chr19  55776065 55776066 5mC      3       3     1
chr19  55776103 55776104 5mC      3       3     1
```

`format = "dss"` emits DSS-ready columns instead (chr, pos, N, X). Returns the data.frame invisibly.

### Statistics

`dmr_test()`, two-sample Fisher exact (batched in C) with effect sizes:

```r
dm <- dmr_test(segs, sample1 = "sample1", sample2 = "sample2",
               mods = "5mC", min_calls = 5)
```

```text
cols: seg_id, seg_chrom, seg_start, seg_end, seg_name, seg_strand, mod,
      meth1, total1, meth2, total2, frac1, frac2, diff_frac, log2or,
      pvalue, padj, significant

                   seg_id seg_chrom seg_start  seg_end seg_name mod meth1 total1
1 chr19:56722083-56723082     chr19  56722083 56723082      LOW 5mC    10    119
2 chr19:56710083-56711082     chr19  56710083 56711082      LOW 5mC     3     81
3 chr19:57486083-57487082     chr19  57486083 57487082      LOW 5mC     1     42
4 chr19:55826083-55827082     chr19  55826083 55827082      LOW 5mC     4    113
  meth2 total2      frac1      frac2   diff_frac    log2or      pvalue
1     4    161 0.08403361 0.02484472  0.05918889  1.746813 2.892938e-02
2     9     88 0.03703704 0.10227273 -0.06523569 -1.422310 1.357241e-01
3    21     52 0.02380952 0.40384615 -0.38003663 -4.239062 5.724615e-06
4    12     91 0.03539823 0.13186813 -0.09646990 -1.935835 1.638897e-02
        padj significant
1 5.133873e-02       FALSE
2 1.988632e-01       FALSE
3 2.096929e-05        TRUE
4 3.118738e-02        TRUE
```

Each mod type is tested independently (5mC and 5hmC get separate rows); `padj_method` (default BH), `alpha` and `min_effect` (log2 odds ratio) control the `significant` flag.

`ks_test_meth()` / `ks_test_segmeth()`, two-sample Kolmogorov-Smirnov in C (statistic matches `stats::ks.test`; p-value asymptotic):

```r
a <- segs$sample1_5mC_methfrac[segs$sample1_5mC_meth_calls >= 5]
b <- segs$sample2_5mC_methfrac[segs$sample2_5mC_meth_calls >= 5]
ks_test_meth(a, b)                       # two numeric vectors
ks_test_segmeth(segs, "sample1", "sample2")   # per mod on a segmeth frame
```

```text
$statistic
[1] 0.1548093
$pvalue
[1] 0
$n1
[1] 1968
$n2
[1] 1950

  mod statistic pvalue   n1   n2
1 5mC    0.1475      0 2000 2000
```

`summarize_read_mods()` counts per read (in C) and aggregates per mod:

```r
s <- summarize_read_mods(md)   # optionally file = "per_read.tsv" for the TSV
```

```text
$summary:
  mod n_reads reads_with_mod frac_reads_with_mod mean_calls_per_read
1 5mC    2776           2606           0.9387608            220.5594

$reads cols: read_id, mod, n_modified, n_canonical, n_ambiguous, meth_frac
                               read_id mod n_modified n_canonical n_ambiguous
1 00093e2d-04c6-4132-b1ed-394ce711a726 5mC         13          11           0
2 00096b73-7e64-4dd5-a083-e36e023923e9 5mC        360         417           0
  meth_frac
1 0.5416667
2 0.4633205
```

`methylation_entropy()` computes methylation entropy over k-CpG haplotype blocks (Shannon entropy of the 2^k methylation patterns, C kernel):

```r
e <- methylation_entropy(md, k = 4L)   # by_strand = TRUE splits +/-
```

```text
cols: pos, n_reads, entropy, entropy_norm

       pos n_reads entropy entropy_norm
1 55756437       1       0            0
2 55756686       1       0            0
3 55756764       1       0            0
4 55756839       1       0            0
```

`by_strand = TRUE` splits +/− strands into separate blocks.

## Region annotation and DMR enrichment

Once you have a set of differential regions, the native post-processing chain answers "where do they sit and what are they near": region-annotation annotation, hypergeometric feature enrichment, GREAT-style gene assignment and an optional AI interpretation. Everything in this section runs on the same GTF you already use for gene tracks, plus an optional UCSC CpG-island BED; no annotation database is required.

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

Long-format inputs like `dmr_test()` output (one row per interval and modification) are deduplicated to unique regions automatically; pass `dedupe = FALSE` for per-row annotation. `feature` follows the region annotator precedence (Promoter > 5'UTR > 3'UTR > Exon > Intron > Downstream > Distal Intergenic) with strand-aware promoter windows (`tss_up`/`tss_down`, default −2000/+200), and `cpg_context` classifies Island / N_Shore / S_Shore / N_Shelf / S_Shelf / Open Sea with `cpg_dist` to the nearest island.

GO, KEGG and GREAT enrichment are optional extensions: they activate only when clusterProfiler (plus the species' org.*.eg.db) or rGREAT happen to be installed, and otherwise stop with the exact manual install command, none of them is a ggMod dependency and nothing is ever auto-installed.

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

`x_metric` picks the x axis (`"fold"` fold enrichment or `"log10p"`),
`color_by` the fill gradient (`"pvalue"`/`"padj"`), and every figure returns
a plain ggplot with `width`/`height` attributes (save via `save_plot()`).
When clusterProfiler IS installed, its own `enrichplot::dotplot()` /
`cnetplot()` etc. stay usable directly on the object returned by
`plot_enrichment(..., plot = FALSE)`.

`interpret_enrichment()` bundles the tables above into one capped prompt and returns a markdown interpretation from a single non-streaming LLM call. It speaks the Anthropic Messages API or any OpenAI-compatible endpoint, and uses whichever HTTP client is already on the system (httr2, httr, or curl + jsonlite). Only summary statistics leave the machine, and a privacy notice prints before every call.

### Configuring the AI endpoint

The API key is deliberately read from environment variables only, never from a CLI flag or a webui field, so it cannot leak into shell history or logs. Resolution order: explicit function argument > environment variable > default.

| Variable | Purpose | Default |
|----------|---------|---------|
| `GG_MOD_AI_API_KEY` | API key; the generic key, honoured for both providers | none, required |
| `GG_MOD_AI_PROVIDER` | `anthropic` or `openai` | `anthropic` |
| `GG_MOD_AI_BASE_URL` | API endpoint (proxies / OpenAI-compatible services) | the provider's official URL |
| `GG_MOD_AI_MODEL` | Model name | `claude-opus-5` / `gpt-4o` |

When `GG_MOD_AI_API_KEY` is unset, the provider-native `ANTHROPIC_API_KEY` or `OPENAI_API_KEY` is used as fallback, so an existing official key works without extra setup.

The persistent place for these is `~/.Renviron` (one `NAME=value` per line; `usethis::edit_r_environ()` opens it); restart the R session afterwards, or call `readRenviron("~/.Renviron")`. For a single session, `Sys.setenv(GG_MOD_AI_API_KEY = "sk-...")` also works, and `interpret_enrichment(..., api_key = "sk-...")` passes one ad hoc without touching the environment.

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

In the web interface the Provider and Model fields mirror `--ai-provider` / `--ai-model`; the key still comes from the environment only.

```r
md <- interpret_enrichment(annotated = annot, feature_enrichment = enr,
                           gene_assignment = ga,
                           extra_context = "2 reps, treatment vs control")
writeLines(md, "interpretation.md")
```

The CLI wraps the whole chain: `annotate` writes one TSV, `enrich` fans out into `<stem>_feature_enrichment.tsv`, `_gene_targets.tsv`, `_go.tsv`, `_kegg.tsv`, `_great.tsv` and `_interpretation.md` (only the pieces you ask for), and accepts the previous annotate TSV as input so the annotation step runs once.

```bash
Rscript ggMod.R annotate dmr.bed --gtf mm10.gtf.gz --cpg cpgIslandExt.bed \
  --output annotated.tsv
Rscript ggMod.R enrich annotated.tsv --gtf mm10.gtf.gz \
  --background bg_intervals.bed --go --species mouse --ai \
  --output enrich_run
```

## AI analysis orchestration

One level above interpretation: instead of reading finished result tables,
`plan_analysis()` reads the DATA INVENTORY (file paths, sizes, assay labels — never file
contents) plus the analysis GOAL and orchestrates — which ggMod functions to run, in what
order, with which arguments, ending in a runnable R script skeleton.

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

The inventory can also be a plain character vector of paths (kinds are guessed from
extensions); `assay` labels (`dna_bam`/`rna_bam`/`bedmethyl`/`bigwig`/`gtf`/`bed`/`extract`)
sharpen the recommendation when extensions are ambiguous. The model may only recommend
functions from the built-in capability catalogue (unknown names are dropped with a warning)
and must return strict JSON (strategy/steps/script/caveats); a missing script is synthesised
from the steps it did give.

`ai = FALSE` (CLI `--no-ai`, no key needed) builds the deterministic heuristic plan locally
from the inventory file kinds — the same skeleton the AI path is asked to improve on. The AI
endpoint and key use the same `ai_config()` resolution as `interpret_enrichment()` above.

The CLI exposes it as `recommend`; the webui enrich tab has an "AI plan" view (goal box +
data-file uploads). On AI failure the webui degrades to the heuristic plan with a warning
instead of erroring.

```bash
Rscript ggMod.R recommend ko.bam,wt.bam,genes.gtf.gz,regions.bed \
  --goal "find DMRs between KO and WT" \
  --samples KO,WT --species mouse --genome mm10
# writes plan_<date>_plan.md + plan_<date>_plan.R (--output overrides the stem)
```
