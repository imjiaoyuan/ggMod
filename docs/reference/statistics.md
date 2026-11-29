# Aggregation and statistics


Generated from source signatures and R help, with curated examples/caveats.
Run examples from the repository root after `source("docs/reference-data.R")`.
That setup reads a bounded local BAM window, creates interval/cache inputs under
`output/docs/reference/`, and defines the variables used below.
Example labels describe prerequisites, not a claim that optional services were tested.

## dmr_test

Compares modification levels between two samples interval by interval with Fisher's exact
test (batched in C), reporting per-modification effect sizes and BH-adjusted p-values.
Each modification type is tested independently, so 5mC and 5hmC (h vs m) get separate
statistics. The first sample is the experimental condition, the second the control:
positive effects mean the experimental sample is more modified.

Source: [R/calc-segmeth.R](../../R/calc-segmeth.R#L693) · R help: `?dmr_test` · [Rd source](../../man/dmr_test.Rd)

```r
dmr_test(
  segmeth_data,
  exper,
  control,
  mods = NULL,
  min_calls = 1L,
  padj_method = "BH",
  pval_col = "padj",
  pval_cutoff = 0.05,
  logfc_col = "log2frac",
  logfc_cutoff = 1,
  padj = NULL,
  min_effect = NULL
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `segmeth_data` | `required` | data.frame from [run_segmeth()] |
| `exper` | `required` | Sample labels to compare (experimental first, control second; both must exist in the data) |
| `control` | `required` | Sample labels to compare (experimental first, control second; both must exist in the data) |
| `mods` | `NULL` | Modification types to test (NULL = all found) |
| `min_calls` | `1L` | Minimum total calls (modified + canonical) per interval in BOTH samples for the interval to be testable (default: 1) |
| `padj_method` | `"BH"` | Multiple-testing correction, see [stats::p.adjust()] |
| `pval_col` | `"padj"` | Which p column drives the `group` call: `"padj"` (default) or `"pvalue"`. |
| `pval_cutoff` | `0.05` | Significance cutoff on `pval_col` (default 0.05). |
| `logfc_col` | `"log2frac"` | Which effect column drives the `group` call: `"log2frac"` (default; log2 ratio of modified fractions, exper/control) or `"log2or"` (log2 odds ratio). |
| `logfc_cutoff` | `1` | Minimum absolute `logfc_col` for up/down (default 1 = 2-fold change). `group` is "up" when `pval_col < pval_cutoff` and `logfc_col >= logfc_cutoff`, "down" mirrored at `-logfc_cutoff`, "ns" for tested intervals that pass neither gate. |
| `padj` | `NULL` | Deprecated aliases for `pval_cutoff` and `logfc_cutoff`; they redirect with a warning and only apply when the new argument was not supplied. |
| `min_effect` | `NULL` | Deprecated aliases for `pval_cutoff` and `logfc_cutoff`; they redirect with a warning and only apply when the new argument was not supplied. |

### Return value

Long-format data.frame: seg_* columns plus mod, meth1, total1, meth2, total2, frac1,
frac2, diff_frac, log2frac, log2or, pvalue, padj, significant and group. 1/frac1 always
refer to `exper`, 2/frac2 to `control`. `log2frac` is the log2 ratio of modified
fractions (exper/control; zero-count sides use the Haldane-Anscombe smoothed estimate so
the column stays finite). `significant` is the logical pval/logfc gate; `group`
classifies each tested interval as "up"/"down"/"ns" (NA when not testable). The sample
order is attached as attributes `sample1` (exper) and `sample2` (control) for the
plotting functions. Non-testable intervals carry NA statistics.

### Use and limits

Two-sample pooled-count Fisher exact tests on predefined intervals. Does not model biological replicate dispersion or discover boundaries. The group gate is selectable: pval_col x pval_cutoff and logfc_col x logfc_cutoff (defaults padj < 0.05, |log2frac| >= 1).

Direct checks in this function (literal message parts; values may be appended):

- Error: sample ' ... ' not found in segmeth columns; available:
- Error: no comparable modification columns found for samples ... /
- Warning: dmr_test(padj = ) is deprecated; use pval_cutoff =
- Warning: dmr_test(min_effect = ) is deprecated; use logfc_cutoff =

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
dmr_test(segs, "sample1", "sample2", mods = "5mC", min_calls = 5)
```

## ks_test_meth

Compares two distributions of methylation fractions (e.g. per-position or per-interval
values from two samples) with the two-sample Kolmogorov-Smirnov test, computed in C. The
statistic matches [stats::ks.test] exactly; the p-value uses the asymptotic Kolmogorov
distribution (equivalent to `ks.test(..., exact = FALSE)`).

Source: [R/calc-stats.R](../../R/calc-stats.R#L14) · R help: `?ks_test_meth` · [Rd source](../../man/ks_test_meth.Rd)

```r
ks_test_meth(x, y)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `x` | `required` | Numeric vectors of methylation fractions in [0,1]; NA values are dropped. |
| `y` | `required` | Numeric vectors of methylation fractions in [0,1]; NA values are dropped. |

### Return value

List with `statistic` (sup|F1-F2|), `pvalue`, `n1`, `n2`. NA statistics when either input
is empty after NA removal.

### Use and limits

Returns statistic/pvalue/n1/n2. The p-value is asymptotic; input filtering and ties affect interpretation.

### Example (synthetic)

```r
ks_test_meth(c(0.1, 0.2, 0.3), c(0.6, 0.7, 0.8))
```

## ks_test_segmeth

Runs [ks_test_meth()] per modification type on the `_methfrac` columns of a
[run_segmeth()] result, comparing two samples.

Source: [R/calc-stats.R](../../R/calc-stats.R#L37) · R help: `?ks_test_segmeth` · [Rd source](../../man/ks_test_segmeth.Rd)

```r
ks_test_segmeth(segmeth_data, sample1, sample2, mods = NULL)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `segmeth_data` | `required` | data.frame from [run_segmeth()] |
| `sample1` | `required` | Sample labels to compare |
| `sample2` | `required` | Sample labels to compare |
| `mods` | `NULL` | Modification types to test (NULL = all found) |

### Return value

data.frame with mod, statistic, pvalue, n1, n2 (one row per mod)

### Use and limits

One row per modification. To apply a custom coverage filter, construct numeric vectors and call ks_test_meth() explicitly.

Direct checks in this function (literal message parts; values may be appended):

- Error: sample ' ... ' not found in segmeth columns; available:
- Error: no comparable methfrac columns found for samples ... /

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
ks_test_segmeth(segs, "sample1", "sample2", mods = "5mC")
```

## methylation_entropy

Computes methylation entropy (epiallele diversity) per sliding window of `k` consecutive
called sites: reads covering all `k` sites vote a k-bit methylation pattern, and the
Shannon entropy (bits) of the pattern distribution is reported. Reads with ambiguous
calls in a window are skipped. The normalized value divides by `k - 1`.

Source: [R/calc-stats.R](../../R/calc-stats.R#L181) · R help: `?methylation_entropy` · [Rd source](../../man/methylation_entropy.Rd)

```r
methylation_entropy(mod_data, k = 4L, mod = NULL, by_strand = FALSE)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `mod_data` | `required` | data.frame as returned by [read_mod_bam()] / [read_rna_bam()] (needs read_id, pos, call; strand when `by_strand = TRUE`). |
| `k` | `4L` | Window size in sites, 1-16 (default 4). |
| `mod` | `NULL` | Modification type to restrict to (NULL = use all rows). |
| `by_strand` | `FALSE` | Compute entropy separately per strand (default FALSE). |

### Return value

data.frame with pos (window start), n_reads, entropy, entropy_norm; a `strand` column is
present when `by_strand = TRUE`. Windows with no fully-covering read carry NA.

### Use and limits

Shannon entropy of observed k-site call patterns, not whole-genome sequence entropy. Sparse blocks can contain too few reads; inspect n_reads and optional strand splitting.

Additional R help details:

Use `by_strand = TRUE` for strand-specific data: on the same strand a read only calls its
own strand's cytosines, so mixed- strand site runs (a CpG's two positions land on
adjacent sites) have no fully-covering read and yield NA unless strands are split.

Direct checks in this function (literal message parts; values may be appended):

- Error: mod_data is missing column(s):
- Error: mod filter requested but mod_data has no mod_name column

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
methylation_entropy(md5, k = 4L, mod = "5mC")
```

## run_segmeth

Run segmeth: aggregate methylation over BED intervals

Source: [R/calc-segmeth.R](../../R/calc-segmeth.R#L109) · R help: `?run_segmeth` · [Rd source](../../man/run_segmeth.Rd)

```r
run_segmeth(
  bam_paths,
  intervals_bed,
  labels = NULL,
  mods = NULL,
  meth_thresh = 0.8,
  can_thresh = 0.8,
  max_reads = NULL,
  predict_dmr = FALSE,
  dmr_minreads = 8,
  dmr_minratio = 0.05,
  dmr_maxoverlap = 0.15,
  dmr_mindiff = 0.3,
  pairwise_test = FALSE,
  verbose = TRUE,
  RNA_mode = FALSE,
  ...,
  gtf_file = NULL
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `bam_paths` | `required` | Character vector of BAM file paths |
| `intervals_bed` | `required` | Path to a BED3+ file (chrom, start, end, name, strand) |
| `labels` | `NULL` | Optional sample labels |
| `mods` | `NULL` | Modification types to include (NULL = all) |
| `meth_thresh` | `0.8` | Modified threshold (default: 0.8) |
| `can_thresh` | `0.8` | Canonical threshold (default: 0.8) |
| `max_reads` | `NULL` | Max reads per segment (NULL = all) |
| `predict_dmr` | `FALSE` | If TRUE, predict DMR status per interval using GMM |
| `dmr_minreads` | `8` | Minimum reads per group for DMR (default: 8) |
| `dmr_minratio` | `0.05` | Minimum group size ratio for DMR (default: 0.05) |
| `dmr_maxoverlap` | `0.15` | Maximum overlap fraction for DMR (default: 0.15) |
| `dmr_mindiff` | `0.3` | Minimum raw difference for DMR (default: 0.3) |
| `pairwise_test` | `FALSE` | If TRUE, run a two-sample DMR test (Fisher exact + effect size via [dmr_test()]) between the first two samples and append `dmr_{mod}_log2or\|_pvalue\|_padj\|_sig` columns per modification type. Requires exactly 2 samples. |
| `verbose` | `TRUE` | Print progress (default: TRUE) |
| `RNA_mode` | `FALSE` | If `TRUE`, read BAMs as RNA modifications via `read_rna_bam` (renames mod codes to `m6A`/`m5C`/..., aggregates per-interval in R via `findOverlaps` instead of the DNA C batch path). |
| `...` | `forwarded arguments` | Deprecated RNA-family spellings (`rna_mode` etc.) still arrive here and redirect to the capitalised name with a warning; anything else is reported as an unknown argument. |
| `gtf_file` | `NULL` | Optional bgzip+tabix GTF; when `RNA_mode = TRUE` and supplied, calls are filtered to exon regions before aggregation. |

### Return value

data.frame with segmeth columns. When `predict_dmr = TRUE`, additional `_dmr`,
`_dmr_means`, `_dmr_groups`, `_dmr_diff` columns per sample.

### Use and limits

BED input is 0-based half-open; returned region coordinates are 1-based inclusive. Counts are per call, readcounts per overlap. Untagged intervals warn with zero counts. GMM predictions are within-interval bimodality.

Additional R help details:

Processes BAM files across BED intervals, computing per-interval methylation fractions
for each sample x modification combination. Uses batch C processing
(`C_process_segmeth_batch`) for performance.

Direct checks in this function (literal message parts; values may be appended):

- Error: BED file not found:
- Error: No valid BED intervals found in: ... Expected BED3+ format: chrom start end [name]
- Error: pairwise_test requires exactly 2 samples, got
- Warning: ` ... ` is deprecated; use ` ... `.
- Warning: Ignoring unknown run_segmeth argument(s):
- Warning: interval(s) had reads but no MM/ML tags and ... were skipped (counts left at zero):

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
run_segmeth(c(ont_b13, ont_b14), interval_bed, labels = c("sample1", "sample2"),
            mods = "5mC", verbose = FALSE)
```

## summarize_read_mods

Counts modification calls per read and modification type (computed in C), and aggregates
per modification: number of covered reads, reads with at least one modified call, the
fraction of modified reads, and mean calls per read.

Source: [R/calc-stats.R](../../R/calc-stats.R#L86) · R help: `?summarize_read_mods` · [Rd source](../../man/summarize_read_mods.Rd)

```r
summarize_read_mods(mod_data, file = NULL)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `mod_data` | `required` | data.frame as returned by [read_mod_bam()] / [read_rna_bam()] (needs read_id, call, mod_name). An optional `sample` column splits the summary by sample. |
| `file` | `NULL` | Optional TSV path for the per-read table |

### Return value

List with `reads` (read_id, mod, n_modified, n_canonical, n_ambiguous, meth_frac) and
`summary` (mod, n_reads, reads_with_mod, frac_reads_with_mod, mean_calls_per_read); both
carry `sample` when the input does.

### Use and limits

Returns separate reads and summary tables. Reads and modification-call totals are distinct units; reads can have many calls.

Additional R help details:

Reads with zero calls for a mod never appear in per-call data, so all fractions are
relative to covered reads (reads with at least one call). Ambiguous calls are counted but
excluded from `meth_frac`.

Direct checks in this function (literal message parts; values may be appended):

- Error: mod_data is missing column(s):

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
summarize_read_mods(md5)
```

## write_segmeth

Write segmeth results to TSV

Source: [R/calc-segmeth.R](../../R/calc-segmeth.R#L639) · R help: `?write_segmeth` · [Rd source](../../man/write_segmeth.Rd)

```r
write_segmeth(segmeth_data, output_path)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `segmeth_data` | `required` | data.frame from run_segmeth() |
| `output_path` | `required` | Output file path |

### Return value

Invisibly returns the output path

### Use and limits

Writes the supplied frame as a TSV and returns the path invisibly. It does not perform another aggregation.

### Example (local)

```r
write_segmeth(segs, file.path(ref_output, "segmeth.tsv"))
```

## write_wgmeth

Reads BAM MM/ML tags genome-wide and writes per-site methylation counts in bedMethyl or
DSS format. Uses `C_aggregate_mod_counts` for high-performance aggregation.

Source: [R/calc-wgmeth.R](../../R/calc-wgmeth.R#L33) · R help: `?write_wgmeth` · [Rd source](../../man/write_wgmeth.Rd)

```r
write_wgmeth(
  bam_path,
  mods = NULL,
  meth_thresh = 0.8,
  can_thresh = 0.8,
  window = 1,
  min_coverage = 1,
  chroms = NULL,
  region = NULL,
  format = c("bedmethyl", "dss"),
  output_path = NULL,
  RNA_mode = FALSE,
  ...,
  gtf_file = NULL
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `bam_path` | `required` | Path to a BAM file with MM/ML tags |
| `mods` | `NULL` | Character vector of modification types to include (NULL = all) |
| `meth_thresh` | `0.8` | Modified base probability threshold (default: 0.8) |
| `can_thresh` | `0.8` | Canonical base probability threshold (default: 0.8) |
| `window` | `1` | Bin width in base pairs (default: 1 = per-base) |
| `min_coverage` | `1` | Minimum total calls (modified + canonical) per site |
| `chroms` | `NULL` | Character vector of chromosomes to include (NULL = all) |
| `region` | `NULL` | One or more genomic regions "chr:start-end" restricting the indexed scan; see `read_mod_bam()`. |
| `format` | `c("bedmethyl", "dss")` | Output format: "bedmethyl" or "dss" |
| `output_path` | `NULL` | Optional file path for output TSV. If NULL, returns data.frame. |
| `RNA_mode` | `FALSE` | If `TRUE`, read as RNA modifications (renames mod codes to `m6A`/`m5C`/..., uses `read_rna_bam`) instead of the default DNA reader. |
| `...` | `forwarded arguments` | Deprecated RNA-family spellings (`rna_mode` etc.) still arrive here and redirect to the capitalised name with a warning; anything else is reported as an unknown argument. |
| `gtf_file` | `NULL` | Optional bgzip+tabix GTF; when `RNA_mode = TRUE` and supplied, calls are filtered to exon regions before aggregation. |

### Return value

Invisibly returns the output data.frame

### Use and limits

Returns the table invisibly. The bedmethyl option is a headered seven-column ggMod summary, not modkit extended pileup. Region restricts fetched reads; export positions may extend beyond it.

Direct checks in this function (literal message parts; values may be appended):

- Error: No modification data found in BAM
- Warning: ` ... ` is deprecated; use ` ... `.
- Warning: Ignoring unknown write_wgmeth argument(s):

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
write_wgmeth(bam, region = region, mods = "5mC", format = "dss",
             output_path = file.path(ref_output, "wgmeth.tsv"))
```
