# Region annotation, enrichment and AI


Generated from source signatures and R help, with curated examples/caveats.
Run examples from the repository root after `source("docs/reference-data.R")`.
That setup reads a bounded local BAM window, creates interval/cache inputs under
`output/docs/reference/`, and defines the variables used below.
Example labels describe prerequisites, not a claim that optional services were tested.

## ai_complete

One completion call over either protocol

Source: [R/calc-interpret.R](../../R/calc-interpret.R#L261) · R help: `?ai_complete` · [Rd source](../../man/ai_complete.Rd)

```r
ai_complete(
  prompt,
  system_prompt = NULL,
  provider = NULL,
  api_key = NULL,
  base_url = NULL,
  model = NULL,
  max_tokens = 4096L,
  timeout_sec = 180,
  max_retries = 3L,
  stream = FALSE
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `prompt` | `required` | User prompt. |
| `system_prompt` | `NULL` | Optional system prompt. |
| `provider` | `NULL` | Overrides; environment variables `GG_MOD_AI_PROVIDER` / `GG_MOD_AI_API_KEY` / `GG_MOD_AI_BASE_URL` / `GG_MOD_AI_MODEL` supply the rest (see `interpret_enrichment` for the full resolution rules and provider examples). A custom `base_url` requires an explicit model. |
| `api_key` | `NULL` | Overrides; environment variables `GG_MOD_AI_PROVIDER` / `GG_MOD_AI_API_KEY` / `GG_MOD_AI_BASE_URL` / `GG_MOD_AI_MODEL` supply the rest (see `interpret_enrichment` for the full resolution rules and provider examples). A custom `base_url` requires an explicit model. |
| `base_url` | `NULL` | Overrides; environment variables `GG_MOD_AI_PROVIDER` / `GG_MOD_AI_API_KEY` / `GG_MOD_AI_BASE_URL` / `GG_MOD_AI_MODEL` supply the rest (see `interpret_enrichment` for the full resolution rules and provider examples). A custom `base_url` requires an explicit model. |
| `model` | `NULL` | Overrides; environment variables `GG_MOD_AI_PROVIDER` / `GG_MOD_AI_API_KEY` / `GG_MOD_AI_BASE_URL` / `GG_MOD_AI_MODEL` supply the rest (see `interpret_enrichment` for the full resolution rules and provider examples). A custom `base_url` requires an explicit model. |
| `max_tokens` | `4096L` | Response token cap. |
| `timeout_sec` | `180` | Request timeout. |
| `max_retries` | `3L` | Retries for transient failures (network errors, HTTP 408/409/429 and 5xx) with exponential backoff (0.5 s, 1 s, 2 s, capped at 8 s; override the base with `options(ggMod.ai_backoff =)`). |
| `stream` | `FALSE` | Stream the response over SSE (requires the httr2 client); text deltas are accumulated and returned in `content`. |

### Return value

list(content, usage, model, provider).

### Use and limits

Sends the supplied prompt to a configured provider. Needs a key/model/base URL; returns content, usage, model and provider. Avoid including sensitive raw data in custom prompts.

Direct checks in this function (literal message parts; values may be appended):

- Error: stream = TRUE requires the httr2 package (installed client: ... )
- Error: AI request failed after ... attempt(s):
- Error: AI request returned HTTP
- Error: AI stream error:
- Error: AI response carried no text (model ' ... ')

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (network)

```r
ai_complete("Explain the supplied enrichment result concisely.")
```

## annotate_regions

Assigns each region (DMR, peak, any BED interval) its nearest gene, signed distance to
that gene's TSS, genomic feature, and CpG-island context. The annotation is computed
natively from a GTF (the same file used for gene tracks) and an optional UCSC CpG-island
BED — no annotation database required.

Source: [R/calc-annotate.R](../../R/calc-annotate.R#L517) · R help: `?annotate_regions` · [Rd source](../../man/annotate_regions.Rd)

```r
annotate_regions(
  regions,
  gtf_file,
  cpg_file = NULL,
  tss_up = 2000L,
  tss_down = 1000L,
  promoter_level = c("gene", "transcript"),
  shore = 2000L,
  shelf = 2000L,
  downstream = 2000L,
  gene_biotype = NULL,
  exclude_genes = NULL,
  dedupe = TRUE,
  verbose = TRUE
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `regions` | `required` | Regions to annotate: `dmr_test()` or `run_segmeth()` output, a data.frame with chrom/start/end, or a BED / TSV file path. Long-format inputs are deduplicated to unique regions (see `dedupe`). |
| `gtf_file` | `required` | GTF path (plain or bgzipped; auto-indexed on first use). |
| `cpg_file` | `NULL` | Optional UCSC CpG-island BED (e.g. cpgIslandExt); NULL leaves `cpg_context`/`cpg_dist` NA. |
| `tss_up` | `2000L` | Promoter window around the TSS (default the usual `[-2000, +1000]` promoter definition). |
| `tss_down` | `1000L` | Promoter window around the TSS (default the usual `[-2000, +1000]` promoter definition). |
| `promoter_level` | `c("gene", "transcript")` | `"gene"` opens one promoter window per gene (the merged model's TSS); `"transcript"` opens one per isoform, as transcript-level annotation does — alternative TSS isoforms widen promoter coverage and raise the promoter fraction accordingly. All other feature classes are judged per transcript in that mode too. |
| `shore` | `2000L` | CpG shore/shelf widths flanking each island. |
| `shelf` | `2000L` | CpG shore/shelf widths flanking each island. |
| `downstream` | `2000L` | Downstream window length past the TES. |
| `gene_biotype` | `NULL` | Gene filters, as in `load_gtf_genes`. |
| `exclude_genes` | `NULL` | Gene filters, as in `load_gtf_genes`. |
| `dedupe` | `TRUE` | Collapse duplicated regions (one row per modification in `dmr_test()` output) to a single annotation row. |
| `verbose` | `TRUE` | Print query/gene counts. |

### Return value

data.frame with columns `region_id, chrom, start, end, gene_id, gene_name, gene_strand,
gene_start, gene_end, distance_to_tss, feature, cpg_context, cpg_dist`.

### Use and limits

Feature precedence is strand-aware. A nearest gene annotation is not proof of regulatory action; CpG context needs a CpG-island file. Use the same parameters for background annotation.

Additional R help details:

Feature precedence: Promoter (strand-aware `[TSS - tss_up, TSS + tss_down]`), 5'UTR,
3'UTR, Exon, Intron (gene body), Downstream (`[TES + 1, TES + downstream]`) and finally
Distal Intergenic (nearest TSS gene). Ties inside a class resolve to the
lowest-coordinate gene. `distance_to_tss` is the strand-aware offset of the region from
the TSS in transcript orientation: negative = 5' of the TSS. CpG contexts are Island,
N/S_Shore (2 kb flanks), N/S_Shelf (next 2 kb) and Open Sea, with `cpg_dist` holding the
distance to the nearest island.

Direct checks in this function (literal message parts; values may be appended):

- Error: no genes found in the GTF for these regions; check chromosome ... names (e.g. chr8 vs 8) and coordinates

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
annotate_regions(region_df, gtf_file = gtf, verbose = FALSE)
```

## assign_region_genes

Each region is linked to every gene whose strand-aware window `[TSS - upstream_kb, TES +
downstream_kb]` (transcript orientation, gene body included) contains it - one region can
claim several genes, and one gene aggregates its regions, matching GREAT's
basal-plus-extension semantics. The result is the gene list (targets) plus the background
gene list (universe) that gene-set enrichment needs.

Source: [R/calc-enrich.R](../../R/calc-enrich.R#L142) · R help: `?assign_region_genes` · [Rd source](../../man/assign_region_genes.Rd)

```r
assign_region_genes(
  regions,
  gtf_file,
  upstream_kb = 5,
  downstream_kb = 1,
  gene_biotype = NULL,
  exclude_genes = NULL,
  background = NULL,
  verbose = TRUE
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `regions` | `required` | Regions: `dmr_test()`/`run_segmeth()` output, a chrom/start/end data.frame, or a BED/TSV file path. |
| `gtf_file` | `required` | GTF path (auto-indexed on first use). |
| `upstream_kb` | `5` | Extension beyond the TSS/TES in kb (GREAT basalPlusExt defaults: 5 kb upstream, 1 kb downstream). |
| `downstream_kb` | `1` | Extension beyond the TSS/TES in kb (GREAT basalPlusExt defaults: 5 kb upstream, 1 kb downstream). |
| `gene_biotype` | `NULL` | Gene filters, as in `load_gtf_genes`. |
| `exclude_genes` | `NULL` | Gene filters, as in `load_gtf_genes`. |
| `background` | `NULL` | Optional background regions (same input forms) the gene universe is derived from; NULL sets universe = targets with a warning. |
| `verbose` | `TRUE` | Print query/gene counts. |

### Return value

list(targets, universe, params); each gene table has columns `gene_id, gene_name, chrom,
n_regions, dist_min_tss, dist_mean_tss` (signed TSS distances, negative = region 5' of
the TSS), sorted by region count then proximity.

### Use and limits

Returns target/universe gene assignments using strand-aware regulatory windows, distinct from nearest-gene annotation. Select an assayed background appropriate to the experiment.

Direct checks in this function (literal message parts; values may be appended):

- Warning: assign_region_genes: no background supplied; universe = target ... gene set - gene-set enrichment against it is uninformative

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
assign_region_genes(region_df, gtf_file = gtf, background = region_df, verbose = FALSE)
```

## enrich_features

Tests whether each annotation term (feature class, CpG context) is over-represented in a
query set relative to an explicitly annotated background, via the hypergeometric test
with Benjamini-Hochberg correction. This answers questions like "are my DMRs enriched in
promoters / CpG islands compared to the assayed background?".

Source: [R/calc-enrich.R](../../R/calc-enrich.R#L39) · R help: `?enrich_features` · [Rd source](../../man/enrich_features.Rd)

```r
enrich_features(
  annotated,
  background,
  categories = c("feature", "cpg_context"),
  min_count = 1L,
  padj_method = "BH"
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `annotated` | `required` | `annotate_regions()` result for the QUERY regions. |
| `background` | `required` | `annotate_regions()` result for the background regions (same annotation parameters). Required. |
| `categories` | `c("feature", "cpg_context")` | Annotation columns to test. |
| `min_count` | `1L` | Report only terms with at least this many query regions. |
| `padj_method` | `"BH"` | Multiple-testing correction, passed to `stats::p.adjust`. |

### Return value

data.frame(category, term, count_query, total_query, count_bg, total_bg, expected,
fold_enrichment, log2_fold_enrichment, pvalue, padj).

### Use and limits

The target subset in shared setup is illustrative. Valid inference needs a prespecified target set and appropriate assayed background, annotated identically.

Additional R help details:

The background matters: annotate the same assayed space the query was drawn from (e.g.
all tested intervals, or all CpG-covered regions) with `annotate_regions` using identical
parameters - enriching a DMR subset against an arbitrary universe is how false biology
gets made.

Direct checks in this function (literal message parts; values may be appended):

- Error: annotated must be a non-empty annotate_regions() result
- Error: background must be a non-empty annotate_regions() result - annotate ... the assayed background regions with annotate_regions() using the ... same parameters
- Error: none of the requested categories are present in both tables
- Error: no terms passed min_count/background filters
- Warning: query set ( ... regions) is larger than its background ( ... ) - is the background really the assayed space?
- Warning: term(s) ... occur more often in the query than in the background - dropped

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
enrich_features(target_annot, annot)
```

## enrich_go

Thin wrapper over `clusterProfiler::enrichGO()` for the gene lists produced by
`assign_region_genes` (or any character ids). clusterProfiler and the species'
org.*.eg.db package must already be installed - they are optional Suggests, not hard
dependencies, and are not installed by default; when absent the call stops with the
manual install command.

Source: [R/calc-enrich.R](../../R/calc-enrich.R#L350) · R help: `?enrich_go` · [Rd source](../../man/enrich_go.Rd)

```r
enrich_go(
  targets,
  universe = NULL,
  species = NULL,
  org_db = NULL,
  key_type = c("auto", "ENSEMBL", "SYMBOL", "ENTREZID"),
  ont = "BP",
  pvalue_cutoff = 0.05,
  qvalue_cutoff = 0.2,
  simplify = TRUE
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `targets` | `required` | Character gene ids or a table with gene_id/gene_name (e.g. `assign_region_genes()$targets`). |
| `universe` | `NULL` | Background gene ids (e.g. `assign_region_genes()$universe$gene_id`); NULL lets clusterProfiler use its default (all annotated genes). |
| `species` | `NULL` | Species name (see `names(SPECIES_ORG_DB)`), or NULL with `org_db`. |
| `org_db` | `NULL` | Direct org.*.eg.db package name (overrides species). |
| `key_type` | `c("auto", "ENSEMBL", "SYMBOL", "ENTREZID")` | `"auto"` detects Ensembl ids (version suffixes are stripped) vs symbols; explicit `"ENSEMBL"/"SYMBOL"/"ENTREZID"` also supported. |
| `ont` | `"BP"` | Passed to `enrichGO()`. |
| `pvalue_cutoff` | `0.05` | Reported-row cutoff (clusterProfiler's own filter). |
| `qvalue_cutoff` | `0.2` | Passed to `enrichGO()`. |
| `simplify` | `TRUE` | Merge similar terms via `clusterProfiler::simplify()` when available. |

### Return value

The clusterProfiler result data.frame with `attr "org_db"` and `attr "key_type"`; BH
adjustment is already inside.

### Use and limits

Requires optional clusterProfiler and an organism database. Identifier mapping and universe choices affect the test; an empty result can be biologically valid.

Direct checks in this function (literal message parts; values may be appended):

- Warning: simplify failed; returning unsimplified ... GO results:

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (optional)

```r
enrich_go(c("NF1", "BRCA1"), species = "human", key_type = "SYMBOL")
```

## enrich_great

Submits regions to the GREAT web service via `rGREAT::submitGreatJob` and returns the
per-ontology enrichment tables stacked with a `source` column. GREAT applies its own
basalPlusExt gene rules (5 kb upstream / 1 kb downstream) - for custom windows use the
native `assign_region_genes` + `enrich_go` instead. rGREAT must already be installed and
needs internet access; submission failures map to a friendly connectivity message.

Source: [R/calc-enrich.R](../../R/calc-enrich.R#L462) · R help: `?enrich_great` · [Rd source](../../man/enrich_great.Rd)

```r
enrich_great(
  regions,
  species = "mm10",
  rule = c("basalPlusExt", "twoNearest", "oneNearest"),
  verbose = TRUE
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `regions` | `required` | Regions: data.frame, `dmr_test()` output, or BED path. |
| `species` | `"mm10"` | GREAT genome assembly name (e.g. `"mm10"`, `"hg38"`). |
| `rule` | `c("basalPlusExt", "twoNearest", "oneNearest")` | GREAT association rule. |
| `verbose` | `TRUE` | Print rGREAT submission progress. |

### Return value

data.frame of stacked enrichment tables (columns normalised to
ID/description/fold/pvalue/padj where recognisable), with `attr "tables_by_ontology"`
holding the raw per-ontology list.

### Use and limits

Requires rGREAT and its supported region-enrichment service. Specify the assembly, not just species; service availability can affect execution.

Direct checks in this function (literal message parts; values may be appended):

- Error: GREAT submission failed - rGREAT needs internet access to the ... GREAT server (great.wehi.edu.au):
- Error: GREAT web service unreachable (job submission returned an error ... page) - check https://great.stanford.edu and internet access

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (network)

```r
enrich_great(region_df, species = "hg38")
```

## enrich_kegg

Same pattern as `enrich_go` but wrapping `clusterProfiler::enrichKEGG()`; the KEGG
organism code resolves from `species` (e.g. mouse -> mmu) or can be passed directly.
Needs internet access for the first KEGG query (results are cached by clusterProfiler).

Source: [R/calc-enrich.R](../../R/calc-enrich.R#L406) · R help: `?enrich_kegg` · [Rd source](../../man/enrich_kegg.Rd)

```r
enrich_kegg(
  targets,
  universe = NULL,
  species = NULL,
  org_db = NULL,
  organism = NULL,
  key_type = c("auto", "ENSEMBL", "SYMBOL", "ENTREZID"),
  pvalue_cutoff = 0.05
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `targets` | `required` | Character gene ids or a table with gene_id/gene_name (e.g. `assign_region_genes()$targets`). |
| `universe` | `NULL` | Background gene ids (e.g. `assign_region_genes()$universe$gene_id`); NULL lets clusterProfiler use its default (all annotated genes). |
| `species` | `NULL` | Species name (see `names(SPECIES_ORG_DB)`), or NULL with `org_db`. |
| `org_db` | `NULL` | Direct org.*.eg.db package name (overrides species). |
| `organism` | `NULL` | KEGG organism code (e.g. `"mmu"`), overriding `species`. |
| `key_type` | `c("auto", "ENSEMBL", "SYMBOL", "ENTREZID")` | `"auto"` detects Ensembl ids (version suffixes are stripped) vs symbols; explicit `"ENSEMBL"/"SYMBOL"/"ENTREZID"` also supported. |
| `pvalue_cutoff` | `0.05` | Reported-row cutoff (clusterProfiler's own filter). |

### Return value

The clusterProfiler result data.frame with `attr "organism"`.

### Use and limits

Requires optional clusterProfiler/organism mapping and service access for KEGG where used. Ensembl/symbol IDs need mapping to supported IDs.

Direct checks in this function (literal message parts; values may be appended):

- Error: pass species = ( ... ) or organism = "mmu" (KEGG code)

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (network)

```r
enrich_kegg(c("NF1", "BRCA1"), species = "human", key_type = "SYMBOL")
```

## interpret_enrichment

Formats the outputs of `annotate_regions`, `enrich_features`, `assign_region_genes` and
the optional `enrich_go()`/`enrich_kegg()`/`enrich_great()` wrappers into one capped
prompt, sends a single non-streaming LLM call and returns the markdown interpretation.
Works with the Anthropic Messages API or any OpenAI-compatible endpoint (see
`ai_config()` for the environment variables). Only summary statistics travel - no raw
sequence data - and a privacy notice is printed before the call.

Source: [R/calc-interpret.R](../../R/calc-interpret.R#L539) · R help: `?interpret_enrichment` · [Rd source](../../man/interpret_enrichment.Rd)

```r
interpret_enrichment(
  annotated = NULL,
  feature_enrichment = NULL,
  gene_assignment = NULL,
  go_results = NULL,
  kegg_results = NULL,
  great_results = NULL,
  dmr_table = NULL,
  top_n = 15L,
  extra_context = NULL,
  provider = NULL,
  api_key = NULL,
  base_url = NULL,
  model = NULL,
  max_tokens = 4096L,
  timeout_sec = 180,
  max_retries = 3L,
  stream = FALSE,
  verbose = TRUE
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `annotated` | `NULL` | `annotate_regions()` output (optional). |
| `feature_enrichment` | `NULL` | `enrich_features()` output (optional). |
| `gene_assignment` | `NULL` | `assign_region_genes()` output (optional). |
| `go_results` | `NULL` | Enrichment tables from the optional wrappers (optional). |
| `kegg_results` | `NULL` | Enrichment tables from the optional wrappers (optional). |
| `great_results` | `NULL` | Enrichment tables from the optional wrappers (optional). |
| `dmr_table` | `NULL` | Optional `dmr_test()` result for a digest of the underlying DMRs. |
| `top_n` | `15L` | Rows per table in the prompt. |
| `extra_context` | `NULL` | Free-text context the analyst wants the model to use. |
| `provider` | `NULL` | Passed to `ai_complete`. |
| `api_key` | `NULL` | Passed to `ai_complete`. |
| `base_url` | `NULL` | Passed to `ai_complete`. |
| `model` | `NULL` | Passed to `ai_complete`. |
| `max_tokens` | `4096L` | Passed to `ai_complete`. |
| `timeout_sec` | `180` | Passed to `ai_complete`. |
| `max_retries` | `3L` | Passed to `ai_complete`. |
| `stream` | `FALSE` | Passed to `ai_complete`. |
| `verbose` | `TRUE` | Print the privacy notice and prompt size. |

### Return value

A markdown string of class `ggMod_interpretation` (printed verbatim by its print method),
with the API usage as `attr "usage"`.

### Use and limits

Needs a configured AI provider/key. Interpretation is a narrative over supplied results, not additional statistical evidence. Returns ggMod_interpretation with report metadata.

Additional R help details:

The HTTP client (httr2, httr or curl + jsonlite) must already be installed; none is a
hard dependency or installed by default (all are optional Suggests).

### Additional behavior

API configuration

The key is read from environment variables only (never a CLI flag or webui
field, so it cannot leak into shell history or logs); resolution order is
explicit argument > environment variable > default. Variables:

  GG_MOD_AI_API_KEYAPI key; the generic key, honoured for both
    providers. Falls back to ANTHROPIC_API_KEY / OPENAI_API_KEY
    per provider when unset.
  GG_MOD_AI_PROVIDER"anthropic" (default) or "openai".
  GG_MOD_AI_BASE_URLAPI endpoint; defaults to the provider's
    official URL. Point it at a proxy or any OpenAI-compatible service.
  GG_MOD_AI_MODELModel name; defaults to claude-sonnet-4-5
    (anthropic) or gpt-4o (openai). A custom base URL requires an
    explicit model (e.g. deepseek-chat for DeepSeek).

Persist them in ~/.Renviron (one NAME=value per line;
usethis::edit_r_environ()), then restart R or call
readRenviron("~/.Renviron"). For OpenAI-compatible services set
provider "openai" plus GG_MOD_AI_BASE_URL and the service's
model name, e.g. DeepSeek:
GG_MOD_AI_BASE_URL=https://api.deepseek.com,
GG_MOD_AI_MODEL=deepseek-chat. Verify with
ai_complete("Reply with exactly the word: ok", max_tokens = 64).

Direct checks in this function (literal message parts; values may be appended):

- Error: nothing to interpret: pass at least one results table
- Warning: AI interpretation omitted requested section(s):

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (network)

```r
interpret_enrichment(annotated = annot, feature_enrichment = feature_enrichment,
                     species = "human")
```

## plan_analysis

Instead of reading finished enrichment tables, the model reads the DATA INVENTORY (file
paths, sizes, assay labels - never file contents) plus the analysis GOAL and
orchestrates: which ggMod functions to run, in what order, with which arguments, ending
in a runnable R script. With `ai = FALSE` (or `offline = TRUE`) a deterministic heuristic
skeleton is built locally from the inventory file kinds - no key, no network, fully
testable.

Source: [R/calc-recommend.R](../../R/calc-recommend.R#L825) · R help: `?plan_analysis` · [Rd source](../../man/plan_analysis.Rd)

```r
plan_analysis(
  inventory = list(),
  goal,
  species = NULL,
  genome = NULL,
  mods = NULL,
  samples = NULL,
  constraints = NULL,
  ai = TRUE,
  provider = NULL,
  api_key = NULL,
  base_url = NULL,
  model = NULL,
  max_tokens = 8192L,
  timeout_sec = 180,
  max_retries = 3L,
  stream = FALSE,
  verbose = TRUE
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `inventory` | `list()` | Data inventory: a character vector of file paths, or a list of entries `list(path =, label =, assay =, mods =, note =)` (aliases `file`/`name`, `sample`, `type` accepted). `assay` values like `"dna_bam"`, `"rna_bam"`, `"bedmethyl"`, `"bigwig"`, `"gtf"`, `"bed"`, `"extract"` sharpen the recommendation. |
| `goal` | `required` | Required free text: the biological question, one or two sentences (e.g. `"find DMRs between KO and WT hypothalamus and characterise their genomic distribution"`). |
| `species` | `NULL` | Optional metadata forwarded to the model. |
| `genome` | `NULL` | Optional metadata forwarded to the model. |
| `mods` | `NULL` | Modification types of interest (`c("5mC", "5hmC")`). |
| `samples` | `NULL` | Sample/condition names; two or more switch on the DMR branch of the heuristic plan. |
| `constraints` | `NULL` | Free-text constraints (compute budget, must-include analyses, chromosome subsets). |
| `ai` | `TRUE` | `TRUE` (default) call the LLM; `FALSE` build the heuristic plan locally (no key needed). |
| `provider` | `NULL` | Passed to `ai_complete`. |
| `api_key` | `NULL` | Passed to `ai_complete`. |
| `base_url` | `NULL` | Passed to `ai_complete`. |
| `model` | `NULL` | Passed to `ai_complete`. |
| `max_tokens` | `8192L` | Passed to `ai_complete`. |
| `timeout_sec` | `180` | Passed to `ai_complete`. |
| `max_retries` | `3L` | Passed to `ai_complete`. |
| `stream` | `FALSE` | Passed to `ai_complete`. |
| `verbose` | `TRUE` | Print the privacy notice and prompt size. |

### Return value

A list of class `ggMod_plan` with elements `strategy`, `steps`
(id/title/function/args/why), `script`, `caveats`; `attr "md"` carries the ready-to-write
markdown rendering. The print method shows the markdown.

### Use and limits

ai = FALSE is deterministic/offline. AI mode sends inventory metadata and returns a script skeleton requiring review of paths, experimental design and parameters.

Additional R help details:

The recommended functions come from a curated capability catalogue; the model cannot
invent functions outside it (unknown names are dropped with a warning). Only file
metadata leaves the machine, same privacy posture as `interpret_enrichment` (see
`ai_config()` for the environment variables).

Direct checks in this function (literal message parts; values may be appended):

- Error: inventory must be a list or character vector
- Error: goal is required: describe the biological question in one or two ... sentences

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plan_analysis(inventory = c(bam, gtf), goal = "Summarise 5mC at NF1", ai = FALSE)
```

## plot_enrichment

The whole enrichment chain in one call: assign query regions to genes via
`assign_region_genes` (GREAT-style TSS windows), run `enrich_go` / `enrich_kegg` /
`enrich_great`, and draw the standard dotplot + barplot panel pair. Returns a patchwork
figure with `width`/`height` attributes (pass to `save_plot`); the raw result object
rides along as `attr(p, "enrichment")` and the gene assignment as `attr(p,
"gene_assignment")`, so every enrichplot visualisation stays reachable
(`enrichplot::cnetplot(attr(p, "enrichment")$go)` …).

Source: [R/calc-enrich.R](../../R/calc-enrich.R#L598) · R help: `?plot_enrichment` · [Rd source](../../man/plot_enrichment.Rd)

```r
plot_enrichment(
  regions,
  background = NULL,
  gtf_file = NULL,
  method = c("go", "kegg", "great"),
  species = NULL,
  show_category = 10,
  terms = NULL,
  style = c("dotplot", "barplot", "lollipop", "enrichplot"),
  ont = "BP",
  pvalue_cutoff = 0.05,
  colors = "viridis",
  theme = "bw",
  plot = TRUE,
  ...
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `regions` | `required` | Query regions: data.frame (chrom/start/end), dmr_test() output, or a BED/TSV path - anything `assign_region_genes` accepts. |
| `background` | `NULL` | Background regions, same input forms. Strongly recommended: without it the universe equals the target gene set and the test is uninformative (a warning is emitted). |
| `gtf_file` | `NULL` | GTF path for the region-to-gene assignment (GO/KEGG routes); unused by `method = "great"` (GREAT applies its own basalPlusExt rules online). |
| `method` | `c("go", "kegg", "great")` | `"go"` (default), `"kegg"` or `"great"`. |
| `species` | `NULL` | Species name (see `names(SPECIES_ORG_DB)`), resolved to the org.*.eg.db / KEGG code internally; `method = "great"` passes it on as the GREAT assembly name (e.g. `"mm10"`). |
| `show_category` | `10` | Terms in each panel. |
| `terms` | `NULL` | Character: draw ONLY these terms (matched against both ID and description, case-insensitive, regex allowed) - the师弟 requirement: show the default top-N, or exactly the GO terms the story needs. Named entries not present in the result stop with the valid top terms listed. Only honoured on the native plot path (see `style`). |
| `style` | `c("dotplot", "barplot", "lollipop", "enrichplot")` | `"dotplot"` (default) or `"barplot"`/ `"lollipop"` - which native `plot_enrich_*()` figure the one-shot call draws. `"enrichplot"` keeps the old enrichplot::dotplot + graphics::barplot pair for direct comparison (needs the enrichplot package installed). |
| `ont` | `"BP"` | GO ontology (`"BP"`/`"CC"`/`"MF"`), GO/KEGG only. |
| `pvalue_cutoff` | `0.05` | Reported-row cutoff: passed to enrichGO()/enrichKEGG(), applied to the returned table for GREAT (whose API has no cutoff). NOTE: clusterProfiler filters on the BH-**adjusted** p, not the raw one, so a term with a tiny raw p can still be dropped here (a single 6.6e-4 hit in a ~250-term test comes out at padj ~0.16); GREAT's table is filtered on the raw `pvalue` column. |
| `colors` | `"viridis"` | Palette name or explicit colour vector for the value gradient (native styles only; the enrichplot legacy path keeps its own palette). |
| `theme` | `"bw"` | Theme name resolved by [resolve_theme_choice()] (default `"bw"` = framed panels; native styles only). |
| `plot` | `TRUE` | Logical; `FALSE` skips drawing and returns NULL with the attributes attached - useful to reuse the result objects directly. |
| `...` | `forwarded arguments` | Further arguments to the underlying enrich_*() call (`org_db`, `key_type`, `universe`, `rule`, …). |

### Return value

patchwork figure (enrichplot path) or a single ggplot figure (native styles) with
`width`/`height` and `enrichment`/`gene_assignment` attributes; the enrichment object
itself when `plot = FALSE`. When nothing passes the cutoff a message is emitted and an
EMPTY ggplot is returned (never the raw enrichment object - `save_plot()` and the webui
both assume a plot), with the result still reachable via `attr(p, "enrichment")` and the
gene lists via `attr(p, "gene_assignment")`.

### Use and limits

Runs gene assignment and optional enrichment before drawing. This example needs GO dependencies and a useful target/background design.

Additional R help details:

clusterProfiler + the species' org.*.eg.db (GO/KEGG) or rGREAT (online GREAT) must be
installed - they are optional Suggests; absent packages stop with the manual install
command.

Direct checks in this function (literal message parts; values may be appended):

- Error: plot_enrichment(method = ... ) needs gtf_file for the ... region-to-gene assignment

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (optional)

```r
plot_enrichment(region_df, background = region_df, gtf_file = gtf,
                method = "go", species = "human")
```

## summarize_region_features

Summarise the feature/CpG distribution of annotated regions

Source: [R/calc-annotate.R](../../R/calc-annotate.R#L639) · R help: `?summarize_region_features` · [Rd source](../../man/summarize_region_features.Rd)

```r
summarize_region_features(annotated, categories = c("feature", "cpg_context"))
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `annotated` | `required` | Output of `annotate_regions`. |
| `categories` | `c("feature", "cpg_context")` | Which annotation columns to tabulate. |

### Return value

data.frame(category, term, n, percent).

### Use and limits

Summarises annotated categories; it does not perform enrichment against a background.

Direct checks in this function (literal message parts; values may be appended):

- Error: annotated must be a non-empty annotate_regions() result
- Error: none of the categories are present:

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
summarize_region_features(annot)
```
