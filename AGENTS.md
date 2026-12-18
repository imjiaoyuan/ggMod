# Repository Guidelines

## What this is

ggMod is an R package for analysing and visualizing DNA and RNA base modifications from long-read sequencing. Its ggplot2 figures and native C analysis routines are available through R, a CLI, a bundled Shiny workbench (`shiny` and `DT` are optional), and an MCP server. Start with the [README](README.md) or the [documentation index](docs/README.md).

## Architecture

See the [R module map](docs/reference/modules.md) and [native backend reference](docs/reference/native.md). `DESCRIPTION` defines the R source load order.

- `ggMod.R` bootstraps the CLI; `R/cli.R` owns flag parsing and dispatch.
- `inst/webui/` is the Shiny app; `inst/rstudio/` integrates its launcher with RStudio.
- `inst/mcp/` holds the server manual and client configurations; `R/mcp-*.R` implements the server.
- `tests/testthat/` holds regression tests; `tests/run_test.R` is a separate fixture-backed figure driver.
- `docs/reference/` is generated from source, `man/` help and curated examples/caveats in `docs/reference-notes.json`; regenerate it with the commands under [Commands](#commands).

| Prefix | Role | Files | Key contents |
|--------|------|-------|--------------|
| `const` | Constants, S3 constructors | 1 | unified mod registry (`MOD_NAMES`/`MOD_BASE`/`MOD_CHEBI`/`MOD_COLORS`/`MOD_SHAPES`), `mod_name()`, `new_modcalls()` |
| `io-*` | I/O | 16 | `read_mod_bam()` (dna), `read_rna_bam()`, `read_ct_bam()` (C/T bisulfite), `read_ag_bam()` (A/G 6mA substitution), `read_bedmethyl()`, `read_modkit_extract()` (per-read text), `read_modkit_dmr()`, `load_gtf_genes()`, `read_bigwig()`, the built-in annotation catalogue (`io-annot.R`), VCF/BED readers |
| `mod-*` | Detection | 3 | `classify_calls()`, `check_motif()`, `auto_threshold()` |
| `proc-*` | Pipelines | 2 | phasing (`scan_phased_bam`); `run_pipeline()` is deprecated — call `read_mod_bam()` → `write_modcalls()` → `summarize_mod_positions()` explicitly |
| `calc-*` | Computation | 7 | `run_segmeth()`, `write_wgmeth()`, stats (`calc-stats.R`: `ks_test_meth()`/`ks_test_segmeth()`, `summarize_read_mods()`, `methylation_entropy()`; `calc-annotate.R`/`calc-enrich.R`/`calc-interpret.R`/`calc-recommend.R`: gene-feature region annotation, native hypergeometric/GREAT-style enrichment + runtime-detected clusterProfiler/rGREAT wrappers, the dual-protocol AI interpretation (`interpret_enrichment()`), and the AI orchestration layer (`plan_analysis()` — inventory + goal → recommended steps + runnable script; HTTP clients are optional Suggests) |
| `pl-*` | Plotting | 24 | `plot_locus()`, `plot_bigwig()`, the `plot_multiomics()` composite browser (`pl-multiomics.R`), standalone motif track (`plot_motif()`, `pl-motif.R`), gene-body metagene (`pl-metagene.R`), DMR figures (`pl-dmr.R`), QC plots (`pl-qc.R`), themes, `layer_*()`/`panel_*()` composable API |
| `xfm-*` | Transforms | 2 | mod-space transforms, `smooth_np()`, window functions |
| `cli` | CLI framework | 1 | `flag_spec()`, per-mode `parse_<mode>_args()`, `ggMod_cli()` |
| `mcp-*` | MCP server | 8 | stdio JSON-RPC transport + `run_mcp_server()` (`mcp-protocol.R`), path policy/argument validation/resource limits (`mcp-validate.R`), tool registry — the permission boundary (`mcp-registry.R`), per-session artifact dirs + uniform manifest (`mcp-artifacts.R`), tool handlers (`mcp-tools.R`), file discovery + gene→region (`mcp-discovery.R`), the reviewed exported-function allow-list behind `ggmod_api_*` (`mcp-api.R`), isolated async workers (`mcp-jobs.R`) |

C lives in `src/` (21 `.c` files + 3 headers). Dependency layering: `const.R` →
`io-*`/`xfm-*` (independent utilities) → `mod-*` → `proc-*` → `.modcalls`/`.modpos`
intermediate formats → `calc-*`/`pl-*` → `RcppExports.R` (C bridge) → `src/*.c`; `cli.R` sits on top and the `mcp-*` tail beside it, calling only
exported functions. `layer_bed_annotations()` in `io-bed.R` is the deliberate exception — a ggplot
layer kept near its reader; it draws in **genomic coordinates** (region-relative `rel_start`
only as fallback) so it composes with absolute-coordinate panels.

### CLI (10 modes, all parsing centralized in `cli.R`)

| Mode | Core function | Purpose |
|------|---------------|---------|
| *(default)* | `plot_locus()` | per-read 6-panel locus plot |
| `segmeth` | `run_segmeth()` | aggregate over BED intervals → TSV |
| `wgmeth` | `write_wgmeth()` | genome-wide bedMethyl/DSS |
| `bigwig` | `plot_bigwig()` | multi-track bigWig browser |
| `multiomics` | `plot_multiomics()` | bigWig signal + per-read locus composite over one window (per-block settings; either block alone) |
| `annotate` | `annotate_regions()` | region annotation → TSV |
| `enrich` | `enrich_features()` + friends | feature/gene/GO/KEGG/GREAT enrichment (+ `--ai`) |
| `recommend` | `plan_analysis()` | AI/heuristic analysis plan: steps + runnable script |
| `metagene` | `plot_metagene_heatmap()` | per-gene gene-body heatmap from `.modcalls` |
| `annotation` | `list_annotations()` / `install_annotation()` / `remove_annotation()` | built-in genome annotation catalogue (`list`/`install`/`remove`) → user cache (`R/io-annot.R`) |

Removed-from-CLI modes (region, segplot, composite, scoredist, scatter, heatmap, haplotype,
circos) remain library functions — some library functions have no CLI mode. CLI flags are
`--` + kebab-case and map 1:1 to function parameter names (`--bams` ↔ `bam_files`); a new
flag's `flag_spec()` dest must match the signature parameter exactly — the only camelCase
flags are `--bedMethyl` and `--extractCalls`. Unknown flags and invalid values `stop()` (not
warning). Default locus-mode inputs are mutually exclusive read-level sources: one of `--bams`
(`--ctbams`/`--agbams` are per-file flags on that list, so a path may not be both), `--modcalls`,
`--extractCalls` (which `stop()`s when combined with `--bams`/`--ctbams`/`--agbams`/`--modcalls`),
plus optional `--bedMethyl` aggregate tracks (`--extractCalls` + `--bedMethyl`
pairs reads with pileup-derived smooth/coverage; `--bedMethyl` alone drops the reads panel).
`--ref` + `--motif` (+ `--motif-size`) filter locus calls by reference context: strand comes from
the read flag (BAM) or the `.modcalls` `strand` column (extract reads too), so the filter applies
on the BAM, `--extractCalls` and `--modcalls` paths alike — `--bedMethyl`-only input is a
per-position aggregate with no strand and warns instead. The webui wires the same three
parameters (Reference FASTA upload/text + motif/motif size in the locus inspector).

`enrich --ai` (and the webui AI report, same code path) resolves its provider in `ai_config()`
(`calc-interpret.R`): `GG_MOD_AI_PROVIDER` = `anthropic`|`openai` (default anthropic), key from
explicit `api_key =` > `GG_MOD_AI_API_KEY` > `ANTHROPIC_API_KEY`/`OPENAI_API_KEY` > the user
`ai.conf` written by `ggmod_ai_setup()` (`tools::R_user_dir("ggMod", "config")/ai.conf`, override
with `GG_MOD_AI_CONFIG`), plus optional `GG_MOD_AI_BASE_URL` (proxies/gateways) and
`GG_MOD_AI_MODEL`. Without a key it `stop()`s with "no AI API key found". `plan_analysis()` (`calc-recommend.R`, CLI `recommend`, webui enrich
"AI plan" view) shares the same `ai_config()` resolution; with `ai = FALSE` (CLI `--no-ai`)
it builds a deterministic heuristic plan locally from the inventory file kinds (no key, no
network). The model sees only file paths/sizes/assay labels, never file contents, and may
only recommend functions from `mod_capability_catalogue()` (unknown names are dropped with a
warning). It returns a `ggMod_plan` object (`strategy`/`steps`/`script`/`caveats`, `attr "md"`)
plus a fallback script synthesised from the steps when the model omits one.

### MCP server (`R/mcp-*.R`, `inst/mcp/`)

`ggMod::run_mcp_server()` (needs `jsonlite`) speaks newline-delimited JSON-RPC 2.0 over stdio
(legacy Content-Length framing auto-detected; frames are written over a binary connection so
Windows keeps bare LF) and calls the installed library in-process — it never sources the checkout
or evaluates client-supplied R. Env: `GG_MOD_MCP_ROOTS` (filesystem allow-list: colon on Unix, semicolon on Windows),
`GG_MOD_MCP_ARTIFACT_DIR` (per-session artifact dir override). `mcp-registry.R` is the permission
boundary: `mcp_call_tool()` dispatches only to registered names; `mcp-api.R` additionally exposes
a reviewed flat allow-list (`mcp_api_names()`, the exported functions) through `ggmod_api_*`
tools with `ggMod_cli`/`run_webui`/`run_mcp_server` excluded. Every tool returns a uniform
manifest — table previews plus TSV paths, plot paths — nothing large is inlined. User manual and
client configs: `inst/mcp/README.md`, `inst/mcp/agent-prompt.md`, `inst/mcp/examples/`.

### In-session agent (`R/agent.R`)

`ggmod_agent(goal, ..., resume =)` is the in-package counterpart of the MCP server: an
OpenAI-compatible `/chat/completions` tool loop for callers already inside R (no CLI mode, no
webui tab, not an MCP tool — `mcp_api_exclusions()` lists it). It exposes only four meta tools —
`ggmod_catalog` (grouped `mod_capability_catalogue()`), `ggmod_help` (formals + Rd per function),
`ggmod_call` (executes through `mcp_api_call()` with a session created by `.agent_new_session()`,
so validation/handles/artifacts are the shared path; wraps plot calls in `pdf(file = NULL)` so no
blank graphics device opens) and `ggmod_find` (wraps `mcp_tool_find_inputs`). Schemas load on
demand, there is no generic file read/write tool, and `resume = <ggMod_agent_result>` continues a
conversation with its history, output dir and object handles. User docs: `docs/agent.md`;
tests: `tests/testthat/test-agent.R` (AI tests isolate `GG_MOD_AI_CONFIG` so a real `ai.conf`
cannot leak in).

## Build and API Conventions

- Reinstall after R, C or bundled WebUI changes before using the CLI, installed WebUI, MCP server or `tests/run_test.R`: those entry points use the installed package. Use a clean install to avoid testing stale native objects after C/header changes.
- `devtools::load_all()` plus `testthat::test_file()` tests the checkout and exposes non-exported helpers. `testthat::test_local()` also loads source by default.
- Adding/renaming an **R file** requires updating the `Collate` field in DESCRIPTION (controls
  source order, `const.R` first, `mcp-jobs.R` then `agent.R` last); R CMD check fails on a mismatch. `load_all()`
  only tracks files it already knows.
- Adding a **C function** touches 3 files: implementation in `src/`, registration in
  `src/init.c` (`extern SEXP` + `CallEntries[]`), R wrapper in `R/RcppExports.R` (or beside its
  reader). New C functions use `C_*` naming without the legacy `_cpp` suffix.
- **Before build/check**: `rm -f src/*.o src/*.so src/symbols.rds` — leftover compiled objects
  cause a WARNING. They are gitignored but persist after `R CMD INSTALL .`.
- Build with a roomy `TMPDIR` and check the tarball, not the checkout: `.Rbuildignore` excludes local fixtures and `tests/run_test.R`, which would otherwise run without its data. Keep publication files and other workspace artifacts out of release tarballs; check `.Rbuildignore` before packaging.
- `NAMESPACE` is hand-maintained (133 exports): new exports need both
  `@export` and an `export()` line; some internals stay exported only because tests use them
  via `library(ggMod)`. Adding/renaming/removing an argument also keeps `R/cli.R`,
  `inst/webui/global.R`, `inst/webui/server.R`, `tests/run_test.R` and `tests/testthat/*` in
  sync.

## Commands

```sh
# Build & install (REQUIRED after C changes or R file renames/additions)
R CMD INSTALL .
R CMD INSTALL --clean .   # safer after C changes (removes stale .o files)

# Dev iteration (R-only changes to existing files, no reinstall needed)
R -e 'devtools::load_all()'

# Regenerate man/ .Rd files (NAMESPACE is NOT regenerated — see above)
R -e 'roxygen2::roxygenize()'

# Regenerate the generated function reference in docs/reference/ (needs the current install)
python3 docs/build_reference.py          # --check diffs instead of writing
Rscript docs/run_reference_examples.R    # smoke-run curated local/synthetic examples

# Tests
Rscript -e 'devtools::load_all(); testthat::test_dir("tests/testthat/")'
Rscript -e 'devtools::load_all(); testthat::test_file("tests/testthat/test-io-bed.R")'  # one test file
Rscript tests/run_test.R  # installed package and local fixtures required

# Same check invocation as CI (.github/workflows/R-CMD-check.yaml)
Rscript -e 'rcmdcheck::rcmdcheck(args = c("--no-manual", "--as-cran"), error_on = "error", check_dir = "check")'

# Local tarball build from the repository root; use the emitted tarball for manual checks.
rm -f src/*.o src/*.so src/symbols.rds
mkdir -p output/check-tmp output/check
TMPDIR="$PWD/output/check-tmp" R CMD build . --no-build-vignettes
# Substitute the Version from DESCRIPTION for <version>.
TMPDIR="$PWD/output/check-tmp" R CMD check ggMod_<version>.tar.gz --no-manual --output=output/check

# Regenerate ALL docs/assets/*.webp figures (locus/bigwig/circos/interval/DMR/
# enrichment/QC/metagene/multiomics) + output/example_outputs.txt console snippets
# from the curated dataset; rerun after changing plot appearance. Legacy webps the
# final dataset cannot regenerate (composite/haplotype and the RNA fixtures) are
# simply not re-rendered and stay as they are.
Rscript docs/regenerate_assets.R

# CLI help and MCP server; data-backed CLI examples are in docs/test-data.md.
Rscript ggMod.R --help
Rscript -e 'ggMod::run_mcp_server()'

# Shiny WebUI (port 8790; GG_MOD_WEBUI_PORT / GG_MOD_WEBUI_HOST to override)
Rscript -e 'ggMod::run_webui()'   # from the installed package (RStudio: Addins menu)
Rscript inst/webui/app.R          # from a source checkout
```

`tests/run_test.R` is a standalone declarative driver (not testthat): it calls the retained
plotting functions with representative parameters against `test/` data (the four Zenodo data
groups), saving to `output/`. It `stop()`s if data is missing and takes ~2 min. CI (`.github/workflows/R-CMD-check.yaml`) runs the check matrix
(Linux × R release/devel/oldrel-1, macOS, Windows) on pushes to main and PRs, via
`rcmdcheck --no-manual --as-cran`.

## Deployment (`deploy/`)

shinyapps.io deployment for <https://ggmod.shinyapps.io/ggmod-demo/>. `inst/webui/` is the single
source of the app code; `deploy/` holds only deployment material: `app.R` (the shinyapps entry
that unpacks `prebuilt/ggMod_lib.tar.gz` — the package build used at runtime), `DESCRIPTION` (R-version window + dependency declaration for the rsconnect
build), `demo_enrich_regions.bed` (seeded into the enrich Examples when present, harmless
locally), `fixtures/` (the re-subsampled mini `test/` subset, unique — NOT regenerable from the
full `test/`), `deploy.R` (assemble `bundle/` from `inst/webui/` + these files, then
`rsconnect::deployApp()`; `Rscript deploy/deploy.R --dry` assembles without publishing, and `--force` bypasses the version guard) and `build_lib.sh` (rebuild the prebuilt lib inside
`rocker/r-ver:4.6.2`, matching the runtime's R version; deps cached in the podman volume
`ggmod_buildlib`). The runtime is R 4.6.2 with glibc ≥ 2.38 (verified 2026-11-24: an
Arch-built lib loads fine). Workflow: webui-only change → `Rscript deploy/deploy.R`; package
change (R/C, version bumped) → `bash deploy/build_lib.sh && Rscript deploy/deploy.R`. deploy.R
refuses to run when the lib tarball version ≠ repo `DESCRIPTION` version, and works around
rsconnect ≥ 1.11's renv snapshot (which rejects the locally-installed ggMod as unknown-source)
by writing a renv.lock into the bundle with unknown entries stripped — ggMod itself never
enters the manifest, the prebuilt lib provides it at runtime. `bundle/`, `fixtures/` and
`prebuilt/` are gitignored; details in `deploy/README.md`.

## WebUI (`inst/webui/`)

Six modes (locus/multiomics/bigwig/circos/qc/enrich — the segmeth tab was removed; the CLI's
`ggMod.R segmeth` covers interval tables; `multiomics` composes the bigwig and locus engines
over one window); the enrich mode runs the annotation/enrichment
chain and returns `kind = "table"` views or `kind = "md"` (AI report / AI plan, rendered
verbatim) — the only non-plot result kind. The enrich tab's "AI plan" view
(`enr_display = "plan"`) short-circuits the chain: `.run_enrich_plan()` runs
`plan_analysis()` over the goal box + uploaded data files and returns the plan markdown
(`kind = "md"`); on AI failure it degrades to the heuristic plan with a warning, and
`build_enrich_code()` mirrors it as a `plan_analysis()` call instead of the annotate chain. `ggMod::run_webui()` (in `R/cli.R`; RStudio Addins entry via
`inst/rstudio/addins.dcf`) is the package-level launcher: port walk-forward + browser auto-open,
then `shiny::runApp`. `app.R` is the source-checkout launcher (fixed port 8790, auto-falls
forward to a free port); it locates the app dir across entry points (`Rscript --file=` argv,
`runApp()`'s `appDir` option, `source()`'s `ofile` frames) — the standard two-file loader used by
`runApp("inst/webui")`/RStudio **ignores `app.R`** and serves `www/` at the app root
(`/style.css`, `/app.js`; bump the `?v=N` cache-buster in `ui.R` when editing those). `global.R`
holds all shared logic — `validate_mode_inputs()` pre-flight checks, `map_error()` diagnostics,
the `run_<mode>()` execution engine, cache manager, `build_<mode>_code()` live R-codegen,
`default_state()` per-mode defaults (fields start EMPTY; `example_state()` seeds `test/` fixtures
only when the Examples modal loads one, and now returns a per-mode `region` — the final dataset
spans mouse chr8/chrM and human chr17/chr19, so the Examples loader reads `s$region` instead of
the shared `DEFAULT_REGION`; fixture GTFs ride `annot_mode = "custom"` because the built-in
branch resolves the genome's downloaded annotation); `server.R`/`ui.R` build the
genome-browser workbench:
navbar (mode tabs + Examples/Session/Settings modals + Export), View-by-Region/Gene toolbar (gene
jump via `query_gene_coords`, span dropdown recentring), left DATA & TRACKS panel (checkbox track
toggles, per-file include/exclude via `state$s$*_off` lists, drag-reorderable track order that
rewrites the file vectors), center canvas, right column (4-tab Track Inspector + Figure Settings
card that feed the export), and the console (R Code with JS line-numbered syntax highlighting from
the hidden `#code_raw` node / Logs / Data Summary) nested INSIDE the center column, under the
canvas — canvas width, collapsible to its tab strip via the `#console_collapse` button.

- **Two-layer cache**: layer 1 keeps `read_mod_bam()` output in memory keyed by `data_key()` =
  (mode, bams, rna/ct, mods, thresholds, chrom), LRU-capped at 4; layer 2 writes the current
  window once via `write_modcalls()` under `output/webui_cache/` and replays it through
  `plot_locus(modcalls = <dir>)` — aesthetic-only changes never touch the BAM. Single-sample
  only; multi-sample calls `plot_locus(bam_files = ...)` directly on every run.
- **Adding a parameter touches 3–4 places**: the inspector UI (`build_inspector()`), the `cfg`
  collector (`collect_cfg()` in `server.R`), the mirrored `build_<mode>_code()` in `global.R`, and
  the `run_<mode>()` dispatch if the native call changes. A control that changes *what data is
  parsed* must also enter `data_key()`, or the cache silently serves stale results.
- **State model**: `state$s` is the per-mode config fallback (seeded from `default_state()` at
  mode entry) that keeps values alive when inspector inputs re-render (e.g. mod choices flip with
  the RNA toggle); track pills write their toggles directly into `state$s`.
- **Genome / annotation picker**: the toolbar `genome_build` select is the single build switch
  (session-wide — `set_mode()` carries `genome`/`annot_mode`/`gtf_file`/`cytoband_file` across
  tabs). The inspector's `annot_fieldset()` offers "built-in" (source/version/status + a
  download modal) or "custom GTF"; `collect_cfg()` only forwards an explicit `gtf_file` for the
  custom branch, otherwise `effective_gtf()`/`effective_cytoband()` resolve it from the genome via
  `ggMod::annotation_path()`, and `build_<mode>_code()` mirrors that with `ggMod::annotation_path("<genome>")`
  so the generated script works anywhere the annotation is cached. `circos` is a first-class mode
  (`run_circos`/`build_circos_code`), and `split_csv()` tolerates zero-length/NA input.
- **Browser file upload**: every data-source path field pairs a `fileInput` with the (still
  editable) text path — uploads are copied to `output/webui_uploads/<session-token>/<field-id>/`
  by `store_uploaded()` and auto-fill the path. `UPLOAD_FIELDS` in `global.R` maps upload id →
  (text input, `state$s` field, `multiple`); adding one means an `upload_field()` row in
  `build_inspector()` plus an `UPLOAD_FIELDS` entry. `global.R` sets
  `options(shiny.maxRequestSize = Inf)` (no upload size cap; Shiny's 5 MB default would reject
  every BAM) — it must stay in `global.R`, because `run_webui()`/`shiny::runApp()` use the classic
  two-file loader and never source `app.R`. Webui file changes only reach `run_webui()` after
  `R CMD INSTALL .` — same trap as R/C changes.
- **runApp cwd trap**: `shiny::runApp()` serves with wd = the app dir (inside the R library for an
  installed package) — never resolve paths from `getwd()` in `global.R`. Everything goes through
  `launch_dir()` (env `GG_MOD_WEBUI_WD`, set by `run_webui()`; source launches keep cwd): the
  `output/webui*` dirs and the `test/`-fixture seeding of `default_state()`. The UI is one 100vh
  flex frame (`app-root`: topbar + layout row, console nested in the center column) — panels scroll
  internally, and `app.js`
  reports the canvas element's own `clientWidth/clientHeight` as `vw_w/vw_h` so plot devices are
  sized to the visible canvas.

## C Integration

Native R C API (`<Rinternals.h>` + `.Call`, no Rcpp), zero external deps except zlib
(`Makevars`: `PKG_LIBS = -lz`, needed by `bigwig.c`'s direct bigWig binary parser — replaces
rtracklayer entirely). Hot paths: `modparse.c` (MM/ML batch parse), `transform.c`
(mod-space/classify), `pack.c` (interval packing), `aggregate.c` (replaces R
`table()`+`split()`), `bigwig.c`, `gtf.c`, `extract.c` (modkit extract streaming via zlib).
Currently 56 registered C functions behind 53 `R/RcppExports.R` wrappers plus 4 inline `.Call()`
sites next to their readers (`io-bigwig.R`, `io-gtf.R`, `io-parse.R`).

**Batch `.Call()` pattern** (preferred for anything looping over reads/intervals): build
per-element input lists in R, pass to ONE C call that runs the loop — e.g.
`C_process_locus_chunk_full` (MM/ML parse + classify + CIGAR→genomic in one call, the
`plot_locus()` fast path), `C_process_segmeth_batch`, `C_parse_bed_lines`/`C_parse_gtf_lines`/
`C_parse_vcf_lines`, `C_aggregate_mod_counts`. For CIGAR logic in C, build the
`read_pos → ref_pos` array once per read and do O(1) lookups — never traverse CIGAR ops per
modification. Implementations PROTECT/UNPROTECT everything allocated and use `Rf_error()` for
fatal errors.

## NAMESPACE and mods

- `NAMESPACE` is manually maintained (133 exports). Check tests before removing an export.
- **New mod types** must be registered in the unified registry in `R/const.R`
  (`MOD_NAMES`/`MOD_BASE`/`MOD_CHEBI`/`MOD_COLORS`/`MOD_SHAPES`, keyed by the full SAM code token
  — single-letter `m`/`a` OR numeric ChEBI such as `17596`), plus `RNA_NAMES`/`NAME_TO_CODE` for
  RNA or ambiguous mods; `.onLoad` pushes the mapping to C via `C_set_mod_mapping`. Unregistered
  codes are **silently dropped** on the C path. Letter codes `a`/`m` are DNA/RNA-shared;
  `RNA_mode = TRUE` selects RNA names (`m6A`/`m5C`).
- **GTF columns**: `C_parse_gtf_lines` appends `transcript_id` (index 8) and `gene_biotype`
  (index 9) as trailing columns; `C_merge_gtf_exons` reads columns positionally 0–7
  (`C_group_gtf_transcripts` reads 0–8). Keep appended columns after the 0–7 core.

## Intermediate formats

`.modcalls` (per-call) and `.modpos` (per-position) are S3-tagged
(`c("modcalls","data.frame")`) bgzip+tabix directories — per-chromosome `chrN.tsv.gz` + `.tbi`,
written by `write_modcalls()`/`write_modpos()`, read via `scanTabix`. This is the "extract once,
use many times" path.

## Code Style

2-space indent, ≤100 cols, `snake_case`, `<-` assignment, spaces around operators/after commas.
Comments explain why, not what; no `# ====` decorative boxes. Long signatures: one argument per
line with aligned defaults and trailing comma; same for named lists. No lintr/styler — match
surrounding code. Plot functions attach `width`/`height` attributes — save via
`save_plot(p, file)` or `ggsave(..., width = attr(p, "width"), height = attr(p, "height"),
limitsize = FALSE)`. Multi-panel composition via `patchwork`; QC composites via
`arrange_plots()`.

## Plot Behavior Rules (verify when touching `pl-*`)

- Default theme `"classic"` with dark `panel.border` on all panels; no `axis.line`. Legends at
  the BOTTOM of the whole figure, never hidden.
- Pre-filter data to the zoom range **before packing** (reads, meth, smooth, link, coverage,
  gene model) — don't rely on `coord_cartesian(xlim=...)` with `clip="off"`.
- bigwig: signal = filled `geom_ribbon`, the ONLY colour scale is
  `scale_fill_manual(values = bw_colors)`; apply `back_color` shading BEFORE the ribbon so it
  can't break the fill scale. Heatmap mode (`geom_tile` + gradient) diverges entirely from ribbon
  mode. Links render as normalized half-ellipse arcs (fixed apex independent of span —
  `geom_curve` was removed for span-dependent clipping); a per-track `.id` offset keeps arc ids
  globally unique so a non-solid `link_linetype` can coexist with a `link_color_col` value
  gradient (id collisions used to merge arcs across rows, drawing diagonal connectors and
  aborting on a non-solid linetype). Motif tracks render directional glyph markers (`▶` for `+`,
  `◀` for `-`, scale-independent); with `motif_strand_col` set and both strands present each file
  splits into two rows (`+` above `-`) coloured by strand (`motif_colors` named `+`/`-`, red/blue
  default); `motif_strand_col = NULL` = one single-colour row per file. bed/link/motif panels
  share the one `region` (overlap-keep + edge-clip; no per-panel region params — standalone
  `plot_link()`/`plot_bed()` take their own `region`). The chromosome axis strip
  (`chr_axis = "ideogram"`, topmost panel; `"arrow"` was removed with the 26-9-5 revision) is the
  deliberate exception: with cytoband data its x-range is the WHOLE chromosome (patchwork panels
  keep independent scales); acen bands split it into flat-ended p/q blocks whose inner edges
  taper into centromere-red tips meeting at the centromere, with italic p/q letters opposite the
  ticks (`chr_ticklabels_pos` below/above/none), a 4-6-tick Mb axis, and the viewed window in a
  red frame with a minimum visible width (mm10's cytoBand ships no acen rows, so nothing is drawn
  there — no synthesised centromere). Without a cytoband file
  / bandless chrom it draws nothing with a warning; grid mode ignores the axis. Track stacking is
  bottom-up by default: `bw_order` (was `sample_order`), `bed_order` and `link_order` each take a
  label vector to set top-to-bottom display order — colours are matched to labels by NAME before
  reordering (positional matching used to scramble `link_colors`/`bed_colors`). The 26-9-5
  revision renamed the signal-label family to
  `bw_label_pos`/`bw_label_colors`/`bw_label_pos_ratio`, `track_space`→`bw_space`,
  `heatmap(_low/_high)`→`bw_ht(_low/_high)`, and folded `chrom`/`start`/`end` into `region` (old
  names redirect via `...` with a warning); `gene_label_size` was dropped from `plot_bigwig()`
  (labels auto-fit). `bed`/`link`/`motif` panels draw their labels in the shared left gutter
  (bold, right-aligned at `start - strip_gap_x`) inside a black frame, and their plot margins
  reproduce the signal panel's `margin_l + strip_w` so the track boxes align with the bigwig
  panels. The side expression heatmap (`ht_matrix`, CLI `--ht-matrix` file via
  `read_expr_matrix()`) aligns its rows with the signal panel only — never the full stack —
  through a spacer gutter column; the column is narrow (0.115 vs the stack) with its `Expr`
  colour bar vertical beside the tiles; `ht_scale = "row"` falls back to scaling the single
  feature column across samples (a 1-gene matrix used to be left raw and clipped flat), and
  `ht_color` places evenly across `ht_color_range` unless the counts match.
- circos: `plot_circos_bigwig()`/`plot_circos()` follow the bigwig naming family (`bw_labels`/
  `bw_colors`, `binSize`, `y_scale` = `"free"|"fixed"`, `bw_order` first = outermost ring,
  `ring_type`/`ring_alpha`/`ring_linewidth` (was `circos_type`/`circos_alpha`/`circos_linewidth`),
  `gene_ring_show`/`gene_ring_color`/`gene_ring_palette`/`gene_ring_width`/`gene_ring_gap`,
  `gene_name` (was `genes`), `bw_label_pos`/`bw_label_colors` (was `label_position`/
  `label_colors`), `width`/`height` (was `plot_width`/`plot_height`), `show_ylim`,
  `back_color`/`back_alpha`, `base_size`; `gene_label_size`/`label_size` removed). Signal bars are
  anchored at each ring's INNER edge and grow OUTWARD (away from the centre); a non-solid-gap
  style needs no opening — sample labels stack in the centre (row pitch derived from the font
  size, so rows never collide) and the `show_ylim` range prints
  as `[low-high]` — the user's `ylim` window (so `ylim = c(0, 1)` reads `[0-1]`)
  when set, otherwise the ring's data maximum (global under `y_scale = "fixed"`); the old bare
  upper bound printed the data max next to a ring the user had scaled to 1. ALL text is drawn
  inside a channel that holds no graphics — the `ring_gap` after its own ring (the `gene_ring_gap`
  for the outermost ring, the `bed_ring_gap` for the BED label) — never on a ring: a deep channel
  stacks `[low-high]` under the track label, a shallow one puts them side by side at the spoke, a
  tighter one shrinks them to a 60 percent floor, and below that the label moves outside the whole
  stack (the radial limit grows to hold it). Font sizes are converted to radial units from the
  device size (the circle spans `[0, max_radius]` over about half the smaller panel side), so this
  holds for any `width`/`height`/`base_size`. Gene-name leader ticks stop short of the glyphs
  (they used to end a fixed 0.12 units below the anchor, i.e. inside the text). `plot_circos()`'s
  per-sample labels sit in the free annulus between the outermost read arc and the gene ring,
  sized to hold one row per sample (they used to sit on the arcs at each sample's mean radius). `ylim` is a length-1
  cap (the window `c(0, ylim)`) or a length-2 authoritative window (the old
  `pmin(score, ylim)` recycled the lower bound into every other bin and printed it back as the
  maximum; reading a length-1 `ylim`'s bound as a floor raised every bin to the cap and flattened
  the ring). `back_color`/`back_alpha` shade one band per signal ring — `NULL`/`FALSE` = off,
  `TRUE` = each ring in its own `bw_colors`, a string = every ring, a vector = one colour per ring
  (recycled in display order, or matched by name against `bw_labels`, resolved AFTER `bw_order`
  reordering). The BED ring (`bed_files`/`bed_labels`/`bed_colors`/`bed_order`/`bed_linewidth`, plus
  `bed_ring_width`/`bed_ring_gap`/`bed_ring_bg`/`show_bed`) sits innermost and widens sub-0.4%-of-
  region intervals to a visible tick — the GATC motif case. Deprecated aliases (`labels`,
  `colors`, `shared_scale`, `track_type`, `circos_*`, `gene_height`, `gene_palette`/`gene_color`,
  `show_genes`, `genes`, `label_position`/`label_colors`, `plot_width`/`plot_height`, …) resolve
  via `...`.
- `plot_motif()` is a standalone LINEAR directional motif track (reuses the bigwig motif
  readers); `motif_style` = `"arrow"` (▶/◀) or `"rect"`, `motif_strand` = `"both"` splits into
  `+` (top) / `-` (bottom) rows, and `motif_colors` named `c("+"=…,"-"=…)` colours by strand.
- locus: modified marks = filled, canonical = same-size hollow; read backbones default per-sample
  colours. The mod-link fan bridges two coordinate systems: its top edge is the called site's
  genome position (docks with the reads panel above), its bottom edge `mod_frame_x()` — the rank
  scaled onto the DRAWN frame — and the panels BELOW the fan (raw probability, smoothed frequency,
  coverage) are drawn with that same map (`x_col = "x_mod"`), so every connector ends on the curve
  point it describes. Mapping the rank into the smooth data's own extent (the old behaviour) leaned
  the fan left at every CpG-density change — worst at the CGI, the densest stretch — and shifted it
  bodily whenever that extent differed from the window (the webui's cached windows), which is what
  the reviewer saw as "the links point at the wrong place". The fan is thinned to ~1 line per
  1.5 pt (`panel_pt`): one connector per called site is moiré soup at 2000-site loci. The coverage
  panel resamples its per-genomic-bin track onto the called sites (`coverage_to_mod_space()`), and
  highlight boxes are mapped into the same space. With `show_mod_link = FALSE`, or without a
  mod-space map (bedMethyl-only input), nothing is bridged and the whole figure stays genomic
  (`x_col` keeps its `"genomic_pos"`/`"pos"` default). In RNA mode the fan is skipped entirely
  (`show_mod_link` is forced off with a notice — the Links panel is a DNA convention, RNA figures
  are exon-focused); with a GTF the RNA coverage/frequency tracks are computed over the exon union
  only (no-GTF windows keep the full region with a warning), and both bands render as comparison
  stacks — one track per (sample, mod) pair (freq) / per sample (coverage), each with its own
  frame, bold name in the label column and an in-frame `[min-max]` range label in its top-left
  corner (the bigwig `show_ylim` convention — a gutter ladder collided at the shared lane
  boundaries), all sharing ONE y scale per band (fixed 0–1 for freq;
  `RNA_cov_ylim` → `coverage_ylim` → 0 and global max, for coverage). Coverage depth is
  **CIGAR-aware** (`calculate_bam_coverage()` scans `cigar` and calls `C_cigar_depth_at`: M/=/X/D
  blocks paint, `N`/`I`/`S`/`H` do not — verifying against `samtools depth -J` must match base for
  base). Depth keeps the same `read_flags` classes the reads panel draws (`calculate_bam_coverage()`
  now also scans `flag`; secondary alignments used to add ~200x of invisible depth and samtools
  exclude them). The old `POS + qwidth` span reported depth only around read starts, so exons showed a
  lone bar and spliced reads covered only their first exon; the grid is laid out over the drawn
  window (not the exon union) so the bar pitch matches the panel's binning. The RNA coverage band
  is ON by default and switched by `RNA_coverage` (it used to be dragged in by `Show_mod_freq`,
  which made `show_coverage = FALSE` look ignored); the webui Coverage pill follows the same
  default per mode. The frequency band draws per-site BARS
  (`Freq_style = "bar"`, the default in DNA and RNA; `"spike"` stems and `"heatmap"` strips stay
  available; the old `"line"` curve is retired and resolves to bars with a warning) — a site is a
  measurement, so nothing is drawn between two sites. Bar thickness is `Freq_barwidth` in POINTS
  (`Freq_linewidth` is a stroke width and cannot size a rect). The left gutter (tick marks,
  ladder labels, panel names) is drawn as data layers left of the frame, so it is sized in POINTS
  from the plot width (`plot_w * 72 - margins`), not as a share of the span — a share stretched
  the panel and drifted the names off the frame as the region grew. `panel_*()` take a `gutter`
  vector (`tick`/`text`/`name`/`name_ladder`); bands that draw a numeric ladder in a named band
  (coverage, LLR) take `name_ladder`, no-ladder bands take the tighter `name`. No axis line is
  drawn: the theme would draw it along the panel edge, which the gutter stretches, so it overhung
  the frames — the per-band frames are the rules. Rotated names read ALONG their band, so each is
  scaled to its band length (via `strwidth`, which returns the glyph advance) and dropped below a
  1.8 pt legibility floor rather than overrunning the frames.
- Gene models: genome-browser style — continuous backbone, directional arrows, thick CDS rects, short UTR
  rects (UTR = exon \ CDS via `IRanges::setdiff`); multi-transcript `expand` stacks one row per
  isoform (all isoforms; `transcript_show` selects by `transcript_name`, falling back to
  `transcript_id` so UCSC RefSeq GTFs work), panel height auto-scales. Gene labels need headroom
  (fixed mm size vs scaled rows); `plot_locus(gene_label_size=)` overrides the auto-fit; it was
  removed from `plot_bigwig()`. CDS/UTR rects smaller than 0.25% of the view are widened to stay
  visible (tiny internal exons used to render as hairlines). UTR `utr_height_ratio` auto-rises
  toward 1 when rows fall below ~0.3 mm. `arrow_size` is the overall chevron scale (both `open`
  and `closed` types); `gene_label = "none"` hides gene AND isoform labels; gene filtering is two
  orthogonal params: `gene_biotype` (keep-list) and `exclude_genes` (drop by name/id regex, e.g.
  `"^Gm[0-9]+$"` — needed because ~1300 mm10 Gm genes are themselves protein_coding).
  `plot_locus()`/`plot_bigwig()` expose the same gene-model styling params (locus reuses
  `gene_palette` as the `exon_color_by` palette; grid mode resolves `exon_color_by` gene→colour
  maps globally across regions). `plot_locus(max_reads=)` randomly subsamples the reads panel per sample; summary panels still use the full read set.
- QC functions output TWO composite figures only ("composition", "genomic"); never individual
  plots.
- Use centralized `palette_colors()` (`pl-themes.R`); colour constants (`MOD_COLORS` etc.) are in
  `const.R`.

## Common Pitfalls

- **`on.exit()` needs `add = TRUE`** — otherwise a later `on.exit` (including in called
  functions) silently replaces it. Has caused file-handle leaks.
- **Sample expansions must expand per-BAM metadata** — `split_strand` and the haplotype groups
  (`build_haplotype_groups()`, which returns `orig_index`) both widen the sample list, so
  `is_ct`/`extract_files` have to follow them; a partially phased single BAM yielding an
  `unphased` + `HP1` group used to read `is_ct[2] == NA` and die in `if (ct_bam)`.
- **R copy-on-write with `[[<-`**: `store <- dmr_store[[s]][[m]]; store$field[i] <- ...` writes
  to a copy — you must write back `dmr_store[[s]][[m]] <- store`. Once caused DMR prediction to
  silently return all-"N".
- **`parse_read_mods()`** (low-level single-read MM/ML parser, `io-bam-core.R`) vs
  **`read_mod_bam()`** (full BAM reader driving the batch C path, `io-dna-bam.R`) — don't
  confuse. `extract_read_mods()`/`proc-extract.R` no longer exist.
- **`theme_classic` adds `axis.line.y`** — conflicts with `panel.border` framing. Always blank
  `axis.line` in plot functions; `plot_locus()`/`plot_bigwig()` do this centrally — follow their
  pattern.
- **`x_limits` / zooming**: pre-filter all data before packing (see Plot Behavior Rules).
- **`%||%`** is internal-only (Rd can't export `%` names). `save_plot()` lives in `cli.R`, not
  `pl-*.R`. `Rplots.pdf` is auto-generated clutter — `rm -f` it.
- **Mixing coordinate systems**: layer data must stay in genomic coordinates; feeding
  region-relative x into an absolute panel once expanded the locus x-scale to full-chromosome and
  squeezed every layer off-screen.
- **bigWig chrom B+ tree** (`bpt_find`/`bpt_list_chroms` in `src/bigwig.c`): interior nodes
  interleave each separator key (the FIRST key of its child) with that child's file offset —
  never a contiguous offset array at the node end — plus one trailing slot that may be zero
  padding; leaf items are `key_size + val_size` bytes with names NUL-padded (a name exactly
  `key_size` long has no terminator). pyBigWig-written files keep all chromosomes in one leaf;
  Kent-written files (blockSize 256) go multi-leaf once the assembly has many scaffolds — the
  GRCz11 zebrafish RNA files (1800+ alt/unplaced scaffolds) used to be that fixture but are no
  longer shipped, so the multi-leaf path is unit-tested from synthetic trees; run
  `test-io-bigwig.R` after touching the tree walk.
- **Segmeth counts calls by genomic position, not by read overlap.** Align results by modification name when filling per-mod columns; a missing mark must not shift another mark's counts. `pairwise_test = TRUE` requires exactly two samples.
- **DMR and enrichment:** use the current arguments in `dmr_test()` and `plot_dmr_volcano()`; their removed aliases are not supported. Volcano `dmr_labels` matches `seg_name` or `seg_id`. The enrichment colour scale uses `−log10` of the selected `pvalue` or `padj`.
- **`--rna`** changes naming (`m6A` vs `6mA`), color schemes, and enables exon-only GTF filtering;
  DNA-only paths like CpG motif filtering don't apply. It also flips the smooth panel default OFF
  (RNA mods are discrete sites, drawn directly; `--smoothed` forces it back). `plot_locus()`
  normalizes `mods` via `canonical_mod_names()`. `read_rna_bam()` and `run_segmeth()` also canonicalize selectors in RNA mode, so DNA spellings such as `6mA` select the corresponding RNA rows (`m6A`). `--min-prob` sets `meth_thresh=N, can_thresh=1.0` (no ambiguous class);
  mutually exclusive with `--meth-thresh`/`--can-thresh`.

## Testing & Fixtures

Tests are `tests/testthat/test-<module>.R`, mirroring `R/` prefixes; self-contained with `skip()`
when data is absent. MCP has its own suite (`test-mcp-protocol/-stdio/-pipe/-api/-discovery/
-jobs/-tools-p2/-summary.R`) exercising the server over real stdio/pipe connections. Fixtures are gitignored and may not exist on a given machine: `test/` (~35 GB, the four curated groups plus the uncurated
`test/human/rna/` and `test/human/xist/`) and `inst/extdata/` (must be created locally;
without it 7 unit tests skip). Most of the old per-module tests (RNA, mouse 6mA/5mC, C/T,
modkit extract, zebrafish) now skip because those fixtures were removed from the final
dataset — that is expected, not a regression. Internal, non-exported C wrappers are only
visible via `devtools::load_all()` + `test_file()` — `library(ggMod)` can't see them.
`tests/run_test.R` is not testthat — it `stop()`s if `test/` data is missing, and covers exactly
the four data groups (ONT locus, PacBio phased + variant strip, mouse H3K4me3 bigWig + motif,
mouse chrM circos); it runs in ~2 min. Known non-blocking noise: the full `test_dir()` reports a
handful of WARN/SKIP for missing clusterProfiler, `GG_MOD_AI_TEST`/`GG_MOD_GREAT_TEST` env vars,
and the removed fixtures.

## Storage / data layout

`test/` is gitignored (~35 GB) and mirrors the four Zenodo data groups (the
`ggMod_Zenodo_data_summary.xlsx` sheet names are the plotting functions they
feed); the runnable walkthrough with shared setup and example windows lives in
`docs/test-data.md`:

- `test/mouse/bigwig/` + `test/mouse/bed/` — GSE242515 H3K4me3 (SETD1B paper):
  `GSE242515_H3K4me3.RS{2,4,8}.merged.ext150.bigWig` (mm10) with their MACS2
  `GSE242515_H3K4me3_RS*_peaks.bed` (chr1). The `plot_bigwig()` fixture set
  (multi-track styling, heatmap, link/BED/motif panels, grid, ideogram).
- `test/mouse/motif/DAZL_CTCF_motif.txt` — fake CTCF sites over the Dazl locus
  (chr17:50277393-50295620), `chr<TAB>start<TAB>end<TAB>strand` with a header;
  the `motif_files` track fixture (a coordinate table, not a sequence scan).
- `test/mouse/chrm/` — six strand-specific chrM coverage bigWigs
  (NC/Treat1/Treat2 × fwd/rev, UCSC `chrM` naming, real signal `chrM:1-16299`
  although headers over-declare the length) for `plot_circos_bigwig()`; the
  Treat2 pair is Dam/GATC signal, paired with
  `test/mouse/bed/mm10_chrM_GATC_locate.bed` (every GATC site on mm10 chrM,
  BED3, 0-based) as the `bed_files` motif-ring case. The Ensembl GTF calls the
  chromosome `MT`, bridged internally.
- `test/{mouse,human}/cytoband/` — UCSC `cytoBand.txt.gz` (mm10/hg38) for
  `chr_axis = "ideogram"`; mm10 uses gpos33/66 stain values (not human's
  25/50/75), so the colour map interpolates the gpos number rather than
  hardcoding four greys.
- `test/human/ont_dorado/` — ONT hereditary-cancer positive control (GRCh38,
  dorado 2.1.2 with the 5mC_5hmC_6mA model, SQK-NBD114-24, subsampled to
  chr2/chr13/chr17; 8.6 GB): the three barcodes
  (`barcode{13,14,15}_dorado_2.1.2_5mC_5hmC_6mA_hg38_chr2_13_17_sort.bam`).
  Each read carries **three modifications in one semicolon-joined MM tag**
  (`A+a` 6mA; `C+h` 5hmC; `C+m` 5mC) and no HP/PS, so they are unphased. The
  reference window is `chr17:31278000-31338000` (60 kb, ~700 reads per barcode;
  5mC 19.7%, 6mA 2.8%, 5hmC 0.5% of calls) — the dense real-ONT locus fixture
  (multi-mod parsing from one tag, three barcodes as a multi-sample panel,
  `show_canonical = FALSE` timing). **The final dataset has no VCFs for the
  ONT barcodes** (only BAMs + cytoBand).
- `test/human/pacbio/` — HG002 Revio movies EA260778, chr19 subsets: Use1
  `m84009_250920_065744_s3.120Gb.GRCh38.haplotagged_sort_chr19.bam` and Use2
  `pb_hg002_use2_haplotagged_chr19.bam` (the same movie as
  `m84009_250921_121606_s3`; keep either name, note the alias). Both are
  MM/ML + HP/PS, used over `chr19:56779437-56871371` for the phased-locus and
  variant-strip fixtures. **Use2's shipped `.bai` indexed the full BAM, not this
  chr19 subset — region queries fail until it is regenerated with
  `samtools index`.**
- `test/human/vcf/` — sawfish 2.1.1 phased **small variants** (SNV/INDEL) for
  both movies: `m84009_250920_065744_s3.120Gb.small_variants.phased.vcf.gz`
  (sample `RAVEN-D-1-120Gb`) and
  `m84009_250921_121606_s3.120Gb.small_variants.phased.vcf.gz`
  (`RAVEN-D-2-120Gb`), each with `.tbi` — the `plot_locus()` variant-strip
  fixtures (one shared VCF, one per sample, phased HP1/HP2 rows, type filter).
  The walkthrough region carries 79 small variants after the reader's filters.
  **No structural-variant VCFs are shipped**, and the sawfish calls carry
  `VID == "."`, so there is no ID for `variant_split` to split on.
- support files the figures above need (not separate data groups):
  `test/human/gtf/` — Ensembl GRCh38.97 (chr-prefixed names) and
  `test/mouse/gtf/mm10_ensembl_full.gtf.bgz.gz` (+ `.tbi`; mm10 has no `chr`
  prefix and is bridged internally) for gene tracks. **No reference FASTA is
  shipped** — `ref_fasta`/`motif` context filtering needs a user-supplied
  indexed FASTA, so that test `skip()`s and the `locus-motif` figure is frozen.

Removed from the final dataset (they made up the old ~56 GB `test/`): the mouse
6mA/5mC dorado BAMs with their modkit pileup + extract outputs, the MCF7/EM-seq
DNA BAMs, the A/G 6mA chrM BAMs, the methylartist benchmark `archive/`, the
zebrafish bigWigs and the PacBio 2022 CpG BAM. Tests that need them `skip()`
(no FAIL); `run_test.R` only runs the four groups above.

Two more groups sit under `test/human/`; they are described in `docs/test-data.md`
but not driven by `run_test.R`: `rna/` (~2.7 GB; HG002/UHRR barcode RNA BAMs +
bigWigs over ACTB/GAPDH/TUBA1A) and `xist/` (~20 GB; the PA-1 XIST locus on the
hs1/T2T genome — bulk RNA-seq, H3K27me3/H3K4me3 CUT&TAG and Iso-Seq bigWigs, an
ONT chrX mod BAM, and `hs1_genome/` with `hs1.fa.gz` (bgzip + `.fai`/`.gzi`, usable
as `ref_fasta`) and a tabix-indexed NCBI RefSeq GTF.

```bash
# Convenience vars for the final dataset
GTF="test/human/gtf/Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz"
# ONT (chr17 walkthrough, three mods in one MM tag, no VCFs)
ONT="test/human/ont_dorado/barcode13_dorado_2.1.2_5mC_5hmC_6mA_hg38_chr2_13_17_sort.bam"
ONT_REGION="chr17:31278000-31338000"
# PacBio Revio Use1/Use2 (chr19) + their phased small-variant VCFs
PB1="test/human/pacbio/m84009_250920_065744_s3.120Gb.GRCh38.haplotagged_sort_chr19.bam"
PB2="test/human/pacbio/pb_hg002_use2_haplotagged_chr19.bam"
PB_VCF1="test/human/vcf/m84009_250920_065744_s3.120Gb.small_variants.phased.vcf.gz"
PB_VCF2="test/human/vcf/m84009_250921_121606_s3.120Gb.small_variants.phased.vcf.gz"
PB_REGION="chr19:56779437-56871371"
# mouse H3K4me3 (GSE242515) + the fake CTCF motif track
BW="test/mouse/bigwig/GSE242515_H3K4me3.RS2.merged.ext150.bigWig"
BW_REGION="chr8:85000000-86000000"
MOTIF="test/mouse/motif/DAZL_CTCF_motif.txt"
MOTIF_REGION="chr17:50277393-50295620"
# mouse chrM coverage rings
CHRM="test/mouse/chrm/NC_forward.bigwig"
```

`inst/extdata/` is not tracked and must be created locally (`genes.gtf.gz`,
`variants.vcf.gz`, `test.bam` + `.bai`).

## Extension Points

- **New layers/panels**: follow `layer_*()`/`panel_*()` in `R/pl-track-*.R`; compose via
  `custom_mod_plot(data, ...) + layer_*(...) + theme_nanopre()`.
- **New QC plots**: `R/pl-qc.R` (extract → ggplot → theme), export in NAMESPACE.
- **New subcommands**: `*_specs()` + `parse_<mode>_args()` + `print_<mode>_help()` in `cli.R`,
  routing case in `ggMod_cli()`.
- **New webui modes/params**: see the WebUI section — inspector UI + `collect_cfg()` +
  `build_<mode>_code()` + `run_<mode>()`, plus `data_key()` when data-affecting.
- **New analysis modes**: `R/calc-*.R`; use the batch `.Call()` pattern for read/interval loops.
- **New file readers/writers**: `R/io-*.R`.
- **New MCP tools**: handler + schema in `R/mcp-tools.R`, registration in `mcp-registry.R`
  (the registry IS the allow-list — an unregistered tool is invisible); funnel args through
  `mcp-validate.R`, return through the `mcp-artifacts.R` manifest, then update
  `inst/mcp/README.md`.

## Commit & PR

Conventional Commits, single line, module scope: `feat(bigwig): ...`, `fix(locus): ...`,
`docs(build): ...`. Commit/push only when asked. Regenerate README figures after changing plot
appearance: `Rscript docs/regenerate_assets.R` (needs the figures' own fixtures; see the
[fixture walkthrough](docs/test-data.md)).
