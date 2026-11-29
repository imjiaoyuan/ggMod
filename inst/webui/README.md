# ggMod WebUI

A genome-browser-style Shiny workbench over the native `ggMod` R API.
No CLI round-trips — every action dispatches the exported ggMod functions
in-process via `ggMod::`.

## Launch

From the installed package (no source checkout needed):

```r
ggMod::run_webui()
# -> http://127.0.0.1:8790  (default fixed port; auto-falls back to a free port if taken)
#    override with GG_MOD_WEBUI_PORT / GG_MOD_WEBUI_HOST or run_webui(port =)
```

In RStudio: Addins → Start ggMod WebUI. From a source checkout:

```bash
Rscript inst/webui/app.R
# or
shiny::runApp("inst/webui")
```

Requirements: `shiny` and `DT` are optional package dependencies. Install them
explicitly if needed:

```r
install.packages(c("shiny", "DT"))
```

The launcher checks both and prints an install hint if either is missing.
Repository Examples require the curated local `test/` directory; it is not
bundled in an installed package. See [local test data](https://github.com/imjiaoyuan/ggMod/blob/main/docs/test-data.md)
for paths and windows when working from a checkout.

## Deployment

The shinyapps.io deployment (<https://ggmod.shinyapps.io/ggmod-demo/>) is assembled from this
directory by `deploy/deploy.R` — see `deploy/README.md`.

## Layout

```
[ GGMOD | Genome Viewer | MultiOmics | BigWig | Circos | QC | Analysis |  Help Examples Session Settings | Export png ]
[ View by (R)Region ( )Gene  [chr19:56,172,382-56,187,168] hg38  |< < > >| (+)(-) [50 kb]  Gene [..] Up/Dn [Go] Reset ]
+----------------+----------------------------------------------------+--------------------------+
| DATA & TRACKS  |  region · span · mode badge                        | TRACK INSPECTOR          |
|  [+ Add Data]  |  [status banner]                                   |  Data|Scale|Appearance|  |
|  v BAM (n)     |  [ plot / table / AI report ]                      |  Labels                  |
|  v Tracks (6)  |  scale · coordinates footer                        +--------------------------+
| TRACK ORDER    |                                                    | FIGURE SETTINGS          |
|  (drag rows)   |  [R Code | Logs | Data Summary]  [Copy] [Download] |  width/height/dpi/bg     |
+----------------+----------------------------------------------------+--------------------------+
```

- **Nav tabs** = modes: Genome Viewer (`plot_locus`), MultiOmics
  (`plot_multiomics` — the integrated browser figure: the bigWig block stacked
  on the locus block over one window), BigWig (`plot_bigwig`),
  Circos (`plot_circos_bigwig`), QC (`read_mod_bam` + QC composites),
  Analysis (`annotate_regions` → enrichment → optional AI report). The old
  Multi-region (segmeth) tab was dropped — use `Rscript ggMod.R segmeth` for
  interval methylation tables.
- **Left panel**: per-track checkboxes include/exclude files and toggle plot
  panels; the track-order list drag-reorders the underlying file vectors
  (drag restricted within a group).
- **Toolbar**: `View by Gene` resolves a gene symbol through the configured
  GTF (`query_gene_coords`) and jumps ±kb; the span dropdown recentres the
  window; Go (or Ctrl+Enter) executes.
- **Track Inspector**: all per-mode settings in tabs (Data / Layout / Reads
  block / …). Uploads live in the LEFT panel only — every data group carries its
  own file picker, so a file is added where its track appears and the inspector
  stays a settings surface. The QC mode's Scale tab carries a Scan Region field
  (comma-separated `chr:start-end` windows bounding the BAM scan; empty = whole
  file) for gene-sized QC on large BAMs. The left panel's "Frequency call
  classes" field feeds `calls_show` of `plot_mod_frequency()` (free text:
  `all`, or comma-separated `modified`/`canonical`/`ambiguous`; empty = the
  default `modified`), and is omitted from the generated R code while unset.
- **Figure Settings** apply to the exported file (width/height/DPI/background);
  format sits next to the Export button (png/pdf/svg).
- **Console**: lives inside the center column, under the canvas (canvas
  width) — live syntax-highlighted native `ggMod::` calls (Copy / Download
  script), package messages under Logs, inputs + file sizes + last-run info
  under Data Summary; the ▾ button collapses it to its tab strip.

### Two-layer execution cache

1. **Layer 1 (in-memory):** the first execution per (BAM, chromosome, mods,
   thresholds) parses the BAM with `read_mod_bam()` / `read_rna_bam()` and keeps
   the parsed calls in the R session.
2. **Layer 2 (windowed tabix dir):** the current genomic window is written once
   with `write_modcalls()` (bgzip+tabix) and replayed through `plot_locus(modcalls_dir = <dir>)`,
   which reads the window via tabix random access — no BAM re-read.

Aesthetic-only changes (smooth kernel, window size, theme, colors, track toggles,
gene display) hit the cache and render in ~0.1–0.3 s vs. ~6 s for a first BAM
parse. Navigating to a neighboring region on the same chromosome is also a cache
hit — only a tiny windowed tabix file is rewritten. The cache is per-session and
lives under `output/webui_cache/` (clear it from Settings).

### Error handling

- Pre-flight validation before every run: file existence, BAM `.bai`/`.csi`
  index, GTF index (notice only), region syntax (`chr:start-end`, commas
  tolerated), `start < end`.
- Execution errors are intercepted with `tryCatch` and re-mapped to actionable
  diagnostics in the status banner: `FILE_NOT_FOUND`, `MISSING_BAI`,
  `INVALID_FORMAT`, `START_GE_END`, zero-coverage regions, missing MM/ML tags,
  mutually exclusive inputs. Package `message()`/`warning()` output lands in
  the Logs tab.

### Responsive canvas

- The server receives the live canvas width and viewport height from the
  browser and sizes the render device accordingly, preserving the plot's native
  aspect ratio (`attr(p, "width")` / `attr(p, "height")`).
- Below 1250 px the right column becomes an overlay drawer; `+ Add Data` opens
  it on the Data tab, the inspector `×` hides it (on wide screens it collapses
  entirely and the canvas grows).

### Reproducibility

Every control state is mirrored live in the bottom "R Code" pane as
copy-pasteable native `ggMod::` calls — Copy puts it on the clipboard,
Download script saves a runnable `.R` file for batch figure generation.
