# ggMod WebUI

A minimal, dependency-light Shiny interface over the native `ggMod` R API.
No CLI round-trips — every action dispatches the exported ggMod functions
in-process via `ggMod::`. Plain-text engineering-console styling: no icons,
no shadows, no rounded corners.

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
```

```r
shiny::runApp("inst/webui")
```

Requirements: `shiny`, `DT` (both already installed alongside the package).

## What it does

| Mode    | Native call(s) behind the button            | Output                      |
|---------|---------------------------------------------|-----------------------------|
| Locus   | `ggMod::plot_locus()`                        | ggplot/patchwork (canvas)   |
| BigWig  | `ggMod::plot_bigwig()`                       | ggplot/patchwork (canvas)   |
| SegMeth | `ggMod::run_segmeth()` (over BED intervals)  | interactive table + TSV export |
| QC      | `read_mod_bam()` + `plot_summary_composite()` / single QC plots | composite grob (canvas) |

### Two-layer execution cache

1. **Layer 1 (in-memory):** the first execution per (BAM, chromosome, mods,
   thresholds) parses the BAM with `read_mod_bam()` / `read_rna_bam()` and keeps
   the parsed calls in the R session.
2. **Layer 2 (windowed tabix dir):** the current genomic window is written once
   with `write_modcalls()` (bgzip+tabix) and replayed through `plot_locus(modcalls = <dir>)`,
   which reads the window via tabix random access — no BAM re-read.

Aesthetic-only changes (smooth kernel, window size, theme, colors, track toggles,
gene display) hit the cache and render in ~0.1–0.3 s vs. ~6 s for a first BAM
parse. Navigating to a neighboring region on the same chromosome is also a cache
hit — only a tiny windowed tabix file is rewritten. The cache is per-session and
lives under `output/webui_cache/`.

### Error handling

- Pre-flight validation before every run: file existence, BAM `.bai`/`.csi`
  index, GTF index (notice only), region syntax (`chr:start-end`), `start < end`.
- Execution errors are intercepted with `tryCatch` and re-mapped to actionable
  diagnostics in the status banner: `FILE_NOT_FOUND`, `MISSING_BAI`,
  `INVALID_FORMAT`, `START_GE_END`, zero-coverage regions, missing MM/ML tags,
  mutually exclusive inputs.
- Package `message()`/`warning()` output is captured and shown under the banner
  (e.g. GTF notices, VCF counts).

### Responsive canvas

- The server receives the live canvas width and viewport height from the browser
  and sizes the render device accordingly, preserving the plot's native aspect
  ratio (`attr(p, "width")` / `attr(p, "height")`).
- Width ≥ 1200 px: the inspector is a fixed 280 px side panel. Below 1200 px it
  becomes a slide-out drawer toggled with `[PANEL]`.

### Reproducibility

Every control state is mirrored live in the bottom "R FUNCTION CONSOLE" as
copy-pasteable native `ggMod::` calls — `[COPY R CODE]` puts it on the
clipboard for batch figure generation in RStudio.

## Layout recap

```
[ggMod Workbench | Mode: Locus|BigWig|SegMeth|QC | Region: chr19:... | < Step | Zoom - | Zoom + | Step > | EXECUTE | RESET | PANEL | EXPORT]
+---------------------------------------------------------------------------------------------------+
| [Track: Reads (ON)] [Track: Smooth (ON)] [Track: Genes (ON)] [Track: Coverage (OFF)] ...          |
| STATUS> [OK] 1 sample(s), 612,273 call(s) on chr19 (cache) | span 14.79 kb (0.17s elapsed)        |
| [plot output sized to container]                            |  DATA SOURCES / MODULATION & FILTER  |
| Scale: ~1.5 kb/tick | Coordinates: chr19:56,172,382 - 56,187,168 (Span: 14.79 kb) | AESTHETICS    |
+---------------------------------------------------------------------------------------------------+
| > p <- ggMod::plot_locus( bam_files = "...", region = "chr19:...", mods = "5mC", ... )  [COPY]    |
+---------------------------------------------------------------------------------------------------+
```