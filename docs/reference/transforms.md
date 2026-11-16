# Coordinate, motif and smoothing helpers

← [Function index](README.md) · [Shared contracts](../contracts.md)

Generated from source signatures and R help, with curated examples/caveats.
Run examples from the repository root after `source("docs/reference-data.R")`.
That setup reads a bounded local BAM window, creates interval/cache inputs under
`output/docs/reference/`, and defines the variables used below.
Example labels describe prerequisites, not a claim that optional services were tested.

## auto_mod_space

Calculate auto mod-space spacing

Source: [R/xfm-modspace.R](../../R/xfm-modspace.R#L100) · R help: `?auto_mod_space` · [Rd source](../../man/auto_mod_space.Rd)

```r
auto_mod_space(mod_map, max_ticks = 1200)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `mod_map` | `required` | data.frame from build_mod_space_map() |
| `max_ticks` | `1200` | Maximum number of ticks to display (default: 1200) |

### Return value

Integer spacing value

### Use and limits

Returns a stride for tick thinning, not a genomic smoothing window.

### Example (synthetic)

```r
auto_mod_space(mod_map, max_ticks = 100)
```

## auto_smooth_window_size

The window is counted in mod-space SITES and auto-scales as `round(0.0167 * sites + 18)`,
forced even - so the curve is smoothed a fixed fraction of the way across the sites. The
rule is scale-free: it is a fixed fraction of the called sites, so a dense CpG track and
a sparse 6mA track both get a sensible window without any correction for how far apart
the sites sit in bp.

Source: [R/xfm-smooth.R](../../R/xfm-smooth.R#L170) · R help: `?auto_smooth_window_size` · [Rd source](../../man/auto_smooth_window_size.Rd)

```r
auto_smooth_window_size(modspace_n)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `modspace_n` | `required` | Number of unique mod-space positions |

### Return value

Integer window size (always even)

### Use and limits

Returns round(0.0167*sites+18), rounded upward to an even integer. Units are called sites, not base pairs.

### Example (synthetic)

```r
auto_smooth_window_size(1000)
```

## build_mod_space_link_data

Build data for the mod-space link panel

Source: [R/xfm-modspace.R](../../R/xfm-modspace.R#L56) · R help: `?build_mod_space_link_data` · [Rd source](../../man/build_mod_space_link_data.Rd)

```r
build_mod_space_link_data(mod_map, genomic_start, genomic_end)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `mod_map` | `required` | data.frame from build_mod_space_map() |
| `genomic_start` | `required` | Start of the genomic region |
| `genomic_end` | `required` | End of the genomic region |

### Return value

data.frame with columns: x (genomic pos), xend, y, yend

### Use and limits

The helper initializes x/xend at genomic sites with y=0/yend=1. It does not apply the locus fan's rank-to-frame mapping; use mod_frame_x() when constructing that bridge.

Additional R help details:

Initialises x/xend at the same genomic site and y=0/yend=1.  genomic_start/genomic_end
are compatibility arguments here; this helper does not apply the rank-to-frame transform.
Use mod_frame_x() for that.

### Example (synthetic)

```r
build_mod_space_link_data(mod_map, 31278000, 31338000)
```

## build_mod_space_map

Build the mapping between genomic and mod-space coordinates

Source: [R/xfm-modspace.R](../../R/xfm-modspace.R#L22) · R help: `?build_mod_space_map` · [Rd source](../../man/build_mod_space_map.Rd)

```r
build_mod_space_map(positions)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `positions` | `required` | Numeric vector of genomic positions (1-based) |

### Return value

data.frame with columns: genomic_pos, mod_space_pos

### Use and limits

Returns genomic_pos/mod_space_pos. A map contains observed sites, not every genomic base.

### Example (synthetic)

```r
build_mod_space_map(c(100L, 110L, 200L))
```

## expand_motif

Degenerate letters (R, Y, ... N) expand into every matching ACGT k-mer, e.g. "DRACH"
(m6A) yields 18 literal 5-mers. Pure-ACGT motifs pass through unchanged.

Source: [R/mod-motif.R](../../R/mod-motif.R#L24) · R help: `?expand_motif` · [Rd source](../../man/expand_motif.Rd)

```r
expand_motif(motif, max_expansion = 4096L)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `motif` | `required` | Motif string (case-insensitive, IUPAC letters) |
| `max_expansion` | `4096L` | Guard against exponential blowup (default 4096) |

### Return value

Sorted character vector of literal ACGT k-mers

### Use and limits

IUPAC expansion grows exponentially. max_expansion stops oversized expansions; invalid letters stop.

Direct checks in this function (literal message parts; values may be appended):

- Error: motif contains non-IUPAC letter(s):
- Error: motif expansion too large ( ... > ... ):

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (synthetic)

```r
expand_motif("DRACH")
```

## generate_window

Sliding window and smoothing utilities

Source: [R/xfm-smooth.R](../../R/xfm-smooth.R#L12) · R help: `?generate_window` · [Rd source](../../man/generate_window.Rd)

```r
generate_window(window_len, window = c("hanning", "hamming", "bartlett", "blackman", "flat"))
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `window_len` | `required` | Integer window length (must be positive) |
| `window` | `c("hanning", "hamming", "bartlett", "blackman", "flat")` | Character: one of "flat", "hanning", "hamming", |

### Return value

Numeric vector of length window_len, normalized to sum to 1

### Use and limits

Returns normalised kernel weights; window_len must be a valid positive length for the selected kernel.

### Example (synthetic)

```r
generate_window(10, window = "hanning")
```

## mask_meth_frac

Mask methylation fraction data at low-coverage positions

Source: [R/xfm-smooth.R](../../R/xfm-smooth.R#L153) · R help: `?mask_meth_frac` · [Rd source](../../man/mask_meth_frac.Rd)

```r
mask_meth_frac(data, cutoff = 20)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `data` | `required` | Numeric vector of values to filter |
| `cutoff` | `20` | Minimum value to retain (values below this are set to NA) |

### Return value

Numeric vector with values below cutoff replaced by NA

### Use and limits

This numeric helper replaces values below cutoff with NA. It does not accept separate frequency and coverage vectors.

### Example (synthetic)

```r
mask_meth_frac(c(1, 20, 30), cutoff = 20)
```

## mod_frame_x

The panels below the mod-link fan (raw probability, smoothed frequency, coverage) are
drawn in mod space: x = r_start + rank/max_rank * (r_end-r_start). Rank 1 sits one rank
pitch after r_start and rank max_rank at r_end. The fan draws its bottom edge with the
same map, so a connector ends exactly on the curve point it describes instead of at the
rank-proportional position (gxh 26-9-20).

Source: [R/xfm-modspace.R](../../R/xfm-modspace.R#L87) · R help: `?mod_frame_x` · [Rd source](../../man/mod_frame_x.Rd)

```r
mod_frame_x(mod_space_pos, max_rank, r_start, r_end)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `mod_space_pos` | `required` | Integer mod-space ranks. |
| `max_rank` | `required` | Largest rank in the region (`max(mod_map$mod_space_pos)`). |
| `r_start` | `required` | Drawn x range (the region bounds the ranks describe). |
| `r_end` | `required` | Drawn x range (the region bounds the ranks describe). |

### Return value

Numeric vector of x positions on the genome frame.

### Use and limits

Computes r_start + rank/max_rank * (r_end-r_start). Rank 1 is one rank pitch after the left edge, not exactly r_start.

### Example (synthetic)

```r
mod_frame_x(c(1L, 2L, 3L), 3L, 100, 400)
```

## mod_to_genomic

Convert mod-space index back to genomic position

Source: [R/xfm-modspace.R](../../R/xfm-modspace.R#L41) · R help: `?mod_to_genomic` · [Rd source](../../man/mod_to_genomic.Rd)

```r
mod_to_genomic(mod_pos, mod_map)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `mod_pos` | `required` | Integer vector of mod-space indices |
| `mod_map` | `required` | data.frame from build_mod_space_map() |

### Return value

Numeric vector of genomic positions (NA for indices not in map)

### Use and limits

Exact rank lookup; unrepresented indices return NA rather than interpolation.

### Example (synthetic)

```r
mod_to_genomic(c(1L, 3L, 9L), build_mod_space_map(c(100L, 110L, 200L)))
```

## resolve_motif

Resolve a named motif preset to its IUPAC motif

Source: [R/mod-motif.R](../../R/mod-motif.R#L42) · R help: `?resolve_motif` · [Rd source](../../man/resolve_motif.Rd)

```r
resolve_motif(motif)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `motif` | `required` | Motif string or preset name (e.g. "m6A" -> "DRACH"); NULL passes through. |

### Return value

The resolved motif string

### Use and limits

Resolves known preset names; unrecognised literal motifs pass through for later IUPAC validation. NULL passes through.

### Example (synthetic)

```r
resolve_motif("m6A")
```

## run_pipeline

Run the full extraction pipeline on one or more BAM files

Source: [R/proc-pipeline.R](../../R/proc-pipeline.R#L18) · R help: `?run_pipeline` · [Rd source](../../man/run_pipeline.Rd)

```r
run_pipeline(
  bam_paths,
  labels = NULL,
  output_dir = "mod_data",
  mods = NULL,
  meth_thresh = 0.8,
  can_thresh = 0.8,
  verbose = TRUE
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `bam_paths` | `required` | Character vector of BAM file paths |
| `labels` | `NULL` | Optional sample labels (defaults to filenames) |
| `output_dir` | `"mod_data"` | Base output directory (default: "mod_data") |
| `mods` | `NULL` | Modification types to extract (NULL = all) |
| `meth_thresh` | `0.8` | Modified threshold (default: 0.8) |
| `can_thresh` | `0.8` | Canonical threshold (default: 0.8) |
| `verbose` | `TRUE` | Print progress information |

### Return value

Invisibly returns a data.frame with sample, bam_path, modcalls_path and modpos_path, or
NULL when no sample produced calls.

### Use and limits

Deprecated, emits .Deprecated(). It scans the BAM without a region argument and inherits the legacy modpos fraction fallback. Use explicit reader/cache calls instead.

Additional R help details:

Deprecated. Use explicit read_mod_bam(), write_modcalls(), summarize_mod_positions() and
write_modpos() calls. This wrapper scans whole BAMs and uses the legacy mod_fraction
fallback when writing modpos; compute meth_frac explicitly in the replacement workflow.

Direct checks in this function (literal message parts; values may be appended):

- Error: Number of labels must match number of BAM files
- Warning: No modification data extracted from ... - skipping sample

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (deprecated)

```r
run_pipeline(bam, mods = "5mC", output_dir = "output/docs/legacy-pipeline")
```

## slide_window

Compute sliding window methylation fraction

Source: [R/xfm-smooth.R](../../R/xfm-smooth.R#L97) · R help: `?slide_window` · [Rd source](../../man/slide_window.Rd)

```r
slide_window(
  meth_table,
  sample_id,
  width = 20,
  step = 2,
  call_col = "call_code",
  loc_col = "orig_loc"
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `meth_table` | `required` | data.frame with columns: orig_loc (genomic position), |
| `sample_id` | `required` | Sample name |
| `width` | `20` | Window width in `loc_col` units |
| `step` | `2` | Step size in `loc_col` units |
| `call_col` | `"call_code"` | Name of column containing call codes (default: "call_code") |
| `loc_col` | `"orig_loc"` | Column holding the window coordinate (default "orig_loc"). Pass `"mod_space"` to count the window in called sites — the unit the window size comes from — instead of genomic bases. |

### Return value

Named numeric vector: window centre -> meth fraction

### Use and limits

call codes are modified +1/canonical -1 (ambiguous 0). width and step use loc_col units; choose site ranks explicitly for a site-count window.

### Example (synthetic)

```r
slide_window(call_codes, "demo", width = 4, step = 2)
```

## smooth_np

Apply numpy-style convolution smoothing

Source: [R/xfm-smooth.R](../../R/xfm-smooth.R#L28) · R help: `?smooth_np` · [Rd source](../../man/smooth_np.Rd)

```r
smooth_np(x, window_len, window = c("hanning", "hamming", "bartlett", "blackman", "flat"))
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `x` | `required` | Numeric vector of values to smooth |
| `window_len` | `required` | Window length (must be even; will be adjusted if odd) |
| `window` | `c("hanning", "hamming", "bartlett", "blackman", "flat")` | Character: window function type (default: "hanning") |

### Return value

Smoothed numeric vector, same length as x

### Use and limits

Returns same-length smoothed values. Boundary handling and data shorter than the kernel matter; this alone does not compute a methylation denominator.

### Example (synthetic)

```r
smooth_np(seq_len(40), window_len = 10, window = "hanning")
```

## subsample_mod_space

Filter mod-space map to display ticks at regular intervals

Source: [R/xfm-modspace.R](../../R/xfm-modspace.R#L115) · R help: `?subsample_mod_space` · [Rd source](../../man/subsample_mod_space.Rd)

```r
subsample_mod_space(mod_map, spacing = 1)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `mod_map` | `required` | data.frame from build_mod_space_map() |
| `spacing` | `1` | Integer spacing between displayed ticks |

### Return value

data.frame filtered to every spacing-th row

### Use and limits

Selects display ticks at the stride; do not use the thinned tick map to discard analysis calls.

### Example (synthetic)

```r
subsample_mod_space(mod_map, spacing = 10)
```

## to_mod_space

Mod-space coordinate system Convert genomic positions to mod-space indices

Source: [R/xfm-modspace.R](../../R/xfm-modspace.R#L9) · R help: `?to_mod_space` · [Rd source](../../man/to_mod_space.Rd)

```r
to_mod_space(positions)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `positions` | `required` | Numeric vector of genomic positions (1-based) |

### Return value

Integer vector of mod-space indices, same length as positions

### Use and limits

Ranks unique genomic sites; repeated positions share a rank. Keep chromosome contexts separate.

### Example (synthetic)

```r
to_mod_space(c(100L, 110L, 110L, 200L))
```
