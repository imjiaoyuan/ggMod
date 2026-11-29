# Output formats and plot semantics

This page is the quick reference for what the functions write to disk and the
drawing rules every figure follows. The guarantee-level statements — schemas,
denominators, missingness and what each function does NOT do — live in [data,
result and execution contracts](contracts.md); input formats are covered in
[input data and readers](input-data.md).

## Output file formats

- **`.modcalls`**, bgzip+tabix directory of per-call TSVs (`chrN.tsv.gz` + `.tbi`), written by `write_modcalls()`.
- **`.modpos`**, same layout for per-position aggregates (`write_modpos()`); columns `chr, pos, mod_name, n_modified, n_canonical, n_total, meth_frac`.
- **segmeth TSV**, the `run_segmeth()` frame as written by `write_segmeth()`: `seg_*` keys plus `<sample>_<mod>_meth_calls`, `_unmeth_calls`, `_no_calls`, `_readcount`, `_methfrac` per sample×mod.
- **bedMethyl**, `chrom start end mod_name n_valid n_mod meth_frac` (0-based, half-open); `write_wgmeth(format = "bedmethyl")`. This is ggMod's headered seven-column summary, not modkit's 18-column extended bedMethyl input.
- **DSS**, `chr pos N X` per site; `write_wgmeth(format = "dss")`.

When constructing `.modpos` from `summarize_mod_positions()`, set `meth_frac`
from `n_mod / n_calls` after excluding ambiguous calls; its `mod_fraction`
column is a cross-modification call share. See [the cache-writing
example](input-data.md#modcalls--modpos-intermediates). A `region =` scan
restriction is not an export boundary — calls from spanning reads can extend
past the window; subset positions explicitly for an exact boundary
([contracts](contracts.md#interval-and-genome-wide-results)).

## Plot semantics

The rules below hold for every figure the package draws.

- **Dual thresholds.** `probability >= meth_thresh` → modified;
  `probability <= 1 - can_thresh` → canonical; between → ambiguous.
  Ambiguous calls are drawn as small gray dots in the reads panel
  (`show_ambiguous = TRUE` by default, `--no-ambiguous` to hide) and are
  always excluded from smoothed statistics, mod-space layout and masking;
  readers drop them unless called with `keep_ambiguous = TRUE`. Defaults
  0.8/0.8. `auto_threshold()` estimates both from the score distribution.
  Registry and classification details: [modifications](modifications.md),
  [input data](input-data.md#call-classification-thresholds-and-motifs).
- **Segmeth counts calls, not reads.** Each modification call counts only in
  the interval containing its genomic position; reads overlap-assign to every
  interval they span ([contracts](contracts.md#interval-and-genome-wide-results)).
- **Mod-space.** Genomic coordinates compress to the dense rank of called
  positions; the link panel maps between the two axes. Mod-space positions
  beyond `max_ticks` are thinned by a constant stride (`auto_mod_space` →
  `subsample_mod_space`).
- **Smoothing.** Windowed mean of ±1 call codes over mod-space positions,
  five window functions, auto window size; positions below `mask_cutoff`
  reads are masked to `NA` (not zero) unless `nomask = TRUE`.
- **Read packing.** Reads are interval-packed in C: a read lands on the first
  row whose last read ends before it starts; row count drives the auto plot
  height.
- **Gene models.** Genome-browser style: continuous backbone, directional
  arrows, thick CDS rectangles, thin UTRs (UTR = exon \ CDS). Spans come from
  the GTF `gene`/`transcript` records, not from the exons visible in the
  window: a gene clipped at a view edge keeps its backbone running to the
  edge and its label clamped inside, exactly like a genome browser.
  `arrow_size` scales the strand chevrons overall (height, depth and, for the
  hollow default, stroke width), and `plot_locus()` and `plot_bigwig()`
  expose the same gene-model styling parameters.
- **Coordinates.** R region strings, `.modcalls`/`.modpos` positions and DSS
  positions are 1-based inclusive; BED inputs and the bedMethyl-style export
  are 0-based half-open. Plot coordinates are genomic unless the locus
  mod-space bridge is enabled; lower panels then use the same frame-scaled
  site rank. Layers that draw in region-relative coordinates are converted
  back before plotting.
- **Circular signal rings.** `plot_circos_bigwig()` stacks one ring per
  bigWig, bars growing outward from each ring's inner edge, and scales each
  ring to its own maximum unless `y_scale = "fixed"` imposes the global one;
  `ylim` clamps beforehand. A `bed_files` ring of motif ticks sits innermost,
  inside the signal stack. UCSC `chrM` queries resolve Ensembl `MT` GTF
  records automatically.
- **Legends sit at the bottom** of the whole figure, never hidden. Modified
  marks are filled, canonical marks same-size hollow.
- **Themes** blank `axis.line` so `panel.border` frames every panel
  (`theme_classic` would otherwise draw a conflicting y-axis line).

Denominators and missingness are package-wide contracts — which counts divide
by what, why an aggregate's denominator can include calls you never filtered
for, and why `NA` ≠ 0 — see [contracts](contracts.md#frequency-denominators-and-missingness).

## Performance

The C batch architecture keeps R out of inner loops. Historical timings
(hardware and package version dependent) on the ONT walkthrough fixture
(barcode13, `chr17:31278000-31338000`, 716 reads): the three modifications of
the joined MM tag parse in `read_mod_bam()` 0.8 s (318,758 calls), and a
single-sample `plot_locus()` with the GTF gene model (716 reads, 16,465 5mC
modified + 78,262 canonical marks) renders in 1.8 s. The modkit extract
reader streams its gz text in C (`C_scan_extract_file`) and re-uses a per
file+region cache on the second query. bigWig decode is a direct binary parse
with no rtracklayer round-trip.
