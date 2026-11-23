# Output formats, plot semantics and performance

← Back to the [documentation index](README.md)

## Output file formats

- **`.modcalls`**, bgzip+tabix directory of per-call TSVs   (`chrN.tsv.gz` + `.tbi`), written by `write_modcalls()`.
- **`.modpos`**, same layout for per-position aggregates   (`write_modpos()`); columns `chr, pos, mod_name, n_modified,   n_canonical, n_total, meth_frac`.
- **segmeth TSV**, the `run_segmeth()` frame as written by   `write_segmeth()`: `seg_*` keys plus `<sample>_<mod>_meth_calls`,   `_unmeth_calls`, `_no_calls`, `_readcount`, `_methfrac` per sample×mod.
- **bedMethyl**, `chrom start end mod_name n_valid n_mod meth_frac`   (0-based, half-open); `write_wgmeth(format = "bedmethyl")`. This is ggMod's headered seven-column summary, not modkit's 18-column extended bedMethyl input.
- **DSS**, `chr pos N X` per site; `write_wgmeth(format = "dss")`.

When constructing `.modpos` from `summarize_mod_positions()`, set `meth_frac`
from `n_mod / n_calls` after excluding ambiguous calls; its `mod_fraction` column
is a cross-modification call share. See [the cache-writing example](input-data.md#modcalls--modpos-intermediates).
`read_mod_bam(region = ...)` and `write_wgmeth(region = ...)` restrict the indexed
alignment scan; calls from those alignments can extend beyond the window.
Subset positions explicitly when an exact export boundary is required.

## Plot semantics

- **Dual thresholds.** `probability >= meth_thresh` → modified;   `probability <= 1 - can_thresh` → canonical; between → ambiguous.   Ambiguous calls are drawn as small gray dots in the reads panel   (`show_ambiguous = TRUE` by default, `--no-ambiguous` to hide) and are   always excluded from smoothed statistics, mod-space layout and masking;   readers drop them unless called with `keep_ambiguous = TRUE`.   Defaults 0.8/0.8. `auto_threshold()` estimates both from the score   distribution.
- **Circular signal rings.** `plot_circos_bigwig()` stacks one ring per   bigWig, bars growing outward from each ring's inner edge, and scales each   ring to its own maximum unless `y_scale = "fixed"` imposes the global   one; `ylim` clamps beforehand. A `bed_files` ring of motif ticks sits   innermost, inside the signal stack. UCSC `chrM` queries resolve Ensembl   `MT` GTF records automatically.
- **Mod-space.** Genomic coordinates compress to the dense rank of called   positions; the link panel maps between the two axes. Mod-space positions   beyond `max_ticks` are thinned by a constant stride   (`auto_mod_space` → `subsample_mod_space`).
- **Read packing.** Reads are interval-packed in C: a read lands on the   first row whose last read ends before it starts; row count drives the   auto plot height.
- **Smoothing.** Windowed mean of ±1 call codes over mod-space positions,   five window functions, auto window size; positions below `mask_cutoff`   reads are masked to `NA` (not zero) unless `nomask = TRUE`.
- **Pileup smoothing and denominators.** bedMethyl pools counts before division
  and uses the same site-rank neighbourhood and kernel as per-read inputs.
  `smooth_window_size` counts sites; optional `smooth_bin_size` bins in bp
  first. The denominator is the file's valid coverage, including other mods
  and implicit canonical calls. Read-level probability/MAPQ filters cannot be
  reapplied to an aggregate, so input-dependent frequency differences remain.
- **Extract negative calls.** Canonical and confident competing winners
  support every requested modification sharing the base. Deduplication is per
  (read, position, modification). Complementary probabilities are upper bounds;
  only each mod's original winning-call evidence is used for classification.
- **Segmeth counting is per-call, not per-read.** Each modification call   counts only in the interval containing its genomic position; reads still   overlap-assign to every interval they span. Breaking this inflates   counts ~N×.
- **Coordinates.** R region strings, `.modcalls`/`.modpos` positions and DSS positions are 1-based inclusive; BED inputs and the bedMethyl-style export are 0-based half-open. Plot coordinates are genomic unless the locus mod-space bridge is enabled; lower panels then use the same frame-scaled site rank. Layers that draw in   region-relative coordinates are converted back before plotting; mixing   the two once expanded a locus x-scale to full-chromosome length.
- **Gene models.** Genome-browser style, continuous backbone, directional arrows,   thick CDS rectangles, thin UTRs (UTR = exon \ CDS). Spans come from the   GTF `gene`/`transcript` records, not from the exons visible in the   window: a gene clipped at a view edge keeps its backbone running to the   edge and its label clamped inside, exactly like a genome browser.   `arrow_size` scales the strand chevrons overall (height, depth and,   for the hollow default, stroke width), and `plot_locus()` and   `plot_bigwig()` expose the same gene-model styling parameters.
- **Legends sit at the bottom** of the whole figure, never hidden.   Modified marks are filled, canonical marks same-size hollow.
- **Themes** blank `axis.line` so `panel.border` frames every panel   (`theme_classic` would otherwise draw a conflicting y-axis line).

## Performance

The C batch architecture keeps R out of inner loops. Historical timings (hardware and package version dependent) on the ONT
walkthrough fixture (barcode13, `chr17:31278000-31338000`, 716 reads): the three
modifications of the joined MM tag parse in `read_mod_bam()` 0.8 s (318,758
calls), and a single-sample `plot_locus()` with the GTF gene model (716 reads,
16,465 5mC modified + 78,262 canonical marks) renders in 1.8 s. The modkit
extract reader streams its gz text in C (`C_scan_extract_file`) and re-uses a
per file+region cache on the second query. bigWig decode is a direct binary
parse with no rtracklayer round-trip.
