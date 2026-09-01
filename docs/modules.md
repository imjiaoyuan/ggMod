# Module Reference

ggMod's R source is organised into **41 files** across **6 prefix groups** plus three standalone files (`const.R`, `RcppExports.R`, `cli.R`). Each prefix is one responsibility. The C sources live under `src/` (18 files, pure R C API, no Rcpp).

| Prefix | Role | Files |
|--------|------|-------|
| `io-*` | I/O: BAM (DNA/RNA/CT), VCF, GTF, BED, bigWig, modcalls/modpos | 11 |
| `mod-*` | Classification, filtering, motif verification, auto-threshold | 3 |
| `proc-*` | Extraction, pipeline orchestration, haplotype phasing | 2 |
| `calc-*` | Computation: segmeth aggregation, wgmeth genome-wide output | 2 |
| `xfm-*` | Mod-space transforms, sliding-window smoothing | 2 |
| `pl-*` | Plotting, themes, QC, composable layers, panels | 18 |

Functions marked `@keywords internal` are not exported — call them via `ggMod:::name()` only for debugging.

---

## const.R — constants, S3 constructors, helpers

```r
mod_name(code)          # "m" -> "5mC"
mod_base(code)          # "m" -> "C"
mod_color(mod)          # "5mC" -> "#E69F00"
mod_color_palette(mods)
mod_shape(mod)
clean_chrom(x)          # "chr8" -> "8"
chrom_factor(x)         # natural-sort chromosome factor
new_modcalls(df)        # S3 tag c("modcalls", "data.frame")
new_modpos(df)          # S3 tag c("modpos", "data.frame")
default_labels(paths)   # sample labels from BAM basenames (vectorised)
`%||%`(x, y)            # NULL coalescing (internal)
set_mod_mapping(codes, names)  # push mod-code map to the C layer (.onLoad)
```

---

## io-* — input/output

### io-bam-core.R — shared BAM machinery

```r
read_bam_chunked(bam_path, sbp, max_reads, process_chunk,
                 empty_result, empty_warn_msg, verbose, scan_msg)
process_bam_chunk(chunk, meth_thresh, can_thresh, ct_bam, mods, keep_ambiguous)
parse_read_mods(seq, flag, mm, ml)   # single-read MM/ML parse
empty_mod_data()                     # zero-row mod-data schema
assert_bam_index(bam_path)           # .bai presence check
```

### io-dna-bam.R / io-rna-bam.R / io-ctbam.R — readers

```r
read_mod_bam(bam_path, chroms, max_reads, meth_thresh, can_thresh,
             ct_bam, mods, keep_ambiguous, verbose)
read_rna_bam(bam_path, ..., gtf_file, exon_filter, verbose)
read_ct_bam(bam_path, chroms, max_reads, meth_thresh, can_thresh,
            min_qual, keep_ambiguous, verbose)
```

The three readers share `read_bam_chunked()`; each supplies its own per-chunk processor. RNA remaps mod codes to RNA names (m6A/m5C/…) and optionally filters to exons; CT parses C/T substitution (no MM/ML tags).

### io-parse.R — CIGAR/sequence utilities

```r
parse_cigar(cigar)
read_to_ref_map(cigar, ref_start, seq_length)  # read pos -> ref pos
cigar_ref_span_batch(cigars)                    # batched ref span (.Call)
```

### io-gtf.R — GTF gene annotation

```r
load_gtf_genes(gtf_path, chrom, start, end, genes)   # auto bgzip+tabix, C-parsed
query_gene_coords(gene_name, gtf_path, extend_upstream, extend_downstream)
parse_interval(region_string)                        # "chr8:1000-2000" -> list
```

### io-vcf.R — variant parsing

```r
read_vcf_region(vcf_path, chrom, start, end)
get_variant_reads(bam_path, chrom, start, end, variants)
```

### io-bed.R — BED annotations

```r
read_bed_annotations(bed_path, chrom, start, end)
pack_bed_annotations(bed_data, region_start)
layer_bed_annotations(bed_data, ...)        # ggplot layer
```

### io-bigwig.R — bigWig reader

```r
read_bigwig(bw_file, chrom, start, end, bins)
```

Direct bigWig binary parser (B+ tree + zlib). No rtracklayer dependency.

### io-modcalls.R / io-modpos.R — intermediate formats

```r
write_modcalls(mod_data, output_dir)        # per-call: bgzip+tabix per chrom
read_modcalls(dir_path, chrom, start, end)  # tabix random access
write_modpos(pos_data, output_dir)          # per-position summary
read_modpos(dir_path, chrom, start, end)
summarize_mod_positions(mod_data, bin_width)
```

---

## mod-* — detection & filtering

```r
# mod-classify.R
classify_calls(x, meth_thresh, can_thresh)   # prob -> modified/canonical/ambiguous
filter_ambiguous(x)
filter_by_read(x, min_calls, min_frac, max_frac)
filter_by_position(x, min_counts)

# mod-motif.R
check_motif(ref_fa, chrom, positions, motif, motif_size, is_reverse)
find_motif_sites(seq, motifs)
find_motif_windows(region_seq, motifs, region_start, ...)

# mod-threshold.R
auto_threshold(x, method = "density")   # antimode / quantile threshold detection
```

---

## proc-* — pipelines

```r
# proc-phasing.R
scan_phased_bam(bam_path, chrom, start, end, ignore_ps, min_mapq)
build_haplotype_groups(hp_by_read, labels, colors, bam_paths, include_unphased, phase_labels)

# proc-pipeline.R (legacy convenience wrapper — deprecated)
run_pipeline(bam_paths, labels, output_dir, mods, ...)   # .Deprecated()
```

`extract_read_mods` and the old per-read extraction loop have been removed; production uses the batched C paths (`C_process_locus_chunk_full`, `C_process_segmeth_batch`, `C_process_composite_batch`).

---

## calc-* — computation

```r
# calc-segmeth.R
run_segmeth(bam_paths, intervals_bed, mods, predict_dmr = FALSE, ...)
write_segmeth(segmeth_data, output_path)

# calc-wgmeth.R
write_wgmeth(bam_paths, output_path, mods, format = "bedmethyl", ...)
```

`run_segmeth(predict_dmr = TRUE)` fits a 2-component GMM per interval via `C_batch_predict_dmr` (one batched `.Call` for all intervals).

---

## xfm-* — transforms & smoothing

```r
# xfm-modspace.R
to_mod_space(positions)
build_mod_space_map(positions)
mod_to_genomic(mod_pos, mod_map)
build_mod_space_link_data(mod_map, genomic_start, genomic_end)
auto_mod_space(mod_map, max_ticks)
subsample_mod_space(mod_map, spacing)

# xfm-smooth.R
generate_window(window_len, window)          # hanning/hamming/bartlett/blackman/flat
smooth_np(x, window_len, window)
slide_window(meth_table, sample_id, width, step, call_col)
mask_meth_frac(data, cutoff)
auto_smooth_window_size(n)                   # round(0.0167 * n + 18), forced even
```

---

## pl-* — plotting, themes, layers, panels

### Controllers (the main entry points)

```r
plot_locus(bam_files, region, mods, ...)                          # 6-panel per-read plot
plot_bigwig(bw_files, chrom, start, end, ...)                     # multi-track bigWig browser
plot_bigwig_grid(regions, genes, bw_files, gtf_file, ...)         # multi-region/gene grid
plot_bed(bed_files, bed_height, bed_labels, bed_space, ...)       # BED track
plot_link(link_files, link_labels, link_colors, link_color_col, ...) # chromatin loop arcs
plot_motif(motif_files, motif_style, motif_strand, ...)            # directional motif track
plot_composite(bam_files, intervals, ...)                         # composite TE profile
plot_segplot(segmeth_data, type, ...)                             # strip/violin/ridge
plot_scoredist(bam_files, mods, ...)                              # probability density
plot_scatter(segmeth_data, ...)                                   # pairwise comparison
plot_meth_heatmap(segmeth_data, ...)                              # interval × sample heatmap
plot_haplotype(segmeth_a, segmeth_b, ...)                         # allele-specific comparison
plot_circos(bam_files, chrom, start, end, ...)                    # circular plot
```

### Layer-composable API (`custom_mod_plot`)

```r
custom_mod_plot(mod_data, chrom, start, end, ...) + layer_*() + theme_nanopre()

layer_read_segments(...)   layer_mod_marks(...)        layer_frequency_track(...)
layer_smoothed_frequency(...)  layer_smoothed_heatmap(...)  layer_raw_probability(...)
layer_coverage(...)        layer_gene_model(...)        layer_mod_link(...)
layer_bed_annotations(...)
```

### Standalone panels (each locus panel, for custom layouts)

```r
panel_reads(...)   panel_smooth(...)   panel_raw_prob(...)
panel_mod_link(...)   panel_coverage(...)   panel_genes(...)
prepare_per_read_data(mod_data, chrom, start, end, ...)
create_frequency_data(mod_data, start, end, bin_width, min_reads)
```

### QC & analysis (pl-qc.R)

```r
plot_mod_frequency(...)    plot_mod_density(...)     plot_mod_composition(...)
plot_mod_landscape(...)    plot_genome_track(...)    plot_metagene(...)
plot_cooccurrence(...)     plot_correlation(...)     plot_summary_composite(...)
```

`plot_summary_composite()` emits the two composite figures ("composition" and "genomic") to `output_dir`.

### Themes

```r
theme_nanopre(base_size, base_family, grid)
theme_track(...)   theme_chrom(...)   theme_ggmod(...)
palette_colors(palette_name, n)   # tab10/Set1/viridis/magma/mako/Blues
```

### Save

```r
save_plot(plot, output, ...)   # reads attr(plot,"width"/"height"), creates dirs
```

---

## cli.R — CLI router

```r
ggMod_cli(args)                                 # entry: dispatches the 4 modes
flag_spec(flags, dest, type, default, help, validate, category)
parse_flag_args(args, specs, start_idx)
```

4 modes: default (`plot_locus`), `segmeth` (`run_segmeth`), `wgmeth` (`write_wgmeth`), `bigwig` (`plot_bigwig`). See [cli-reference.md](cli-reference.md).

---

## C integration (src/)

41 `.Call` bindings registered in `src/init.c`, wrapped in `R/RcppExports.R`. Hot paths are batched (one `.Call` per mode, not per read/interval):

| C function | Replaces |
|------------|----------|
| `C_process_locus_chunk_full` | MM/ML parse + classify + CIGAR map (locus) |
| `C_process_segmeth_batch` | all intervals × mods (segmeth) |
| `C_process_composite_batch` | per-element TE profiles (composite) |
| `C_batch_predict_dmr` | GMM fit + DMR decision for all intervals |
| `C_mixmodel_gmm` | single-interval GMM (threshold/DMR) |
| `C_read_bigwig_cpp` | bigWig binary parse |
| `C_aggregate_mod_counts` | per-group aggregation |
| `C_parse_bed_lines` / `C_parse_gtf_lines` / `C_parse_vcf_lines` | file parsers |

Shared helpers (`utils.h`): dynamic arrays, hash maps/sets, `make_dataframe`, `_cmp_double`. Adding a C function requires 3 files: `src/<file>.c`, `src/init.c`, `R/RcppExports.R`.
