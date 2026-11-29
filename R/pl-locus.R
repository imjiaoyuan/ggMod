
#' Per-read nanopore methylation visualization (locus plot)
#'
#' Renders per-read methylation data from nanopore BAM files as a multi-panel
#' locus plot. Supports
#' multi-sample comparison, gene annotation, mod-space coordinate
#' transformation, sliding window smoothing, and motif filtering.
#'
#' @param bam_files Character vector of BAM file paths with MM/ML tags.
#' @param region Genomic region in `"chr:start-end"` format
#'   (e.g. `"chr8:105535000-105650000"`).
#' @param modcalls_dir Path to a `.modcalls` directory produced earlier by
#'   [write_modcalls()] (or the WebUI cache under `output/webui_cache/`):
#'   re-plot the same data without touching the BAM - the "extract once, use
#'   many times" path. Pass the directory itself, e.g.
#'   `plot_locus(modcalls_dir = "output/locus_modcalls", "chr19:...")`; the
#'   chromosome is read from the region string and only that chromosome's
#'   `chrN.tsv.gz` is scanned.
#'   When set, skips BAM reading and uses tabix random access instead.
#' @param bedmethyl_files Optional modkit pileup `bedMethyl.gz` file(s) -
#'   per-position aggregate methylation (no per-read data). Each file is one
#'   sample; reads/mod-link/raw-prob panels are disabled, smooth + coverage +
#'   gene panels render. Mutually exclusive with `bam_files`/`ctbam_files`/
#'   `modcalls_dir`. See also [read_bedmethyl()].
#'   Binned values are coverage-weighted (`sum(N_mod) / sum(N_valid)` per bin),
#'   so a file whose per-position percentages are
#'   mostly `0.00` plots near zero however many positions it holds - check
#'   `awk '$1=="chr1" \{s+=$11; n++\} END \{print s/n\}'` on the file if a curve
#'   looks lower than expected. Codes may be letters (`m`/`h`/`a`) or numeric
#'   ChEBI IDs (`27551` = 5mC, `76792` = 5hmC); `mods = "5mC"` matches both.
#' @param extract_files Optional modkit `extract calls` `.txt.gz` file(s) -
#'   per-read modification calls with true alignment spans. Alone, a complete
#'   read-level source (reads panel, marks, per-read smooth/coverage, stats).
#'   Paired with `bedmethyl_files` it adds the read-level panels on top while
#'   the aggregate smooth/coverage tracks stay from bedMethyl; lengths must
#'   match (or a single file is recycled). Mutually exclusive with
#'   `bam_files`/`ctbam_files`/`modcalls_dir`. See also [read_modkit_extract()].
#' @param ctbam_files Character vector of C/T substitution BAM paths. A path
#'   that is also in \code{bam_files} is simply flagged as bisulfite/EM-seq
#'   data there (keeping its position, label and colour); a path that is not is
#'   appended as an extra C/T sample.
#' @param agbam_files Character vector of A/G substitution BAM paths (DNA 6mA
#'   conversion libraries). Same handling as \code{ctbam_files}: a path already
#'   in \code{bam_files} is flagged in place, an unknown path is appended. Each
#'   file is read at reference `A`/`T` by MD, with the forward (`A`->`G`) vs
#'   reverse (`T`->`C`) molecule class auto-detected per read, so a one-strand
#'   file (`..._forward`, `..._reverse`) contributes only its own strand.
#' @param mods Modification types to display, e.g. `mods = "5mC"` or
#'   `c("5mC", "5hmC")`; `NULL` shows all. Names are matched
#'   case-insensitively against the registry, so `"6mA"`, `"6ma"`, `"m6A"`
#'   (RNA naming), raw SAM codes (`"m"`, `"a"`, `"21839"`) and synonyms
#'   (`"Inosine"`, `"pseU"`) all resolve. DNA names: 5mC, 5hmC, 5fC, 5caC,
#'   5hmU, 5fU, 5caU, 6mA, 8oxoG, Xao, 4mC, Inosine, pseU, 2OmeC, 2OmeA,
#'   2OmeG, 2OmeU; with `RNA_mode = TRUE` ambiguous codes display as RNA
#'   names (m6A, m5C).
#' @param meth_thresh Probability threshold for modified calls (0-1). Either a
#'   single value applied to every modification, or a named vector keyed by
#'   modification name when one BAM carries several types that need different
#'   bars - dense 5mC wants a high threshold, a scarce mark such as 6mA a much
#'   lower one (`c("5mC" = 0.8, "6mA" = 0.2)`). Names are matched
#'   case-insensitively; unlisted mods fall back to the first value.
#' @param can_thresh Probability threshold for canonical calls (0-1); the same
#'   single-value / named-per-mod forms as `meth_thresh`. Calls between
#'   `1 - can_thresh` and `meth_thresh` are classed as ambiguous: drawn as
#'   small gray reads-panel marks when `show_ambiguous = TRUE` and always
#'   excluded from statistics.
#' @param mod_colors Named colour vector overriding the modification registry
#'   colours (`R/const.R`), e.g. `c("5mC" = "#F0E442", "6mA" = "#D55E00")`.
#'   Drives the read lanes/backbones when several mods share one BAM (each mod
#'   becomes its own lane and legend entry) and the multi-mod frequency scale.
#'   A single unnamed value colours every displayed mod; unknown names are
#'   reported. Names are matched case-insensitively.
#' @param bam_colors Sample color vector (hex). Recycled if shorter than
#'   n_samples. (Was `colors` before the 26-9-10 revision; the old name still
#'   resolves through `...` with a warning.)
#' @param bam_labels Sample display labels. Defaults to BAM filenames. (Was
#'   `labels`; still accepted via `...` with a warning.)
#' @param min_mapq Minimum mapping quality. Reads below this are filtered out.
#' @param min_mods_calls Minimum modification calls per read. Reads carrying
#'   fewer calls than this are dropped from the reads panel entirely (no
#'   backbone row). Default 0 keeps every read in the region; set 1 to hide
#'   zero-call backbones.
#' @param read_flags Which alignment classes the reads panel keeps, as a
#'   subset of "primary", "duplicate", "secondary", "supplementary"
#'   (default "primary"). Duplicates and secondary/supplementary records
#'   repeat the same molecule, so drawing them stacks near-identical rows;
#'   pass e.g. c("primary", "duplicate") to put duplicates back.
#' @param merge_mates Merge a read pair's alignments into one fragment row
#'   spanning min(start)..max(end), sharing one y position - the mate pair
#'   no longer occupies two rows (default TRUE; FALSE draws every alignment
#'   record on its own row).
#' @param min_mods_frac Minimum fraction of modified calls per read.
#' @param max_mods_frac Maximum fraction of modified calls per read.
#'
#' @param show_mod_align Show the read alignment panel (default TRUE).
#' @param show_canonical Show canonical (unmodified) marks.
#' @param show_ambiguous Show between-threshold ("ambiguous") marks as small
#'   gray dots in the reads panel (default FALSE). Display-only: ambiguous
#'   calls never enter smoothed statistics, mod-space layout, or masking.
#' @param ambig_color Color for ambiguous marks.
#' @param ambig_size Point size for ambiguous marks (`NULL` = canonical size).
#' @param ambig_alpha Transparency for ambiguous marks.
#' @param ambig_shape Point shape for ambiguous marks (name or pch 0-25;
#'   `NULL` = 19, the solid circle the panel drew before this became settable).
#' @param read_linewidth Read backbone line width.
#' @param read_line_alpha Read backbone transparency.
#' @param read_line_type Read backbone line type: `"solid"`, `"dashed"`,
#'   `"dotted"`, `"dotdash"`, `"longdash"` or `"twodash"` (applied to the
#'   backbone segments; the modification marks on top stay unaffected).
#' @param read_line_color Read backbone colour (default `NULL` = per-sample
#'   colours, matching the frequency panel). Pass a single colour (e.g.
#'   `"#555555"`) for uniform gray backbones.
#' @param show_read_lines Draw read backbone lines.
#' @param Read_splice Draw spliced reads as thick exon blocks joined by thin
#'   intron connectors instead of one straight start→end line:
#'   N CIGAR ops become connectors, deletions stay inside the block. Default
#'   `NULL` = `TRUE` in RNA mode (reads bridge introns there), `FALSE` in
#'   DNA mode.
#' @param raster_reads Render the reads panel (backbones + mod marks) as a
#'   bitmap inside the vector PDF. Deep data (many reads x many calls) paints
#'   hundreds of thousands of vector objects into the file - 20+ MB PDFs that
#'   editors struggle to open. Rasterising keeps the panel visually identical
#'   while the file drops to 1-3 MB; frames, gutters, labels and every other
#'   panel stay vector. Default FALSE (fully vector).
#' @param raster_dpi Resolution of the rasterised reads panel (dots per inch,
#'   default 300). Only used when `raster_reads = TRUE`.
#' @param reads_mask Comma-separated intervals to mask reads (e.g.
#'   `"1000-2000,3000-4000"`).
#' @param read_marker_shape Global marker shape family: `"circle"` (default), `"triangle"`,
#'   `"square"` or `"diamond"`. Modified marks render as the filled variant,
#'   canonical marks as the hollow one (circle = 19/1, triangle = 17/2,
#'   square = 15/0, diamond = 18/5). `meth_shape`/`unmeth_shape` override with
#'   exact pch values.
#' @param read_marker_size Modification marker size anchor, in mm. Auto if
#'   `NULL` (scales down with read-panel row density). The filled modified dot
#'   is drawn at 0.55× this anchor and the hollow
#'   canonical mark at 0.65×, so one number moves the whole mark family;
#'   `meth_size`/`unmeth_size` override either one absolutely.
#' @param read_marker_alpha Marker transparency, applied to modified and canonical
#'   marks alike; `meth_alpha`/`unmeth_alpha` override per group.
#' @param read_newstyle Logical; accessible-chromatin colouring mode - modified
#'   marks red filled, canonical marks blue hollow (see `newstyle_*` params).
#' @param newstyle_meth_fill Fill colour for modified marks in `read_newstyle`
#'   mode (default `"#DC267F"`).
#' @param newstyle_unmeth_fill Fill colour for canonical marks in
#'   `read_newstyle` mode (default `"#648FFF"`).
#' @param newstyle_meth_shape Shape for modified marks in `read_newstyle` mode
#'   (default 19, filled circle).
#' @param newstyle_unmeth_shape Shape for canonical marks in `read_newstyle`
#'   mode (default 1, hollow circle).
#' @param newstyle_mark_size Mark size in `read_newstyle` mode. `NULL` scales from
#'   `read_marker_size`.
#' @param newstyle_mark_alpha Mark transparency in `read_newstyle` mode.
#' @param meth_shape Shape for modified marks: a pch integer (0-25) or a name
#'   (`"circle"`, `"triangle"`, `"square"`, `"diamond"`). `NULL` uses the
#'   filled variant of the global `read_marker_shape` family; with several mod types
#'   shown together, `NULL` keeps the per-type registry shapes (with legend)
#'   and an explicit value collapses them to one uniform mark.
#' @param unmeth_shape Shape for canonical (unmodified) marks: a pch integer
#'   (e.g. 1 hollow circle, 2 hollow triangle) or a name. `NULL` uses the
#'   hollow variant of the global `read_marker_shape` family.
#' @param meth_fill Fill colour for modified marks (visible on fillable pch
#'   21-25). `NULL` follows `meth_color`.
#' @param unmeth_fill Fill colour for canonical marks; `NA` (default) keeps
#'   them hollow with the sample edge colour.
#' @param meth_color Colour for modified marks (default black).
#' @param meth_size Size for modified marks. `NULL` uses `read_marker_size`
#'   (scaled by 0.55). In `read_newstyle` mode
#'   `newstyle_mark_size` governs instead.
#' @param meth_alpha Transparency for modified marks. `NULL` follows
#'   `read_marker_alpha`.
#' @param unmeth_color Colour for the canonical (unmodified) mark edge. `NULL`
#'   (default) uses each sample's own colour, matching the frequency panel; a
#'   single colour makes every sample's canonical marks identical.
#' @param unmeth_alpha Transparency for unmodified marks.
#' @param unmeth_size Size for unmodified marks. `NULL` uses `read_marker_size`.
#' @param show_meth_smooth Show smoothed frequency panel. Defaults to
#'   \code{TRUE} for DNA and \code{FALSE} in `RNA_mode` (RNA modifications are
#'   discrete sites, drawn directly as per-read marks; smoothing is
#'   meaningless and DNA-only).
#' @param show_meth_heatmap When \code{TRUE}, render smoothed panel as heatmap
#'   (geom_tile) instead of line plot. Each sample gets a horizontal strip.
#' @param smooth_window_size Smoothing window size: the main
#'   smoothing-strength knob, counted in **called sites** (mod-space
#'   positions) on the BAM/extract paths - a window of 500 therefore averages
#'   500 called positions whether they are 200 bp or 20 kb apart. bedMethyl
#'   uses the same site-rank smoothing; optional genomic binning is controlled
#'   separately by `smooth_bin_size`. `NULL` auto-scales with the data on
#'   all paths ([auto_smooth_window_size()]: `0.0167 * sites + 18`, forced
#'   even), which keeps the window a fixed fraction of the called sites
#'   instead of a fixed genomic span. Smoothing is skipped when the window
#'   reaches the data length. If the curve looks jittery, double this before
#'   touching anything else; sparse mods (e.g. 6mA) typically want 200-500, a
#'   dense CpG track ~30-60. It is the hanning length applied ONCE on top of the
#'   per-site methylation fractions, and the coverage track is convolved with
#'   the same window, so the curve and the coverage panel carry the same
#'   features.
#' @param smooth_bin_size Optional bedMethyl bin width in bp before site-rank
#'   smoothing. Default 1 retains each position. Counts are summed within
#'   each bin before calculating frequencies; `smooth_window_size` remains
#'   the kernel length in sites (or bins when this value exceeds 1).
#' @param smooth_window_step Sliding window step: spacing of window centres in
#'   called sites. Only affects point density (and cost), never smoothing
#'   strength. 1 (default) evaluates every called site; `size/2` gives 50%
#'   overlap and half the points; `size` makes windows non-overlapping
#'   (cheapest on wide regions).
#' @param smooth_func Window kernel (default `"hanning"`): a two-stage
#'   smoother - each window's raw frequency is `modified / (modified +
#'   canonical)` calls, then the frequency series is convolved with the kernel.
#'   `"hanning"` weights neighbours by a raised-cosine bell (centre-heavy),
#'   `"flat"` is a plain moving average; also `"hamming"`, `"bartlett"`,
#'   `"blackman"`. `smooth_func = "flat"` is the plain equal-weight
#'   average of the per-site fractions.
#' @param smooth_line_alpha Smoothed line transparency.
#' @param smooth_linewidth Smoothed line width.
#' @param meth_ylim Frequency panel y-axis range as `c(min, max)` (like
#'   `plot_bigwig`). `NULL` (default) spans 0 to the data maximum; a negative
#'   lower bound such as `c(-0.05, 0.6)` buys headroom below the 0 line.
#'   Values outside the range are clamped flat.
#' @param mask_cutoff Minimum reads per position for the smoothed panel.
#' @param nomask Skip low-coverage masking entirely.
#' @param max_mask_frac Maximum allowable masked fraction per window
#'   (0-1). Windows exceeding this are hidden in the smoothed panel.
#'
#' @param show_mod_link Show the mod-space link fan. With it on (and a
#'   mod-space map available) the panels BELOW the fan - raw probability,
#'   smoothed frequency, coverage - are drawn in mod space, i.e. against the
#'   fan's bottom edge rather than the genome, so each connector ends on the
#'   curve point it describes. With it off the whole figure stays genomic.
#'   **RNA only off:** the link fan is a DNA locus convention and is skipped
#'   in RNA mode (`show_mod_link = TRUE` there draws no Links panel and
#'   prints a notice) - RNA figures are exon-focused, without the per-call
#'   fan.
#' @param min_mods_coverage Minimum modification calls per mod-space position.
#'
#' @param show_mod_prob Show the raw probability panel: one dot per mod call
#'   (dot height = the call's ML probability) over faint reference lines at
#'   0/0.5/1 - a per-call view of the same data the dual thresholds
#'   classify. Dots sit on a diverging blue (0) to red (1) ramp by default, so
#'   the colour reads as the value. `mod_prob_color` sets the ramp (or one flat
#'   colour), `mod_prob_size` the dot size and `mod_prob_alpha` the dot
#'   transparency.
#' @param mod_prob_size Dot size for the probability panel (default 0.6).
#' @param mod_prob_color Colour ramp for the probability dots: `NULL` keeps the
#'   diverging blue (0) to red (1) ramp, one colour draws every dot flat, a
#'   vector (e.g. `c("blue", "white", "red")`) interpolates a custom ramp.
#' @param mod_prob_alpha Dot transparency. `NULL` (default) keeps the
#'   probability encoded as alpha; a value fixes one alpha for every dot.
#' @param mod_prob_label Label for the probability panel. `NULL` uses "LLR/Prob".
#'
#' @param Show_mod_freq Show a per-modification frequency peak panel: at every
#'   mod-space site the fraction of calls classified modified, drawn 0-1 as
#'   one coloured series per mod (per mod within each sample; a narrow bar per
#'   site by default - see `Freq_style`). RNA mode: default TRUE - the smooth panel is off there, so
#'   this is the aggregate frequency view of the sparse per-read marks; DNA
#'   keeps the smooth panel. Uses the SAME mod colours as the reads panel
#'   (legend "Modification" at the bottom, per mod).
#' @param Freq_mincalls Minimum calls (modified + canonical, per sample per
#'   mod) backing a site; sites below it are dropped from the frequency band
#'   (default 5 - sparse RNA sites otherwise read as 0/1 noise). `NULL`/`0`
#'   keeps every site.
#' @param Freq_linewidth Frequency line/stem width (default 0.4; the `"bar"`
#'   style sizes its bars with `Freq_barwidth` instead - a rect has no stroke
#'   width to scale).
#' @param Freq_barwidth Thickness of the `Freq_style = "bar"` bars, in POINTS
#'   (device-independent - the same visual width at any `width`/`dpi`). `NULL`
#'   (default) derives the width from the site pitch (half the median gap,
#'   capped at 2% of the view), so dense tracks draw thin bars and isolated
#'   sites stay visible. A bar is a rectangle, so `Freq_linewidth` - a stroke
#'   width - has no say in it; raise `Freq_barwidth` to fatten the bars (e.g.
#'   `3`) or lower it to thin them (e.g. `0.5`).
#' @param Freq_alpha Frequency line transparency (default 0.85).
#' @param Freq_style Frequency drawing style. `"bar"` (default) draws each
#'   site as its own narrow bar rising from the baseline - per-site values are
#'   measurements, so nothing is drawn between two sites; `"spike"` draws a
#'   vertical stem per site (the same idea, a thinner mark); `"heatmap"` draws
#'   a per-track heat strip (one tile per called site coloured by the
#'   methylation fraction - genome-browser missing-data convention: sites absent from a
#'   sample stay background). The old `"line"` style (a connected curve) is
#'   retired: it interpolated between sites and drew connector triangles
#'   wherever the sites thinned out - it now resolves to `"bar"` with a
#'   warning. Works in DNA and RNA mode; the RNA comparison stacks draw one
#'   track per (sample, mod) pair, and each lane prints its own scale as an
#'   in-frame `[min-max]` label in the top-left corner (the bigwig
#'   `show_ylim` convention - a gutter ladder collided at the shared lane
#'   boundaries).
#' @param Freq_ylim Frequency band y-axis window `c(min, max)`, applied to
#'   every track of the RNA comparison stack (a band-level knob - there is
#'   no per-track ylim). `NULL` follows the smooth band's `meth_ylim` window
#'   (0-1 by default). This window is what each lane's in-frame `[min-max]`
#'   range label prints. Heatmap colourbar breaks follow `Freq_ht_range`.
#' @param Freq_ht_color Two or more colours for the `Freq_style = "heatmap"`
#'   fill gradient (default the smoothed-heatmap ramp). Ignored by the bar
#'   and spike styles.
#' @param Freq_ht_range Authoritative fill limits for the heatmap colourbar
#'   `c(min, max)`; values outside are squished. `NULL` (default) auto-scales
#'   to the drawn data - 0 to the lanes' 90th-percentile level rounded up at
#'   0.05 granularity
#'   (RNA m6A fractions sit below ~0.15, where the old fixed `c(0, 1)` read
#'   every tile as one flat pale colour).
#' @param Freq_color_by What colours a frequency line: `"sample"` (one line
#'   per sample in the sample colour, matching the reads backbones - the
#'   single-modification default) or `"mod"` (per-modification registry
#'   colours, the multi-modification default so the line colour agrees with
#'   the mod's marks above).
#'
#' @param coverage_bams BAM path(s) for the coverage track. Defaults to the
#'   sample BAMs themselves, drawing one coverage line per sample. Pass a
#'   vector to use separate BAMs (lines are
#'   then labelled by file basename). Lines reuse the sample colours.
#' @param coverage_ylim_log Log-transform coverage.
#' @param show_coverage Draw the coverage panel (default FALSE in DNA mode -
#'   opt in). With BAM input, coverage defaults to one line per
#'   sample BAM; for bedMethyl input it derives per-sample coverage from the
#'   pileup counts. The panel is always the bottom track of the stack. In
#'   RNA mode the panel splits into ONE bigwig/ribbon track per
#'   sample on a single shared depth scale (see `coverage_ylim`), computed
#'   over exons only when a GTF is available, and it defaults ON - see
#'   `RNA_coverage` to turn it off.
#' @param RNA_coverage **RNA only** - draw the coverage band in `RNA_mode`
#'   (default `TRUE`). The RNA figure used to draw coverage implicitly,
#'   piggybacked on the frequency panel, which left no way to switch it off;
#'   `FALSE` drops the band (and its panel slot) while keeping the frequency
#'   band, `TRUE` is the default. Explicit `show_coverage = TRUE` still wins.
#'   Ignored in DNA mode, where `show_coverage` is the switch.
#' @param RNA_cov_ylim **RNA only** - depth window `c(min, max)` of the RNA
#'   coverage band; falls back to `coverage_ylim` when `NULL`. Same semantics
#'   as `coverage_ylim` (one range shared by every per-sample track).
#' @param coverage_nbins Coverage track number of bins (default 500). This is a
#'   bin COUNT, not a bin width: raise it for a finer (noisier) polyline, lower
#'   it to smooth the shape. Under `coverage_style = "bar"` the bin count IS
#'   the bar pitch, and the bars are sampled on the panel's own bin grid over
#'   the drawn window; with site positions available and line style the depth is
#'   instead sampled AT the mod-space sites the curve is drawn on.
#' @param coverage_ylim Coverage track y-axis range `c(min, max)`, like `ylim`
#'   (replaces the old `coverage_ymin`/`coverage_ymax`). `NULL` spans 0 to the
#'   data maximum; `NA` in either slot leaves that end automatic. Tick lines
#'   with numeric labels are drawn in the left gutter. In RNA mode this one
#'   range is the SHARED scale behind every per-sample coverage track (a
#'   comparison needs a common axis; per-track ylim is not exposed), and
#'   `RNA_cov_ylim` overrides it there.
#' @param coverage_linetype Coverage line type (`"solid"`, `"dashed"`, ...).
#' @param coverage_linewidth Coverage line width.
#' @param coverage_style Coverage draw style: `"bar"` draws each site as a
#'   thin vertical stem from the lane baseline up to its depth - no connecting
#'   line, introns stay empty (the reviewer's panel-5 look); `"line"` keeps
#'   the bigwig-style continuous envelope. `NULL` (default) picks by assay:
#'   `"bar"` in RNA mode (exon-sparse coverage), `"line"` otherwise (DNA
#'   coverage is continuous - stems at every bin fuse into a striped wall).
#' @param coverage_smooth Centred moving-average width applied to the coverage
#'   counts (default 3, a short window). Raw per-bin counts at
#'   `coverage_nbins = 500` render as a sawtooth; `0`/`FALSE` turns the
#'   smoothing off, larger values give a smoother envelope. Points
#'   are never removed, only averaged. Ignored under `coverage_style = "bar"` -
#'   per-bin stems ARE the raw counts.
#' @param meth_ht_color Colours for the smoothed-panel heatmap ramp
#'   (`show_meth_heatmap = TRUE`), e.g. `c("blue", "white", "red")`. `NULL` keeps
#'   the built-in cream-to-navy ramp.
#' @param meth_ht_range Heatmap colour range as `c(min, max)`. `NULL` pins the
#'   scale at `c(0, 1)`; on a low-methylation or single-mod track that range
#'   flattens every difference away, so set e.g. `c(0, 0.2)`. Values outside
#'   the range are squished to the end colours rather than dropped.
#'
#' @param show_gene_panel Show gene annotation panel.
#' @param gtf_file Path to GTF/GFF annotation file (auto-indexed with tabix).
#' @param gene_show Character vector of gene names to filter the gene track.
#'   `NULL` shows all genes overlapping the region.
#' @param hide_gene_labels Hide gene name labels.
#' @param gene_label Column to use for gene labels (e.g. `"gene_name"`,
#'   `"gene_id"`).
#' @param gene_color Named colour vector for gene-level colour mapping
#'   (e.g. `c("BRCA1" = "red", "TP53" = "blue")`). Names are matched against
#'   the GTF gene names *and* the BED row labels, so a `--bed` track labelled
#'   "Pomc" is recoloured by the same argument.
#' @param gene_palette Gene colour palette name (default `"browser"`, a
#'   blue browser-style family). One colour per gene.
#' @param exon_height Exon/CDS rectangle height as a fraction of the row
#'   height (default 0.6). UTR = `utr_height_ratio` × this height.
#' @param utr_height_ratio UTR height relative to CDS height (default 0.5,
#'   UTR is half the CDS height).
#' @param exon_color Exon fill colour. `NULL` uses gene_palette; a colour
#'   fills all exons (single colour). No outline is drawn.
#' @param exon_color_by Column whose values map to per-gene / per-transcript
#'   colours: `"gene_name"`, `"gene_id"`, or `"transcript_name"`
#'   (transcript-level only in expand mode).
#' @param exon_color_palette Palette name for the `exon_color_by` colour map
#'   (`NULL` = follow `gene_palette`, the locus default; `"Set2"` etc. are
#'   palette names from `palette_colors()`).
#' @param intron_width Intron line width.
#' @param intron_color Intron line colour (`NULL` = inherit exon fill).
#' @param intron_linetype Intron line style (`"solid"`, `"dashed"`, etc.).
#' @param arrow_size Overall chevron scale (default 1) - scales height and
#'   depth for both `"open"` and `"closed"` chevrons (open stroke width
#'   scales along).
#' @param arrow_color Arrow colour. `NULL` (default) = genome-browser convention - white
#'   chevrons on coding blocks, gene colour on introns. A colour overrides all.
#' @param arrow_type Arrowhead style: `"open"` (hollow, default) or `"closed"`.
#' @param arrow_height_ratio Chevron height as a fraction of the CDS block
#'   height (default 0.1, small marks). Chevrons scale with each
#'   block and stay a consistent shape across genes; raise for larger marks.
#' @param transcript_style `"collapse"` (default; one merged row per gene) or
#'   `"expand"` (one labelled row per isoform).
#' @param transcript_show Optional transcript names to display in expand mode
#'   (default `NULL` = all isoforms, longest first).
#' @param gene_biotype Keep only genes with these GTF `gene_biotype` values
#'   (e.g. `c("protein_coding","lncRNA")`); NULL keeps all.
#' @param exclude_genes Regular expression(s) matched against gene_name and
#'   gene_id; matching genes are dropped entirely (e.g. `"^Gm[0-9]+$"` hides
#'   mouse predicted Gm genes, which biotype filtering can't remove - many Gm
#'   genes are themselves protein_coding).
#' @param gene_label_size Gene name font size in mm; NULL (default) auto-fits
#'   the gene panel's row height so dense panels don't stack label on label.
#' @param max_reads Cap on reads drawn in the reads panel per sample. `NULL`
#'   (default) draws all. Subsampling is uniform at random over the sample's
#'   reads (the old rule took the first N in alignment order, so a re-plot
#'   always showed the same left-hand block and looked like a rendering bug).
#'   The reads panel height follows the drawn count; aggregate panels
#'   (smooth/coverage/mod-space) always use the full read set.
#'
#' @param bed_file Path to BED annotation track.
#' @param bed_label Show BED annotation labels (default `TRUE`). The BED rows
#'   sit at the TOP of the shared gene panel, above the gene/transcript rows.
#' @param highlight_regions Highlight regions: a character vector of
#'   `"chr:start-end"` / `"start-end"` strings (or comma-separated within one
#'   string), a BED file path, or a list of `c(start, end)` pairs. A `chr`
#'   prefix on a different chromosome is skipped with a warning.
#' @param highlight_color Highlight fill colour (default `"#FFE066"`, matching
#'   `plot_bigwig`); a vector is recycled across regions.
#' @param highlight_alpha Highlight fill transparency.
#'
#' @param ref_fasta Path to reference genome FASTA (indexed) for motif
#'   verification.
#' @param motif Expected motif sequence (e.g. `"CG"`). Requires `ref_fasta`.
#' @param motif_size Motif length in bp (default: \code{nchar(motif)}).
#' @param show_phased Split reads by haplotype using the HP tag. Renamed
#'   from `phased`: the old spelling cannot resolve through `...` because it
#'   is a prefix of both `phased_linewidth` and `phasediff_ylim` (R stops
#'   with "matches multiple formal arguments" before the deprecation
#'   handler runs), so `show_phased` is the only valid spelling.
#' @param phase_labels Custom phase labels in either form: `"key=label"`
#'   entries (`c("HP1=Maternal","HP2=Paternal")`) or
#'   `"hp:name"` pairs (`"1:Father,2:Mother"`).
#' @param phase_colors Haplotype colours replacing the per-sample backbone
#'   colours for the HP virtual samples. Either a named vector keyed by
#'   haplotype (`c("HP1" = "red", "HP2" = "blue")` - also matching the
#'   custom names given in `phase_labels`) or a positional vector
#'   (`c("red", "blue")` for HP1, HP2, ... in numeric order). Applies to
#'   read backbones, smooth/coverage curves and the phasediff panel.
#' @param phased_linewidth Line width of the phasediff (HP1 − HP2
#'   difference) curve; default matches `smooth_linewidth`.
#' @param show_phasediff Draw the phasediff panel: the pointwise absolute
#'   difference of the smoothed methylation curves of each HP1/HP2 pair,
#'   one curve per phased sample, coloured
#'   with the sample's `phase_colors` colour.
#' @param phasediff_ylim Phasediff panel y-axis range as `c(min, max)` (like
#'   `meth_ylim`). `NULL` (default) follows the smooth panel's window but
#'   drops its floor by 0.02 - the difference curve is ≥ 0, and the zero
#'   line sitting ON the panel's bottom frame read as "the curve hugs the
#'   bottom" (gxh 26-9-30; reviewer asked for a deeper gap than the first
#'   0.01 attempt, 26-10-3). The ladder's printed ticks start at 0.00 -
#'   the floor below is window only, no negative numbers. Pass
#'   `c(-0.02, 0.5)` for a fixed window: small differences stay low in
#'   the panel instead of being stretched to the ceiling.
#' @param show_phaseset Group by the PS (phase set) tag as well as HP: reads
#'   from different phase blocks never share a virtual sample even when their
#'   HP matches (a partially phased region yields one group per PS per HP
#'   instead of merging same-HP reads across blocks). Default `FALSE` keeps
#'   the plain HP grouping; groups without a PS tag behave identically.
#'   Groups are still paired HP1xHP2 within the same PS for the phasediff
#'   panel. `FALSE` also skips reading the PS tag. Renamed from `ignore_ps`
#'   (inverted; the old spelling resolves through `...` with a warning).
#' @param show_unphased Include unphased (HP=0) reads when `show_phased =
#'   TRUE`. Renamed from `include_unphased` (the old spelling resolves
#'   through `...` with a warning).
#'
#' @param vcf_file Path to VCF file for variant highlighting; a vector of
#'   length equal to the number of BAMs draws sample-specific markers (one
#'   VCF per sample). SNVs/indels and structural variants (BND/DEL/DUP/INS/INV,
#'   sawfish/sniffles VCFs) are both read; SVs overlap the window by their
#'   POS..END span.
#' @param variant_split Variant ID to split reads into ref/alt virtual samples.
#' @param variant_type Keep only these variant types (case-insensitive):
#'   `"SNV"`, `"INDEL"`, or SVTYPE values such as `"DEL"`, `"DUP"`, `"INS"`,
#'   `"INV"`, `"BND"`. `NULL` (default) keeps everything.
#' @param variant_shape Marker pch per variant type: a single value (default
#'   `25`, filled inverted triangle) or a named vector such as
#'   `c(DEL = 25, INS = 17)`; accepts pch integers or the names
#'   circle/triangle/square/diamond/inverted-triangle. Phased figures key
#'   colour on the haplotype, so shape is how types stay distinguishable.
#' @param variant_palette Variant marker colours, by type: a palette name
#'   (`"Set1"` default), a named vector `c(DEL = "red", DUP = "blue")`, or a
#'   positional vector aligned with `variant_type`. In phased figures a
#'   named vector keyed by `HP1`/`HP2` instead colours the two strip rows
#'   (`c(HP1 = "red", HP2 = "blue")`). A bottom legend maps the
#'   colours (unphased) or shapes (phased) to types.
#' @param variant_size Variant marker size (default 4).
#'
#' @param panel_ratios Relative panel heights in canonical panel order:
#'   gene model, variants, reads, mod-link, raw probability, smoothed frequency,
#'   mod frequency, coverage, phasediff - counting only the panels actually
#'   shown (a gene + reads + link + smooth figure takes 4 values, e.g.
#'   `c(1, 4, 1, 2)`; each unit is 0.25 in of physical height, inter-panel gaps
#'   stay fixed). `NULL` for data-driven defaults. Fewer values than shown
#'   panels is an error-free
#'   no-op (defaults are kept), so check the count when a change seems
#'   ignored; MORE values than shown panels warns and applies the surplus
#'   in shown order - a hidden gene panel (no `gtf_file`/`bed_file`)
#'   shrinks the count, which used to shift every downstream panel by one.
#' @param panel_label_size Panel label text size (default 3.5).
#' @param gutter_labels Draw the rotated panel names (Genes/Reads/...) in the
#'   left gutter. Composers such as [plot_multiomics()] turn these off when the
#'   gutter instead carries right-aligned sample/track names for every band
#'   (matches the bigWig tracks' label column).
#' @param RNA_mode Read BAMs as RNA modifications via [read_rna_bam()]:
#'   renames mod codes to m6A/m5C/..., enables exon-only GTF filtering, and
#'   turns the smoothed panel off by default (RNA mods are discrete sites,
#'   drawn directly as per-read marks; pass `show_meth_smooth = TRUE` to
#'   override).
#' @param Exon_filter **RNA only** - with `RNA_mode` and a `gtf_file`, keep
#'   only modification calls inside annotated exons (default). `FALSE`
#'   disables the mark filter; the gene track is drawn from the GTF either
#'   way. DNA mode has no exon concept (genomic DNA is contiguous), so a
#'   non-default `Exon_filter = FALSE` under `RNA_mode = FALSE` warns.
#' @param Read_splice **RNA only** - draw spliced reads as thick exon blocks
#'   joined by thin connectors (see above). DNA alignments are contiguous, so
#'   there is nothing to splice: under `RNA_mode = FALSE` the argument is
#'   ignored and an explicit `Read_splice = TRUE` warns.
#' @section RNA comparison tracks (frequency + coverage):
#' In RNA mode the frequency and coverage bands render as COMPARISON stacks:
#' one track per (sample, mod) pair in the frequency band and one track per
#' sample in the coverage band, each with its own frame and bold name in the
#' label column. All tracks within a band share ONE y scale - the fixed 0-1
#' fraction for frequency, one depth window for coverage (`RNA_cov_ylim`,
#' else `coverage_ylim`, otherwise 0 to the global data maximum) - so heights
#' read against a common axis; there is no per-track ylim. The coverage band
#' is on by default in RNA mode and is switched by `RNA_coverage`. With a GTF
#' available the two bands are computed over exons only (the mod-link fan is
#' skipped entirely in RNA mode - see `show_mod_link`).
#'
#' @section RNA-only parameters:
#' `Exon_filter`, `Read_splice`, `RNA_coverage` and `RNA_cov_ylim` are
#' RNA-only (marked **RNA only** above):
#' they exist because RNA alignments splice and RNA modification analysis is
#' scoped to exons, neither of which applies to contiguous genomic DNA. Used
#' with `RNA_mode = FALSE` they draw a `warning()` naming the parameter; the
#' value is ignored and the DNA behaviour is unchanged. The remaining
#' RNA/DNA differences below are *defaults*, not RNA-only params - passing
#' them explicitly is meaningful in both modes.
#' @param Show_mod_freq Draw the methylation-frequency panel (per
#'   sample/mod). Defaults `TRUE` in RNA mode (when the smoothed panel is
#'   off) and `FALSE` in DNA.
#' @param Freq_color_by Colour key of the frequency panel. RNA-mode default
#'   (`"sample"` for single-mod input) - one mod would paint every sample the
#'   same registry colour; the DNA default is `"mod"`.
#' @param theme ggplot2 theme: `"bw"`, `"classic"`, `"minimal"`, `"gray"`,
#'   `"dark"`, `"light"`, `"void"`, `"nanopre"`, `"track"`, or `"chrom"`. The theme owns
#'   the panel border and the legend; each band draws its own frame, so no axis
#'   line is drawn - a theme axis line runs along the panel edge, which the
#'   left gutter stretches, and would overhang the frames.
#' @param split_strand Split each sample into \code{+}/\code{-} strand virtual
#'   samples: separate read blocks and frequency tracks per strand. The `-`
#'   track is drawn dashed in every panel (reads, smoothed, coverage) so the two
#'   strands of a sample are told apart by line style as well as colour.
#' @param strand_show Which strands to draw once `split_strand` is on:
#'   `"both"` (default), `"positive"` (the `+` track only) or `"negative"`
#'   (the `-` track only). Setting anything else implies `split_strand = TRUE`.
#' @param strand_colors Named colours for the two strand tracks, e.g.
#'   `c("+" = "#2166AC", "-" = "#B2182B")`. Default `NULL`: a single sample
#'   gets a high-contrast blue/red pair (the strand tracks used to differ only
#'   by a 15% darker shade of the sample colour, which was not readable), and
#'   with several samples each keeps its own colour for `+` and a clearly
#'   darker shade for `-` so samples stay identifiable.
#' @param duplex Dorado duplex read selection via the \code{dx} tag:
#'   "all" (default), "duplex" or "simplex". No effect without the tag.
#' @param width Plot width in inches. Auto if `NULL`.
#' @param height Plot height in inches. Auto if `NULL`.
#' @param meth_smooth_csv Export smoothed data to CSV at this path (`"auto"`
#'   derives the file name from the region).
#' @param x_axis_limits X-axis window `c(min, max)`. `NULL` uses the queried
#'   region bounds. A window wider than the region leaves blank margins on
#'   both sides; the panel labels and frequency ticks stay
#'   outside the frame because they anchor to the window, not the region.
#' @param x_axis_breaks Numeric vector of x-axis tick positions, or a
#'   comma-separated string. `NULL` derives them from the window.
#' @param x_axis_label X-axis title. `NULL` uses default.
#' @param x_axis_label_size X-axis title font size.
#' @param x_axis_text_size X-axis tick label font size.
#' @param x_axis_text_angle X-axis tick label rotation angle.
#' @param x_axis_pos X-axis position: `"bottom"`, `"top"`, or `"none"`
#'   (no coordinate axis; used by [plot_multiomics()] on the block that does
#'   not own the shared axis, so the coordinates render once).
#' @param chr_axis Chromosome axis strip on top: `"default"` (none) or
#'   `"ideogram"` (whole-chromosome cytoband bar with the viewed window in a
#'   red frame; same strip as [plot_bigwig()], needs `cytoband_file`).
#' @param cytoband_file UCSC `cytoBand.txt(.gz)` path for the ideogram strip.
#' @param chr_ticklabels_pos Ideogram tick-label position: `"below"`,
#'   `"above"`, or `"none".
#'
#' @param ... Deprecated parameter aliases, resolved with a warning; any
#'   other name is an error.
#' @param .return_panels Internal composer hook: return one sub-plot per
#'   track band instead of a single figure (used by [plot_multiomics()] so
#'   both blocks assemble as a single-level patchwork and their panel
#'   columns align exactly). Each sub-plot's y window is its own frame box,
#'   and neighbouring frame boxes are contiguous, so the borders the bands
#'   share still render as one line.
#' @return With `.return_panels = FALSE` (default) a ggplot object with
#'   attributes `width`, `height` and `frame_xlim`; otherwise a list with
#'   `panels` (named ggplots, top-down band order), `heights` (named
#'   matching relative heights), `region_label` and `frame_xlim`.
#'
#' @details
#' `plot_locus()` is a convenience wrapper that stacks six panel functions
#' in a vertical layout (top to bottom):
#' \enumerate{
#'   \item \code{\link{panel_genes}} - gene models + BED annotations
#'   \item \code{\link{panel_reads}} - per-read alignments with modification marks
#'   \item \code{\link{panel_mod_link}} - genomic to mod-space tick mapping
#'   \item \code{\link{panel_raw_prob}} - per-read raw modification probabilities (optional)
#'   \item \code{\link{panel_smooth}} - smoothed methylation fraction (line or heatmap)
#'   \item \code{\link{panel_coverage}} - read coverage track (optional, bottom)
#' }
#' Use \code{\link{custom_mod_plot}()} + layer functions for custom compositions.
#' Each panel function can also be used standalone for maximum control.
#'
#' Mod-space coordinates use dense-rank transform to compress non-modification
#' regions. Canonical marks are shown as unfilled markers by default.
#'
#' @seealso [panel_reads()], [panel_smooth()], [panel_mod_link()],
#'   [panel_raw_prob()], [panel_coverage()], [panel_genes()],
#'   [custom_mod_plot()], [plot_composite()], [plot_bigwig()]
#'
#' @examples
#' \dontrun{
#' # Single sample
#' plot_locus("test.bam", region = "chr8:105535000-105570000", mods = "5mC")
#'
#' # Two-sample comparison
#' plot_locus(c("nc.bam", "ptfe.bam"), region = "chr8:105535000-105650000",
#'   mods = "5mC", bam_labels = c("NC", "PTFE"),
#'   bam_colors = c("#1F77B4", "#FF7F0E")
#' )
#' }
#'
#' @export
plot_locus <- function(
  bam_files = NULL,
  gtf_file = NULL,
  region = NULL,
  mods = NULL,
  meth_thresh = 0.8,
  can_thresh = 0.8,
  mod_colors = NULL,
  bam_colors = NULL,
  bam_labels = NULL,
  modcalls_dir = NULL,
  show_mod_align = TRUE,
  read_marker_shape = c("circle", "triangle", "square", "diamond"),
  read_marker_size = NULL,
  read_marker_alpha = 1.0,
  show_canonical = TRUE,
  meth_shape = NULL,
  unmeth_shape = NULL,
  meth_size = NULL,
  unmeth_size = NULL,
  meth_fill = NULL,
  unmeth_fill = NA,
  meth_color = "#000000",
  unmeth_color = NULL,
  meth_alpha = NULL,
  unmeth_alpha = 0.45,
  show_ambiguous = FALSE,
  ambig_shape = NULL,
  ambig_size = NULL,
  ambig_color = "#999999",
  ambig_alpha = 0.5,
  read_newstyle = FALSE,
  newstyle_mark_size = NULL,
  newstyle_mark_alpha = 0.8,
  newstyle_meth_fill = "#DC267F",
  newstyle_unmeth_fill = "#648FFF",
  newstyle_meth_shape = 19L,
  newstyle_unmeth_shape = 1L,
  show_read_lines = TRUE,
  Read_splice = NULL,
  read_line_type = "solid",
  read_linewidth = 0.7,
  read_line_color = NULL,
  read_line_alpha = 0.55,
  raster_reads = FALSE,
  raster_dpi = 300,
  min_mapq = 0L,
  read_flags = "primary",
  merge_mates = TRUE,
  min_mods_calls = 0L,
  min_mods_coverage = 0,
  min_mods_frac = NULL,
  max_mods_frac = NULL,
  split_strand = FALSE,
  strand_show = c("both", "positive", "negative"),
  strand_colors = NULL,
  highlight_regions = NULL,
  highlight_color = "#FFE066",
  highlight_alpha = 0.25,
  show_mod_link = TRUE,
  show_mod_prob = FALSE,
  mod_prob_size = NULL,
  mod_prob_color = NULL,
  mod_prob_alpha = NULL,
  mod_prob_label = NULL,
  show_meth_smooth = NULL,
  meth_ylim = NULL,
  smooth_func = c("hanning", "hamming", "bartlett", "blackman", "flat"),
  smooth_linewidth = 1.0,
  smooth_line_alpha = 1.0,
  smooth_window_size = NULL,
  smooth_window_step = 1,
  meth_smooth_csv = NULL,
  show_meth_heatmap = FALSE,
  meth_ht_color = NULL,
  meth_ht_range = NULL,
  Show_mod_freq = NULL,
  Freq_mincalls = 5L,
  Freq_linewidth = 0.4,
  Freq_barwidth = NULL,
  Freq_alpha = 0.85,
  Freq_style = NULL,
  Freq_color_by = NULL,
  Freq_ylim = NULL,
  Freq_ht_color = NULL,
  Freq_ht_range = NULL,
  show_coverage = FALSE,
  RNA_coverage = NULL,
  coverage_bams = NULL,
  coverage_style = NULL,
  coverage_smooth = 3,
  coverage_ylim = NULL,
  RNA_cov_ylim = NULL,
  coverage_ylim_log = FALSE,
  coverage_nbins = 500L,
  coverage_linetype = "solid",
  coverage_linewidth = 1,
  panel_ratios = NULL,
  panel_label_size = 3.5,
  gutter_labels = TRUE,
  chr_axis = c("default", "ideogram"),
  cytoband_file = NULL,
  chr_ticklabels_pos = c("below", "above", "none"),
  x_axis_pos = c("top", "bottom", "none"),
  x_axis_label = NULL,
  x_axis_limits = NULL,
  x_axis_breaks = NULL,
  x_axis_label_size = 10,
  x_axis_text_size = 8,
  x_axis_text_angle = 0,
  bed_file = NULL,
  bed_label = TRUE,
  gene_show = NULL,
  gene_color = NULL,
  gene_palette = "browser",
  gene_label = "gene_name",
  gene_biotype = NULL,
  exclude_genes = NULL,
  gene_label_size = NULL,
  hide_gene_labels = FALSE,
  show_gene_panel = TRUE,
  transcript_style = "collapse",
  transcript_show = NULL,
  exon_height = 0.6,
  exon_color = NULL,
  exon_color_by = NULL,
  exon_color_palette = NULL,
  intron_width = 0.5,
  intron_color = NULL,
  intron_linetype = "solid",
  arrow_size = 1,
  arrow_color = NULL,
  arrow_type = "open",
  arrow_height_ratio = 0.1,
  utr_height_ratio = 0.5,
  duplex = c("all", "duplex", "simplex"),
  motif = NULL,
  ref_fasta = NULL,
  motif_size = NULL,
  nomask = FALSE,
  reads_mask = NULL,
  mask_cutoff = 1,
  max_mask_frac = NULL,
  ctbam_files = NULL,
  agbam_files = NULL,
  show_phased = FALSE,
  phase_labels = NULL,
  phase_colors = NULL,
  phased_linewidth = 1,
  show_phasediff = FALSE,
  phasediff_ylim = NULL,
  show_phaseset = FALSE,
  show_unphased = FALSE,
  vcf_file = NULL,
  variant_type = NULL,
  variant_shape = 25,
  variant_split = NULL,
  variant_palette = "Set1",
  variant_size = 4,
  extract_files = NULL,
  bedmethyl_files = NULL,
  RNA_mode = FALSE,
  Exon_filter = TRUE,
  max_reads = NULL,
  theme = c("classic", "bw", "minimal", "gray", "dark", "light", "void",
            "nanopre", "track", "chrom"),
  width = NULL,
  height = NULL,
  ...,
  smooth_bin_size = 1L,
  .return_panels = FALSE
) {
  read_marker_shape <- match.arg(read_marker_shape)
  smooth_func <- match.arg(smooth_func)
  if (!is.numeric(smooth_bin_size) || length(smooth_bin_size) != 1L ||
      !is.finite(smooth_bin_size) || smooth_bin_size < 1 ||
      smooth_bin_size != floor(smooth_bin_size) || smooth_bin_size > .Machine$integer.max)
    stop("smooth_bin_size must be a positive integer", call. = FALSE)
  smooth_bin_size <- as.integer(smooth_bin_size)
  for (param in c("smooth_window_size", "smooth_window_step")) {
    value <- get(param)
    if (is.null(value) && param == "smooth_window_size") next
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value < 1 || value != floor(value) || value > .Machine$integer.max)
      stop(param, " must be a positive integer", call. = FALSE)
  }
  theme <- match.arg(theme)
  x_axis_pos <- match.arg(x_axis_pos)
  chr_axis <- match.arg(chr_axis)
  chr_ticklabels_pos <- match.arg(chr_ticklabels_pos)
  strand_show <- match.arg(strand_show)
  duplex <- match.arg(duplex)

  dots_locus <- list(...)
  # A caller that forwards a pre-seeded parameter list (the CLI does) passes
  # `arg = NULL` for everything it did not set; drop those so they are not
  # mistaken for a deprecated/unknown argument below.
  dots_locus <- dots_locus[!vapply(dots_locus, is.null, logical(1))]
  if ("skip_align_plot" %in% names(dots_locus)) {
    warning("`skip_align_plot` is deprecated; use `show_mod_align` ",
            "(inverted logic: show_mod_align = FALSE hides the reads panel).")
    show_mod_align <- !isTRUE(dots_locus$skip_align_plot)
    dots_locus$skip_align_plot <- NULL
  }
  # 26-9-10 revision: renamed arguments still resolve through `...` with a
  # warning, so existing scripts keep plotting, but the signature and the docs
  # carry only the new names.
  #
  # Which names did the caller actually supply? `is.null(get(new))` is the
  # wrong test for an alias whose target has a non-NULL default: the old value
  # was silently dropped whenever the new default was not NULL (read_line_alpha
  # = 0.55, show_gene_panel = TRUE, ambig_color = "#999999", ...).
  supplied_locus <- names(match.call())[-1]
  alias_wins <- function(new_name) !(new_name %in% supplied_locus)

  renamed_locus <- c(
    plot_coverage    = "coverage_bams",
    coverage_binsize = "coverage_nbins",
    output_csv       = "meth_smooth_csv",
    x_limits         = "x_axis_limits",
    x_breaks         = "x_axis_breaks",
    x_axis_position  = "x_axis_pos",
    plot_width       = "width",
    plot_height      = "height"
  )
  for (old_name in intersect(names(dots_locus), names(renamed_locus))) {
    new_name <- renamed_locus[[old_name]]
    warning("`", old_name, "` is deprecated; use `", new_name, "`.",
            call. = FALSE)
    if (alias_wins(new_name))
      assign(new_name, dots_locus[[old_name]])
    dots_locus[[old_name]] <- NULL
  }
  # 27-9-18 naming pass: same three-step contract for the mark/coverage/gene
  # families. The old spellings keep working through `...` for a while.
  renamed_more <- c(
    modcalls             = "modcalls_dir",
    shape                = "read_marker_shape",
    marker_alpha         = "read_marker_alpha",
    amb_color            = "ambig_color",
    amb_size             = "ambig_size",
    amb_alpha            = "ambig_alpha",
    newstyle_size        = "newstyle_mark_size",
    newstyle_alpha       = "newstyle_mark_alpha",
    read_alpha           = "read_line_alpha",
    min_calls_per_read   = "min_mods_calls",
    min_calls            = "min_mods_coverage",
    show_smoothed        = "show_meth_smooth",
    smooth_alpha         = "smooth_line_alpha",
    smooth_csv           = "meth_smooth_csv",
    show_heatmap         = "show_meth_heatmap",
    log_coverage         = "coverage_ylim_log",
    max_masked_frac      = "max_mask_frac",
    genes                = "gene_show",
    show_genes           = "gene_show",
    show_gene            = "show_gene_panel",
    show_raw_stat        = "show_mod_prob",
    stat_name            = "mod_prob_label"
  )
  for (old_name in intersect(names(dots_locus), names(renamed_more))) {
    new_name <- renamed_more[[old_name]]
    warning("`", old_name, "` is deprecated; use `", new_name, "`.",
            call. = FALSE)
    if (alias_wins(new_name))
      assign(new_name, dots_locus[[old_name]])
    dots_locus[[old_name]] <- NULL
  }
  # Phase-family naming pass: `phasediff` was the
  # placeholder flag for a phase-difference panel - it is now a regular
  # logical (`show_phasediff`). `color_by_hp`/`color_by_phase` fold into
  # `phase_colors`, which colours the HP virtual samples directly.
  renamed_phase <- c(
    phasediff      = "show_phasediff",
    color_by_hp    = "phase_colors",
    color_by_phase = "phase_colors"
  )
  for (old_name in intersect(names(dots_locus), names(renamed_phase))) {
    new_name <- renamed_phase[[old_name]]
    warning("`", old_name, "` is deprecated; use `", new_name, "`.",
            call. = FALSE)
    if (alias_wins(new_name))
      assign(new_name, dots_locus[[old_name]])
    dots_locus[[old_name]] <- NULL
  }
  # 26-10-3 reviewer naming pass: the phase family became show_-prefixed
  # (gxh: "tracks 的参数都是以 show 开头，简洁统一清晰") and the signature was
  # reordered to the agreed 1-8 list. `include_unphased` -> `show_unphased`
  # is a plain rename; `ignore_ps` inverts into `show_phaseset` (it no
  # longer means "ignore": the default already skips PS, TRUE now GROUPS by
  # it). The old `phased` spelling cannot route through `...` at all: as a
  # call tag it is a prefix of both `phased_linewidth` and `phasediff_ylim`,
  # so R's partial matching rejects the call before this body runs. Only
  # `show_phased` is valid.
  renamed_phase2 <- c(
    include_unphased = "show_unphased"
  )
  for (old_name in intersect(names(dots_locus), names(renamed_phase2))) {
    new_name <- renamed_phase2[[old_name]]
    warning("`", old_name, "` is deprecated; use `", new_name, "`.",
            call. = FALSE)
    if (alias_wins(new_name))
      assign(new_name, dots_locus[[old_name]])
    dots_locus[[old_name]] <- NULL
  }
  # RNA-family naming pass (gxh 26-11-29): the RNA-visualisation parameters
  # carry capitalised names (RNA_mode, Freq_style, ...) so the RNA modification
  # figure's knobs are visually distinct from the DNA default flow. The body
  # keeps the old lower-case short names (aliased right after the redirect),
  # and the old spellings keep resolving through `...` with a warning.
  renamed_rna <- c(
    rna_mode       = "RNA_mode",
    rna_coverage   = "RNA_coverage",
    rna_cov_ylim   = "RNA_cov_ylim",
    exon_filter    = "Exon_filter",
    read_splice    = "Read_splice",
    show_mod_freq  = "Show_mod_freq",
    freq_mincalls  = "Freq_mincalls",
    freq_barwidth  = "Freq_barwidth",
    freq_linewidth = "Freq_linewidth",
    freq_alpha     = "Freq_alpha",
    freq_style     = "Freq_style",
    freq_color_by  = "Freq_color_by",
    freq_ylim      = "Freq_ylim",
    freq_ht_color  = "Freq_ht_color",
    freq_ht_range  = "Freq_ht_range"
  )
  for (old_name in intersect(names(dots_locus), names(renamed_rna))) {
    new_name <- renamed_rna[[old_name]]
    warning("`", old_name, "` is deprecated; use `", new_name, "`.",
            call. = FALSE)
    if (alias_wins(new_name))
      assign(new_name, dots_locus[[old_name]])
    dots_locus[[old_name]] <- NULL
  }
  if ("ignore_ps" %in% names(dots_locus)) {
    warning("`ignore_ps` is deprecated; use `show_phaseset` (inverted logic: ",
            "show_phaseset = TRUE groups by the PS tag).", call. = FALSE)
    if (alias_wins("show_phaseset"))
      show_phaseset <- !isTRUE(dots_locus$ignore_ps)
    dots_locus$ignore_ps <- NULL
  }
  # The body keeps `phased` as its short local name; the signature carries
  # the 26-10-3 show_-prefixed list.
  phased <- show_phased
  # colors/labels/ylim renamed in the 26-9-10 final list; they map onto
  # local short names (the body reads `labels`/`colors`/`ylim` in ~40 places),
  # so alias them separately from the generic loop above.
  for (pair in list(c("colors", "bam_colors"), c("labels", "bam_labels"),
                    c("ylim", "meth_ylim"))) {
    if (pair[1] %in% names(dots_locus)) {
      warning("`", pair[1], "` is deprecated; use `", pair[2], "`.",
              call. = FALSE)
      if (alias_wins(pair[2]))
        assign(pair[2], dots_locus[[pair[1]]])
      dots_locus[[pair[1]]] <- NULL
    }
  }
  # The body keeps the short local names; the signature carries the
  # 26-9-10 final-list names.
  labels <- bam_labels
  colors <- bam_colors
  ylim <- meth_ylim
  # `highlight` was removed outright: R refuses to partial-match it against the
  # three `highlight_*` formals ("matches multiple formal arguments"), so the
  # call errors at matching time and a `...` fallback can never see it.
  # `highlight_regions` is the only spelling.
  # `hide_bed_label` was the inverse of the new `bed_label`
  if ("hide_bed_label" %in% names(dots_locus)) {
    warning("`hide_bed_label` is deprecated; use `bed_label` (inverted logic).",
            call. = FALSE)
    bed_label <- !isTRUE(dots_locus$hide_bed_label)
    dots_locus$hide_bed_label <- NULL
  }
  # `coverage_ymin`/`coverage_ymax` fold into `coverage_ylim`; NA in a slot
  # means "leave that end automatic".
  if (any(c("coverage_ymin", "coverage_ymax") %in% names(dots_locus))) {
    warning("`coverage_ymin`/`coverage_ymax` are deprecated; use ",
            "`coverage_ylim = c(min, max)`.", call. = FALSE)
    if (alias_wins("coverage_ylim"))
      coverage_ylim <- c(dots_locus$coverage_ymin %||% NA_real_,
                         dots_locus$coverage_ymax %||% NA_real_)
    dots_locus[c("coverage_ymin", "coverage_ymax")] <- NULL
  }

  # Removed outright in the 26-9-10 revision (no replacement). Named here so an
  # old call warns instead of dying on a partial-match error.
  removed_locus <- c(
    "cover_palette", "coverage_color", "exon_width", "sample_box",
    "sample_label_size", "sample_label_family", "sample_label_face",
    "sample_label_angle", "sample_label_position", "sample_label_hjust",
    "sample_label_vjust", "no_text", "base_size", "shuffle_samples",
    "x_axis_line_type",
    "x_axis_line_width"
  )
  gone_locus <- intersect(names(dots_locus), removed_locus)
  if (length(gone_locus) > 0L) {
    warning("Ignoring removed plot_locus argument(s): ",
            paste(gone_locus, collapse = ", "), call. = FALSE)
    dots_locus[gone_locus] <- NULL
  }

  if (length(dots_locus) > 0L) {
    warning("Ignoring unknown plot_locus argument(s): ",
            paste(names(dots_locus), collapse = ", "))
  }

  # Threshold validation/setup. A named vector means each mod type gets its own
  # bar; the C classifier only takes scalars, so it then runs at the loosest
  # value with keep_ambiguous = TRUE and every row is re-labelled in R from its
  # stored probability (see finalize_meth).
  if (!is.numeric(meth_thresh) || !is.numeric(can_thresh) ||
      any(!is.finite(meth_thresh)) || any(!is.finite(can_thresh)) ||
      any(meth_thresh < 0 | meth_thresh > 1) ||
      any(can_thresh < 0 | can_thresh > 1)) {
    stop("`meth_thresh` and `can_thresh` must be numeric in [0, 1]: a single ",
         "value or a named vector keyed by modification name.")
  }
  per_mod_thresh <- length(meth_thresh) > 1L || length(can_thresh) > 1L ||
    !is.null(names(meth_thresh)) || !is.null(names(can_thresh))
  # A bare multi-value vector has no way to say which mod gets which value, so
  # ask for names rather than silently using the first entry for everything.
  for (.tn in c("meth_thresh", "can_thresh")) {
    .tv <- get(.tn)
    if (length(.tv) > 1L && (is.null(names(.tv)) || any(!nzchar(names(.tv)))))
      stop("`", .tn, "` needs one named value per modification, e.g. ",
           "c(\"5mC\" = 0.8, \"6mA\" = 0.3).")
  }
  meth_thresh_c <- loosest_meth_thresh(meth_thresh)
  can_thresh_c <- loosest_can_thresh(can_thresh)
  # The C call must keep ambiguous rows while per-mod thresholds are in play
  # (a row ambiguous under the loose value may be canonical under a strict one)
  show_ambiguous_c <- if (per_mod_thresh) TRUE else show_ambiguous

  # `strand_show` other than "both" implies the strand split.
  if (!identical(strand_show, "both") && !isTRUE(split_strand)) {
    message("strand_show = \"", strand_show, "\": enabling split_strand")
    split_strand <- TRUE
  }

  if (RNA_mode) {
    .env_mod_colors <- RNA_MOD_COLORS
    .env_mod_shapes <- RNA_MOD_SHAPES
  } else {
    .env_mod_colors <- MOD_COLORS
    .env_mod_shapes <- MOD_SHAPES
  }
  # RNA mods are discrete sparse sites (m6A/m5C): a smoothed frequency curve
  # is misleading, so the smooth panel defaults OFF in RNA mode and per-read
  # marks draw directly. DNA keeps the smooth panel. In its place the RNA
  # figure gets the per-modification frequency peak panel - an explicit
  # show_meth_smooth = TRUE in RNA mode keeps the
  # freq panel too unless it is explicitly turned off.
  show_meth_smooth <- show_meth_smooth %||% !RNA_mode
  # Frequency-panel defaults follow the mode: sparse RNA sites draw
  # as vertical spikes (a connected line tangles them into a
  # dense band, and where sites thin out the connectors show as斜 lines /
  # box tops - the reviewer's "Pi" artefact, gxh 26-10-11), and with a single
  # modification the line colour keys to the
  # SAMPLE (the reads panel's backbones) - with several mods it keys to the
  # mod, matching the marks' registry colours.
  # RNA figures drop the mod-link fan (gxh req 26-10-4): the Links panel is a
  # DNA locus convention - RNA tracks are exon-focused, and the per-call fan
  # belongs to contiguous-DNA mod-space browsing. Forcing it off here (before
  # the panel ratios) zeroes the band's slot so no empty gap is reserved, and
  # the aggregate panels keep genomic coordinates (no mod-space bridge).
  if (isTRUE(RNA_mode) && isTRUE(show_mod_link)) {
    message("RNA_mode: show_mod_link ignored - the mod-link fan is skipped ",
            "in RNA mode (exon-focused figure)")
    show_mod_link <- FALSE
  }
  # The frequency band draws per-site BARS (gxh 26-10-21): a site is a
  # measurement, so nothing may be drawn between two sites. The retired
  # "line" style connected them and showed connector triangles wherever the
  # sites thinned out; it now resolves to bars with a warning instead of
  # silently drawing the old artefact.
  Freq_style <- Freq_style %||% "bar"
  if (identical(Freq_style, "line")) {
    warning("Freq_style = \"line\" is retired - drawing per-site bars",
            call. = FALSE)
    Freq_style <- "bar"
  }
  Freq_style <- match.arg(Freq_style, c("bar", "spike", "heatmap"))
  # Coverage style default follows the data shape (gxh 26-10-11): RNA coverage
  # is exon-sparse, so per-bin stems read as clean bars with empty introns;
  # DNA coverage is continuous, and stems at every bin fuse into a moire
  # wall - the envelope reads better. Both can be pinned explicitly.
  coverage_style <- match.arg(
    coverage_style %||% if (isTRUE(RNA_mode)) "bar" else "line",
    c("bar", "line"))
  # Heatmap ramp: layer_smoothed_heatmap's palette by default (NULL fills it
  # here so the panel receives a concrete vector).
  Freq_ht_color <- Freq_ht_color %||% c("#FFF7EC", "#E8E8FF", "#1A1A6B")
  # NULL is legal here: it selects the data-driven p90 auto window resolved
  # after the frequency rows are built (bad non-NULL values still fall back).
  if (!is.null(Freq_ht_range) &&
      (!is.numeric(Freq_ht_range) || length(Freq_ht_range) != 2L ||
       Freq_ht_range[1] >= Freq_ht_range[2])) {
    warning("Freq_ht_range must be NULL or c(low, high) with low < high - ",
            "using c(0, 1)")
    Freq_ht_range <- c(0, 1)
  }
  # Freq_color_by also defaults off multi_mod, which the parse decides -
  # resolved right after multi_mod is known (below the read loop). The
  # fallback here only matters for the default path; DNA keeps "mod" even
  # for a single modification (the pre-RNA behaviour), RNA keys a single
  # modification to the sample colours.
  freq_color_by_given <- !is.null(Freq_color_by)
  Freq_color_by <- match.arg(
    Freq_color_by %||% if (isTRUE(RNA_mode)) "sample" else "mod",
    c("sample", "mod"))
  Read_splice <- isTRUE(Read_splice %||% RNA_mode)
  Show_mod_freq <- if (is.null(Show_mod_freq)) isTRUE(RNA_mode) && !show_meth_smooth else isTRUE(Show_mod_freq)
  # mods accept canonical names, raw SAM codes and synonyms, any case
  mods <- canonical_mod_names(mods, RNA_mode)

  # Reads-panel semantics: unknown alignment classes are a typo (silently
  # drawing everything would look like the filter not working); a merge
  # request on inputs whose reads frame has no alignment records to merge
  # (per-position aggregates) is not actionable. mate merging is a no-op for
  # single-end data (no duplicated query names) and costs nothing there.
  unknown_flags <- setdiff(read_flags,
                           c("primary", "duplicate", "secondary", "supplementary"))
  if (length(unknown_flags) > 0L)
    stop("read_flags: unknown class(es) ", paste0('"', unknown_flags, '"', collapse = ", "),
         "; valid classes are \"primary\", \"duplicate\", \"secondary\", \"supplementary\".",
         call. = FALSE)
  read_flags <- unique(read_flags)
  if (!is.numeric(min_mods_calls) || length(min_mods_calls) != 1L ||
      is.na(min_mods_calls) || min_mods_calls < 0L)
    stop("min_mods_calls must be a single non-negative number", call. = FALSE)
  min_mods_calls <- as.integer(min_mods_calls)
  merge_mates <- isTRUE(merge_mates)

  # RNA-only parameters used in DNA mode are meaningless (DNA mods sit on
  # contiguous genomic DNA - no exons, no splicing), so say so instead of
  # silently accepting them. `Exon_filter` ships TRUE as its DNA-safe default
  # (the CLI/webui forward it unconditionally), so only an explicit
  # `Exon_filter = FALSE` - the value that would matter - warns. Warnings are
  # issued here, after the RNA defaults above are resolved, so this block can
  # read the final `Read_splice`; and before any I/O, so the caller hears it
  # even when the run dies later on missing data.
  if (!isTRUE(RNA_mode)) {
    if (isFALSE(Exon_filter))
      warning("`Exon_filter = FALSE` is an RNA-only setting (exon filtering ",
              "needs `RNA_mode = TRUE`); ignored in DNA mode - genomic DNA ",
              "is contiguous, there are no exons to filter to.", call. = FALSE)
    if (isTRUE(Read_splice))
      warning("`Read_splice = TRUE` is an RNA-only setting (spliced read ",
              "backbones need `RNA_mode = TRUE`); ignored in DNA mode - DNA ",
              "alignments are contiguous.", call. = FALSE)
    if (!is.null(RNA_coverage))
      warning("`RNA_coverage` is an RNA-only setting (the DNA coverage panel ",
              "is switched by `show_coverage`); ignored in DNA mode.",
              call. = FALSE)
    if (!is.null(RNA_cov_ylim))
      warning("`RNA_cov_ylim` is an RNA-only setting (use `coverage_ylim` in ",
              "DNA mode); ignored.", call. = FALSE)
  }
  # RNA coverage band (gxh 27-11): the band used to come along with the
  # frequency panel implicitly - `show_coverage` (DNA's opt-in switch) had no
  # say over it. `RNA_coverage` is that switch for RNA: default ON (the
  # reviewer expects a depth track under the reads), `FALSE`
  # drops the band, and `RNA_cov_ylim` overrides the shared depth window.
  if (isTRUE(RNA_mode)) {
    RNA_coverage <- RNA_coverage %||% TRUE
    if (!is.null(RNA_cov_ylim)) coverage_ylim <- RNA_cov_ylim
  }

  # RNA mode: pre-load exon regions once (before the per-read loop) so the
  # post-hoc exon filter inside the loop has them available. Defer until after
  # `parsed` exists so we can scope the scan to the plotted chromosome.
  # A mistyped gtf_file must stop at load_exon_regions(), never silently
  # switch the exon filter off - silent RNA calls outside exons are wrong data.
  rna_gtf_file <- if (RNA_mode && !is.null(gtf_file)) gtf_file else NULL

  n_native <- length(bam_files)
  # A NULL bam_files (e.g. `--ctbams` only) must behave like an empty vector:
  # `basename(NULL)` below used to abort the C/T-only call with an unreadable
  # "a character vector argument expected".
  bam_paths <- bam_files %||% character(0)
  is_ct <- rep(FALSE, n_native)
  if (!is.null(ctbam_files) && length(ctbam_files) > 0) {
    # C/T substitution BAMs are a FLAG on the sample list, not a second list:
    # a path already passed as `bam_files` keeps its position (its label, order
    # and colour stay put) and is only marked as bisulfite/EM-seq data there.
    # Paths that are not in `bam_files` are still appended, so the older
    # "--bams a.bam --ctbams b.bam" call keeps working.
    known <- basename(bam_paths) %in% basename(ctbam_files)
    is_ct[known] <- TRUE
    extra <- ctbam_files[!basename(ctbam_files) %in% basename(bam_paths)]
    if (length(extra) > 0) {
      bam_paths <- c(bam_paths, extra)
      is_ct <- c(is_ct, rep(TRUE, length(extra)))
    }
  }
  is_ag <- rep(FALSE, length(bam_paths))
  if (!is.null(agbam_files) && length(agbam_files) > 0) {
    # A/G substitution BAMs use the same flag-on-the-sample-list pattern: a
    # path already in `bam_files` keeps its slot and is only marked as an A/G
    # library; unknown paths are appended as extra samples. Refuse a path sent
    # as both C/T and A/G - one BAM cannot be two chemistries at once.
    if (any(basename(bam_paths) %in% basename(agbam_files) &
            is_ct)) {
      stop("a path cannot be both ctbam_files and agbam_files: ",
           paste(basename(agbam_files)[basename(agbam_files) %in%
                   basename(bam_paths)[is_ct]], collapse = ", "))
    }
    known <- basename(bam_paths) %in% basename(agbam_files)
    is_ag[known] <- TRUE
    extra <- agbam_files[!basename(agbam_files) %in% basename(bam_paths)]
    if (length(extra) > 0) {
      bam_paths <- c(bam_paths, extra)
      is_ag <- c(is_ag, rep(TRUE, length(extra)))
    }
  }
  # Appending an extra C/T or A/G sample lengthens only its own flag vector;
  # the per-sample lookup `is_ct[s]` / `is_ag[s]` would then read NA. Pad both
  # to the sample-list length before any consumer indexes them.
  if (length(is_ct) < length(bam_paths))
    is_ct <- c(is_ct, rep(FALSE, length(bam_paths) - length(is_ct)))
  if (length(is_ag) < length(bam_paths))
    is_ag <- c(is_ag, rep(FALSE, length(bam_paths) - length(is_ag)))
  n_samples <- length(bam_paths)

  # .modcalls mode: one virtual sample when no BAM files given
  if (!is.null(modcalls_dir) && n_samples == 0L) {
    bam_paths <- "modcalls"
    n_samples <- 1L
  }

  # .bedMethyl mode: per-position aggregate source (modkit pileup). Each file
  # is one virtual sample. Alone it carries no per-read data (read-level
  # panels off); paired with extract_files it gains them while the aggregate
  # smooth/coverage tracks stay from bedMethyl.
  use_bedmethyl <- !is.null(bedmethyl_files) && length(bedmethyl_files) > 0L
  use_extract <- !is.null(extract_files) && length(extract_files) > 0L
  if (use_bedmethyl) {
    if (n_samples > 0L || !is.null(modcalls_dir)) {
      stop("bedmethyl_files cannot be combined with bam_files/ctbam_files/modcalls")
    }
    bam_paths <- bedmethyl_files
    n_samples <- length(bedmethyl_files)
    if (use_extract) {
      if (length(extract_files) != 1L && length(extract_files) != n_samples) {
        stop("extract_files must have length 1 or match bedmethyl_files (",
             n_samples, " file(s))")
      }
      extract_files <- if (length(extract_files) == 1L)
        rep(extract_files, n_samples) else extract_files
    }
    # No per-read data: disable read-level panels (smooth + coverage + gene
    # remain). Panel-ratio logic zeroes these when their flags are off.
    if (!use_extract) {
      show_mod_align <- FALSE
      show_mod_link <- FALSE
      show_mod_prob <- FALSE
      show_meth_heatmap <- FALSE
      Show_mod_freq <- FALSE
    }
  } else if (use_extract) {
    # extract alone: a complete read-level source, no BAM needed
    if (n_samples > 0L || !is.null(modcalls_dir)) {
      stop("extract_files cannot be combined with bam_files/ctbam_files/modcalls")
    }
    if (phased)
      stop("phased requires BAM input (HP tags); not available for extract_files")
    bam_paths <- extract_files
    n_samples <- length(extract_files)
  }

  if (is.null(colors)) {
    base_colors <- c("#1F77B4", "#FF7F0E", "#2CA02C", "#D62728", "#9467BD",
                     "#8C564B", "#E377C2", "#7F7F7F", "#BCBD22", "#17BECF")
    if (n_samples <= length(base_colors)) {
      colors <- base_colors[1:n_samples]
    } else {
      colors <- grDevices::colorRampPalette(base_colors)(n_samples)
    }
  }
  labels <- labels %||% default_labels(bam_paths)
  if (is.null(names(colors))) {
    # phased / split_strand expand BOTH vectors per virtual sample AFTER
    # this point (one BAM → HP1/HP2 groups), so bam_labels may legitimately
    # already hold the final count here while colors still has one per
    # input BAM - naming with the full labels vector crashed on the length
    # mismatch. Name only the slots that exist; the expanded vectors are
    # re-named after the split.
    n0 <- min(length(labels), length(colors))
    names(colors) <- c(labels[seq_len(n0)],
                       rep(NA_character_, length(colors) - n0))
  }

  parsed <- parse_interval(region)
  if (is.null(parsed)) {
    if (length(region) != 1L || is.na(region))
      stop("Region required. Use region = \"chr:start-end\" or gene.",
           call. = FALSE)
    stop("Invalid region format: '", region,
         "'. Expected chr:start-end (e.g. chr8:105535000-105650000)",
         call. = FALSE)
  }
  if (!is.null(ylim) &&
      (length(ylim) != 2 || !all(is.finite(ylim)) || ylim[1] >= ylim[2])) {
    stop("ylim must be c(min, max) with min < max, e.g. c(0, 0.6) or c(-0.05, 0.6)")
  }
  # Declared-but-unimplemented placeholders were removed; the working
  # phasing entry point is `phased` (+ `phase_colors`, `show_phasediff`).
  chrom <- parsed$chrom
  r_start <- parsed$start
  r_end <- parsed$end

  rna_exons <- NULL
  if (!is.null(rna_gtf_file) && isTRUE(Exon_filter)) {
    rna_exons <- load_exon_regions(rna_gtf_file, chroms = chrom)
    if (!is.null(rna_exons))
      message("RNA exon filtering: ", nrow(rna_exons), " exon regions loaded")
  }

  mask_intervals <- NULL
  if (!is.null(reads_mask) && nchar(reads_mask) > 0) {
    parts <- strsplit(reads_mask, ",")[[1]]
    mask_intervals <- lapply(parts, function(p) {
      se <- as.integer(strsplit(p, "-")[[1]])
      if (length(se) == 2) se else NULL
    })
    mask_intervals <- mask_intervals[!vapply(mask_intervals, is.null, logical(1))]
  }

  # User colours merge over the registry defaults (merge_mod_colors was added
  # in the 26-9-10 review but never wired in, so a custom 5mC colour was
  # silently dropped - gxh's multi-mod recolouring question).
  mod_colors <- merge_mod_colors(.env_mod_colors, mod_colors)

  # Motif verification: keep only calls whose reference context matches
  # `motif` (dorado all-context models call every C, so a CpG-only view needs
  # this). The FaFile stays open for the whole plot; scanFa reads lazily.
  ref_fa <- NULL
  if (!is.null(ref_fasta) && !is.null(motif)) {
    if (!file.exists(ref_fasta))
      stop("ref_fasta file not found: ", ref_fasta)
    if (!file.exists(paste0(ref_fasta, ".fai"))) Rsamtools::indexFa(ref_fasta)
    ref_fa <- Rsamtools::FaFile(ref_fasta)
    open(ref_fa)
    on.exit(close(ref_fa), add = TRUE)
    message(sprintf("Motif filtering: %s (motif=%s)", basename(ref_fasta), motif))
  }
  use_motif_filter <- !is.null(ref_fa) && !is.null(motif)
  # bedMethyl-only input is a per-position aggregate: it carries no reads and
  # no strand, so the filter cannot run. Say so instead of plotting unfiltered.
  if (use_motif_filter && use_bedmethyl && !use_extract && is.null(modcalls_dir)) {
    warning("`motif` filtering needs per-read input (BAM/extract/.modcalls); ",
            "ignored for bedMethyl-only tracks.", call. = FALSE)
  }

  variants <- NULL
  allele_groups <- list()
  use_variant_split <- !is.null(vcf_file) && !is.null(variant_split)
  if (!is.null(vcf_file)) {
    vcf_paths <- recycle_vcf_paths(vcf_file, n_samples)
    # Every user-supplied VCF path must exist: whole-file absence (or one bad
    # path in a per-sample vector) would otherwise silently drop the variant
    # annotations and the allele grouping while the plot still renders.
    missing_vcf <- vcf_paths[!file.exists(unique(vcf_paths))]
    if (length(missing_vcf) > 0)
      stop("VCF file not found: ", paste(unique(missing_vcf), collapse = ", "))
    if (length(unique(vcf_paths)) == 1L) {
      # One VCF shared by all samples (original behaviour)
      variants <- read_vcf_region(unique(vcf_paths), chrom, r_start, r_end,
                                  variant_type = variant_type)
      if (!is.null(variants)) {
        message(sprintf("VCF: %d variant(s) in region", nrow(variants)))
      }
    } else {
      # One VCF per sample: read each into a per-sample list
      if (use_variant_split)
        stop("variant_split requires a single VCF, got ", length(unique(vcf_paths)))
      variants <- lapply(seq_along(vcf_paths), function(s) {
        v <- read_vcf_region(vcf_paths[s], chrom, r_start, r_end,
                             variant_type = variant_type)
        if (!is.null(v) && nrow(v) > 0) {
          message(sprintf("VCF [%s]: %d variant(s) in region",
                          labels[s], nrow(v)))
        }
        v
      })
    }
    # If variant_split: find and use variant for sample splitting
    if (use_variant_split && !is.null(variants)) {
      split_idx <- which(variants$vid == variant_split)
      if (length(split_idx) == 0) {
        warning("variant_split ID not found in VCF: ", variant_split)
        use_variant_split <- FALSE
      } else {
        message(sprintf(
          "  variant_split: %s (pos=%d, ref=%s/%s)",
          variant_split, variants$pos[split_idx[1]],
          variants$ref[split_idx[1]], variants$alt[split_idx[1]]
        ))
        # Classify reads per BAM by allele
        for (s in seq_len(n_samples)) {
          allele_groups[[bam_paths[s]]] <- get_variant_reads(
            bam_paths[s], chrom, r_start, r_end, variants[split_idx, , drop = FALSE]
          )
        }
        # Expand sample list: ref/alt per original sample
        n_split <- n_samples * 2L
        split_bams <- character(n_split)
        split_labels <- character(n_split)
        split_colors <- character(n_split)
        idx <- 1L
        for (s in seq_len(n_samples)) {
          for (allele in c("ref", "alt")) {
            split_bams[idx] <- bam_paths[s]
            split_labels[idx] <- paste(labels[s], allele, sep = "_")
            split_colors[idx] <- colors[s]
            idx <- idx + 1L
          }
        }
        bam_paths <- split_bams
        labels <- split_labels
        colors <- split_colors
        n_samples <- length(bam_paths)
        message(sprintf("  variant_split: %d virtual samples", n_samples))
      }
    }
  }

  # Variant marker styling, resolved ONCE from the union of types across
  # every VCF (shared or per-sample): variant_palette may be a palette name,
  # a named c(DEL="red", DUP="blue") vector, or a positional vector aligned
  # with variant_type; variant_shape takes a single pch or a per-type named
  # vector. The lookup lives here (not in panel_reads) so the per-sample
  # list and the shared frame share one colour/shape map and one legend.
  variant_levels <- character(0)
  if (!is.null(variants)) {
    vtabs <- if (is.list(variants) && !is.data.frame(variants)) variants else list(variants)
    variant_levels <- unique(unlist(lapply(vtabs, function(v)
      if (is.null(v) || nrow(v) == 0) character(0) else unique(as.character(v$type)))))
  }
  variant_color_map <- NULL
  variant_shape_map <- NULL
  if (length(variant_levels) > 0) {
    lv <- variant_levels
    is_palette_name <- is.character(variant_palette) && length(variant_palette) == 1L &&
      is.null(names(variant_palette)) &&
      variant_palette %in% c("Set1", "viridis", "magma", "mako", "Blues", "tab10")
    if (is_palette_name) {
      # Palette name: one colour per type, in first-seen order
      variant_color_map <- stats::setNames(palette_colors(variant_palette, length(lv)), lv)
    } else if (is.character(variant_palette) && !is.null(names(variant_palette)) &&
               all(nzchar(names(variant_palette)))) {
      # Named per-type colours c(DEL="red", DUP="blue"): matched by name,
      # types without an entry fall back to the palette order
      hit <- toupper(names(variant_palette))
      base <- palette_colors("Set1", length(lv))
      variant_color_map <- stats::setNames(base, lv)
      mt <- match(toupper(lv), hit)
      for (k in seq_along(lv)) if (!is.na(mt[k]))
        variant_color_map[k] <- unname(as.character(variant_palette)[mt[k]])
    } else if (length(variant_palette) >= length(lv)) {
      # Positional colours aligned with variant_type's requested types
      variant_color_map <- stats::setNames(as.character(variant_palette)[seq_along(lv)], lv)
    } else {
      variant_color_map <- stats::setNames(palette_colors("Set1", length(lv)), lv)
    }
    # Shapes: single pch applies to all; a named vector matches by type,
    # a positional vector follows variant_type order
    if (length(variant_shape) == 1L && is.null(names(variant_shape))) {
      variant_shape_map <- stats::setNames(rep(resolve_variant_shape(variant_shape), length(lv)), lv)
    } else {
      if (is.null(names(variant_shape))) {
        variant_shape_map <- stats::setNames(
          vapply(as.character(variant_shape)[seq_along(lv)],
                 resolve_variant_shape, integer(1)), lv)
      } else {
        base <- rep(resolve_variant_shape(25), length(lv))
        variant_shape_map <- stats::setNames(base, lv)
        hit2 <- toupper(names(variant_shape))
        mt2 <- match(toupper(lv), hit2)
        for (k in seq_along(lv)) if (!is.na(mt2[k]))
          variant_shape_map[k] <- resolve_variant_shape(unname(variant_shape)[mt2[k]])
      }
    }
  }
  # Row-level colour/shape columns ride on the variant tables themselves
  tag_variant_style <- function(v) {
    if (is.null(v) || nrow(v) == 0) return(v)
    v$shape <- unname(variant_shape_map[toupper(as.character(v$type))])
    v$shape[is.na(v$shape)] <- 25L
    v$fill <- unname(variant_color_map[as.character(v$type)])
    # Unknown type (user-filtered subset, hand-built table): fall back to
    # the first palette colour so the marker still draws
    v$fill[is.na(v$fill)] <- unname(variant_color_map[1])
    v
  }
  if (!is.null(variants)) {
    if (is.list(variants) && !is.data.frame(variants)) {
      variants <- lapply(variants, tag_variant_style)
    } else {
      variants <- tag_variant_style(variants)
    }
  }

  # Shared-VCF markers get their own thin band above the reads panel (the
  # 27-11 PDF: variants off the per-read lines, phased two rows keyed by the
  # GT allele / PS). Per-sample VCFs keep their per-block top markers. In
  # phased mode the fill switches from per-TYPE colours to the phase colours
  # (shapes carry the types); unphased keeps the type palette. GT "1|0" →
  # HP1 (lower row), "0|1" → HP2 (upper); unphased GTs draw on
  # row 1. Rows count from the band floor so the strip reads in the same
  # bottom-up order as the reads panel's sample pack (HP1 lowest, HP2 above
  # it - reviewer point 4).
  # `is.list()` is TRUE for data.frames too - the shared single-VCF table
  # must be told apart from a per-sample list by !is.data.frame().
  has_variant_strip <- !is.null(variants) && is.data.frame(variants) &&
    nrow(variants) > 0
  variant_strip_phased <- FALSE
  if (has_variant_strip) {
    hp_row <- rep(1L, nrow(variants))
    if (phased) {
      gt <- toupper(as.character(variants$gt))
      # Hap row from the phased GT: 1|0 = allele on HP1, 0|1 = HP2. Multi-
      # allele or unphased calls (0/1, ./.) share HP1's bottom row.
      hp_row[gt == "0|1"] <- 2L
      variants$hp_row <- hp_row
      variant_strip_phased <- any(hp_row == 2L)
      if (variant_strip_phased) {
        # Phase colours for the strip: a named `variant_palette` keyed by
        # HP1/HP2 overrides (the reviewer case: red/blue asked for, the
        # builtin #377EB8/#E41A1C drawn, because the override only looked at
        # `phase_colors`); then `phase_colors`, then the builtin pair.
        var_pal_names <- if (is.character(variant_palette) &&
            !is.null(names(variant_palette)))
          toupper(names(variant_palette)) else character(0)
        hp1_col <- if ("HP1" %in% var_pal_names)
          unname(as.character(variant_palette)[which(var_pal_names == "HP1")[1]]) else
          if (!is.null(phase_colors) && !is.null(names(phase_colors)) &&
              "HP1" %in% names(phase_colors)) unname(phase_colors[["HP1"]]) else
            if (!is.null(phase_colors) && length(phase_colors) >= 1L)
              unname(as.character(phase_colors)[1]) else "#377EB8"
        hp2_col <- if ("HP2" %in% var_pal_names)
          unname(as.character(variant_palette)[which(var_pal_names == "HP2")[1]]) else
          if (!is.null(phase_colors) && !is.null(names(phase_colors)) &&
              "HP2" %in% names(phase_colors)) unname(phase_colors[["HP2"]]) else
            if (!is.null(phase_colors) && length(phase_colors) >= 2L)
              unname(as.character(phase_colors)[2]) else "#E41A1C"
        variants$fill <- ifelse(hp_row == 2L, hp2_col, hp1_col)
      }
    }
  }

  if (phased) {
    message("Phasing enabled -- scanning HP tags")
    hp_by_read <- list()
    ps_by_read <- if (show_phaseset) list() else NULL
    phased_chunks <- list()

    for (s in seq_len(n_samples)) {
      result <- scan_phased_bam(bam_paths[s], chrom, r_start, r_end,
                                show_phaseset = show_phaseset,
                                min_mapq = min_mapq)
      phased_chunks[[bam_paths[s]]] <- result$chunk
      hp_by_read[[bam_paths[s]]] <- result$hp_map
      if (show_phaseset) ps_by_read[[bam_paths[s]]] <- result$ps_map
    }

    groups <- build_haplotype_groups(hp_by_read, labels, colors, bam_paths,
                                     show_unphased = show_unphased,
                                     phase_labels = phase_labels,
                                     ps_by_read = ps_by_read)
    bam_paths <- groups$bam_paths
    labels <- groups$labels
    colors <- groups$colors
    # Per-BAM metadata must follow the group expansion: a single phased sample
    # that yields an unphased + HP1 group used to leave is_ct / extract_files
    # at length 1, so group 2 read NA and `if (ct_bam)` errored.
    if (length(groups$orig_index) > 0L) {
      is_ct <- is_ct[groups$orig_index]
      is_ag <- is_ag[groups$orig_index]
      if (use_extract) extract_files <- extract_files[groups$orig_index]
    }
    n_samples <- length(bam_paths)
    hp_label_map <- groups$hp_label_map
    # Haplotype colours: entries keyed "HP1"/
    # "HP2" (or the custom phase labels) recolour the matching virtual
    # samples; a positional vector colours HP1, HP2, ... in numeric order.
    # Groups without a key (unphased, HP values beyond the palette) keep
    # their per-sample colour.
    if (!is.null(phase_colors)) {
      pc <- as.character(phase_colors)
      pn <- names(phase_colors)
      if (is.null(pn)) {
        pn <- paste0("HP", seq_along(pc))
      } else {
        pn[grepl("^[0-9]+$", pn)] <- paste0("HP", pn[grepl("^[0-9]+$", pn)])
      }
      names(pc) <- pn
      for (s2 in seq_len(n_samples)) {
        sfx <- strsplit(labels[s2], "_")[[1]]
        sfx <- sfx[length(sfx)]
        hit <- if (sfx %in% names(pc)) {
          sfx
        } else {
          # Custom label (e.g. "Father"): map back through the label map
          key <- names(hp_label_map)[vapply(hp_label_map,
            function(v) identical(v, sfx), logical(1))]
          if (length(key) >= 1L && key[1] %in% names(pc)) key[1] else NULL
        }
        if (!is.null(hit)) colors[s2] <- pc[[hit]]
      }
    }
    message(sprintf(
      "  %d haplotype groups across %d BAM(s)", n_samples,
      length(unique(bam_paths))
    ))
  }

  # Strand split: expand every sample into +/- virtual samples (same shape as
  # the allele-split/haplotype expansions above); the read filter runs per chunk.
  # `strand_show` narrows the expansion to a single strand track.
  strand_of_sample <- NULL
  if (split_strand) {
    strand_levels <- switch(strand_show,
      both     = c("+", "-"),
      positive = "+",
      negative = "-"
    )
    # Strand palette: the old "sample colour, 15% darker" pair was not
    # readable. One sample gets a dedicated blue/red pair; with several
    # samples each keeps its own colour for "+" and a clearly darker shade
    # for "-", so samples stay identifiable.
    if (!is.null(strand_colors)) {
      sc <- as.character(strand_colors)
      sn <- names(strand_colors) %||% c("+", "-")[seq_along(sc)]
      sc <- stats::setNames(sc, sn)
      if (all(c("+", "-") %in% names(sc))) {
        strand_colors <- sc
      } else {
        warning("strand_colors needs named '+' and '-' entries, e.g. ",
                "c('+' = '#2166AC', '-' = '#B2182B'); ignoring", call. = FALSE)
        strand_colors <- NULL
      }
    }
    if (is.null(strand_colors) && n_samples == 1L)
      strand_colors <- c("+" = "#2166AC", "-" = "#B2182B")

    n_orig <- n_samples
    n_strand <- length(strand_levels)
    new_bams <- new_labels <- new_colors <- character(n_orig * n_strand)
    strand_of_sample <- character(n_orig * n_strand)
    idx <- 1L
    for (s in seq_len(n_orig)) {
      for (st in strand_levels) {
        new_bams[idx] <- bam_paths[s]
        new_labels[idx] <- paste0(labels[s], "_", st)
        new_colors[idx] <- if (!is.null(strand_colors)) {
          strand_colors[[st]]
        } else if (st == "+") {
          colors[s]
        } else {
          grDevices::adjustcolor(colors[s], offset = c(-0.15, -0.35, -0.35, 0))
        }
        strand_of_sample[idx] <- st
        idx <- idx + 1L
      }
    }
    bam_paths <- new_bams
    labels <- new_labels
    colors <- new_colors
    is_ct <- rep(is_ct, each = n_strand)  # per-sample vector must follow the expansion
    is_ag <- rep(is_ag, each = n_strand)
    if (use_extract) extract_files <- rep(extract_files, each = n_strand)
    n_samples <- length(bam_paths)
    message(sprintf("strand split: %d virtual samples (%s)", n_samples,
                    strand_show))
  }

  all_data <- list()
  pack_base <- 0L
  all_meth_for_modspace <- list()

  # .modcalls path: read pre-extracted data once, skip per-sample BAM scanning
  modcalls_data <- NULL
  if (!is.null(modcalls_dir)) {
    if (!dir.exists(modcalls_dir)) stop("modcalls directory not found: ", modcalls_dir)
    message(sprintf("[modcalls] %s (%s:%d-%d)", modcalls_dir, chrom, r_start, r_end))
    modcalls_data <- read_modcalls_region(modcalls_dir, chrom, r_start, r_end, mods)
  }

  # .bedMethyl path: build smooth + coverage panels directly from per-position
  # counts. The per-read loop below is skipped; combined_meth stays empty so
  # the per-read-derived smoothing section is skipped too.
  smooth_data <- NULL
  diff_data <- NULL
  coverage_data <- NULL
  multi_mod <- FALSE
  if (use_bedmethyl) {
    message(sprintf("[bedMethyl] %d file(s), region %s:%d-%d",
      n_samples, chrom, r_start, r_end))
    sd_list <- list()
    cov_list <- list()
    for (s in seq_len(n_samples)) {
      bdf <- read_bedmethyl(bam_paths[s], chrom, r_start, r_end,
        mods = mods, min_coverage = 1L, RNA_mode = RNA_mode)
      if (is.null(bdf) || nrow(bdf) == 0L) {
        message(sprintf("  [%d/%d] %s: no positions in region",
          s, n_samples, labels[s]))
        next
      }
      message(sprintf("  [%d/%d] %s: %d positions (%s)",
        s, n_samples, labels[s], nrow(bdf),
        paste(unique(bdf$mod_name), collapse = ",")))
      sd_list[[length(sd_list) + 1L]] <- data.frame(
        genomic_pos = bdf$pos,
        n_modified  = bdf$n_modified,
        n_total     = bdf$n_total,
        sample      = labels[s],
        mod_name    = bdf$mod_name,
        stringsAsFactors = FALSE, row.names = NULL)
      cov_list[[length(cov_list) + 1L]] <- data.frame(
        pos = bdf$pos, count = bdf$coverage, sample = labels[s],
        stringsAsFactors = FALSE, row.names = NULL)
    }
    # Keep the source's valid-coverage denominator, including other mods and
    # implicit canonical bases. Aggregates cannot reconstruct read-level
    # thresholds or identify which canonical counts were implicit.
    bin_w <- smooth_bin_size
    if (length(sd_list) > 0L) {
      position_counts <- do.call(rbind, sd_list)
      multi_mod <- length(unique(position_counts$mod_name)) > 1L
      smooth_data <- smooth_position_counts(position_counts,
        window_size = smooth_window_size, step = smooth_window_step,
        window = smooth_func, bin_size = bin_w)
      message("  bedMethyl: using stored valid-coverage counts; read-level ",
              "probability/MAPQ filters cannot be reapplied to aggregate input.")
      # Methylation fraction is definitionally 0-1, and the axis is
      # pinned at 0-1 by default. That default hides the whole point of the
      # panel on sparse
      # mods and low-methylation samples: a 6mA track sitting at 0.02-0.08
      # against a 0-1 axis is a flat line, so raising `can_thresh` moved the
      # reads panel and left the frequency panel looking unchanged. The window
      # now follows the data (see smooth_ymax below) unless `ylim` pins it.
    }
    if (length(cov_list) > 0L) {
      coverage_data <- do.call(rbind, cov_list)
      if (bin_w >= 2L && nrow(coverage_data) > 1L) {
        coverage_data$bin <- (coverage_data$pos - 1L) %/% bin_w
        coverage_data <- do.call(rbind, lapply(
          split(coverage_data, list(coverage_data$bin, coverage_data$sample), drop = TRUE),
          function(d)
            data.frame(pos = d$bin[1L] * bin_w + (bin_w - 1L) %/% 2L + 1L,
                       count = mean(d$count), sample = d$sample[1L],
                       stringsAsFactors = FALSE)))
      }
      coverage_data <- coverage_data[order(coverage_data$pos), c("pos", "count", "sample")]
    }
    # Empty per-read placeholders so the reads-panel machinery has valid
    # structure to no-op on. When extract files are paired the per-read loop
    # below replaces these with real reads/calls.
    all_data <- vector("list", n_samples)
    for (s in seq_len(n_samples)) {
      all_data[[s]] <- list(
        label = labels[s], color = colors[s],
        reads = data.frame(), meth = data.frame(),
        n_reads = 0L, n_rows = 0L)
    }
  }

  if (!use_bedmethyl || use_extract) for (s in seq_len(n_samples)) {
    # modkit extract path: per-read calls from text with true alignment spans,
    # skip scanBam + MM/ML parsing
    if (use_extract) {
      message(sprintf("[%d/%d] %s", s, n_samples, labels[s]))
      ed <- read_modkit_extract(extract_files[s], chrom, r_start, r_end,
        mods = mods, meth_thresh = meth_thresh, can_thresh = can_thresh,
        RNA_mode = RNA_mode, keep_ambiguous = show_ambiguous)
      reads <- ed$reads
      meth_df <- ed$meth[, c("id", "pos", "call", "mod_name", "probability")]
      if (split_strand && nrow(reads) > 0L) {
        keep <- (bitwAnd(reads$flag, 0x10L) != 0L) == (strand_of_sample[s] == "-")
        reads <- reads[keep, , drop = FALSE]
        meth_df <- meth_df[meth_df$id %in% reads$id, , drop = FALSE]
      }
    } else if (!is.null(modcalls_data)) {
      message(sprintf("[%d/%d] %s", s, n_samples, labels[s]))
      if (min_mapq > 0L)
        warning("min_mapq has no MAPQ column in a .modcalls source; ",
                "filter at read_mod_bam() time instead.", call. = FALSE)
      reads <- modcalls_data$reads
      meth_df <- modcalls_data$meth
      keep_cols <- c("id", "pos", "call", "mod_name", "probability")
      # `strand` rides along only for the motif filter below; the BAM path
      # takes the same information from the read flag.
      if (use_motif_filter && !is.null(meth_df$strand)) keep_cols <- c(keep_cols, "strand")
      meth_df <- meth_df[, intersect(keep_cols, names(meth_df)), drop = FALSE]
      # Stored call values pass through verbatim; a cache written with
      # keep_ambiguous = TRUE must still honor show_ambiguous = FALSE here.
      if (!show_ambiguous && nrow(meth_df) > 0)
        meth_df <- meth_df[meth_df$call != "ambiguous", , drop = FALSE]
    } else {
    bam <- bam_paths[s]
    message(sprintf("[%d/%d] %s", s, n_samples, labels[s]))

    hp_filter <- if (phased) resolve_hp_filter(labels[s], hp_label_map) else NULL
    # Phase-set mode: filter on the full "PS<ps>|HP<n>" key so same-HP reads
    # from other phase blocks stay out of this virtual sample.
    ps_filter <- if (phased && show_phaseset && !is.null(hp_filter) &&
                     grepl("^PS", hp_filter)) {
      sub("\\|.*$", "", hp_filter)
    } else NULL
    ct_bam <- is_ct[s]
    ag_bam <- is_ag[s]
    if (ct_bam) message("  C/T substitution mode: reference CpGs, per-strand query base gives the state")
    if (ag_bam) message("  A/G substitution mode: reference adenines (A/T), per-strand query base gives the state")

    # scanBam
    if (phased && !is.null(phased_chunks[[bam]])) {
      chunk <- phased_chunks[[bam]]
    } else {
      what_fields <- c("qname", "flag", "pos", "cigar", "seq")
      subst_bam <- ct_bam || ag_bam
      tag_fields <- if (subst_bam) "MD" else c(mod_tag_fields(), "HP")
      if (duplex != "all") tag_fields <- c(tag_fields, "dx")
      if (subst_bam) what_fields <- c(what_fields, "qual")
      if (min_mapq > 0L) what_fields <- c(what_fields, "mapq")
      sbp <- Rsamtools::ScanBamParam(
        what = what_fields,
        which = GenomicRanges::GRanges(chrom, IRanges::IRanges(r_start, r_end)),
        tag = tag_fields
      )
      chunk <- Rsamtools::scanBam(bam, param = sbp)[[1]]
      chunk$tag <- coalesce_mod_tags(chunk$tag)
    }
    # Strand split: drop reads of the other strand before any chunk consumer
    if (split_strand) {
      chunk <- subset_scanbam_chunk(
        chunk,
        ((bitwAnd(chunk$flag, 0x10L) != 0L) == (strand_of_sample[s] == "-"))
      )
    }
    # Dorado duplex selection via the dx tag (no-op without the tag)
    if (duplex != "all") {
      chunk <- subset_scanbam_chunk(chunk, duplex_keep(chunk, duplex))
    }
    N <- length(chunk$qname)

    if (phased && !is.null(hp_filter)) {
      read_keys <- chunk_read_group_keys(chunk, use_ps = !is.null(ps_filter))
      if (!is.null(ps_filter)) {
        keep_reads <- read_keys == hp_filter
      } else {
        # Plain HP mode: "HP1" matches by number, "unphased" verbatim
        hp_num <- suppressWarnings(as.integer(sub("^HP", "", hp_filter)))
        keep_reads <- if (!is.na(hp_num)) {
          vals <- chunk$tag$HP
          if (is.null(vals)) vals <- rep(0L, N)
          vals[is.na(vals)] <- 0L
          vals == hp_num
        } else {
          read_keys == hp_filter
        }
      }
    } else {
      keep_reads <- rep(TRUE, N)
    }

    if (use_variant_split && !is.null(allele_groups[[bam]])) {
      split_allele <- strsplit(labels[s], "_")[[1]]
      split_allele <- split_allele[length(split_allele)]
      ag <- allele_groups[[bam]]
      keep_reads <- keep_reads & (as.character(chunk$qname) %in% names(ag)[ag == split_allele])
    }

    reads <- data.frame(
      id = as.character(chunk$qname), flag = chunk$flag,
      start = chunk$pos, cigar = as.character(chunk$cigar),
      seq = as.character(chunk$seq), stringsAsFactors = FALSE
    )
    if (!is.null(chunk$mapq)) {
      reads$mapq <- chunk$mapq
      reads <- reads[reads$mapq >= min_mapq, , drop = FALSE]
    }
    reads$end <- reads$start + cigar_ref_span_batch(reads$cigar) - 1L
    # Unmapped / no-CIGAR records come back as all-NA rows; they have no span
    # to draw and NA positions would poison pack_reads' ordering (NA ypos
    # propagates through the row budget as NA panel heights).
    reads <- reads[!is.na(reads$end) & !is.na(reads$start), , drop = FALSE]
    reads <- reads[reads$end >= r_start & reads$start <= r_end, ]

    # Alignment-class filter (duplicates/secondary/supplementary repeat the
    # same molecule; drawing them stacks near-identical backbone rows)
    reads <- reads[read_flag_keep(read_flags)[reads$flag + 1L], , drop = FALSE]

    if (phased && !is.null(hp_filter) && "id" %in% names(reads)) {
      reads <- reads[keep_reads[match(reads$id, as.character(chunk$qname))] == TRUE, , drop = FALSE]
      if (nrow(reads) == 0) {
        all_data[[s]] <- list(
          label = labels[s], color = colors[s],
          reads = data.frame(), meth = data.frame(),
          n_reads = 0L, n_rows = 0L
        )
        all_meth_for_modspace[[s]] <- data.frame(
          id = character(0), pos = numeric(0), call = character(0),
          mod_name = character(0), probability = numeric(0),
          sample = labels[s], color = colors[s], call_code = integer(0),
          stringsAsFactors = FALSE
        )
        message("  0 reads (HP filter)"); next
      }
    }

    # Extract modifications
    if (ct_bam || ag_bam) {
      ct_result <- if (ag_bam) {
        parse_ag_bam_chunk(chunk,
          meth_thresh = meth_thresh_c, can_thresh = can_thresh_c)
      } else {
        parse_ct_bam_chunk(chunk,
          meth_thresh = meth_thresh_c, can_thresh = can_thresh_c)
      }
      if (!is.null(ct_result) && nrow(ct_result) > 0) {
        if (!show_ambiguous_c)
          ct_result <- ct_result[ct_result$call != "ambiguous", , drop = FALSE]
        ct_result <- ct_result[ct_result$pos >= r_start &
                                 ct_result$pos <= r_end, , drop = FALSE]
        ct_result <- ct_result[ct_result$id %in% reads$id, , drop = FALSE]
        meth_df <- if (nrow(ct_result) > 0) {
          ct_result[, c("id", "pos", "call", "mod_name", "probability")]
        } else {
          data.frame(
            id = character(0), pos = numeric(0), call = character(0),
            mod_name = character(0), probability = numeric(0)
          )
        }
      } else {
        meth_df <- data.frame(
          id = character(0), pos = numeric(0), call = character(0),
          mod_name = character(0), probability = numeric(0)
        )
      }
    } else {
      # In RNA mode, do NOT filter by mod inside C (it matches DNA names like
      # "6mA"); pass NULL here and filter on RNA names after the rename below.
      # A BAM without MM/ML tags would otherwise die inside C with
      # "attempt access index 0/0 in STRING_ELT" (e.g. an EM-seq BAM in a
      # mixed bam_files vector).
      assert_mod_tags(chunk, bam, paste0(chrom, ":", r_start, "-", r_end))
      mods_for_c <- if (RNA_mode) NULL else mods
      meth_df <- process_locus_chunk_full(
        chunk$qname, chunk$seq, chunk$flag, chunk$tag$MM, chunk$tag$ML,
        chunk$cigar, chunk$pos, mods_for_c, meth_thresh_c, can_thresh_c,
        show_ambiguous_c
      )
      if (is.null(meth_df) || nrow(meth_df) == 0) {
        meth_df <- data.frame(
          id = character(0), pos = numeric(0), call = character(0),
          mod_name = character(0), probability = numeric(0)
        )
      } else {
        meth_df <- meth_df[meth_df$pos >= r_start & meth_df$pos <= r_end, , drop = FALSE]
        if (nrow(meth_df) == 0) {
          meth_df <- data.frame(
            id = character(0), pos = numeric(0), call = character(0),
            mod_name = character(0), probability = numeric(0)
          )
        } else {
          meth_df <- meth_df[meth_df$id %in% reads$id, , drop = FALSE]
          # Keep mod_code through the RNA rename below; drop it for DNA.
          keep_cols <- if (RNA_mode)
            c("id", "pos", "call", "mod_name", "probability", "mod_code")
          else c("id", "pos", "call", "mod_name", "probability")
          keep_cols <- intersect(keep_cols, names(meth_df))
          meth_df <- meth_df[, keep_cols, drop = FALSE]
        }
      }
    }
    }  # end of BAM path

    # Motif (reference-context) filter, applied once every per-call source has
    # produced meth_df - BAM MM/ML, modkit extract and .modcalls inputs all
    # filter identically. Per-call strand comes from meth_df$strand when the
    # source stores it (.modcalls) and from the read flag otherwise (BAM reads
    # carry `flag`); the helper column is dropped again so the panels below
    # keep consuming the same 5-column frame.
    if (use_motif_filter && nrow(meth_df) > 0) {
      is_rev <- if (!is.null(meth_df$strand)) {
        meth_df$strand == "-"
      } else if (!is.null(reads$flag)) {
        fl <- reads$flag[match(meth_df$id, reads$id)]
        !is.na(fl) & bitwAnd(fl, 0x10L) != 0L
      } else {
        rep(FALSE, nrow(meth_df))
      }
      meth_df <- meth_df[check_motif(ref_fa, chrom, meth_df$pos, motif,
        motif_size = motif_size, is_reverse = is_rev), , drop = FALSE]
    }
    if (!is.null(meth_df$strand))
      meth_df <- meth_df[, setdiff(names(meth_df), "strand"), drop = FALSE]

    # RNA post-processing: rename mod codes, filter on RNA names, filter to exons
    if (RNA_mode && nrow(meth_df) > 0) {
      if (!is.null(meth_df$mod_code)) {
        new_names <- rna_mod_name(meth_df$mod_code)
        has_name <- !is.na(new_names)
        if (any(has_name)) meth_df$mod_name[has_name] <- new_names[has_name]
      }
      # Filter on RNA names (m6A/m5C/...) AFTER the rename - C was asked not
      # to filter above, so `--rna --mods m6A` now works.
      if (!is.null(mods)) {
        avail <- unique(meth_df$mod_name)
        meth_df <- meth_df[meth_df$mod_name %in% mods, , drop = FALSE]
        if (nrow(meth_df) == 0) {
          stop("No calls for mods = ", paste(mods, collapse = ", "),
               " on ", chrom, " in RNA_mode. Available: ",
               paste(avail, collapse = ", "),
               "\n(names resolve case-insensitively; see ?plot_locus)")
        }
      }
      if (!is.null(rna_exons)) {
        # process_locus_chunk_full returns no `chr` column (8-col output); add it
        # so filter_to_exons can build a GRanges. Mirrors io-bam-core.R process_bam_chunk.
        # nrow() guard: assigning to a 0-row frame is an error, and the mods
        # filter above may legitimately leave nothing.
        if (nrow(meth_df) > 0 && is.null(meth_df$chr)) meth_df$chr <- chrom
        meth_df <- filter_to_exons(meth_df, rna_exons)
      }
      # Drop the helper column before downstream panels consume meth_df.
      if (!is.null(meth_df$mod_code))
        meth_df <- meth_df[, setdiff(names(meth_df), "mod_code"), drop = FALSE]
    }

    # Filter to visible x-range before packing so only visible reads
    # consume y-positions and no data overflows with clip="off".
    if (!is.null(x_axis_limits)) {
      reads <- reads[reads$end >= x_axis_limits[1] & reads$start <= x_axis_limits[2], , drop = FALSE]
      if (nrow(meth_df) > 0) {
        meth_df <- meth_df[meth_df$pos >= x_axis_limits[1] & meth_df$pos <= x_axis_limits[2], , drop = FALSE]
      }
    }

    # Display-only read subsampling: cap the reads panel to `max_reads` reads
    # per sample, drawn uniformly at random over that sample's reads (the old
    # leftmost-N rule re-drew the same block every time). Aggregate panels
    # (smooth/coverage/mod-space) keep the full set - full_meth is finalized
    # through the identical pipeline and collected below, so subsampling
    # changes only what the reads panel draws.
    full_meth <- meth_df

    # Zero-call reads: a backbone with no marks carries no per-read
    # methylation information and still costs a packing row. min_mods_calls
    # defaults to 0 (keep every read); set 1 to hide zero-call backbones.
    # Applied before max_reads sampling so rows are not burned on empty
    # backbones. Measured on read IDs so any coordinate system stays
    # consistent.
    reads_call_n <- table(meth_df$id[meth_df$id %in% reads$id])
    calls_by_id <- as.integer(reads_call_n[reads$id])
    calls_by_id[is.na(calls_by_id)] <- 0L
    keep_by_calls <- calls_by_id >= min_mods_calls
    dropped_empty <- sum(!keep_by_calls)
    if (dropped_empty > 0) {
      reads <- reads[keep_by_calls, , drop = FALSE]
      meth_df <- meth_df[meth_df$id %in% reads$id, , drop = FALSE]
      message(sprintf("  %d reads without modification calls hidden (min_mods_calls = %d)",
                      dropped_empty, min_mods_calls))
    }

    if (!is.null(max_reads) && nrow(reads) > max_reads) {
      n_reads_all <- nrow(reads)
      keep_ids <- reads$id[sample.int(n_reads_all, max_reads)]
      reads <- reads[reads$id %in% keep_ids, , drop = FALSE]
      meth_df <- meth_df[meth_df$id %in% keep_ids, , drop = FALSE]
      message(sprintf("  reads panel: %d of %d reads drawn at random (max_reads)",
                      max_reads, n_reads_all))
    }

    # Mate merge + packing: records sharing a query name collapse to one
    # fragment spanning min(start)..max(end), packed on that span; every
    # record of a fragment inherits the fragment's row (all backbone lines
    # of a pair share one y position).
    packed <- pack_fragments(reads, merge = merge_mates)
    packed$ypos <- packed$ypos + pack_base
    n_rows <- if (nrow(packed) > 0) max(packed$ypos) - pack_base + 1L else 0L
    # Two blank rows (~2 read heights) between samples so the blocks read as
    # separate samples at a glance (gxh 26-9-10: one row was too tight).
    pack_base <- pack_base + n_rows + 2L

    # Shared per-sample finalizer: numeric call code, per-read mod filtering,
    # sample tagging. Applied identically to the display copy (meth_df) and
    # the aggregate copy (full_meth) so the two never diverge structurally.
    finalize_meth <- function(md) {
      if (nrow(md) > 0) {
        # Per-mod thresholds: the C classifier ran at the loosest value and
        # kept every call, so re-derive each row's call from its probability.
        # Ambiguous rows stay in the frame (statistics exclude them, the reads
        # panel draws them only when show_ambiguous is TRUE).
        # Extract already applied per-mod rules to winning-call evidence.
        # Its negative-call probabilities can be bounds, not exact P(mod).
        if (per_mod_thresh && !use_extract)
          md <- recode_calls_by_mod(md, meth_thresh, can_thresh, show_ambiguous)
        code_map <- c("modified" = 1L, "canonical" = -1L, "ambiguous" = 0L)
        md$call_code <- code_map[as.character(md$call)]
        md$call_code[is.na(md$call_code)] <- 0L
        # min_mods_calls is not re-applied here: the reads panel already
        # dropped below-threshold reads entirely (zero-call block above), and
        # meth_df was subset to the surviving ids with them.
        if (!is.null(min_mods_frac) || !is.null(max_mods_frac)) {
          md <- filter_by_read(md,
            min_calls = NULL,
            min_frac  = min_mods_frac,
            max_frac  = max_mods_frac
          )
        }
        if (nrow(md) > 0) {
          md$sample <- labels[s]
          md$color <- colors[s]
        }
      } else {
        md$call_code <- integer(0)
      }
      md
    }
    meth_df <- finalize_meth(meth_df)
    all_meth_for_modspace[[s]] <- finalize_meth(full_meth)

    all_data[[s]] <- list(
      label = labels[s], color = colors[s], reads = packed,
      meth = meth_df, n_reads = nrow(reads), n_rows = n_rows
    )
    # Break the call counts down per modification type, one line each. A single
    # sample can carry several mods (5mC + 5hmC + 6mA) under independent
    # thresholds, and a summed "N modified marks" reads as if all of them were
    # the first mod - the counts have to say which mod they belong to. The
    # requested mods come first (the order the user typed), then any extra the
    # data carries. The ambiguous count is printed only when that class is
    # drawn (show_ambiguous), and only for the mod it belongs to.
    if (nrow(meth_df) > 0 && "call" %in% names(meth_df)) {
      mnames <- if ("mod_name" %in% names(meth_df)) {
        as.character(meth_df$mod_name)
      } else if ("mod_code" %in% names(meth_df)) {
        as.character(meth_df$mod_code)
      } else {
        rep("", nrow(meth_df))
      }
      mnames[is.na(mnames)] <- ""
      seen <- unique(mnames)
      seen <- c(intersect(mods, seen), setdiff(seen, mods))
      lines <- vapply(seen, function(m) {
        sel <- mnames == m
        mlabel <- if (nzchar(m)) paste0(m, " ") else ""
        txt <- sprintf("%d reads, %d %smodified marks, %d %scanonical marks",
                       nrow(reads),
                       sum(meth_df$call[sel] == "modified"), mlabel,
                       sum(meth_df$call[sel] == "canonical"), mlabel)
        if (show_ambiguous)
          txt <- paste0(txt, sprintf("; %d ambiguous marks",
                                     sum(meth_df$call[sel] == "ambiguous")))
        txt
      }, character(1))
      counts_msg <- paste0("  ", lines, collapse = "\n")
    } else {
      counts_msg <- sprintf("  %d reads, no modification calls", nrow(reads))
    }
    message(counts_msg)
  }

  # Multi-mod + single sample: expand mods into virtual samples so the entire
  # downstream multi-sample path (reads stacking, panel_reads black-dot/hollow
  # rendering, sample labels/boxes, smooth/coverage lines) is reused verbatim,
  # keyed by mod instead of by sample. Multi-sample input keeps the legacy
  # overlay (all mods on one backbone per sample).
  mod_lanes <- FALSE
  if (n_samples == 1L && length(all_data) == 1L) {
    ad <- all_data[[1]]
    if (!is.null(ad$meth) && "mod_name" %in% names(ad$meth) && nrow(ad$meth) > 0) {
      # Lane structure follows non-ambiguous calls only; ambiguous marks stay
      # inside their lane (drawn) without creating or reordering lanes.
      lane_src <- if ("call" %in% names(ad$meth))
        ad$meth[ad$meth$call != "ambiguous", , drop = FALSE] else ad$meth
      mods_present <- intersect(names(mod_colors), unique(lane_src$mod_name))
      if (length(mods_present) > 1L) {
        block <- ad$n_rows + 1L
        new_all <- vector("list", length(mods_present))
        for (k in seq_along(mods_present)) {
          mn <- mods_present[k]
          rd <- ad$reads
          if (nrow(rd) > 0) rd$ypos <- rd$ypos + (k - 1L) * block
          mk <- ad$meth[ad$meth$mod_name == mn, , drop = FALSE]
          if (nrow(mk) > 0) mk$sample <- mn
          new_all[[k]] <- list(
            label = mn, color = mod_colors[[mn]],
            reads = rd, meth = mk,
            n_reads = nrow(rd), n_rows = ad$n_rows
          )
        }
        all_data <- new_all
        # Mirror into all_meth_for_modspace so combined_meth (built from it)
        # carries mod-name sample labels - the smooth/coverage panels filter
        # by sample==labels[s] (now mod names) and the colour scale matches
        all_meth_for_modspace <- lapply(seq_along(mods_present), function(k) {
          mn <- mods_present[k]
          mk <- ad$meth[ad$meth$mod_name == mn, , drop = FALSE]
          if (nrow(mk) > 0) mk$sample <- mn
          mk
        })
        n_samples <- length(all_data)
        labels <- as.character(mods_present)
        colors <- mod_colors[mods_present]  # keep names so scale_color_manual matches the sample (mod) levels
        sample_order <- seq_len(n_samples)
        pack_base <- length(mods_present) * block  # reflect all mod blocks
        mod_lanes <- TRUE
        # bedMethyl-paired mode: smooth/coverage were prebuilt with the
        # original sample labels - remap to mod names so the panels' sample
        # filters and colour scales still match (mirrors the rename above).
        # Coverage is mod-agnostic, so it is duplicated per lane like the
        # per-read path duplicates it.
        if (use_bedmethyl) {
          if (!is.null(smooth_data) && nrow(smooth_data) > 0)
            smooth_data$sample <- as.character(smooth_data$mod_name)
          if (!is.null(coverage_data) && nrow(coverage_data) > 0)
            coverage_data <- do.call(rbind, lapply(mods_present, function(mn) {
              d <- coverage_data
              d$sample <- mn
              d
            }))
        }
      }
    }
  }

  total_reads <- sum(vapply(all_data, `[[`, 0L, "n_reads"))
  if (total_reads == 0L && !use_bedmethyl) {
    stop(
      sprintf(
        "No reads found in region %s:%d-%d across %d sample(s). ",
        chrom, r_start, r_end, n_samples
      ),
      "Check that the BAM file(s) are indexed and the region is correct."
    )
  }
  total_marks <- sum(vapply(all_meth_for_modspace, nrow, 0L))
  if (total_marks == 0L && !use_bedmethyl) {
    warning(
      sprintf(
        "%d read(s) in region %s:%d-%d, but no modification calls. ",
        total_reads, chrom, r_start, r_end
      ),
      "Possible causes: no MM/ML tags in BAM, all calls filtered by ",
      "thresholds, or --mods excludes all calls."
    )
  }

  total_rows <- pack_base

  combined_meth <- if (use_bedmethyl && !use_extract) {
    # bedMethyl has no per-call data; keep a valid empty frame so downstream
    # combined_meth references (raw-stat, mod-space, clipping) no-op cleanly.
    data.frame(
      id = character(0), pos = numeric(0), call = character(0),
      mod_name = character(0), probability = numeric(0),
      stringsAsFactors = FALSE)
  } else {
    do.call(rbind, all_meth_for_modspace)
  }
  if (!use_bedmethyl && (is.null(combined_meth) || nrow(combined_meth) == 0)) {
    stop(
      sprintf(
        "No modification data in region %s:%d-%d. ",
        chrom, r_start, r_end
      ),
      "Possible causes: no reads in region, all reads filtered by ",
      "thresholds (meth_thresh=", paste(meth_thresh, collapse = ","),
      ", can_thresh=", paste(can_thresh, collapse = ","),
      "), or no MM/ML tags in BAM. ",
      "Try lowering --meth-thresh or checking --mods."
    )
  }

  # min_mods_coverage (gxh 26-9-10): the threshold used to prune low-coverage positions
  # from the mod-space map / frequency track only, so the reads panel kept
  # drawing isolated single-read dots in regions the curve had already
  # discarded. Now the count is pooled across every sample in the plot
  # (ambiguous excluded - same counting as the mod-space filter) and the
  # positions are dropped from the reads panel and the statistics alike.
  if (!is.null(min_mods_coverage) && min_mods_coverage > 1 && nrow(combined_meth) > 0) {
    call_tab <- table(combined_meth$pos[combined_meth$call != "ambiguous"])
    keep_pos <- as.numeric(names(call_tab)[call_tab >= min_mods_coverage])
    if (length(keep_pos) < length(call_tab)) {
      message(sprintf("  min_mods_coverage=%d: dropped %d low-coverage position(s)",
        as.integer(min_mods_coverage), length(call_tab) - length(keep_pos)))
      combined_meth <- combined_meth[
        combined_meth$call == "ambiguous" | combined_meth$pos %in% keep_pos, , drop = FALSE]
      for (s in seq_len(n_samples)) {
        md <- all_data[[s]]$meth
        if (is.data.frame(md) && nrow(md) > 0 && "pos" %in% names(md))
          all_data[[s]]$meth <- md[
            md$call == "ambiguous" | md$pos %in% keep_pos, , drop = FALSE]
      }
    }
  }

  mod_map <- NULL
  # Preserve bedMethyl-prebuilt smooth_data (the per-call smoothing block
  # below is skipped because combined_meth is empty).
  smooth_data <- if (use_bedmethyl) smooth_data else NULL

  if (nrow(combined_meth) > 0) {
    combined_meth$mod_space <- NA_integer_
    combined_meth$orig_loc <- combined_meth$pos
  }

  # Statistics read the non-ambiguous subset only: ambiguous calls draw in
  # the reads panel but never alter mod-space layout, min_mods_coverage counting,
  # smooth fractions, mask coverage, or panel structure. The full set (with
  # ambiguous rows) feeds the reads and raw-probability panels. Derived after
  # the orig_loc/mod_space init so the subset carries those columns.
  stats_idx <- which(combined_meth$call != "ambiguous")
  stats_meth <- combined_meth[stats_idx, , drop = FALSE]

  # Detect multi-mod types for per-mod smoothed-frequency splitting
  multi_mod <- if (use_bedmethyl) multi_mod else
    (length(unique(stats_meth$mod_name)) > 1L)
  # Now that multi_mod is known: RNA keys a single-modification freq line to
  # the SAMPLE colour (it reads as the sample's aggregate curve), multi-mod
  # keeps the per-mod registry colours so a line matches its mod's marks
  # above. DNA always keys to the mod - the pre-RNA behaviour.
  if (!freq_color_by_given)
    Freq_color_by <- if (isTRUE(RNA_mode) && !multi_mod) "sample" else "mod"
  # Mod-lane mode already expanded mods into virtual samples, so the per-mod
  # dimension is now the sample dimension - force the single-mod code path so
  # reads/smooth/coverage reuse the multi-sample rendering verbatim (black
  # dots, hollow canonical, per-block stacking) instead of the mod overlay.
  if (mod_lanes) multi_mod <- FALSE

  # Window length shared by the smooth curve AND the freq/coverage tracks.
  # Must sit BEFORE both the freq block and the smooth block: the smooth
  # lapply closes over `sw_size`, and an earlier placement below that block
  # made the DNA path die with `object 'sw_size' not found` (the RNA path
  # skips the smooth block, which masked it).
  sw_size <- NULL
  if (nrow(stats_meth) > 0) {
    # mod_map may still be NULL here (the smooth block builds it); fall back
    # to the site count so the smooth path gets its window either way.
    n_sites <- if (!is.null(mod_map) && nrow(mod_map) > 0) nrow(mod_map) else
      length(unique(stats_meth$pos))
    w <- if (is.null(smooth_window_size)) {
      auto_smooth_window_size(n_sites)
    } else {
      as.integer(smooth_window_size)
    }
    if (w %% 2 != 0) w <- w + 1
    sw_size <- w
  }

  # Frequency-panel aggregation: the SAME mod-space map the smooth panel
  # builds (shared ranks - the fan and every x_mod below agree with it), fed
  # by combined_meth. The smooth block owns its map (only when it runs), so
  # the freq block builds its own when the smooth panel is off. No mask
  # smooth-upstream-of-agg: freq sites with < Freq_mincalls backing calls are
  # simply dropped (NA sites break geom_line and draw nothing) - sparse RNA
  # sites otherwise read as 0/1 noise.
  freq_rows <- data.frame()
  if (Show_mod_freq && nrow(stats_meth) > 0 && !use_bedmethyl) {
    if (is.null(mod_map) || nrow(mod_map) == 0L) {
      mod_positions <- sort(unique(stats_meth$pos))
      mod_map <- build_mod_space_map(mod_positions)
      if (min_mods_coverage > 0 && nrow(mod_map) > 0) {
        ms <- mod_space_assign_cpp(stats_meth$pos, as.integer(min_mods_coverage))
        mod_map <- data.frame(
          genomic_pos = ms$unique_positions,
          mod_space_pos = ms$mod_space_positions,
          stringsAsFactors = FALSE
        )
        combined_meth$mod_space[stats_idx] <- ms$per_call_mod_space
      } else {
        combined_meth$mod_space[stats_idx] <- mod_map$mod_space_pos[
          match(stats_meth$pos, mod_map$genomic_pos)]
      }
    }
    # stats_meth was copied BEFORE combined_meth$mod_space was initialised, and
    # the assignment above writes the per-call ranks into combined_meth only -
    # refresh the subset or fm filters an all-NA column and the panel never
    # draws (the smooth block's later refresh runs after this block, too late).
    stats_meth$mod_space <- combined_meth$mod_space[stats_idx]
    fm <- stats_meth[!is.na(stats_meth$mod_space) & stats_meth$mod_space > 0, , drop = FALSE]
    if (nrow(fm) > 0) {
      fm$is_mod <- as.integer(fm$call == "modified")
      # Two scalar aggregates + merge: a FUN returning c(n, k) makes
      # aggregate() fold the column into an n×2 MATRIX whose `[[i]]` reads
      # single column-major elements instead of per-group slices - every
      # n/k came back NA and the panel silently drew nothing.
      agg_n <- aggregate(
        cbind(n = rep(1L, nrow(fm))) ~ sample + mod_name + mod_space,
        data = fm, FUN = sum)
      agg_k <- aggregate(
        cbind(k = is_mod) ~ sample + mod_name + mod_space,
        data = fm, FUN = sum)
      agg <- merge(agg_n, agg_k,
                   by = c("sample", "mod_name", "mod_space"))
      keep <- if (is.null(Freq_mincalls) || Freq_mincalls <= 0) {
        rep(TRUE, nrow(agg))
      } else {
        agg$n >= Freq_mincalls
      }
      agg <- agg[keep, , drop = FALSE]
      if (nrow(agg) > 0) {
        freq_rows <- data.frame(
          genomic_pos = mod_map$genomic_pos[
            match(as.integer(agg$mod_space), mod_map$mod_space_pos)],
          meth_frac = agg$k / agg$n,
          sample = as.character(agg$sample),
          mod_name = as.character(agg$mod_name),
          stringsAsFactors = FALSE, row.names = NULL)
        # RNA comparison figure (gxh req 26-10-4): one track per (sample,
        # mod) PAIR - the aggregate above is keyed by sample + mod_name +
        # mod_space, so both keys already ride every row and the panel can
        # stack tracks by the pair. The DNA aggregate keeps its shape.
        freq_rows <- freq_rows[order(freq_rows$sample, freq_rows$mod_name,
                                     freq_rows$genomic_pos), , drop = FALSE]
      }
    }
  }

  if (nrow(stats_meth) > 0 && show_meth_smooth) {
    if (is.null(mod_map) || nrow(mod_map) == 0L) {
      mod_positions <- sort(unique(stats_meth$pos))
      mod_map <- build_mod_space_map(mod_positions)

      # Filter by min_mods_coverage - now using C for counting+filter+rank
      if (min_mods_coverage > 0 && nrow(mod_map) > 0) {
        ms <- mod_space_assign_cpp(stats_meth$pos, as.integer(min_mods_coverage))
        mod_map <- data.frame(
          genomic_pos = ms$unique_positions,
          mod_space_pos = ms$mod_space_positions,
          stringsAsFactors = FALSE
        )
        combined_meth$mod_space[stats_idx] <- ms$per_call_mod_space
      } else if (!is.null(mod_map) && nrow(mod_map) > 0) {
        # Map each meth call to mod-space
        combined_meth$mod_space[stats_idx] <- mod_map$mod_space_pos[
          match(stats_meth$pos, mod_map$genomic_pos)
        ]
      }
    }

    # The smoothing window is counted in called sites - that is the unit
    # auto_smooth_window_size() (and smooth_window_size) is expressed in - so
    # the stats subset carries the mod-space coordinate and the window centres
    # come back in mod-space, mapped to genomic positions for the panels below.
    if (!is.null(mod_map) && nrow(mod_map) > 0)
      stats_meth$mod_space <- combined_meth$mod_space[stats_idx]

    # Smoothing runs after mod-space assignment (either path above). Paired
    # bedMethyl+extract keeps the bedMethyl aggregate smooth track - the
    # recompute below would replace it with a threshold-dependent per-read
    # curve. The mod-space map above still gets built (link panel needs it).
    if (!is.null(mod_map) && nrow(mod_map) > 0 &&
        !is.null(combined_meth$mod_space) &&
        !(use_bedmethyl && use_extract)) {
      # Calculate smoothed meth fraction per sample. The stack is a
      # per-site sliding window (width 2, which over integer
      # mod-space ranks selects that site and its neighbour) followed by ONE
      # hanning convolution of `smooth_window_size`.
      # Feeding the window size to BOTH steps double-smoothed the curve, and
      # rescaling the auto window by call density instead collapsed it to 2 on
      # a dense CpG track - where `smooth_np()` then returns its input
      # untouched, so the panel drew raw per-site values (a jagged curve).
      slide_w <- 2L

      # Window centres are mod-space positions; every panel draws genomic x.
      center_genomic <- function(sm) {
        mod_map$genomic_pos[match(as.integer(names(sm)),
                                  mod_map$mod_space_pos)]
      }

      # Per-mod smoothing split
      all_mod_names <- unique(stats_meth$mod_name)

      smooth_list <- list()
      if (multi_mod) {
        for (mn in all_mod_names) {
          cm_mod <- stats_meth[stats_meth$mod_name == mn, ]
          mod_col <- mod_color(mn)
          for (s in seq_len(n_samples)) {
            sm <- slide_window(cm_mod, labels[s],
              width = slide_w, step = 1L,
              loc_col = "mod_space"
            )
            if (length(sm) > 0) {
              smooth_list[[length(smooth_list) + 1]] <- data.frame(
                genomic_pos = center_genomic(sm),
                meth_frac = as.numeric(sm),
                sample = labels[s],
                color = mod_col,
                mod_name = mn,
                stringsAsFactors = FALSE, row.names = NULL
              )
            }
          }
        }
      } else {
        for (s in seq_len(n_samples)) {
          sm <- slide_window(stats_meth, labels[s],
            width = slide_w, step = 1L,
            loc_col = "mod_space"
          )
          if (length(sm) > 0) {
            smooth_list[[length(smooth_list) + 1]] <- data.frame(
              genomic_pos = center_genomic(sm),
              meth_frac = as.numeric(sm),
              sample = labels[s],
              color = colors[s],
              stringsAsFactors = FALSE, row.names = NULL
            )
          }
        }
      }
      if (length(smooth_list) > 0) {
        smooth_data <- do.call(rbind, smooth_list)

        # Split key: either "sample" or c("sample","mod_name") for multi-mod
        split_cols <- if (multi_mod) c("sample", "mod_name") else "sample"

        # Split once into per-group lists; smooth, mask, and recombine in one
        # pass instead of split/rbind three separate times over the frame
        sd_split <- split(smooth_data, smooth_data[, split_cols], drop = TRUE)
        cm_split <- NULL
        if (!nomask && mask_cutoff > 1)
          cm_split <- split(stats_meth, stats_meth[, split_cols], drop = TRUE)

        sd_split <- lapply(names(sd_split), function(key) {
          sd <- sd_split[[key]]
          if (sw_size >= 3 && sw_size < nrow(mod_map) && nrow(sd) >= 2)
            sd$meth_frac <- smooth_np(sd$meth_frac, sw_size, smooth_func)
          if (!is.null(cm_split)) {
            cm <- cm_split[[key]]
            if (!is.null(cm) && nrow(cm) > 0) {
              pos_counts <- table(cm$orig_loc)
              pos_cov <- as.numeric(pos_counts[as.character(sd$genomic_pos)])
              sd$meth_frac[pos_cov < mask_cutoff] <- NA_real_
            }
          }
          # Sample after convolution so step changes point density, not the
          # genomic/site span of the smoothing kernel.
          sd <- sd[seq.int(1L, nrow(sd), by = smooth_window_step), , drop = FALSE]
          sd
        })
        smooth_data <- do.call(rbind, unname(sd_split))
        if (!is.null(max_mask_frac) && max_mask_frac < 1) {
          # tapply over the precomputed character key always returns a named
          # vector (multi-column factors yield an unnamed matrix, which
          # silently dropped every group and emptied the panel)
          group_key <- do.call(paste, c(smooth_data[, split_cols, drop = FALSE], sep = "|"))
          masked <- tapply(smooth_data$meth_frac, group_key,
                           function(x) sum(is.na(x)) / length(x))
          keep_groups <- names(masked)[masked <= max_mask_frac]
          smooth_data <- smooth_data[group_key %in% keep_groups, , drop = FALSE]
        }
        smooth_data <- smooth_data[!is.na(smooth_data$meth_frac), , drop = FALSE]
      }

      # Phasediff data: per HP-pair difference of
      # the SMOOTHED curves. The expansion suffixes each group's label with
      # its phase name, so grouping on the stripped label pairs HP1/HP2 rows
      # of one sample; their genomic_pos columns share the same mod-space
      # sites. (gxh 26-9-30)
      if (show_phasediff && isTRUE(phased) && !is.null(smooth_data) &&
          nrow(smooth_data) > 0 && !multi_mod) {
        base_of <- function(lb) sub("_([^_]*)$", "", lb)
        pd_rows <- list()
        for (bg in unique(base_of(smooth_data$sample))) {
          mem <- smooth_data[base_of(smooth_data$sample) == bg, , drop = FALSE]
          hp_members <- split(mem, mem$sample)
          hp_keys <- names(hp_members)
          hp_nums <- vapply(hp_keys, function(k) {
            sfx <- strsplit(k, "_")[[1]]
            sfx <- sfx[length(sfx)]
            key <- names(hp_label_map)[vapply(hp_label_map,
              function(v) identical(v, sfx), logical(1))]
            key <- if (length(key) >= 1L) key[1] else sfx
            hp_num <- suppressWarnings(as.integer(sub("^HP", "", key)))
            if (is.na(hp_num)) NA_integer_ else hp_num
          }, integer(1))
          lo <- which(hp_nums == 1L)
          hi <- which(hp_nums == 2L)
          if (length(lo) == 0L || length(hi) == 0L) next
          # Every HP1 x HP2 combination (one real sample yields one pair)
          for (ilo in lo) for (ihi in hi) {
            a <- hp_members[[ilo]]
            b <- hp_members[[ihi]]
            mi <- match(a$genomic_pos, b$genomic_pos)
            keep <- !is.na(mi)
            if (sum(keep) < 2L) next
            a <- a[keep, , drop = FALSE]
            b <- b[mi[keep], , drop = FALSE]
            pd_rows[[length(pd_rows) + 1L]] <- data.frame(
              genomic_pos = a$genomic_pos,
              meth_diff   = abs(a$meth_frac - b$meth_frac),
              sample      = bg,
              # The difference carries the pair's sample
              # colour; the base name is not in the expanded labels, so
              # carry it here.
              sample_color = colors[match(names(hp_members)[ilo], labels)],
              stringsAsFactors = FALSE, row.names = NULL)
          }
        }
        if (length(pd_rows) > 0) diff_data <- do.call(rbind, pd_rows)
      }

    }
  }

  if (!is.null(meth_smooth_csv) && !is.null(smooth_data) && nrow(smooth_data) > 0) {
    csv_path <- if (identical(meth_smooth_csv, "auto")) {
      paste0("ggmod_smoothed_", chrom, "_", r_start, "_", r_end, ".csv")
    } else {
      meth_smooth_csv
    }
    write.csv(smooth_data, csv_path, row.names = FALSE)
    message("Smoothed data written to: ", csv_path)
  }

  gene_model <- NULL

  # RNA exon regions are pre-loaded above (before the per-read loop).

  if (show_gene_panel) {
    if (!is.null(gtf_file)) {
      gene_model <- load_gtf_genes(gtf_file, chrom, r_start, r_end, gene_show,
        transcript_style = transcript_style,
        transcript_show = transcript_show, gene_biotype = gene_biotype,
        exclude_genes = exclude_genes)
    } else {
      # Auto-find GTF in current directory
      auto_gtf <- list.files(".",
        pattern = "\\.gtf\\.gz$|\\.gtf$",
        recursive = FALSE, full.names = TRUE
      )
      if (length(auto_gtf) > 0) {
        message("Auto-detected GTF: ", auto_gtf[1])
        gene_model <- load_gtf_genes(auto_gtf[1], chrom, r_start, r_end, gene_show,
          transcript_style = transcript_style,
          transcript_show = transcript_show, gene_biotype = gene_biotype,
          exclude_genes = exclude_genes)
      }
    }
    # Clip genes to the viewed window so structures and labels don't stick
    # out past the panel edges (the locus coord uses clip = "off" for labels;
    # plot_bigwig already clips this way). Also filters later via
    # clip_panels_to_xlim when x_limits zooms in.
    gene_model <- clip_genes_to_view(gene_model, r_start, r_end)
  }

  # RNA exon focus (gxh req 26-10-4): with a GTF available, the coverage and
  # frequency tracks are computed over EXON sequence only - the coverage
  # query window becomes the exon union clipped to the region, and sites/
  # bins outside every exon are dropped, so an intron reads as empty track
  # instead of baseline noise. Without a GTF (or when no exon overlaps the
  # window) the full region stays - a warning says so.
  exons_df <- NULL
  if (isTRUE(RNA_mode) && !use_bedmethyl) {
    rna_gtf_track <- if (!is.null(gtf_file)) gtf_file else
      if (exists("auto_gtf", inherits = FALSE) && length(auto_gtf) > 0)
        auto_gtf[1] else NULL
    if (!is.null(rna_gtf_track) && file.exists(rna_gtf_track)) {
      message("RNA_mode: focusing frequency/coverage tracks on exons (",
              basename(rna_gtf_track), ")")
      exons_df <- load_exon_regions(rna_gtf_track, chroms = chrom)
    }
  }

  bed_data <- NULL
  if (!is.null(bed_file)) {
    bed_data <- read_bed_annotations(bed_file, chrom, r_start, r_end)
    if (nrow(bed_data) > 0) {
      bed_data <- pack_bed_annotations(bed_data, r_start)
    }
  }

  hilites <- parse_locus_highlights(
    highlight_regions = highlight_regions, highlight_color = highlight_color,
    chrom = chrom, r_start = r_start, r_end = r_end
  )

  # RNA exon focus (gxh req 26-10-4): with a GTF available the coverage and
  # frequency tracks are computed over EXON sequence only - the query region
  # is the exon union clipped to the window (RNA displays don't spend track
  # height on introns). Depth and sites outside every exon are dropped, so a
  # big intron reads as empty track rather than as baseline noise. Without a
  # GTF (or with no exons overlapping the window) the full region stays.
  exons_ci <- NULL
  if (!is.null(exons_df) && nrow(exons_df) > 0) {
    ov <- exons_df$end > r_start & exons_df$start < r_end
    if (any(ov)) {
      exons_ci <- IRanges::reduce(IRanges(
        start = pmax(exons_df$start[ov] + 1L, r_start),
        end = pmin(exons_df$end[ov], r_end)))
    } else {
      warning("RNA_mode: no exons overlap ", chrom, ":", r_start, "-", r_end,
              " in the GTF - frequency/coverage tracks keep the full region",
              call. = FALSE)
    }
  }
  if (!use_bedmethyl) {
    coverage_data <- NULL
    # Coverage band switch: DNA opts in via `show_coverage`; the RNA figure
    # draws it by default and `RNA_coverage` governs it (`show_coverage = TRUE`
    # still forces it on). The frequency panel no longer drags coverage in -
    # it used to, which is why `show_coverage` seemed to do nothing in RNA.
    cov_wanted <- show_coverage || !is.null(coverage_bams) ||
      (isTRUE(RNA_mode) && isTRUE(RNA_coverage))
    if (cov_wanted && show_mod_align) {
      cover_bams <- if (!is.null(coverage_bams)) coverage_bams else bam_paths
      if (length(cover_bams) > 0) {
        # Depth is sampled at the mod-space SITES and convolved with the same
        # window as the smooth curve: the coverage track is a pileup
        # over the coordinates the curve is drawn on
        # followed by the same hanning convolution, which is why the two
        # panels carry the same features. A per-region bin average cannot line
        # up with the site curve.
        site_pos <- if (!is.null(mod_map) && nrow(mod_map) > 0)
          sort(unique(as.numeric(mod_map$genomic_pos))) else NULL
        # Scan the DRAWN window, not the exon union (gxh 27-11): the panel
        # lays its bars out on (frame span)/coverage_nbins, so a grid built
        # over the narrower exon-union span packed several depth samples into
        # one panel bin - only the tallest survived and a narrow exon drew as
        # a single bar. Exonic bins are still the only ones KEPT (below), so
        # the exon-focus behaviour is unchanged.
        cov_rng <- c(r_start, r_end)
        # BAR style samples the COVERAGE GRID (gxh 26-10-11): the comb must
        # stand on every bin of the exons (no coverage = 0 = no bar), not
        # only under mod sites - site-sampled depth clustered the bars at
        # the DRACH positions and left exon stretches unpainted. RNA LINE
        # style samples the same grid: RNA figures keep genomic x (no
        # mod-space bridge), and site-sampled depth drew a plateau across
        # every gap between two mod sites instead of a solid depth block.
        # DNA LINE keeps the site positions so the envelope mirrors the
        # smooth curve in mod space.
        grid_pos <- if (coverage_style == "bar" || isTRUE(RNA_mode)) {
          gbw <- (cov_rng[2] - cov_rng[1]) / max(1L, coverage_nbins)
          cov_rng[1] + (seq_len(max(1L, coverage_nbins)) - 0.5) * gbw
        } else site_pos
        cov_list <- list()
        for (ci in seq_along(cover_bams)) {
          # extract input: no BAM to scan - derive coverage from read spans
          if (is.null(coverage_bams) && use_extract) {
            message("Computing coverage from extract reads: ", labels[ci])
            cdat <- extract_coverage(all_data[[ci]]$reads,
              cov_rng[1], cov_rng[2], n_bins = coverage_nbins, positions = grid_pos,
              log = coverage_ylim_log)
          } else {
            message("Computing coverage from: ", cover_bams[ci])
            cdat <- calculate_bam_coverage(
              cover_bams[ci], chrom, cov_rng[1], cov_rng[2],
              n_bins = coverage_nbins, positions = grid_pos,
              log = coverage_ylim_log,
              # Same alignment classes as the reads panel, so the depth lanes
              # describe the reads drawn above them (not the stacked secondary
              # alignments - they used to add ~200x of hidden depth).
              read_flags = read_flags
            )
          }
          if (!is.null(exons_ci) && nrow(cdat) > 0) {
            keep_i <- IRanges::overlapsAny(
              IRanges::IRanges(cdat$pos, cdat$pos), exons_ci)
            if (coverage_style == "line" && !is.null(grid_pos)) {
              # The LINE envelope must BREAK at the exon edges. Dropping the
              # intronic rows leaves geom_line() to connect the two exons with
              # a straight segment, which reads as a plateau of depth across
              # the intron (the reviewer compared that with a browser and saw
              # coverage "in the wrong place"). NA rows keep the grid spacing
              # and punch a hole in the stroke instead.
              keep_count <- rep(NA_real_, length(grid_pos))
              keep_count[match(cdat$pos, grid_pos)] <- cdat$count
              keep_count[!keep_i] <- NA_real_
              cdat <- data.frame(pos = grid_pos, count = keep_count,
                                 stringsAsFactors = FALSE)
            } else {
              cdat <- cdat[keep_i, , drop = FALSE]
            }
          }
          if (is.null(cdat)) next
          # Site-level hanning serves the LINE style only (gxh 26-10-11): the
          # envelope mirrors the smooth curve's window; bar style reports RAW
          # per-site depth - smoothing would flatten every bar to the same
          # height and lie about the coverage.
          # The wide smooth-curve window is a DNA-only convenience (the
          # envelope then mirrors the methylation curve on the same sites).
          # RNA line coverage samples the grid instead, so a window sized in
          # hundreds of bases flattened every exon into its neighbouring
          # intron; there the panel's own bin-level `coverage_smooth` applies.
          if (coverage_style == "line" && !isTRUE(RNA_mode) && !is.null(site_pos) &&
              !is.null(sw_size) && sw_size >= 3L && nrow(cdat) >= sw_size)
            cdat$count <- smooth_np(cdat$count, sw_size, smooth_func)
          cdat$sample <- if (identical(cover_bams, bam_paths) && ci <= n_samples) {
            labels[ci]
          } else {
            sub("\\.[Bb][Aa][Mm]$", "", basename(cover_bams[ci]))
          }
          cov_list[[length(cov_list) + 1L]] <- cdat
        }
        if (length(cov_list) > 0) coverage_data <- do.call(rbind, cov_list)
      }
    }
  } else {
    # bedMethyl has no reads for a coverage track; a calculate_bam_coverage
    # call over the sample BAM would still find reads and silently draw a
    # track inconsistent with the aggregate (gxh 26-9-25). The freq panel
    # needs per-read calls for the same reason.
    if (!is.null(coverage_bams)) {
      warning("coverage_bams ignored: bedMethyl input has no reads for a ",
              "coverage track", call. = FALSE)
    }
    if (show_coverage || Show_mod_freq) {
      warning("show_coverage/Show_mod_freq need per-read input; bedMethyl ",
              "is a per-position aggregate with no read count", call. = FALSE)
    }
    show_coverage <- FALSE
    Show_mod_freq <- FALSE
    coverage_data <- NULL   # bedMethyl coverage is opt-in (off by default)
  }

  # Panel ratios (gene, reads, mod_link, raw_stat, smoothed, freq, coverage,
  # phasediff)
  # Dynamically scaled to actual data density
  n_read_rows <- total_rows
  n_genes_shown <- if (!is.null(gene_model) && show_gene_panel) length(gene_model) else 0L
  # Rows in the gene panel: 1 per gene (collapse) or 1 per transcript (expand).
  # Drives the gene-panel height so multi-transcript genes get enough room.
  if (n_genes_shown > 0 && identical(transcript_style, "expand") &&
      !is.null(gene_model[[1]]$transcripts)) {
    n_gene_rows <- sum(vapply(gene_model, function(gm) {
      length(gm$transcripts)
    }, integer(1)))
  } else {
    n_gene_rows <- n_genes_shown
  }
  # A BED annotation track shares the gene panel; with no genes it still needs
  # a (small) panel of its own, otherwise the annotations silently vanish.
  bed_only <- n_genes_shown == 0L && !is.null(bed_data) && nrow(bed_data) > 0

  ratios <- rep(0, 8)
  ratios[1] <- if (n_gene_rows > 0) min(max(0.6, n_gene_rows * 0.5), 6) else 0
  ratios[2] <- if (show_mod_align) min(max(4, n_read_rows * 0.08), 30) else 0
  ratios[3] <- if (show_mod_link) 0.8 else 0
  # Raw-probability band: the per-read probabilities sit in two clusters
  # (called ~1.0 / uncalled ~0.2), so a tall band was mostly blank white in the
  # middle (gxh 26-9-14); 1.0 unit keeps both clusters apart without the gap.
  ratios[4] <- if (show_mod_prob) 0.8 else 0
  ratios[5] <- if (show_meth_smooth) max(3, n_samples * 0.8) else 0
  # Frequency peak panel: mirrors the smooth panel's height in DNA figures;
  # in RNA figures (smooth off, freq on) it IS the aggregate band. The 3-unit
  # floor made each per-sample track a thin sliver once the band split into
  # (sample, mod) lanes (gxh 26-10-5); 1.2 units per lane was still cramped
  # once four lanes stacked (2 samples x 2 mods) - the reviewer asked for
  # roughly half again (gxh 26-10-4), so ~1.8 units per track with the
  # 4-unit floor for a lone track.
  ratios[6] <- if (Show_mod_freq) {
    if (ratios[5] > 0) ratios[5] else {
      # RNA stacks one lane per (sample, mod) pair - the band is empty air
      # until it counts those lanes, not just the samples (2x2 used to get
      # a 2-lane budget: every lane half-height).
      n_lanes <- if (isTRUE(RNA_mode) && nrow(freq_rows) > 0)
        length(unique(paste(freq_rows$sample, freq_rows$mod_name))) else
        length(labels)
      # 2.7 units per lane, 6-unit floor (gxh 26-10-11): the reviewer asked
      # the bottom tracks ~50% taller - the 1.8-unit lanes read as strips
      # next to the reads band.
      max(6, ceiling(n_lanes * 2.7))
    }
  } else 0
  # Coverage default = the smooth panel's height (gxh 26-9-25): the 2-unit
  # band read as a squeezed afterthought under its neighbours and the
  # 5-value panel_ratios vector was the only way to even them out. Without a
  # smooth panel to mirror, scale with the per-sample tracks like the freq
  # band (the RNA figure's coverage band splits into one track per sample -
  # a fixed 3-unit floor gave each lane under half a unit), floor 4; the
  # 1.8-unit per-lane pitch matches the freq band's (gxh 26-10-4).
  ratios[7] <- if (!is.null(coverage_data)) {
    mirror <- max(ratios[5], ratios[6])
    if (mirror > 0) mirror else
      # Same 2.7-unit pitch as the freq band (gxh 26-10-11).
      max(6, ceiling(length(labels) * 2.7))
  } else 0
  # Phasediff panel: the HP1-vs-HP2 difference
  # curve hangs BELOW the smooth panel with a full
  # ratio unit, so the default mirrors the smooth band (half height
  # read as a stub next to the panel it diffs from).
  ratios[8] <- if (show_phasediff && show_meth_smooth) ratios[5] else 0
  # Variants band (27-11 PDF): a thin strip directly above the reads panel
  # holding the shared-VCF markers - single row unphased, HP1/HP2 two rows
  # phased. Off unless a shared VCF actually contributed in-window variants.
  ratios[9] <- if (has_variant_strip) 1.1 else 0
  # Apply user panel_ratios only when explicitly set and enough values provided
  if (!is.null(panel_ratios) && length(panel_ratios) >= sum(ratios > 0)) {
    if (length(panel_ratios) > sum(ratios > 0)) {
      # Surplus values used to be consumed silently slot by slot - with the
      # gene panel hidden (no GTF/bed) an 8-value vector shifted every
      # downstream panel by one (reads got the gene slot's height) and the
      # figure read as a layout bug (gxh 26-10-3). Apply the shown count in
      # shown order and say which panels matched.
      shown <- c("gene", "reads", "mod-link", "raw-prob", "smooth",
                 "freq", "coverage", "phasediff", "variants")[ratios > 0]
      warning("panel_ratios has ", length(panel_ratios), " values but only ",
              sum(ratios > 0), " panels are shown (", paste(shown, collapse = ", "),
              "); applying the first ", sum(ratios > 0), " in shown order. ",
              "A hidden gene panel (no gtf_file/bed_file) shrinks the count.",
              call. = FALSE)
    }
    ri <- 1
    for (i in seq_along(ratios)) {
      if (ratios[i] > 0) {
        ratios[i] <- panel_ratios[ri]
        ri <- ri + 1
      }
    }
  } else if (!is.null(panel_ratios)) {
    # A matched-length vector that still does nothing reads as a bug; say why.
    warning("panel_ratios needs at least ", sum(ratios > 0),
            " values for the panels shown (got ", length(panel_ratios),
            "); keeping data-driven defaults.")
  }

  # Smooth-curve panels flatten visually as thin ribbons (gxh 26-9-10: the
  # frequency band rendered visibly shallower than the requested ratio).
  # Doubling the shown values keeps every requested proportion, at twice the
  # absolute height per unit; user-supplied vectors already reflect the true
  # proportions and pass through untouched.
  if (is.null(panel_ratios)) ratios <- ratios * 2

  # Physical height per ratio unit. Declared before the gene-headroom block,
  # which is its first consumer.
  unit_h <- 0.25

  # Label headroom: gene-name labels have a fixed physical size (mm) while
  # transcript rows scale with the panel, so dense gene panels otherwise draw
  # the top row hard against the panel border with its label overlapping both.
  # Reserve the label height (in panel units) above the rows and ensure the
  # panel is tall enough for headroom + at least ~0.1in per row.
  gene_headroom <- 0
  if (bed_only) {
    ratios[1] <- if (ratios[1] > 0) ratios[1] else 0.6
    n_gene_rows <- max(n_gene_rows, 1L)
  }
  if (ratios[1] > 0) {
    label_sz <- gene_label_size %||% 2.2   # headroom follows the requested size
    n_active <- sum(ratios > 0)
    prov_total <- sum(ratios[ratios > 0]) * unit_h + 0.06 * (n_active - 1) + 0.4
    in_per_unit <- max(3, prov_total + 0.5) / prov_total
    gene_headroom <- min((label_sz / 25.4) * 1.6 * in_per_unit,
                         ratios[1] * unit_h * 0.4)
    if (is.null(panel_ratios)) {
      need <- gene_headroom + n_gene_rows * (0.10 * in_per_unit)
      if (need > ratios[1] * unit_h)
        ratios[1] <- min(need / unit_h, 8)
    }
  }

  # Auto gene-label size and UTR height from the gene panel's physical row
  # height (final ratios): labels are fixed-mm text over data-scaled rows -
  # taller than their row they stack onto the label above (floor 1.2mm); UTR
  # rects below ~0.3mm read as hairlines, so the ratio rises toward CDS
  # height, for cramped rows.
  gene_lbl_auto <- 2.2
  utr_eff_locus <- utr_height_ratio
  if (ratios[1] > 0 && n_gene_rows > 0) {
    gene_row_in <- (ratios[1] * unit_h / n_gene_rows) * in_per_unit
    gene_lbl_auto <- min(max(gene_row_in * 25.4 * 0.9, 1.2), 2.2)
    utr_mm <- gene_row_in * 25.4 * exon_height * utr_height_ratio
    if (utr_mm < 0.3)
      utr_eff_locus <- min(1, 0.3 / (gene_row_in * 25.4 * exon_height))
  }

  unit_h <- 0.25
  active_panels <- which(ratios > 0)
  n_active <- length(active_panels)

  if (n_active == 0) {
    # Fallback: at least show reads
    ratios[2] <- 6
    ratios[5] <- 3
    active_panels <- c(2, 5)
    n_active <- 2
  }

  # Panel height computation (unit_h = 0.25)
  gene_h <- ratios[1] * unit_h
  reads_h_raw <- ratios[2] * unit_h
  modlink_h <- ratios[3] * unit_h
  rawstat_h <- ratios[4] * unit_h
  smoothed_h <- ratios[5] * unit_h
  freq_h <- ratios[6] * unit_h
  coverage_h <- ratios[7] * unit_h
  phasediff_h <- ratios[8] * unit_h
  variants_h <- ratios[9] * unit_h

  # Read panel: adjust row height with internal padding
  reads_pad <- reads_h_raw * 0.04
  row_h <- reads_h_raw * 0.92 / max(total_rows, 1)
  reads_h <- reads_h_raw
  # Wider inter-band gaps (gxh 26-10-11): with the bottom tracks grown, the
  # old 0.06in channels read as one glued block; 0.1in gives each band air.
  GAP <- 0.1

  # Build y-offsets
  y_offsets <- numeric(9)
  current_y <- 0
  # Bottom-up: coverage, phasediff, freq, smoothed, raw, modlink, reads,
  # variants, gene - coverage at the very bottom (gxh 26-9-10), the variants
  # strip just above the reads band it annotates, genes at the top.
  for (i in c(7, 8, 6, 5, 4, 3, 2, 9, 1)) { # bottom-up
    if (ratios[i] > 0) {
      if (i == 2) {
        y_offsets[i] <- current_y
        current_y <- current_y + reads_h + GAP
      } else {
        y_offsets[i] <- current_y
        current_y <- current_y + ratios[i] * unit_h + GAP
      }
    }
  }
  total_h <- current_y + 0.4

  y_reads_base <- y_offsets[2]
  # Pack order (sample 1 at the BOTTOM) is deliberate: the 26-9-30 round
  # mirrored the blocks so the first sample read top-down, but the reviewer
  # found the empty strip it left under the last block uglier than the old
  # bottom-up stack and asked for the revert (gxh 26-10-3) - pack order it
  # is, sample 1 at the bottom, HP2 above HP1.
  for (s in seq_len(n_samples)) {
    rd <- all_data[[s]]$reads
    if (nrow(rd) > 0) {
      all_data[[s]]$reads$yplot <- y_reads_base + reads_pad + rd$ypos * row_h
    }
    if (nrow(all_data[[s]]$meth) > 0) {
      all_data[[s]]$meth$yplot <- all_data[[s]]$reads$yplot[
        match(all_data[[s]]$meth$id, all_data[[s]]$reads$id)
      ]
    }
  }

  y_smooth_base <- y_offsets[5]
  y_freq_base <- y_offsets[6]
  y_diff_base <- y_offsets[8]
  y_variants_base <- y_offsets[9]

  # Frequency-panel scaling: fixed 0-1 axis (the panel IS a fraction); the
  # user's ylim stretches it exactly like the smooth panel's window.
  # Band-level ladder window: Freq_ylim is the knob; NULL keeps the old
  # behaviour of following the smooth band's meth_ylim window, else fixed 0-1.
  fwin <- Freq_ylim %||% ylim
  freq_lo <- if (!is.null(fwin) && length(fwin) >= 1L && is.finite(fwin[1]))
    fwin[1] else 0
  freq_hi <- if (!is.null(fwin) && length(fwin) >= 2L && is.finite(fwin[2]))
    fwin[2] else 1
  if (!is.finite(freq_hi) || freq_hi <= freq_lo) freq_hi <- freq_lo + 1
  if (nrow(freq_rows) > 0) {
    freq_rows$yplot <- y_freq_base +
      pmin(freq_hi, pmax(freq_lo, freq_rows$meth_frac) - freq_lo) /
      (freq_hi - freq_lo) * freq_h
  }

  # Heat-strip fill window (gxh 26-11-29): NULL auto-scales to the drawn
  # data - RNA m6A fractions sit below ~0.15, so the old fixed c(0, 1) read
  # every tile as one flat pale colour no matter the range knob. The ceiling
  # rounds up at 0.05 granularity (floored at 0.05) like plot_bigwig's
  # 0-to-data-max ylim convention; an explicit Freq_ht_range still wins.
  if (is.null(Freq_ht_range) && nrow(freq_rows) > 0) {
    # Robust ceiling: the 90th-percentile site level. The plain max is set by
    # whichever bin holds one strong site and re-flattens the whole strip,
    # and p95 still landed wide of the goldilocks window on the HG002/UHRR
    # chr12 loci (p95=0.167 -> c(0,0.2) read flat; p90=0.105 -> c(0,0.15)
    # grades, gxh 26-11-29); squish pins the outliers to the ends.
    ht_p <- as.numeric(quantile(freq_rows$meth_frac, probs = 0.90,
                                na.rm = TRUE, names = FALSE))
    if (is.finite(ht_p) && ht_p > 0)
      Freq_ht_range <- c(0, max(0.05, ceiling(ht_p * 20) / 20))
  }
  Freq_ht_range <- Freq_ht_range %||% c(0, 1)

  # Frequency-axis bounds: ylim = c(min, max) is authoritative (like
  # plot_bigwig); NULL means 0 to the data maximum. A negative lower bound
  # just buys headroom below the 0 line. Data outside the range is clamped
  # flat (the coord keeps clip = "off" for in-margin labels, same as bigwig).
  y_lo <- if (is.null(ylim)) 0 else ylim[1]
  smax <- if (is.null(ylim)) 1 else ylim[2]
  if (!is.null(smooth_data) && nrow(smooth_data) > 0) {
    smax <- if (is.null(ylim)) max(smooth_data$meth_frac, na.rm = TRUE) else ylim[2]
    if (is.na(smax) || smax <= y_lo) smax <- y_lo + 1
    smooth_data$meth_frac <- pmax(y_lo, pmin(smax, smooth_data$meth_frac))
    if (!show_meth_heatmap) {
      smooth_data$yplot <- y_smooth_base +
        (smooth_data$meth_frac - y_lo) / (smax - y_lo) * smoothed_h
    }
  }
  if (is.na(smax) || smax <= y_lo) smax <- y_lo + 1
  # Axis ticks span the FULL visible window inclusive of both ends
  # (pretty() excludes the endpoints, which used to leave a c(0, 0.6) window
  # with no 0.60 gridline). ymin/smax drive panel_smooth()'s tick + label
  # loop; the endpoints are drawn there too.
  smooth_ymin <- y_lo
  smooth_ymax <- smax
  if (!is.null(smooth_data) && nrow(smooth_data) > 0 && is.null(ylim)) {
    # Data-max window: round the top up to a pretty value so the label reads
    # as an axis bound rather than a data artefact. The floor is a small
    # constant, NOT 1 - `max(1, ...)` re-pinned every track whose maximum sat
    # below 1 back to a 0-1 axis, which is exactly the flat 6mA curve the
    # reviewer could not move by changing thresholds.
    smooth_ymax <- max(0.05, ceiling(smax * 10) / 10)
  }

  # Phasediff rows sit on the SAME fraction scale as the smooth panel, so
  # the difference curve reads against the window the curves above use -
  # except the floor: the difference is >= 0, so the smooth band's floor
  # (0) put the zero line ON the bottom frame and small diffs hugged it
  # (gxh 26-9-30). The default window drops the floor 0.02 below zero -
  # the reviewer asked for a deeper gap than the first 0.01 attempt
  # (26-10-3) - and the ladder LABELS start at 0.00: the printed ticks read
  # 0.00 … max, only the frame sits below the zero line, so no negative
  # number ever appears (a -0.02 tick under a curve that is ≥ 0 read as a
  # bug). phasediff_ylim = c(min, max) still sets an explicit window.
  # diff_ymin/diff_ymax are that window; panel_phasediff()'s tick ladder is
  # driven by the same pair so labels and curve share one scale.
  diff_ymin <- y_lo
  diff_ymax <- smooth_ymax
  if (is.null(phasediff_ylim)) {
    diff_ymin <- diff_ymin - 0.02
  } else if (length(phasediff_ylim) >= 2L && all(is.finite(phasediff_ylim[1:2])) &&
             phasediff_ylim[2] > phasediff_ylim[1]) {
    diff_ymin <- phasediff_ylim[1]
    diff_ymax <- phasediff_ylim[2]
  } else {
    warning("phasediff_ylim must be c(min, max) with min < max; ignoring.",
            call. = FALSE)
  }
  if (!is.null(diff_data) && nrow(diff_data) > 0) {
    diff_data$meth_diff <- pmax(diff_ymin, pmin(diff_ymax, diff_data$meth_diff))
    diff_data$yplot <- y_diff_base +
      (diff_data$meth_diff - diff_ymin) / (diff_ymax - diff_ymin) * phasediff_h
  }

  y_rawstat_base <- y_offsets[4]
  if (show_mod_prob && nrow(combined_meth) > 0 && "probability" %in% names(combined_meth)) {
    combined_meth$y_rawstat <- y_rawstat_base +
      combined_meth$probability * rawstat_h
  }

  y_modlink_base <- y_offsets[3]
  link_data <- build_locus_link_data(
    mod_map = mod_map, show_mod_link = show_mod_link,
    y_modlink_base = y_modlink_base, modlink_h = modlink_h, GAP = GAP,
    r_start = r_start, r_end = r_end
  )

  y_coverage_base <- y_offsets[7]

  sample_order <- seq_len(n_samples)

  # Effective x-axis extent: use user-specified limits when zooming,
  # otherwise use the queried region bounds directly (no data-driven
  # tightening - that causes out-of-sync positioning with panel elements
  # like frequency ticks and gene labels that reference r_start/r_end).
  eff_xlim <- if (is.null(x_axis_limits)) c(r_start, r_end) else x_axis_limits

  region_kb <- (r_end - r_start) / 1000
  # Cap the auto width at 16in: wider defaults (e.g. 30in for a 500kb region)
  # shrink text and marks to unreadable sizes on screen. Users can still pass
  # `width` explicitly for genuinely read-dense wide regions.
  plot_w <- if (!is.null(width)) width else max(10, min(16, region_kb / 8))
  plot_h <- if (!is.null(height)) height else max(3, total_h + 0.5)

  # Left gutter geometry. Tick marks, ladder labels and panel names are drawn
  # as data layers just LEFT of the frame, so the panel stretches out to
  # whatever sits furthest away. Sizing them as a share of the span made the
  # gutter track the REGION instead of the text it holds: at 10 in wide the
  # panel names sat 26 pt off the frame (0.042 of the span) with nothing in
  # between on bands that carry no ladder, and a wide region pushed them
  # further out still. Convert points to data units from the panel width
  # instead, so the gutter is the width of the text it holds.
  panel_pt <- max(plot_w * 72 - 80, 60)          # minus the two margins
  pt2x     <- 1 / panel_pt
  lab_pt   <- function(txt, size)
    graphics::strwidth(txt, units = "inches", cex = size * 2.8346 / 10) * 72.27
  # Widest ladder label drawn NEXT TO a panel name: only the coverage band
  # carries both (the frequency and LLR bands have no name), and the LLR band
  # prints "0.00". Measuring the coverage band's own pretty()'d counts keeps
  # its name close to the frame instead of reserving room for a label it
  # never draws.
  ladder_pt <- if (show_mod_prob) lab_pt("0.00", 2.2) else 0
  if (!is.null(coverage_data) && nrow(coverage_data) > 0) {
    cov_ticks <- pretty(c(0, max(coverage_data$count, 1)), n = 5)
    ladder_pt <- max(ladder_pt, max(lab_pt(
      format(cov_ticks, big.mark = ",", scientific = FALSE, trim = TRUE), 2.2)))
  }
  # The phasediff band prints its own ladder next to its name (same shared
  # gutter column), and its labels can be wider than the others' - the deep
  # default floor still prints from 0.00 (labels start at zero; see the
  # window note above), so measure the exact strings the panel will draw
  # (same pretty + sprintf pipeline), or the name sat on top of the numbers
  # (gxh 26-9-30).
  if (show_phasediff && !is.null(diff_data) && nrow(diff_data) > 0) {
    pd_cand <- unique(signif(c(0, diff_ymax,
                               pretty(c(diff_ymin, diff_ymax), n = 5)), 10))
    pd_cand <- pd_cand[pd_cand >= 0 & pd_cand <= diff_ymax + 1e-9]
    ladder_pt <- max(ladder_pt, max(lab_pt(sprintf("%.2f", sort(pd_cand)), 2.2)))
  }
  name_half_pt <- panel_label_size * 2.8346 / 2   # rotated text, half height
  # RNA comparison bands (freq/coverage) draw bold sample names in the label
  # column instead of a rotated panel name, so the gutter must hold the WIDEST
  # name - measured, not assumed: filenames run 150+ pt where the default
  # column reserved ~12 pt and the labels clipped at the device edge
  # (gxh 26-10-5). The 7.5 pt bold label size lives in the panel functions.
  track_lab_pt <- 0
  track_lab_extra <- 0   # label ink that must fit in the LEFT MARGIN, not data
  if (isTRUE(RNA_mode) && isTRUE(gutter_labels) && length(labels) > 0 &&
      ((!is.null(coverage_data) && nrow(coverage_data) > 0) ||
       (Show_mod_freq && nrow(freq_rows) > 0))) {
    # Measured against the DEVICE's own point size (strwidth cex scales
    # par("ps"), not ggplot's mm units): bold adds ~5%. The earlier
    # cex = size / .pt calibration measured the 7.5 pt labels at ~32 pt
    # (4x) - the gutter annotation then pulled the x-scale itself 58% wider
    # (expand = c(0,0) turns annotation x into data range) and every band
    # squeezed into the right 63% of the figure (gxh 26-10-5, take 2).
    # Measure the strings the panels actually DRAW: the frequency band labels
    # its lanes "<sample> · <mod>" (much wider than the bare sample label),
    # so measuring `labels` alone clipped the names a character or two at the
    # device edge (gxh 26-10-21).
    labs_drawn <- labels
    if (Show_mod_freq && nrow(freq_rows) > 0) {
      mods_u <- unique(as.character(freq_rows$mod_name))
      labs_drawn <- c(labs_drawn, as.vector(t(outer(
        labels, mods_u, paste, sep = " / "))))
    }
    track_lab_pt <- max(graphics::strwidth(
      labs_drawn, units = "inches", cex = 7.5 / graphics::par("ps"))) *
      72.27 * 1.05
    # The label column must live OUTSIDE the data range: with
    # expand = c(0, 0) any annotation x left of x0 widens the scale itself
    # (the bands shrink to the remaining fraction). Pin the cartesian window
    # to the region (below) and hold the ink in the left margin instead.
    # The name anchor sits (5 + ladder + 2) pt left of the frame, so the
    # margin holds that offset PLUS the label's own ink - forgetting the
    # ladder column clipped the names to "2 · m6A" once the per-lane ladders
    # gave that column real content (gxh 26-10-21).
    track_lab_extra <- track_lab_pt + 7 + ladder_pt
  }
  name_frac <- (5 + 2 + name_half_pt) * pt2x    # name: clear of the ticks
  # Bold track labels RIGHT edge sits just left of the ladder-number column
  # (from the frame: ticks, numbers, then the names) - hjust = 1 extends the
  # ink LEFT of the anchor, so anchoring a track_lab_pt-wide label at
  # 5 + 1 + track_lab_pt left of the frame left that whole width as dead
  # space AND pushed the ink ~track_lab_pt past the device edge (gxh 26-10-5).
  if (track_lab_pt > 0) name_frac <- (5 + ladder_pt + 2) * pt2x
  gutter <- c(
    tick        = 1.75 * pt2x,                    # tick mark, ends at the frame
    text        = 5 * pt2x,                       # ladder label anchor (hjust = 1)
    name        = name_frac,
    name_ladder = (5 + ladder_pt + 2 +
                   name_half_pt) * pt2x           # name: also clears a ladder
  )

  # Rotated panel names read ALONG their band, so the band must hold the
  # name's LENGTH, not its height. The gene band is ~8 mm by default while
  # "Genes" at the default size paints ~9.9 mm, so the name used to poke out
  # through the frames above and below it (gxh 26-9-14). Size scales the
  # length linearly, so shrink the size to the band; below a legibility floor
  # draw no name rather than one that straddles the borders. `strwidth`
  # measures the glyph advance, which runs ~1.4x the painted ink, and the
  # ink sits off-centre in that box (these names have no descenders), so 0.9
  # leaves a safe margin at both ends - measured 67 percent fill.
  band_mm <- (plot_h - 0.5) * 25.4 / total_h
  fit_name <- function(txt, band_y, base = panel_label_size) {
    advance_mm <- graphics::strwidth(txt, units = "inches",
                                     cex = base * 2.8346 / 10) * 25.4
    sz <- base * (band_y * band_mm * 0.9) / advance_mm
    if (!is.finite(sz) || sz < 1.8) NA_real_ else min(base, sz)
  }
  # Gutter names come from the caller's labels when given (they must then
  # match the sample/track order); otherwise the band's own default name.
  name_size <- list(
    genes    = fit_name("Genes", gene_h),
    reads    = fit_name("Reads", reads_h, 2.8),
    coverage = fit_name("Coverage", coverage_h),
    freq     = fit_name("Freq", freq_h),
    phased   = fit_name("Phasediff", phasediff_h),
    raw      = fit_name(mod_prob_label %||% "LLR/Prob", rawstat_h, 2.8),
    link     = fit_name("Links", modlink_h),
    variants = fit_name("Variants", variants_h)
  )

  L <- list()
  L_bands <- list()
  add_layer <- function(band, ly) {
    L[[length(L) + 1]] <<- ly
    # Key the band tag on its OWN length: `length(L)` was already incremented
    # by the line above, so every tag landed one slot late (L_bands[1] stayed
    # the auto-padded NULL) and .return_panels handed each band its
    # PREDECESSOR's layers - the reads highlight leaked into the Links panel
    # and the coverage panel lost its highlight rects (gxh 26-9-29 PDF).
    L_bands[[length(L_bands) + 1]] <<- band
    invisible(NULL)
  }

  # Clip link endpoints to visible x-range and to the actual smooth-data
  # extent (prevents dangling links to positions with no frequency curve).
  if (nrow(link_data) > 0) {
    link_data <- link_data[
      link_data$x_top >= eff_xlim[1] & link_data$x_top <= eff_xlim[2] &
      link_data$x_bot >= eff_xlim[1] & link_data$x_bot <= eff_xlim[2], , drop = FALSE
    ]
  }

  # The aggregate bands (smooth included) all share one highlight set:
  # `hilites_mod` below maps the genomic intervals through the same mod-space
  # frame the bands are drawn on. Deriving smooth's boxes from the link
  # fans' x_bot extents instead shrank every interval to its called-site
  # span - an interval whose ends fell in call gaps drew nothing at all
  # (gxh 26-9-29 PDF, the purple box that stopped at the fan).

  # Clip all panel data to visible x-range (prevents overflow with clip="off")
  clipped <- clip_panels_to_xlim(
    x_axis_limits = x_axis_limits, eff_xlim = eff_xlim, smooth_data = smooth_data,
    combined_meth = combined_meth, coverage_data = coverage_data,
    gene_model = gene_model, diff_data = diff_data
  )
  smooth_data   <- clipped$smooth_data
  combined_meth <- clipped$combined_meth
  coverage_data <- clipped$coverage_data
  gene_model    <- clipped$gene_model
  diff_data     <- clipped$diff_data
  # Freq rows share the smooth panel's genomic_pos column and precomputed
  # yplot - clip on genomic_pos and RE-derive yplot for the survivors, the
  # same way smooth_data is rebuilt in clip_panels_to_xlim().
  if (nrow(freq_rows) > 0) {
    freq_rows <- freq_rows[freq_rows$genomic_pos >= eff_xlim[1] &
                           freq_rows$genomic_pos <= eff_xlim[2], , drop = FALSE]
    if (nrow(freq_rows) > 0)
      freq_rows$yplot <- y_freq_base +
        pmin(freq_hi, pmax(freq_lo, freq_rows$meth_frac) - freq_lo) /
        (freq_hi - freq_lo) * freq_h
  }

  # Everything below the fan is drawn in mod space: the
  # fan's bottom edge, the raw-probability dots, the frequency curve and the
  # coverage envelope all use `mod_frame_x()`, so a connector ends on the curve
  # point it describes. The genomic columns stay untouched - clipping, the
  # smooth CSV export and the highlight ranges are genomic - and the panels take
  # `x_col = "x_mod"`. Without a mod-space map (bedMethyl-only input) or with
  # the link panel off there is no fan to bridge, and the whole figure stays
  # genomic as before (gxh 26-9-20).
  max_rank <- if (!is.null(mod_map) && nrow(mod_map) > 0)
    max(mod_map$mod_space_pos, na.rm = TRUE) else NA_real_
  aggregate_modspace <- isTRUE(show_mod_link) && is.finite(max_rank)
  x_col_agg <- if (aggregate_modspace) "x_mod" else "genomic_pos"

  # RNA exon-junction breaks for the line-drawn tracks (gxh 26-10-5): the
  # freq band's lines must not connect ACROSS an intron - two sites flanking
  # a splice junction are not adjacent (the ghost diagonals). Runs are keyed
  # by counting the junction edges each x position sits to the right of, so
  # any gap shape works (a span threshold can't - CENPO's exons run 100 bp
  # to 2 kb). NULL = no breaks (DNA, or no exon union).
  exon_breaks <- if (!is.null(exons_ci) && length(exons_ci) > 1L) {
    as.numeric(head(IRanges::end(exons_ci), -1))
  } else NULL

  if (aggregate_modspace) {
    mod_x <- function(genomic_pos) {
      mod_frame_x(mod_map$mod_space_pos[match(genomic_pos, mod_map$genomic_pos)],
                  max_rank, r_start, r_end)
    }
    if (!is.null(smooth_data) && nrow(smooth_data) > 0)
      smooth_data$x_mod <- mod_x(smooth_data$genomic_pos)
    if (!is.null(diff_data) && nrow(diff_data) > 0)
      diff_data$x_mod <- mod_x(diff_data$genomic_pos)
    if (nrow(combined_meth) > 0)
      combined_meth$x_mod <- mod_x(combined_meth$pos)
    if (nrow(freq_rows) > 0)
      freq_rows$x_mod <- mod_x(freq_rows$genomic_pos)
    if (!is.null(coverage_data) && nrow(coverage_data) > 0) {
      if (coverage_style == "bar") {
        # Raw grid bins keep their own depth (gxh 26-10-11): approx() onto
        # mod sites would INTERPOLATE counts across introns and paint fake
        # comb teeth between exons; only the x coordinate gets mapped (the
        # rank function is smooth, the depth is not).
        coverage_data$x_mod <- mod_frame_x(
          stats::approx(mod_map$genomic_pos, mod_map$mod_space_pos,
                        xout = coverage_data$pos, rule = 2)$y,
          max_rank, r_start, r_end)
      } else {
        coverage_data <- coverage_to_mod_space(coverage_data, mod_map, max_rank,
                                               r_start, r_end)
      }
    }

    # Highlight ranges enter the aggregate panels through the same map: in mod
    # space the CGI occupies different coordinates than in the genome. The
    # edges BRACKET the interval (gxh 26-9-29 PDF): the left edge is the last
    # called site before `start` (rank 0 when none) and the right edge the
    # first called site after `end` (max_rank when none), so the rectangle
    # covers the whole interval including its call gaps - intersecting the
    # interval used to clip the box to its called-site span, visibly narrower
    # than the same highlight in the genomic bands above.
    hilites_mod <- lapply(hilites, function(h) {
      gp <- mod_map$genomic_pos
      lo <- which(gp >= h$start)
      lo <- if (length(lo) > 0) lo[1L] else nrow(mod_map) + 1L
      hi <- which(gp <= h$end)
      hi <- if (length(hi) > 0) hi[length(hi)] else 0L
      r_lo <- if (lo > 1L) mod_map$mod_space_pos[lo - 1L] else 0
      r_hi <- if (hi >= 1L && hi < nrow(mod_map))
        mod_map$mod_space_pos[hi + 1L] else max_rank
      data.frame(
        start = mod_frame_x(r_lo, max_rank, r_start, r_end),
        end   = mod_frame_x(r_hi, max_rank, r_start, r_end),
        color = h$color, stringsAsFactors = FALSE)
    })
    hilites_mod <- hilites_mod[!vapply(hilites_mod, is.null, logical(1))]
  } else {
    hilites_mod <- hilites
  }

  if (show_meth_smooth) {
    sl <- panel_smooth(smooth_data, sample_order, labels, colors,
      r_start, r_end, y_smooth_base, y_smooth_base + smoothed_h,
      y_lo, smooth_ymax, smoothed_h,
      frame_xlim = eff_xlim, gutter = gutter,
      hilites = hilites_mod, highlight_alpha = highlight_alpha,
      show_meth_heatmap = show_meth_heatmap,
      smooth_linewidth = smooth_linewidth, smooth_line_alpha = smooth_line_alpha,
      ht_color = meth_ht_color, ht_range = meth_ht_range,
      multi_mod = multi_mod, mod_colors = mod_colors, x_col = x_col_agg,
      # Sample names live in the reads band only (gxh 26-9-29 PDF): handing
      # them to the aggregate bands blanked their numeric ladders, so a
      # composer figure showed names where plot_locus() shows ticks.
      track_labels = NULL)
    for (ly in sl) add_layer("smooth", ly)
  }

  if (show_phasediff && !is.null(diff_data) && nrow(diff_data) > 0) {
    dl <- panel_phasediff(diff_data, r_start, r_end,
      y_diff_base, y_diff_base + phasediff_h, phasediff_h,
      frame_xlim = eff_xlim, gutter = gutter,
      hilites = hilites_mod, highlight_alpha = highlight_alpha,
      x_col = x_col_agg,
      labels = labels, colors = colors,
      phased_linewidth = phased_linewidth,
      # The ladder must read the window the curve is mapped onto, or the
      # ticks and the curve disagree about where 0 sits.
      ymin = diff_ymin, ymax = diff_ymax,
      track_labels = NULL)
    for (ly in dl) add_layer("phasediff", ly)
  }

  if (Show_mod_freq && nrow(freq_rows) > 0) {
    fl <- panel_mod_freq(freq_rows, r_start, r_end,
      y_freq_base, y_freq_base + freq_h, freq_h,
      frame_xlim = eff_xlim, gutter = gutter,
      hilites = hilites_mod, highlight_alpha = highlight_alpha,
      x_col = x_col_agg,
      mod_colors = mod_colors,
      Freq_linewidth = Freq_linewidth, Freq_alpha = Freq_alpha,
      # Bars are rectangles: their thickness is a POINT width converted to the
      # band's x units (a stroke width cannot size a rect). NULL keeps the
      # pitch-derived auto width.
      bar_w = if (!is.null(Freq_barwidth) && is.finite(Freq_barwidth) &&
                   Freq_barwidth > 0)
        Freq_barwidth / panel_pt * (eff_xlim[2] - eff_xlim[1]) else NULL,
      Freq_style = Freq_style, Freq_color_by = Freq_color_by,
      # Display floor for a heat tile: ~2.2 pt in x units (panel_pt = the
      # band's usable point width) - below that a tile is an unreadable
      # hairline and the lane switches to binned max-aggregation.
      min_tile = 2.2 / panel_pt * (eff_xlim[2] - eff_xlim[1]),
      sample_colors = colors, labels = labels,
      # Band-level ladder window (Freq_ylim zooms every track's shared 0-1
      # axis together); the heatmap ramp mirrors the meth-heatmap params.
      Freq_ylim = Freq_ylim,
      Freq_ht_color = Freq_ht_color, Freq_ht_range = Freq_ht_range,
      # Line breaks at the exon-union junction edges - never draw across an
      # intron (the ghost diagonals).
      line_breaks = exon_breaks,
      no_text = is.na(name_size$freq) || !isTRUE(gutter_labels),
      panel_label_size = name_size$freq,
      # RNA comparison figure (gxh req 26-10-4): one stacked track per
      # (sample, mod) pair inside the freq band, all on ONE shared 0-1 scale
      # - a comparison needs a common axis, so no per-track ylim knob.
      # Sample names move into the band's label column (one bold label per
      # track); the gutter keeps its own "Freq" name.
      split_tracks = isTRUE(RNA_mode),
      track_labels = if (isTRUE(RNA_mode)) labels else NULL)
    for (ly in fl) add_layer("freq", ly)
  }

  if (show_mod_prob && nrow(combined_meth) > 0) {
    rl <- panel_raw_prob(combined_meth, r_start, r_end,
      y_rawstat_base, y_rawstat_base + rawstat_h,
      frame_xlim = eff_xlim, gutter = gutter,
      hilites = hilites_mod, highlight_alpha = highlight_alpha,
      x_col = if (aggregate_modspace) "x_mod" else "pos",
      panel_label_size = name_size$raw,
      no_text = is.na(name_size$raw) || !isTRUE(gutter_labels),
      # The numeric ladder stays (gxh 26-9-29 PDF): sample names are drawn
      # in the reads band only, in the composer's shared label column.
      mod_prob_label = mod_prob_label %||% "LLR/Prob",
      size = mod_prob_size %||% 0.6,
      color = mod_prob_color, alpha = mod_prob_alpha)
    for (ly in rl) add_layer("raw", ly)
  }

  if (show_mod_link && nrow(link_data) > 0) {
    # One connector per called site is moire soup at a dense locus (1922 lines
    # over a ~640 pt panel): thin them evenly, endpoints kept, so individual
    # links stay readable.
    max_links <- max(200L, as.integer(panel_pt / 1.5))
    if (nrow(link_data) > max_links) {
      link_data <- link_data[round(seq(1, nrow(link_data), length.out = max_links)), ,
                             drop = FALSE]
    }
    ll <- panel_mod_link(link_data, r_start, r_end,
      y_modlink_base, y_modlink_base + modlink_h,
      hilites = hilites, highlight_alpha = highlight_alpha,
      frame_xlim = eff_xlim, gutter = gutter,
      panel_label_size = name_size$link,
      no_text = is.na(name_size$link) || !isTRUE(gutter_labels))
    for (ly in ll) add_layer("modlink", ly)
  }

  if (has_variant_strip) {
    vl <- panel_variants(variants, r_start, r_end,
      y_variants_base, y_variants_base + variants_h, variants_h,
      frame_xlim = eff_xlim, gutter = gutter,
      hilites = hilites, highlight_alpha = highlight_alpha,
      two_rows = variant_strip_phased,
      variant_size = variant_size,
      band_mm = band_mm,
      panel_label_size = name_size$variants,
      no_text = is.na(name_size$variants) || !isTRUE(gutter_labels))
    for (ly in vl) add_layer("variants", ly)
  }

  if (show_mod_align) {
    rl <- panel_reads(all_data, sample_order, labels, colors,
      r_start, r_end, y_reads_base, y_reads_base + reads_h, reads_h,
      frame_xlim = eff_xlim, gutter = gutter,
      hilites = hilites, highlight_alpha = highlight_alpha,
      read_linewidth = read_linewidth, read_line_alpha = read_line_alpha,
      read_line_color = read_line_color, show_read_lines = show_read_lines,
      read_line_type = read_line_type,
      Read_splice = Read_splice,
      read_newstyle = read_newstyle,
      multi_mod = multi_mod,
      mod_colors = mod_colors, mod_shapes = .env_mod_shapes,
      xlim = x_axis_limits,
      newstyle_meth_fill = newstyle_meth_fill,
      newstyle_unmeth_fill = newstyle_unmeth_fill,
      newstyle_meth_shape = newstyle_meth_shape,
      newstyle_unmeth_shape = newstyle_unmeth_shape,
      newstyle_mark_size = newstyle_mark_size,
      newstyle_mark_alpha = newstyle_mark_alpha,
      read_marker_size = read_marker_size %||% {
        # Auto marker size scales with read-panel density: fixed-mm dots over
        # rows that compress as total_rows grows merge into colour bands once
        # the dot outgrows its row (~sqrt keeps the shrink gentle; floor 0.5).
        base <- if (n_samples == 1) 1.7 else 1.3
        min(base, max(0.5, base * sqrt(120 / max(total_rows, 120))))
      }, read_marker_alpha = read_marker_alpha,
      shape_family = read_marker_shape, meth_shape = meth_shape, unmeth_shape = unmeth_shape,
      meth_color = meth_color, meth_fill = meth_fill,
      meth_size = meth_size, meth_alpha = meth_alpha,
      unmeth_fill = unmeth_fill, unmeth_color = unmeth_color,
      unmeth_alpha = unmeth_alpha,
      unmeth_size = unmeth_size,
      show_canonical = show_canonical,
      show_ambiguous = show_ambiguous, ambig_shape = ambig_shape,
      ambig_color = ambig_color,
      ambig_size = ambig_size, ambig_alpha = ambig_alpha,
      variants = variants, variant_size = variant_size,
      panel_label_size = name_size$reads,
      no_text = is.na(name_size$reads) || !isTRUE(gutter_labels),
      track_labels = if (isTRUE(gutter_labels)) NULL else labels,
      raster_reads = raster_reads, raster_dpi = raster_dpi)
    for (ly in rl) add_layer("reads", ly)
  }

  if ((!is.null(gene_model) && show_gene_panel) || bed_only) {
    gl <- panel_genes(if (bed_only && is.null(gene_model)) list() else gene_model,
      bed_data,
      r_start, r_end, y_offsets[1], y_offsets[1] + gene_h, gene_h,
      frame_xlim = eff_xlim, gutter = gutter,
      hilites = hilites, highlight_alpha = highlight_alpha,
      gene_palette = gene_palette, gene_color = gene_color,
      exon_color = exon_color,
      exon_height = exon_height,
      utr_height_ratio = utr_eff_locus,
      gene_label_size = gene_label_size %||% gene_lbl_auto,
      exon_color_by = exon_color_by,
      exon_color_palette = exon_color_palette,
      intron_color = intron_color, intron_width = intron_width,
      intron_linetype = intron_linetype,
      arrow_color = arrow_color, arrow_size = arrow_size,
      arrow_type = arrow_type,
      arrow_height_ratio = arrow_height_ratio,
      gene_label = gene_label, hide_gene_labels = hide_gene_labels,
      transcript_style = transcript_style,
      transcript_show = transcript_show,
      label_headroom = gene_headroom,
      bed_label = bed_label,
      panel_label_size = name_size$genes,
      no_text = is.na(name_size$genes) || !isTRUE(gutter_labels),
      panel_name = if (bed_only) "BED" else "Genes")
    for (ly in gl) add_layer("genes", ly)
  }

  if (!is.null(coverage_data) && nrow(coverage_data) > 0) {
    cl <- panel_coverage(coverage_data, r_start, r_end,
      y_coverage_base, y_coverage_base + coverage_h, coverage_h,
      frame_xlim = eff_xlim, gutter = gutter,
      hilites = hilites_mod, highlight_alpha = highlight_alpha,
      x_col = if (aggregate_modspace) "x_mod" else "pos",
      coverage_ylim = coverage_ylim,
      # The bar pitch must match the grid the depth was sampled on, otherwise
      # the panel groups several samples into one bin and draws only the
      # tallest (a custom `coverage_nbins` used to leave the panel at 500).
      coverage_nbins = coverage_nbins,
      coverage_linetype = coverage_linetype,
      coverage_linewidth = coverage_linewidth,
      coverage_smooth = coverage_smooth,
      # Thin per-bin stems by default (gxh 26-10-11 review): coverage reads
      # as bars from the baseline, introns stay empty.
      coverage_style = coverage_style,
      panel_label_size = name_size$coverage,
      no_text = is.na(name_size$coverage) || !isTRUE(gutter_labels),
      # RNA comparison figure (gxh req 26-10-4): one bigwig/ribbon
      # track per sample, stacked inside the coverage band on ONE shared
      # depth scale (no per-track ylim); sample names in the label column.
      split_tracks = isTRUE(RNA_mode),
      track_labels = if (isTRUE(RNA_mode)) labels else NULL,
      cov_colors = if (n_samples < 1) NULL else {
        # Reuse the sample colours whenever the coverage samples ARE the
        # plot samples - multi-mod RNA used to fall through with NULL and
        # draw every lane in the mako fallback (gxh 26-10-4).
        cov_s <- unique(as.character(coverage_data$sample))
        if (identical(sort(cov_s), sort(labels[seq_len(n_samples)]))) {
          cols <- colors[seq_len(n_samples)]; names(cols) <- labels[seq_len(n_samples)]
          cols
        } else NULL
      })
    for (ly in cl) add_layer("coverage", ly)
  }

  if (n_samples > 0 &&
      (!multi_mod || (isTRUE(RNA_mode) && !isTRUE(show_meth_smooth)))) {
    names(colors) <- labels
  }

  # Theme dispatch. The theme owns the panel border and the legend; locus
  # draws no axis line of its own - every band frames itself, and a theme axis
  # line is drawn along the PANEL edge, which stretches left to hold the
  # gutter. It used to overhang the frames by the whole gutter width.
  base_theme <- switch(theme,
    bw       = ggplot2::theme_bw(base_size = 10),
    classic  = ggplot2::theme_classic(base_size = 10),
    minimal  = ggplot2::theme_minimal(base_size = 10),
    gray     = ggplot2::theme_gray(base_size = 10),
    dark     = ggplot2::theme_dark(base_size = 10),
    light    = ggplot2::theme_light(base_size = 10),
    void     = ggplot2::theme_void(base_size = 10),
    nanopre  = theme_ggmod("nanopre", base_size = 10),
    track    = theme_ggmod("track", base_size = 10),
    chrom    = theme_ggmod("chrom", base_size = 10)
  )

  # Adaptive margins for text drawn outside panel edges (clip="off")
  left_texts <- character(0)
  left_sizes <- numeric(0)
  if (show_meth_smooth) {
    # Frequency tick labels (e.g., "0.00") at size=2.2, hjust=1
    left_texts <- c(left_texts, "0.00")
    left_sizes <- c(left_sizes, 2.2)
  }
  # Panel labels rotated 90° - horizontal extent ≈ text height, small
  {
    # Rotated panel names only draw when the caller keeps the gutter-label
    # convention (a composer that re-purposes the gutter for sample/track
    # names passes gutter_labels = FALSE and owns that column itself).
    if (!isTRUE(gutter_labels)) {
      left_texts <- character(0); left_sizes <- numeric(0)
    } else {
    if (show_meth_smooth)      { left_texts <- c(left_texts, ""); left_sizes <- c(left_sizes, panel_label_size) }
    if (!is.null(gene_model) && show_gene_panel) { left_texts <- c(left_texts, "Genes"); left_sizes <- c(left_sizes, panel_label_size) }
    if (show_phasediff && !is.null(diff_data) && nrow(diff_data) > 0) { left_texts <- c(left_texts, "Phasediff"); left_sizes <- c(left_sizes, panel_label_size) }
    if (!is.null(coverage_data)) { left_texts <- c(left_texts, "Coverage"); left_sizes <- c(left_sizes, panel_label_size) }
    if (show_mod_align)    { left_texts <- c(left_texts, "Reads"); left_sizes <- c(left_sizes, panel_label_size) }
    if (show_mod_prob)      { left_texts <- c(left_texts, ""); left_sizes <- c(left_sizes, panel_label_size) }
    }
  }
  left_margin_pt <- 12L
  if (length(left_texts) > 0) {
    est_widths <- vapply(seq_along(left_texts), function(i) {
      # ggplot2 size in mm -> approximate strwidth cex
      mm_to_pt <- 2.8346
      cex_val  <- left_sizes[i] * mm_to_pt / 10  # base_size 10 -> cex
      if (nchar(left_texts[i]) == 0) {
        # Rotated text: horizontal extent ≈ text height ≈ size in pt
        return(left_sizes[i] * mm_to_pt)
      }
      graphics::strwidth(left_texts[i], units = "inches", cex = cex_val) * 72.27
    }, numeric(1))
    left_margin_pt <- max(left_margin_pt, ceiling(max(est_widths) + 4))
  }

  # Right side: reserve space for x-axis tick labels that may extend beyond
  # the panel edge. (Sample labels are no longer drawn, so nothing else lives
  # out here.)
  right_margin_pt <- 36L
  # Keep the two sides visually balanced: the left margin carries the rotated
  # panel labels and frequency ticks, which reads as extra whitespace unless
  # the right margin matches it.
  right_margin_pt <- max(right_margin_pt, left_margin_pt)

  # X-axis configuration
  region_label <- sprintf("%s:%s-%s", chrom,
    format(r_start, big.mark = ",", scientific = FALSE),
    format(r_end, big.mark = ",", scientific = FALSE))

  # Adaptive x-axis label formatting: bp for small regions (<10 kb, where a
  # kb label rounds every tick to the same integer), integer kb under 500 kb,
  # 1-decimal Mb otherwise, with thousands separators
  region_span <- r_end - r_start
  if (region_span < 1e4) {
    x_label_fmt <- function(x)
      paste0(formatC(round(x), format = "d", big.mark = ","), " bp")
  } else if (region_span < 5e5) {
    x_label_fmt <- function(x)
      paste0(formatC(round(x / 1e3), format = "d", big.mark = ","), " kb")
  } else {
    x_label_fmt <- function(x)
      paste0(formatC(x / 1e6, format = "f", digits = 1, big.mark = ","), " Mb")
  }
  x_axis_title <- if (!is.null(x_axis_label)) {
    x_axis_label
  } else if (region_span < 1e4) {
    paste(chrom, "(bp)")
  } else if (region_span < 5e5) {
    paste(chrom, "(kb)")
  } else {
    paste(chrom, "(Mb)")
  }

  # Compute x-axis breaks - strictly inside plot boundaries, no edge labels
  if (!is.null(x_axis_breaks)) {
    x_breaks_vals <- if (is.character(x_axis_breaks)) {
      as.numeric(strsplit(x_axis_breaks, ",")[[1]])
    } else {
      as.numeric(x_axis_breaks)
    }
  } else {
    n_brks <- 5L
    xrng <- if (!is.null(x_axis_limits)) x_axis_limits else c(r_start, r_end)
    brk_step <- (xrng[2] - xrng[1]) / (n_brks + 1L)
    x_breaks_vals <- round(xrng[1] + brk_step * seq_len(n_brks))
  }

  # Frame boxes for the split panels (.return_panels = TRUE,
  # plot_multiomics): every band draws its own border rect, and neighbouring
  # frames are CONTIGUOUS - the mod-link band pads its frame by GAP into the
  # gaps so its fan can span them, the other bands' frames sit edge to edge.
  # The split panels key their y windows off these boxes (not off the padded
  # slots band_*() receives), so two neighbours' frames land on ONE device
  # line instead of two parallel ones (gxh 26-9-28).
  panel_defs <- list(
    list(id = "genes",
         present = (!is.null(gene_model) && show_gene_panel) || bed_only,
         fy0 = y_offsets[1], fy1 = y_offsets[1] + gene_h),
    list(id = "reads",
         present = show_mod_align,
         fy0 = y_reads_base, fy1 = y_reads_base + reads_h),
    list(id = "variants",
         present = has_variant_strip,
         fy0 = y_variants_base, fy1 = y_variants_base + variants_h),
    list(id = "modlink",
         present = show_mod_link,
         fy0 = y_modlink_base - GAP, fy1 = y_modlink_base + modlink_h + GAP),
    list(id = "raw",
         present = show_mod_prob && nrow(combined_meth) > 0,
         fy0 = y_rawstat_base, fy1 = y_rawstat_base + rawstat_h),
    list(id = "smooth",
         present = show_meth_smooth,
         fy0 = y_smooth_base, fy1 = y_smooth_base + smoothed_h),
    list(id = "freq",
         present = Show_mod_freq && nrow(freq_rows) > 0,
         fy0 = y_freq_base, fy1 = y_freq_base + freq_h),
    list(id = "phasediff",
         present = show_phasediff && !is.null(diff_data) && nrow(diff_data) > 0,
         fy0 = y_diff_base, fy1 = y_diff_base + phasediff_h),
    list(id = "coverage",
         present = !is.null(coverage_data) && nrow(coverage_data) > 0,
         fy0 = y_coverage_base, fy1 = y_coverage_base + coverage_h)
  )

  p <- ggplot2::ggplot() +
    L +
    ggplot2::labs(title = region_label, x = x_axis_title, y = NULL) +
    ggplot2::scale_x_continuous(
      expand = c(0, 0),
      breaks = x_breaks_vals,
      labels = x_label_fmt,
      position = if (x_axis_pos == "top") "top" else "bottom"
    ) +
    # No expansion at the TOP of the y-scale: the 1 percent band used to sit
    # between the panel edge and the top track frame, which is where the x-axis
    # ticks attach - so the ticks hung in white space above the Genes frame
    # instead of landing on it (the reviewer's "floating ticks"). The bottom
    # keeps its slack so the last band's frame is not clipped.
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = c(0.01, 0))) +
    base_theme +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        size = 9, face = "plain", color = "#333333",
        margin = ggplot2::margin(b = 6)
      ),
      # Every band draws its own frame, and the theme's x-axis line runs along
      # the panel edge - which the gutter stretches leftwards - so it used to
      # stick out past the frames on the axis side. Blanked: the frames are
      # the rules (gxh 26-9-14).
      axis.line.x        = ggplot2::element_blank(),
      axis.line.x.top    = ggplot2::element_blank(),
      axis.line.x.bottom = ggplot2::element_blank(),
      axis.line.y        = ggplot2::element_blank(),
      axis.line.y.right  = ggplot2::element_blank(),
      # panel.border (bw/gray/light/dark) frames the whole panel, and the left
      # gutter (tick/ladder/label bands) lives INSIDE it - the border reads as
      # one giant outer box around the gutter, stacked on top of the per-band
      # frames. Every band frames itself; blank the theme's border whatever
      # the theme (gxh 26-9-24).
      panel.border       = ggplot2::element_blank(),
      # Every x-axis element has a bottom and a .top variant and ggplot draws
      # whichever matches the scale's position, so "none" must blank BOTH:
      # blanking only the bottom ones left the top axis fully drawn.
      axis.title.x     = if (x_axis_pos == "none") ggplot2::element_blank() else
        ggplot2::element_text(
          size = x_axis_label_size, margin = ggplot2::margin(t = 4)
        ),
      axis.title.x.top = if (x_axis_pos == "none") ggplot2::element_blank() else
        ggplot2::element_text(
          size = x_axis_label_size, margin = ggplot2::margin(b = 4)
        ),
      axis.text.x      = if (x_axis_pos == "none") ggplot2::element_blank() else
        ggplot2::element_text(
          size = x_axis_text_size, color = "#333333",
          angle = x_axis_text_angle,
          hjust = if (x_axis_text_angle != 0) 1 else 0.5
        ),
      axis.text.x.top  = if (x_axis_pos == "none") ggplot2::element_blank() else
        ggplot2::element_text(
          size = x_axis_text_size, color = "#333333",
          angle = x_axis_text_angle,
          hjust = if (x_axis_text_angle != 0) 1 else 0.5
        ),
      axis.ticks.x     = if (x_axis_pos == "none") ggplot2::element_blank() else
        ggplot2::element_line(color = "#000000", linewidth = 0.5),
      axis.ticks.x.top = if (x_axis_pos == "none") ggplot2::element_blank() else
        ggplot2::element_line(color = "#000000", linewidth = 0.5),
      axis.text.y      = ggplot2::element_blank(),
      axis.ticks.y     = ggplot2::element_blank(),
      panel.grid       = ggplot2::element_blank(),
      legend.position      = "bottom",
      legend.justification = "center",
      legend.direction     = "horizontal",
      legend.box           = "horizontal",
      # White key background: a rect-keyed layer drawn without a mapped fill
      # inherits ggplot2's default `draw_key_rect` grey (#595959 x alpha) and
      # the sample keys rendered as grey boxes that hid which colour was which.
      # Explicit white keeps every key readable whatever the panel set is.
      legend.key           = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin      = ggplot2::margin(18, right_margin_pt, 18, left_margin_pt)
    ) +
    ggplot2::coord_cartesian(
      clip = "off",
      xlim = if (!is.null(x_axis_limits)) x_axis_limits else c(r_start, r_end)
    ) +
    # The gutter annotations (ticks, ladder numbers, track names) sit LEFT of
    # x0. With expand = c(0, 0) their x would otherwise WIDEN the scale
    # itself: the RNA track-name column pulled the data range 58% to the left
    # and squeezed every band into the right 63% of the figure. Pinning the
    # cartesian window to the region keeps the scale frozen; the ink paints
    # into the left margin (clip = "off" lets it), which must therefore hold
    # the widest label - widened below from track_lab_extra (gxh 26-10-5).
    ggplot2::theme(plot.margin = ggplot2::margin(
      18, right_margin_pt, 18,
      if (track_lab_extra > 0)
        max(left_margin_pt, ceiling(track_lab_extra + 12))
      else left_margin_pt)) +
    # Legend text styling for the merged bottom row (sample legend +
    # Variant type guide side-by-side): keep the 7-pt grey text the old
    # standalone legend rows used, so merging does not rescale the row.
    ggplot2::theme(legend.position = "bottom",
                   legend.title = ggplot2::element_text(
                     size = 7, color = "#333333"),
                   legend.text = ggplot2::element_text(
                     size = 7, color = "#333333"))

  # RNA multi-mod joins the sample-legend path (gxh 26-10-4): its bottom row
  # carries the sample LINE keys beside the marks' Modification shape guide
  # (legend.box = "horizontal" packs the two guides side by side; the
  # freq-colour dot row below the figure is gone - it read as a stray legend
  # and duplicated the shape key). DNA multi-mod keeps out: its smooth panel
  # maps colour to MODS, and a sample scale added here would clobber it.
  needs_sample_leg <- n_samples > 0 &&
    (!multi_mod || (isTRUE(RNA_mode) && !isTRUE(show_meth_smooth)))
  if (needs_sample_leg) {
    p <- p + ggplot2::scale_color_manual(
      values = colors,
      guide = ggplot2::guide_legend(
        direction = "horizontal", title = NULL, order = 1))
    # The legend keys need a layer that MAPS the colour aesthetic. In DNA
    # figures the smooth panel's `color = sample` line feeds the scale; an
    # RNA figure (smooth off, freq on) draws every layer with fixed colours,
    # so the scale above had no data - ggplot warned "No shared levels found
    # between `names(values)` of the manual scale and the data's colour
    # values" and the figure showed no sample legend at all (the RNA-mode gap
    # in the 26-9-29 PDF). One invisible line per sample, far below the
    # frame, feeds the scale without touching any pixel of the figure.
    # LINE keys (gxh 26-10-5): the RNA figure's samples read as backbone /
    # curve COLOURS, and a dot key used to read as a marker (shape) key.
    # `.return_panels` panels re-assemble under a composer that carries the
    # scale on its own bands (the `is_last` copy at the bottom of this file).
    # Gated on the smooth panel being OFF: DNA figures feed the scale through
    # the smooth lines, and an extra key layer would bolt a point onto their
    # line-only legend keys.
    if ((!isTRUE(.return_panels) || !isTRUE(gutter_labels)) &&
        !isTRUE(show_meth_smooth)) {
      key_df <- data.frame(
        x = rep((eff_xlim[1] + eff_xlim[2]) / 2, each = 2),
        y = rep(y_offsets[1] * 0.5, each = 2),
        sample = factor(rep(labels, each = 2),
                        levels = names(colors) %||% labels))
      p <- p + ggplot2::geom_line(
        data = key_df,
        ggplot2::aes(x = x, y = y, color = sample, group = sample),
        linewidth = 0, alpha = 0) +
        # The key glyphs inherit the layer's linewidth/alpha (both zero) -
        # the legend would render as invisible colourless keys. Restore
        # visible keys in the GUIDE only; the drawn lines stay zero-size.
        # LINE keys, never dots (gxh 26-10-4): the DNA figure's sample
        # legend reads as coloured strokes - a point key reads as a marker
        # shape and contradicts the backbone strokes it names.
        ggplot2::guides(color = ggplot2::guide_legend(
          direction = "horizontal", title = NULL,
          override.aes = list(linewidth = 1.2, alpha = 1,
                              shape = NA)))
    }
  }

  # Sample colour legend: the guide on the scale above renders it at the
  # bottom wherever a layer actually maps the colour aesthetic (the invisible
  # key layer in RNA mode, the smooth panel's sample lines in DNA mode).

  # The region label heads the TRACKS, not the scale ladder. The left gutter
  # (ladder labels, panel names) is drawn as data layers LEFT of the frame, so
  # a default hjust = 0 title starts at the gutter's edge and reads as one more
  # scale label; the frame - and with it the ideogram strip's chromosome bar -
  # starts a fixed share into the panel, and hjust is measured in panel widths.
  x_rng <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$x.range
  p <- p + ggplot2::theme(plot.title = ggplot2::element_text(
    hjust = max(0, (eff_xlim[1] - x_rng[1]) / diff(x_rng))))

  # Variant-type legend (27-11 PDF #5): keys the marker colours (unphased)
  # or shapes (phased, where fill follows the phase colours) to SV/variant
  # types. Drawn as an INVISIBLE KEY LAYER on the main plot (same idiom as
  # the RNA sample-colour keys above) so it lands on the SAME bottom row as
  # the sample legend - legend.box = "horizontal" packs the two guides
  # side-by-side. A separate patchwork row under the figure stacked it a
  # whole legend-height lower with dead whitespace between (reviewer
  # point 3). Added BEFORE the freq-legend wrap below: adding to a
  # patchwork object routes the layer to its LAST subplot (the freq legend
  # row), which pushed the variant guide a full legend-height down again
  # in multi-mod figures. Only on the assembled path.
  if (has_variant_strip && length(variant_levels) > 0 &&
      !isTRUE(.return_panels)) {
    vl_lv <- variant_levels
    vl_cols <- unname(variant_color_map[vl_lv])
    vl_shp <- unname(variant_shape_map[vl_lv])
    var_key <- data.frame(
      x = eff_xlim[1], y = y_variants_base,
      vtype = factor(vl_lv, vl_lv), stringsAsFactors = FALSE)
    if (isTRUE(variant_strip_phased)) {
      # Phased: fill is the phase colour, so TYPE rides on shape - grey
      # filled keys, glyph = the type's pch
      p <- p + ggplot2::geom_point(
        data = var_key,
        ggplot2::aes(x = x, y = y, shape = vtype),
        alpha = 0, show.legend = TRUE, inherit.aes = FALSE) +
        ggplot2::scale_shape_manual(
          values = stats::setNames(vl_shp, vl_lv), breaks = vl_lv,
          name = "Variant type",
          guide = ggplot2::guide_legend(
            direction = "horizontal", title.position = "top",
            override.aes = list(alpha = 1, size = 3, color = "#555555",
                                fill = "#555555")))
    } else {
      # Unphased: keys ride FILL, not colour - the colour scale belongs to
      # the samples (reads backbones, smooth lines, coverage lanes). A second
      # colour scale silently replaced it (ggplot2 keeps only the last), so
      # the smooth lines resolved their sample keys against the variant
      # palette, found nothing, and drew grey while the sample legend
      # vanished. Nothing else in the figure maps fill (the strip markers
      # pass fixed fills), so the type guide can own it conflict-free.
      # Aesthetic occupancy decides where the type keys ride. FILL first:
      # the strip markers pass fixed fills, so fill is free unless a
      # gradient owns it (show_meth_heatmap / Freq_style = "heatmap" - in
      # ggplot2 the LAST scale wins, and a manual fill would swap the
      # tiles' ramp for the type palette). Under a gradient, SHAPE carries
      # the keys instead (the glyphs already encode type in the strip);
      # that is only taken in multi-mod figures, where shape keys the
      # modification marks - there the guide is skipped rather than
      # clobbering a scale (colour is not an escape: it maps samples, or
      # mods in multi-mod, and losing it is what greyed the smooth lines).
      use_fill <- !show_meth_heatmap && !identical(Freq_style, "heatmap")
      if (use_fill) {
        # The key glyph must be the type's ACTUAL pch, not a generic
        # circle: a hardcoded shape = 21 drew a round key against the strip's
        # inverted triangle (reviewer: "the strip shows an inverted triangle,
        # why is the legend a circle" - only wrong without show_phased, where
        # the phased branch already maps vl_shp). Shapes 0-20 ignore `fill`
        # and are drawn by `colour`, so they take the type colour; the
        # fillable 21-25 split fill (scale) from a neutral stroke - the same
        # split panel_variants() draws.
        vl_fillable <- !is.na(vl_shp) & vl_shp >= 21 & vl_shp <= 25
        vl_border <- ifelse(vl_fillable, "#333333", vl_cols)
        p <- p + ggplot2::geom_point(
          data = var_key,
          ggplot2::aes(x = x, y = y, fill = vtype),
          alpha = 0, show.legend = TRUE, inherit.aes = FALSE) +
          ggplot2::scale_fill_manual(
            values = stats::setNames(vl_cols, vl_lv), breaks = vl_lv,
            name = "Variant type",
            guide = ggplot2::guide_legend(
              direction = "horizontal", title.position = "top",
              override.aes = list(alpha = 1, size = 3, shape = vl_shp,
                                  colour = vl_border, stroke = 0.3)))
      } else if (!multi_mod) {
        p <- p + ggplot2::geom_point(
          data = var_key,
          ggplot2::aes(x = x, y = y, shape = vtype),
          alpha = 0, show.legend = TRUE, inherit.aes = FALSE) +
          ggplot2::scale_shape_manual(
            values = stats::setNames(vl_shp, vl_lv), breaks = vl_lv,
            name = "Variant type",
            guide = ggplot2::guide_legend(
              direction = "horizontal", title.position = "top",
              override.aes = list(alpha = 1, size = 3, color = "#555555",
                                  fill = "#555555")))
      } else {
        message("variant type legend skipped: all key aesthetics are taken ",
                "by the methylation heatmap and mod-shape scales")
      }
    }
  }

  # Mod-frequency panel: a bottom legend row mapping the line colours to mod
  # names - the same registry colours the reads marks carry above. Only when
  # the freq lines ARE keyed by mod: Freq_color_by = "sample" hands colour
  # duty to the sample legend (the same registry colours the marks carry
  # would otherwise mislabel the lines). Built as a separate invisible-geom
  # plot joined UNDER the figure, so the data layers and the sample colour
  # scale stay untouched. After the title pass (its
  # ggplot_build needs the raw ggplot) and only on the assembled path - the
  # composer assembles its own figure (gxh 26-9-29).
  if (Show_mod_freq && nrow(freq_rows) > 0 && !isTRUE(.return_panels) &&
      identical(Freq_color_by, "mod") && !multi_mod) {
    freq_mods <- intersect(names(mod_colors), unique(freq_rows$mod_name))
    if (length(freq_mods) > 0) {
      freq_legend <- ggplot2::ggplot(
          data = data.frame(x = 0, mod = factor(freq_mods, freq_mods)),
          ggplot2::aes(x = x, y = x, colour = mod)) +
        ggplot2::geom_point(alpha = 0) +
        ggplot2::scale_colour_manual(
          values = mod_colors[freq_mods], breaks = freq_mods,
          name = "Modification",
          guide = ggplot2::guide_legend(
            direction = "horizontal", title.position = "top",
            # the key points draw with alpha = 0 (invisible-key idiom);
            # without this the legend shows only the title/text
            override.aes = list(alpha = 1, size = 3))) +
        ggplot2::theme_void() +
        ggplot2::theme(legend.position = "bottom",
                       legend.direction = "horizontal",
                       legend.box = "horizontal",
                       legend.title = ggplot2::element_text(
                         size = 7, color = "#333333"),
                       legend.text = ggplot2::element_text(
                         size = 7, color = "#333333"),
                       legend.key = ggplot2::element_rect(
                         fill = "white", colour = NA))
      p <- patchwork::wrap_plots(p, freq_legend, ncol = 1,
        heights = c(1, 0.05 + 0.03 * length(freq_mods)))
    }
  }

  # -- Composer mode: hand back one sub-plot per track band, top-down, so a
  # caller can assemble locus + bigWig panels in ONE patchwork. Each sub-plot
  # keeps ONLY its own band's layers - the full L draws every band inside
  # every sub-plot's clip="off" window (the bands would bleed into each
  # other, rendering the reads panel six times over). Shared coord window
  # (x exactly eff_xlim, y the band's ink window) makes patchwork merge the
  # layouts and land the panel columns strictly coincident - the highlight
  # rectangles then share one x mapping with the bigWig block (gxh 26-9-27).
  # The ideogram strip is NOT split off here: composers draw it on the bigWig
  # block (multiomics forces chr_axis = "default").
  if (isTRUE(.return_panels)) {
    present <- vapply(panel_defs, function(pd) isTRUE(pd$present), logical(1))
    ids <- vapply(panel_defs[present], `[[`, character(1), "id")
    panels <- lapply(seq_along(ids), function(i) {
      pd <- panel_defs[present][[i]]
      keep <- vapply(L_bands, function(b) identical(b, pd$id), logical(1))
      # Only the BOTTOM band owns the x-axis (its frame doubles as the
      # figure's axis line; the legend rides there too); accessory strips
      # above stay clean. Same axis expressions as the main assembly below.
      is_last   <- i == length(ids)
      owns_axis <- is_last && x_axis_pos != "none"
      owns_top  <- is_last && x_axis_pos == "top"
      p_band <- ggplot2::ggplot() +
        (if (any(keep)) L[keep] else list()) +
        ggplot2::labs(title = NULL, x = NULL, y = NULL) +
        ggplot2::scale_x_continuous(
          expand = c(0, 0), breaks = x_breaks_vals, labels = x_label_fmt,
          position = if (x_axis_pos == "top") "top" else "bottom") +
        ggplot2::scale_y_continuous(
          expand = ggplot2::expansion(mult = c(0.01, 0))) +
        ggplot2::coord_cartesian(
          xlim = eff_xlim,
          # The window IS the band's frame box: adjacent frames are contiguous
          # in the data grid, so with the zero top/bottom margins below the
          # neighbours' borders land on one device line (gxh 26-9-28).
          ylim = c(pd$fy0, pd$fy1),
          expand = FALSE, clip = "off") +
        base_theme +
        ggplot2::theme(
          plot.title = ggplot2::element_blank(),
          plot.margin = ggplot2::margin(
            t = 0, r = right_margin_pt, b = 0, l = left_margin_pt),
          # The main assembly blanks the y axis and the theme's panel border
          # (every band frames itself, the gutter lives inside the border).
          # Split panels carry the same blanks - without them the reads band
          # leaked its numeric y scale into the gutter (gxh 26-9-28).
          axis.line.y = ggplot2::element_blank(),
          axis.line.y.right = ggplot2::element_blank(),
          axis.text.y = ggplot2::element_blank(),
          axis.ticks.y = ggplot2::element_blank(),
          panel.border = ggplot2::element_blank(),
          panel.grid = ggplot2::element_blank(),
          axis.title.x = if (owns_axis) ggplot2::element_text(
            size = x_axis_label_size, margin = ggplot2::margin(t = 4)) else
            ggplot2::element_blank(),
          axis.title.x.top = if (owns_top) ggplot2::element_text(
            size = x_axis_label_size, margin = ggplot2::margin(b = 4)) else
            ggplot2::element_blank(),
          axis.text.x = if (owns_axis) ggplot2::element_text(
            size = x_axis_text_size, color = "#333333",
            angle = x_axis_text_angle,
            hjust = if (x_axis_text_angle != 0) 1 else 0.5) else
            ggplot2::element_blank(),
          axis.text.x.top = if (owns_top) ggplot2::element_text(
            size = x_axis_text_size, color = "#333333",
            angle = x_axis_text_angle,
            hjust = if (x_axis_text_angle != 0) 1 else 0.5) else
            ggplot2::element_blank(),
          axis.ticks.x = if (owns_axis) ggplot2::element_line(
            color = "#000000", linewidth = 0.5) else ggplot2::element_blank(),
          axis.ticks.x.top = if (owns_top) ggplot2::element_line(
            color = "#000000", linewidth = 0.5) else ggplot2::element_blank(),
          legend.position = "none")
      # The main assembly puts ONE colour scale on the whole figure; split
      # panels each need their own copy (reads backbones / coverage lines map
      # the sample colour). Only the bottom band shows the legend. An RNA
      # band set (smooth off) maps colour on NO layer, so an invisible key
      # point feeds the scale here too - otherwise the legend silently
      # disappears and ggplot warns about unshared levels (26-9-29 PDF).
      if (!multi_mod && n_samples > 0) {
        p_band <- p_band +
          ggplot2::scale_color_manual(
            values = colors,
            guide = if (is_last && !isTRUE(gutter_labels))
              ggplot2::guide_legend(direction = "horizontal", title = NULL)
            else "none")
        # Same smooth-panel gate as the single-plot path: bands with the
        # smooth panel already feed the scale through its sample lines.
        if (is_last && !isTRUE(gutter_labels) && !isTRUE(show_meth_smooth)) {
          # LINE keys (gxh 26-10-4): the DNA figure's sample legend is a row
          # of coloured strokes; a point key here read as a marker glyph.
          key_df <- data.frame(
            x = rep((eff_xlim[1] + eff_xlim[2]) / 2, each = 2),
            y = rep(y_offsets[1] - (y_offsets[1] - 0) * 0.5, each = 2),
            sample = factor(rep(labels, each = 2),
                            levels = names(colors) %||% labels))
          p_band <- p_band + ggplot2::geom_line(
            data = key_df,
            ggplot2::aes(x = x, y = y, color = sample, group = sample),
            linewidth = 0, alpha = 0) +
            ggplot2::guides(color = ggplot2::guide_legend(
              direction = "horizontal", title = NULL,
              override.aes = list(linewidth = 1.2, alpha = 1, shape = NA)))
        }
      }
      if (is_last && !multi_mod && n_samples > 0 && !isTRUE(gutter_labels)) {
        p_band <- p_band +
          ggplot2::theme(legend.position = "bottom",
                         legend.justification = "center",
                         legend.direction = "horizontal",
                         legend.box = "horizontal",
                         legend.key = ggplot2::element_rect(
                           fill = "white", colour = NA))
      }
      p_band
    })
    names(panels) <- ids
    return(list(
      panels = panels,
      heights = stats::setNames(
        vapply(panel_defs[present], function(pd) pd$fy1 - pd$fy0, numeric(1)),
        ids),
      region_label = region_label, frame_xlim = eff_xlim,
      band_mm = band_mm))
  }


  # -- Chromosome axis strip (ideogram) on top, patchwork-stacked. Same panel
  # builder as plot_bigwig; the whole-chromosome x-range deliberately differs
  # from the locus window, so a separate patchwork plot (not a layer) is the
  # only honest way to draw it.
  if (chr_axis == "ideogram") {
    cytoband <- NULL
    if (is.null(cytoband_file)) {
      warning("chr_axis = 'ideogram' needs a cytoband_file; ",
              "no axis strip drawn.")
    } else {
      cytoband <- read_cytoband(cytoband_file, chrom)
      if (is.null(cytoband)) {
        warning("No cytobands for '", chrom, "' in ", cytoband_file,
                "; no axis strip drawn.")
      }
    }
    p_chr <- NULL
    if (!is.null(cytoband)) {
      # The locus panel is wider than its frames: the left gutter (tick marks,
      # ladder labels, panel names) is drawn as data layers LEFT of the frame,
      # so a bar filling the strip's panel overhangs the frames by exactly that
      # share - the reviewer's screenshot, where the karyotype lined up with
      # the gutter ticks instead of the track borders. Measure the built panel
      # rather than re-deriving the gutter share: margin nudging cannot work,
      # because patchwork re-pads the panels to align them and swallows the
      # offset. The strip then maps the chromosome onto the frame sub-interval.
      frame_frac <- c(
        max(0, (eff_xlim[1] - x_rng[1]) / diff(x_rng)),
        max(0, (x_rng[2] - eff_xlim[2]) / diff(x_rng)))
      p_chr <- build_chr_axis_panel(
        start = r_start, end = r_end,
        cytoband = cytoband,
        chr_ticklabels_pos = chr_ticklabels_pos,
        base_size = 8,
        frame_frac = frame_frac)
    }
    if (!is.null(p_chr)) {
      # The strip carries no axis furniture of its own, so a small margin is
      # all it needs; patchwork pads the narrower panel to align the two.
      p_chr <- p_chr + ggplot2::theme(
        plot.margin = ggplot2::margin(t = 4, r = 2, b = 2, l = 2))
      # The strip is sized to hold the Mb labels and a bar tall enough to read
      # the cytobands - the reviewer's double-height band overcorrected (it
      # dwarfed the tracks) and is scaled back to ~0.6 of it; the locus panels
      # keep their own heights, so the figure only grows by the strip's extra
      # inch.
      p <- patchwork::wrap_plots(p_chr, p, ncol = 1,
                                 heights = c(1.35, 14))
      plot_h <- plot_h + 1.1
    }
  }

  attr(p, "width") <- plot_w
  attr(p, "height") <- plot_h
  # The frame window every band frame is anchored on - a composer
  # (plot_multiomics) reads it back to hand the identical window to the next
  # block, so the frames coincide under patchwork's panel alignment.
  attr(p, "frame_xlim") <- eff_xlim
  p
}



#' Create custom modification plot from scratch
#'
#' Layer-composable ggplot2 API for building custom methylation plots. Unlike
#' \code{\link{plot_locus}()} (automatically composed locus layout), this returns a bare plot
#' that you compose by adding layer and panel functions with \code{+}.
#'
#' @section Layer functions:
#' Add these with \code{+} to build tracks:
#' \itemize{
#'   \item \code{\link{layer_read_segments}()} - read backbone lines
#'   \item \code{\link{layer_mod_marks}()} - modification mark points
#'   \item \code{\link{layer_frequency_track}()} - raw frequency line
#'   \item \code{\link{layer_smoothed_frequency}()} - smoothed methylation line
#'   \item \code{\link{layer_smoothed_heatmap}()} - smoothed methylation heatmap
#'   \item \code{\link{layer_raw_probability}()} - raw probability tile
#'   \item \code{\link{layer_coverage}()} - coverage bar
#'   \item \code{\link{layer_gene_model}()} - gene annotation
#'   \item \code{\link{layer_mod_link}()} - genomic-to-mod-space ticks
#'   \item \code{\link{layer_bed_annotations}()} - BED annotation track
#' }
#'
#' @section Panel functions:
#' Pre-built panels for standalone use or composition:
#' \itemize{
#'   \item \code{\link{panel_reads}()} - reads + modification marks
#'   \item \code{\link{panel_smooth}()} - smoothed methylation fraction
#'   \item \code{\link{panel_mod_link}()} - mod-space link
#'   \item \code{\link{panel_raw_prob}()} - raw probability
#'   \item \code{\link{panel_coverage}()} - coverage track
#'   \item \code{\link{panel_genes}()} - gene models
#' }
#'
#' @section Data preparation:
#' \itemize{
#'   \item \code{\link{prepare_per_read_data}()} - per-read data for layer_read_segments
#'   \item \code{\link{create_frequency_data}()} - binned frequency for layer_frequency_track
#' }
#'
#' @param mod_data Modification data from read_mod_bam()
#' @param chrom Chromosome name
#' @param start Region start
#' @param end Region end
#' @param ... Additional parameters passed to layer functions (see Details).
#'
#' @return A ggplot object.
#'
#' @details
#' \preformatted{
#' ## Basic example:
#' custom_mod_plot(data, "chr1", 1000, 5000) +
#'   layer_read_segments(reads) +
#'   layer_mod_marks(mods) +
#'   theme_nanopre()
#' }
#'
#' @seealso [plot_locus()], [panel_reads()], [layer_mod_marks()]
#' @export
custom_mod_plot <- function(mod_data, chrom, start, end, ...) {
  args <- list(...)
  mod_colors <- args$mod_colors %||% MOD_COLORS

  # Prepare data
  prepared <- prepare_per_read_data(mod_data, chrom, start, end,
    max_reads = args$max_reads,
    sample_label = args$sample_label
  )

  # Build plot
  p <- ggplot() +
    # Add read segments
    layer_read_segments(prepared$reads,
      color = args$read_color %||% "#374151",
      linewidth = args$read_linewidth %||% 0.6,
      alpha = args$read_line_alpha %||% 0.4
    ) +
    # Add modification marks
    layer_mod_marks(prepared$mods,
      mod_colors = mod_colors,
      shape = args$shape %||% 16,
      size = args$mod_size %||% 1,
      alpha = args$mod_alpha %||% 0.7
    ) +
    # Color scale for modification marks
    ggplot2::scale_color_manual(
      values = args$mod_colors %||% mod_colors, name = "Modification"
    ) +
    # Scales
    scale_x_continuous(
      limits = c(start, end),
      labels = function(x) {
        if ((end - start) < 1e4)
          paste0(formatC(round(x), format = "d", big.mark = ","), " bp")
        else if ((end - start) < 5e5)
          paste0(formatC(round(x / 1e3), format = "d", big.mark = ","), " kb")
        else
          paste0(formatC(x / 1e6, format = "f", digits = 1, big.mark = ","), " Mb")
      }
    ) +
    labs(x = if ((end - start) < 1e4) paste(chrom, "(bp)") else if ((end - start) < 5e5) paste(chrom, "(kb)") else paste(chrom, "(Mb)"), y = NULL) +
    theme_minimal() +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      panel.grid = element_blank()
    )

  p
}


# Compact "min"/"max" text for the in-frame range labels the split bands draw
# ("[0-1]", "[0-94]"): 3 significant digits, no scientific notation, no
# trailing zeros - the numbers sit inside a lane a few mm tall.
fmt_range <- function(v) {
  format(signif(as.numeric(v), 3), trim = TRUE, scientific = FALSE)
}

# Bar width for the frequency band's per-site bars: half the site pitch
# (median nearest-gap), so neighbouring bars keep a seam; capped at 2% of the
# drawn span (an isolated site must not smear a block) and floored at 0.15%
# of the view - a bar has to stay visibly wider than a line, otherwise the
# per-site bars read as the stems/line the reviewer rejected (gxh 26-10-21).
# The floor rose to 0.3% of the view (gxh 26-11-29): at 0.15% the bar came out
# ~1 px - the same stroke a `Freq_style = "spike"` stem draws - so the two
# styles were indistinguishable at wide zoom ("spike has no effect"). Bars now
# always read as blocks, spikes stay hairline needles.
freq_bar_width <- function(x, span) {
  span <- max(as.numeric(span)[1], 1e-9)
  xu <- sort(unique(x[is.finite(x)]))
  gap <- if (length(xu) > 1L) stats::median(diff(xu), na.rm = TRUE) else NA_real_
  if (!is.finite(gap) || gap <= 0) gap <- 0.004 * span
  min(max(0.5 * gap, 0.003 * span), 0.02 * span)
}

# One narrow BAR per called site, from the lane baseline up to the site's
# value: the frequency band's per-site measurement. A connected line
# interpolates sites that do not exist, and wherever the sites thin out that
# interpolation draws connector triangles - the reviewer read them as a
# "chart that is still connected" twice (gxh 26-10-11, 26-10-21). Bars never
# claim a value between two sites.
freq_site_bars <- function(d, col, y0, x_col, span, alpha = 0.85, bar_w = NULL) {
  d <- d[!is.na(d$yplot) & is.finite(d$yplot), , drop = FALSE]
  if (nrow(d) == 0) return(NULL)
  y0 <- as.numeric(y0)[1]
  if (is.null(bar_w)) bar_w <- freq_bar_width(d[[x_col]], span)
  half <- bar_w / 2
  d$xmin_bar <- d[[x_col]] - half
  d$xmax_bar <- d[[x_col]] + half
  ggplot2::geom_rect(
    data = d,
    ggplot2::aes(xmin = .data$xmin_bar, xmax = .data$xmax_bar,
                 ymin = y0, ymax = .data$yplot),
    fill = col, color = NA, alpha = alpha, na.rm = TRUE)
}

# Heat-strip cells for the frequency band. Two regimes (gxh 26-11-29, the
# reviewer's RNA m6A strip):
#
#   - Sparse lanes draw one tile per called site, bounded by its neighbours so
#     a quiet site cannot paint over a strong one (the ffd5988 rule).
#   - Dense lanes - an RNA transcript puts a call on every covered A, so a
#     110 kb window can carry 40k+ sites to ~700 display pixels - would draw
#     sub-pixel tiles whose anti-aliased blends read as one uniform block that
#     hides every peak inside it (the occlusion the reviewer hit). Those lanes
#     are downsampled into adjacent bins of ~min_tile width and each occupied
#     bin draws ONE full-bin tile at the bin's MEAN fraction - the browser-
#     standard quantitative strip. Mean (not max) is deliberate, gxh 26-11-29
#     real-data check: a bin max drove EVERY bin of the HG002/UHRR chr12
#     loci to the Freq_ht_range ceiling (small-depth sites scatter high
#     fractions, and max eagerly keeps them), so a narrow ramp saturated the
#     whole strip and the HG002-vs-UHRR contrast vanished. The mean keeps
#     quiet bins graded and enriched bins clearly redder at any range; the
#     exact per-site tiles below still take over once zoom separates sites.
#
# `min_tile` is the smallest worth-drawing tile width in x units (the caller
# converts ~1.3 pt through panel_pt; standalone callers get span/800). The
# binned result collapses lane-constant columns to their first row, which is
# all the panel needs (one lane = one sample x mod).
freq_heatmap_cells <- function(d, x_col, xlim, min_tile = NULL) {
  span <- max(diff(xlim), 1e-9)
  min_tile <- max(1, if (is.null(min_tile)) span / 800 else min_tile)
  if (nrow(d) == 0L) return(d)
  x <- sort(unique(d[[x_col]][is.finite(d[[x_col]])]))
  if (length(x) == 0L) {
    d$xmin_tile <- d$xmax_tile <- NA_real_
    return(d)
  }
  if (length(x) * min_tile > 0.8 * span) {
    nb <- max(1L, as.integer(floor(span / min_tile)))
    brks <- seq(xlim[1], xlim[2], length.out = nb + 1L)
    bin <- as.integer(cut(d[[x_col]], breaks = brks, include.lowest = TRUE))
    ok <- !is.na(bin) & !is.na(d$meth_frac)
    if (!any(ok)) {
      d$xmin_tile <- d$xmax_tile <- NA_real_
      return(d)
    }
    lv <- sort(unique(bin[ok]))
    agg <- tapply(d$meth_frac[ok], factor(bin[ok], levels = lv), mean)
    bins <- as.integer(names(agg))
    tmpl <- d[which(ok)[1L], , drop = FALSE][rep(1L, length(bins)), , drop = FALSE]
    tmpl$meth_frac <- as.numeric(agg)
    tmpl[[x_col]] <- (brks[bins] + brks[bins + 1L]) / 2
    tmpl$xmin_tile <- brks[bins]
    tmpl$xmax_tile <- brks[bins + 1L]
    return(tmpl)
  }
  pitch <- if (length(x) > 1L) stats::median(diff(x)) else 0.004 * span
  half <- max(1, min(0.02 * span, max(pitch, min_tile))) / 2
  mid <- if (length(x) > 1L) head(x, -1L) + diff(x) / 2 else numeric()
  idx <- match(d[[x_col]], x)
  d$xmin_tile <- pmax(xlim[1], pmax(x - half, c(-Inf, mid))[idx])
  d$xmax_tile <- pmin(xlim[2], pmin(x + half, c(mid, Inf))[idx])
  d
}

#' Per-modification frequency panel (per-mod frequency peaks)
#'
#' One coloured series per mod (per mod within each sample): at every mod-space
#' site the fraction of calls classified modified, drawn 0-1. Colours follow
#' the reads panel's mod registry (RNA mode uses RNA_MOD_COLORS); the bottom
#' legend maps "Modification".
#'
#' @param freq_rows data.frame with genomic_pos, meth_frac, sample, mod_name,
#'   yplot columns (built by [plot_locus()]).
#' @param x_col Column holding the drawn x positions (`"x_mod"` when the panel
#'   sits below the mod-link fan, i.e. in mod space); `"genomic_pos"` default.
#' @param r_start,r_end Region bounds for x-axis.
#' @param yb,yt Panel y bounds (bottom, top).
#' @param freq_h Panel height in plot units.
#' @param mod_colors Mod-name-to-colour vector (the reads panel's own scale).
#' @param bar_w Bar thickness in x units (the drawn column's units) for
#'   `Freq_style = "bar"`; `NULL` derives it from the site pitch. Callers
#'   scaling a POINT width to the band must convert it themselves - the panel
#'   has no device geometry.
#' @param Freq_linewidth,Freq_alpha Line/stem styling.
#' @param Freq_style `"bar"` one narrow bar per site (default), `"spike"`
#'   vertical stems, `"heatmap"` a tile matrix over mod x site. The retired
#'   `"line"` style resolves to `"bar"` with a warning.
#' @param Freq_color_by Colour lines by `"mod"` or `"sample"`.
#' @param sample_colors Named per-sample colours for `Freq_color_by =
#'   "sample"`; `NULL` falls back to the default palette.
#' @param labels Named panel labels overriding the sample/mod defaults.
#' @param Freq_ylim Frequency y-axis range `c(min, max)`; `NULL` is automatic.
#' @param Freq_ht_color,Freq_ht_range Heatmap-mode colour gradient and its
#'   value range.
#' @param min_tile Smallest worth-drawing heat-strip tile width in x units;
#'   lanes whose per-site tiles would fall below it (a dense RNA transcript
#'   has a call on every covered A) are downsampled into adjacent bins of
#'   this width, each drawn at the bin's mean fraction (the browser-standard
#'   quantitative downsample - a max would chase small-depth noise and
#'   saturate narrow `Freq_ht_range` ramps). `NULL` derives it from the
#'   drawn span (~1.3 pt of display width).
#' @param line_breaks Retired with the `"line"` style (kept so old callers
#'   still match the signature); ignored.
#' @param hilites Highlight rectangles, one list per entry with start/end/color.
#' @param highlight_alpha Alpha of the highlight rectangles.
#' @param frame_xlim Drawn x-range; `NULL` derives it from r_start/r_end.
#' @param gutter Left-gutter offsets (tick marks, ladder labels, panel names) -
#'   see [panel_smooth()].
#' @param split_tracks If TRUE, strand-split tracks render as two rows
#'   (`+` above `-`).
#' @param track_labels Labels for split tracks; `NULL` keeps the sample labels.
#' @param no_text If TRUE, suppress label.
#' @param panel_label_size Size of the panel name text in the left gutter.
#' @return A list of ggplot2 layers.
#' @export
panel_mod_freq <- function(freq_rows, r_start, r_end, yb, yt, freq_h,
    frame_xlim = NULL,
    hilites = NULL, highlight_alpha = 0.25,
    x_col = "genomic_pos",
    mod_colors = MOD_COLORS,
    Freq_linewidth = 0.4, Freq_alpha = 0.85,
    bar_w = NULL,
    Freq_style = c("bar", "spike", "heatmap"),
    Freq_color_by = c("mod", "sample"),
    sample_colors = NULL, labels = NULL,
    Freq_ylim = NULL,
    Freq_ht_color = c("#FFF7EC", "#E8E8FF", "#1A1A6B"),
    Freq_ht_range = c(0, 1), line_breaks = NULL,
    min_tile = NULL,
    gutter = NULL, split_tracks = FALSE, track_labels = NULL,
    no_text = FALSE,
    panel_label_size = 3.5) {
  L <- list()
  gutter <- gutter %||% .LOCUS_GUTTER_DEFAULT

  # Highlight background rects
  for (h in hilites) {
    L[[length(L) + 1]] <- ggplot2::annotate("rect",
      xmin = h$start, xmax = h$end, ymin = yb, ymax = yt,
      fill = h$color, alpha = highlight_alpha)
  }

  # In-panel horizontal gridlines are GONE (gxh 26-10-11): the reviewer wants
  # the y ladder read from the gutter ticks alone - the panel shows only the
  # curve. Ladder window: Freq_ylim wins; NULL keeps the caller's window
  # (fixed 0-1 without Freq_ylim). Levels: on a 0-1 window the 0 / 0.5 / 1
  # ladder - on other windows pretty() picks readable levels.
  fx1 <- frame_xlim[1] %||% r_start
  fx2 <- frame_xlim[2] %||% r_end
  ladder_lo <- if (!is.null(Freq_ylim) && is.finite(Freq_ylim[1]))
    Freq_ylim[1] else 0
  ladder_hi <- if (!is.null(Freq_ylim) && length(Freq_ylim) >= 2L &&
                   is.finite(Freq_ylim[2])) Freq_ylim[2] else 1
  if (identical(c(ladder_lo, ladder_hi), c(0, 1))) {
    ladder_vals <- c(0, 0.5, 1)
    ladder_labs <- c("0", "0.5", "1")
  } else {
    ladder_vals <- pretty(c(ladder_lo, ladder_hi), n = 5)
    ladder_vals <- ladder_vals[ladder_vals >= ladder_lo - 1e-9 &
                               ladder_vals <= ladder_hi + 1e-9]
    ladder_labs <- format(signif(ladder_vals, 3), trim = TRUE)
  }
  # One bar (or spike) set per (sample, mod). Colour source: `mod` keys to
  # the reads panel's per-mod registry colours (multi-mod default); `sample`
  # keys to the sample colour the backbones carry (single-mod default - with
  # one mod, per-mod colour makes every sample the same red).
  # The retired "line" style interpolated between sites (connector triangles
  # wherever the sites thinned out, gxh 26-10-21) - keep old callers running,
  # but draw bars. Checked BEFORE match.arg, which no longer lists it.
  if (identical(Freq_style, "line")) {
    warning("Freq_style = \"line\" is retired - drawing per-site bars",
            call. = FALSE)
    Freq_style <- "bar"
  }
  Freq_style <- match.arg(Freq_style)
  Freq_color_by <- match.arg(Freq_color_by)
  Freq_ht_range <- Freq_ht_range %||% c(0, 1)
  # Heat-strip colour-bar breaks (both heatmap layouts share one ramp/window)
  ht_brks <- seq(Freq_ht_range[1], Freq_ht_range[2], length.out = 5)
  # Comparison layout (gxh req 26-10-4): split_tracks stacks ONE track per
  # (sample, mod) pair inside the band - each series gets its own lane and
  # its own frame, all sharing ONE 0-1 scale, so differences read against a
  # common axis (no per-track ylim; the caller owns the single scale).
  # Track order follows `labels` when the samples are a subset of it (the
  # reads panel's order, sample 1 packed at the BOTTOM) - the alphabetical
  # unique() order once read top-down as sample-3, sample-1, sample-2 and
  # scrambled the colour story next to the reads band. Unknown samples keep
  # first-seen order after the known ones.
  split_tracks <- isTRUE(split_tracks) && !is.null(freq_rows$sample) &&
    !is.null(freq_rows$mod_name)
  if (split_tracks) {
    tr_samp <- unique(as.character(freq_rows$sample))
    if (!is.null(labels)) {
      known <- labels[labels %in% tr_samp]
      tr_samp <- c(known, tr_samp[!tr_samp %in% known])
    }
    keys <- as.vector(t(outer(tr_samp, unique(freq_rows$mod_name),
                             paste, sep = "\r")))
    keys <- keys[keys %in% paste(freq_rows$sample, freq_rows$mod_name,
                                 sep = "\r")]
    kd_list <- split(freq_rows, factor(
      paste(freq_rows$sample, freq_rows$mod_name, sep = "\r"), levels = keys))
    # Unequal stack: total band split evenly, then given back only where a
    # series has data - empty pairs (filtered by Freq_mincalls, or a mod
    # absent from a sample) leave no hole.
    n_tr <- length(kd_list)
    tr_h <- freq_h / n_tr
    if (Freq_style == "heatmap") {
      # Colour ramp: layer_smoothed_heatmap's (range 0-1 like the ladder
      # says), spread evenly across Freq_ht_range unless the breaks match.
      ramp <- Freq_ht_color
      if (length(ramp) != length(Freq_ht_range))
        ramp <- grDevices::colorRampPalette(ramp)(256)
      freq_cols <- ramp
      L[[length(L) + 1]] <- ggplot2::scale_fill_gradientn(
        colours = freq_cols,
        na.value = "#E8E8E8",
        limits = Freq_ht_range, oob = scales::squish,
        # Breaks follow the WINDOW (gxh 26-10-11): the ladder numbers are the
        # gutter's 0/0.5/1 axis - inside the colour bar they lied whenever
        # Freq_ht_range zoomed off 0-1. Character labels (gxh 26-11-29): the
        # numeric vector got re-rounded by the guide (0.025 printed as 0.03).
        breaks = ht_brks,
        labels = as.character(signif(ht_brks, 3)),
        name = NULL,
        guide = ggplot2::guide_colorbar(
          barwidth = ggplot2::unit(2.2, "in"),
          barheight = ggplot2::unit(0.28, "in")))
    }
    tr_slot <- vapply(seq_len(n_tr), function(i) {
      length(kd_list[[i]]$yplot) > 0L
    }, logical(1))
    tr_cum <- cumsum(tr_slot) - 1L
    # One bar width across the whole band: a lane with a denser site set must
    # not draw different-sized bars than its neighbours (the comparison is
    # read horizontally). `bar_w` (a caller-set POINT width converted to x
    # units) wins over the pitch-derived auto width.
    band_bar_w <- if (!is.null(bar_w) && is.finite(bar_w) && bar_w > 0) bar_w else
      freq_bar_width(freq_rows[[x_col]], fx2 - fx1)
    for (i in seq_len(n_tr)) {
      if (!tr_slot[i]) next
      kd <- kd_list[[i]]
      tb <- yb + tr_cum[i] * tr_h
      # The caller's yplot spans the FULL band (its own ylim window, clamped
      # to the band edges) - normalise onto the band's ladder axis first,
      # then place inside this track's sub-window (a raw offset would
      # overflow the slot whenever the caller's window is taller than tr_h).
      rel <- pmin(1, pmax(0, (kd$yplot - yb) / freq_h))
      kd$yplot <- tb + rel * tr_h
      # Lane geometry rides as COLUMNS, never bare scalars in aes(): the
      # loop's tb/tr_h are single frame bindings ggplot captures lazily, so
      # every track's stems anchored at the LAST track's base and its tiles
      # drew at the last track's size - the dangling connectors that crossed
      # the lanes below (gxh 26-10-4).
      kd$y_base <- tb
      kd$tile_y <- tb + tr_h / 2
      kd$tile_h <- tr_h * 0.98
      kd_tb <- tb + tr_h
      for (h in hilites) {
        L[[length(L) + 1]] <- ggplot2::annotate("rect",
          xmin = h$start, xmax = h$end, ymin = tb, ymax = kd_tb,
          fill = h$color, alpha = highlight_alpha)
      }
      col <- switch(Freq_color_by,
        mod = {
          c <- mod_colors[[kd$mod_name[1]]]
          if (is.null(c) || is.na(c)) "#999999" else c
        },
        sample = {
          si <- match(kd$sample[1], labels)
          if (!is.na(si) && !is.null(sample_colors) && si <= length(sample_colors))
            unname(sample_colors[si]) else "#999999"
        })
      if (Freq_style == "heatmap") {
        kd <- freq_heatmap_cells(kd, x_col, c(fx1, fx2), min_tile)
        kd$ymin_tile <- kd$tile_y - kd$tile_h / 2
        kd$ymax_tile <- kd$tile_y + kd$tile_h / 2
        L[[length(L) + 1]] <- ggplot2::geom_rect(
          data = kd,
          ggplot2::aes(xmin = .data$xmin_tile, xmax = .data$xmax_tile,
                       ymin = .data$ymin_tile, ymax = .data$ymax_tile,
                       fill = .data$meth_frac),
          color = NA, alpha = Freq_alpha, na.rm = TRUE)
      } else if (Freq_style == "bar") {
        # Per-site bars (gxh 26-10-21): one narrow rect per called site, no
        # connector between neighbours. Width comes from the band-wide site
        # pitch so every lane draws the same bar shape.
        g <- freq_site_bars(kd, col, tb, x_col, fx2 - fx1,
          alpha = Freq_alpha, bar_w = band_bar_w)
        if (!is.null(g)) L[[length(L) + 1]] <- g
      } else if (Freq_style == "spike") {
        L[[length(L) + 1]] <- ggplot2::geom_segment(
          data = kd,
          ggplot2::aes(x = .data[[x_col]], xend = .data[[x_col]],
                       y = .data$y_base, yend = .data$yplot),
          color = col, linewidth = Freq_linewidth, alpha = Freq_alpha,
          lineend = "butt", na.rm = TRUE)
        # No cap dots (gxh 26-10-11, reviewer req): the tip circle read as
        # a bead on every stem; the stem length alone carries the value.
      }
      L[[length(L) + 1]] <- ggplot2::annotate("rect",
        xmin = fx1, xmax = fx2, ymin = tb, ymax = kd_tb,
        fill = NA, color = "#444444", linewidth = 0.3)
      # In-frame range label, bigwig-style (gxh 26-10-21): "[0-1]" just
      # inside the lane's top-left corner. The gutter ladder is GONE in a
      # stacked band - the lanes share contiguous boundaries, so lane 1's
      # floor and lane 2's ceiling sit on the same y and their numbers printed
      # on top of each other no matter how they were justified. One compact
      # range per lane carries the same information with no collision.
      if (!no_text) {
        L[[length(L) + 1]] <- ggplot2::annotate("text",
          x = fx1 + 0.008 * (fx2 - fx1),
          y = kd_tb - 0.06 * tr_h,
          # Heatmap lanes carry the FILL window (the colourbar's range - a
          # y ladder is meaningless to tiles); bar/spike keep the y-ladder one.
          label = paste0("[", fmt_range(if (identical(Freq_style, "heatmap"))
            Freq_ht_range else c(ladder_lo, ladder_hi))[1], "-",
            fmt_range(if (identical(Freq_style, "heatmap"))
              Freq_ht_range else c(ladder_lo, ladder_hi))[2], "]"),
          hjust = 0, vjust = 1, size = 2.2, color = "#333333")
      }
      # Bold label per track, right-aligned in the name column (the same
      # bold convention the bed/link tracks use).
      if (!no_text && !is.null(track_labels) && length(track_labels) > 0) {
        lab_x <- locus_gutter_x(gutter[["name"]], frame_xlim, r_start, r_end)
        idx <- match(kd$sample[1], track_labels)
        sample_label <- track_labels[if (is.na(idx)) 1 else idx]
        nm <- paste(sample_label, kd$mod_name[1], sep = " / ")
        if (!is.na(sample_label) && nzchar(sample_label)) {
          L[[length(L) + 1]] <- ggplot2::annotate("text",
            x = lab_x, y = (tb + kd_tb) / 2, label = nm,
            size = 7.5 / ggplot2::.pt, fontface = "bold", hjust = 1,
            vjust = 0.5, color = "#333333")
          if (identical(Freq_color_by, "mod")) {
            mod_shapes <- c(MOD_SHAPES, RNA_MOD_SHAPES)
            L[[length(L) + 1]] <- ggplot2::annotate("point",
              x = locus_gutter_x((gutter[["text"]] + gutter[["name"]]) / 2,
                                 frame_xlim, r_start, r_end),
              y = (tb + kd_tb) / 2,
              shape = mod_shapes[[kd$mod_name[1]]], size = 1.7,
              color = mod_colors[[kd$mod_name[1]]], vjust = 0.5)
          }
        }
      }
    }
    L
  } else {
  key <- paste(freq_rows$sample, freq_rows$mod_name, sep = "\r")
  for (k in unique(key)) {
    kd <- freq_rows[key == k, , drop = FALSE]
    kd <- kd[order(kd[[x_col]]), , drop = FALSE]
    col <- switch(Freq_color_by,
      mod = {
        c <- mod_colors[[kd$mod_name[1]]]
        if (is.null(c) || is.na(c)) "#999999" else c
      },
      sample = {
        si <- match(kd$sample[1], labels)
        if (!is.na(si) && !is.null(sample_colors) && si <= length(sample_colors))
          unname(sample_colors[si]) else "#999999"
      })
    if (Freq_style == "heatmap") {
      kd <- freq_heatmap_cells(kd, x_col, c(fx1, fx2), min_tile)
      kd$ymin_tile <- (yb + yt) / 2 - freq_h * 0.49
      kd$ymax_tile <- (yb + yt) / 2 + freq_h * 0.49
      ramp <- Freq_ht_color
      if (length(ramp) != length(Freq_ht_range))
        ramp <- grDevices::colorRampPalette(ramp)(256)
      L[[length(L) + 1]] <- ggplot2::geom_rect(
        data = kd,
        ggplot2::aes(xmin = .data$xmin_tile, xmax = .data$xmax_tile,
                     ymin = .data$ymin_tile, ymax = .data$ymax_tile,
                     fill = .data$meth_frac),
        color = NA, alpha = Freq_alpha, na.rm = TRUE)
      L[[length(L) + 1]] <- ggplot2::scale_fill_gradientn(
        colours = ramp,
        na.value = "#E8E8E8",
        limits = Freq_ht_range, oob = scales::squish,
        # Breaks follow the WINDOW (gxh 26-10-11): same rule as the split
        # layout's colour bar above; character labels keep exact values.
        breaks = ht_brks,
        labels = as.character(signif(ht_brks, 3)),
        name = NULL,
        guide = ggplot2::guide_colorbar(
          barwidth = ggplot2::unit(2.2, "in"),
          barheight = ggplot2::unit(0.28, "in")))
    } else if (Freq_style == "bar") {
      # Per-site bars (gxh 26-10-21): from the window's floor to each site's
      # fraction - a measurement, never an interpolated curve.
      y_floor <- yb + (ladder_lo - ladder_lo) / (ladder_hi - ladder_lo) * freq_h
      g <- freq_site_bars(kd, col, y_floor, x_col, fx2 - fx1,
        alpha = Freq_alpha, bar_w = bar_w)
      if (!is.null(g)) L[[length(L) + 1]] <- g
    } else if (Freq_style == "spike") {
      # Stems anchored at the window's floor (Freq_ylim may raise it above
      # the band's yb; the plain 0-1 window keeps the yb baseline).
      y_floor <- yb + (ladder_lo - ladder_lo) / (ladder_hi - ladder_lo) * freq_h
      L[[length(L) + 1]] <- ggplot2::geom_segment(
        data = kd,
        ggplot2::aes(x = .data[[x_col]], xend = .data[[x_col]],
                     y = y_floor, yend = .data$yplot),
        color = col, linewidth = Freq_linewidth, alpha = Freq_alpha,
        lineend = "butt", na.rm = TRUE)
      # No cap dots (gxh 26-10-11, reviewer req): stems alone, matching the
      # coverage comb - the measured value is the stem height.
    }
  }

  # Frame box (the band's rule; every band frames itself)
  L[[length(L) + 1]] <- ggplot2::annotate("rect",
    xmin = fx1, xmax = fx2, ymin = yb, ymax = yt,
    fill = NA, color = "#444444", linewidth = 0.3)

  # Rotated panel name in the ladder gutter (fixed 0-1 axis carries no
  # numeric ladder - the gridlines say the range), yielding to a composer's
  # shared label column like every other band (gxh 26-9-28).
  if (!no_text && is.null(track_labels)) {
    L[[length(L) + 1]] <- ggplot2::annotate("text",
      x = locus_gutter_x(gutter[["name"]], frame_xlim, r_start, r_end),
      y = (yb + yt) / 2, label = "Freq", angle = 90,
      size = panel_label_size, color = "#333333", hjust = 0.5)
  }
  if (!is.null(track_labels) && length(track_labels) > 0 &&
      "sample" %in% names(freq_rows)) {
    lab_x <- locus_gutter_x(gutter[["name"]], frame_xlim, r_start, r_end)
    # Label one slot per SAMPLE: the mod dimension is already the colour, and
    # the reads/smooth bands label samples the same way (last on top).
    fr_samples <- unique(as.character(freq_rows$sample))
    if (!is.null(labels)) {
      known <- labels[labels %in% fr_samples]
      fr_samples <- c(known, fr_samples[!fr_samples %in% known])
    }
    lab_h <- graphics::strwidth("M", units = "inches", cex = 7.5 / ggplot2::.pt)
    y <- vapply(fr_samples, function(fs) {
      mean(range(freq_rows$yplot[freq_rows$sample == fs]))
    }, numeric(1))
    # Sample 1 at the TOP here (reads pack it at the bottom); spread the
    # labels with the known-sample pairing kept (spread_track_labels may
    # permute equal-value labels).
    keep <- order(order(y, decreasing = TRUE))
    y <- rev(spread_track_labels(rev(y), range(freq_rows$yplot), lab_h))
    y[keep] <- y
    for (i in seq_along(fr_samples)) {
      idx <- match(fr_samples[i], track_labels)
      nm <- track_labels[if (is.na(idx)) 1 else idx]
      if (!is.na(nm) && nzchar(nm)) {
        L[[length(L) + 1]] <- ggplot2::annotate("text",
          x = lab_x, y = y[i], label = nm,
          size = 7.5 / ggplot2::.pt, fontface = "bold", hjust = 1,
          vjust = 0.5, color = "#333333")
      }
    }
  }

  }

  L
}


# ── 6-panel locus plot: panel functions ──

#' Panel: phasediff - HP1 vs HP2 methylation difference curve
#
#' One curve per HP-paired virtual-sample group: the pointwise
#' difference of the two haplotypes'
#' smoothed methylation curves, drawn with the pair's sample colour
#' (overridden by \code{phase_colors} when given). Drawn below the smooth
#' panel; the y window is the fraction range the caller maps the curve
#' onto (the smooth panel's window, or a \code{phasediff_ylim} override).
#
#' @param diff_data data.frame with genomic_pos / meth_diff / sample.
#' @param ymin,ymax The value range the curve's y window spans (the caller
#'   maps meth_diff onto the band with exactly this window, so the tick
#'   labels read the same scale the curve is drawn on). A negative \code{ymin}
#'   (e.g. from \code{phasediff_ylim} or its default 0.02 floor gap) is
#'   window only - the printed ticks and labels start at 0.
#' @inheritParams panel_mod_freq
#' @keywords internal
panel_phasediff <- function(diff_data, r_start, r_end, yb, yt, phasediff_h,
    frame_xlim = NULL,
    hilites = NULL, highlight_alpha = 0.25,
    x_col = "genomic_pos",
    labels = NULL, colors = NULL,
    phased_linewidth = 1, phasediff_alpha = 0.85,
    ymin = 0, ymax = 1,
    gutter = NULL, track_labels = NULL, no_text = FALSE,
    panel_label_size = 3.5) {
  L <- list()
  gutter <- gutter %||% .LOCUS_GUTTER_DEFAULT

  # Highlight background rects
  for (h in hilites) {
    L[[length(L) + 1]] <- ggplot2::annotate("rect",
      xmin = h$start, xmax = h$end, ymin = yb, ymax = yt,
      fill = h$color, alpha = highlight_alpha)
  }

  # Numeric tick ladder (gxh 26-9-30: the panel had guides but no values,
  # so the axis was unreadable). Driven by the caller's data window - the
  # same (ymin, ymax) the diff values are mapped onto - not a fixed 0-1.
  # The PRINTED ticks start at 0, not at the window floor: the difference
  # is >= 0, so the -0.02 tick the deep default floor produced read as a
  # bug (gxh 26-10-3) - the floor keeps its frame, the ticks + numbers
  # start at the 0.00 baseline.
  fx1 <- frame_xlim[1] %||% r_start
  fx2 <- frame_xlim[2] %||% r_end
  pd_range <- max(ymax - ymin, 1e-9)
  pd_ticks <- pretty(c(ymin, ymax), n = 5)
  pd_ticks <- unique(signif(c(0, ymax, pd_ticks), 10))
  pd_ticks <- sort(pd_ticks[pd_ticks >= 0 & pd_ticks <= ymax + 1e-9])
  pd_bottom <- max(ymin, 0)   # lowest printed level, for label nudging
  # A window floor just under 0 can print two labels one hundredth apart
  # (the 0.00 baseline and an interior 0.02), which no font size survives.
  # Drop ladder labels closer than a text line IN DATA units (the endpoint
  # ticks are the candidates to go: an interior level's number says the
  # level better than a frame value); the in-panel lines are gone, the
  # gutter carries the whole ladder.
  if (length(pd_ticks) > 1L) {
    min_gap <- diff(range(pd_ticks)) * 0.045
    keep <- rep(TRUE, length(pd_ticks))
    ord <- order(pmin(abs(pd_ticks - ymin), abs(pd_ticks - ymax)),
                 decreasing = TRUE)  # interior ticks first
    for (t in ord) {
      nb <- keep[t]; i <- t - 1L
      while (i >= 1L) { if (keep[i] && pd_ticks[t] - pd_ticks[i] < min_gap) nb <- FALSE; i <- i - 1L }
      i <- t + 1L
      while (i <= length(pd_ticks)) { if (keep[i] && pd_ticks[i] - pd_ticks[t] < min_gap) nb <- FALSE; i <- i + 1L }
      keep[t] <- nb
    }
    pd_labels <- pd_ticks[keep]
  } else pd_labels <- pd_ticks
  for (ft in pd_ticks) {
    ly <- yb + (ft - ymin) / pd_range * phasediff_h
    ly <- pmin(yt, pmax(yb, ly))
    # The zero level keeps its darker draw (the raw-prob band darkens its 0
    # line the same way): with a phasediff_ylim window below zero it is the
    # baseline just off the floor - the one reference that means something
    # (gxh 26-10-11 review: interior gridlines out, baselines stay).
    is_zero <- abs(ft) < 1e-9
    if (is_zero) {
      L[[length(L) + 1]] <- ggplot2::annotate("segment",
        x = fx1, xend = fx2, y = ly, yend = ly,
        color = "#BBBBBB", linewidth = 0.3)
    }
    # One gutter slot cannot hold both a numeric ladder and the composer's
    # sample names, so the ticks + numbers yield to the names (their
    # in-panel gridlines stay) - same rule as the smooth band.
    if (is.null(track_labels)) {
      L[[length(L) + 1]] <- ggplot2::annotate("segment",
        x = locus_gutter_x(gutter[["tick"]], frame_xlim, r_start, r_end),
            xend = locus_gutter_x(0, frame_xlim, r_start, r_end),
        y = ly, yend = ly, color = "#666666", linewidth = 0.25)
      # Edge labels are nudged half a text line into the band so they do not
      # sit on the shared boundary line: this band's top label meets the
      # frequency band's own 0.00 there, its bottom the coverage band's top
      # label. Symmetric top and bottom, or the band reads lopsided
      # (gxh 26-9-14).
      label_y <- ly
      if (ft <= pd_bottom + 1e-9) label_y <- yb + 0.045
      if (ft >= ymax - 1e-9) label_y <- yt - 0.045
      if (!ft %in% pd_labels) next
      L[[length(L) + 1]] <- ggplot2::annotate("text",
        x = locus_gutter_x(gutter[["text"]], frame_xlim, r_start, r_end),
        y = label_y,
        label = sprintf("%.2f", ft), hjust = 1, size = 2.2, color = "#333333")
    }
  }

  # One difference curve per HP pair (per sample). Colour: the pair's sample
  # colour, carried in `sample_color` (phase_colors overrides land there
  # through the reads/smooth path); the labels/colors fallback serves
  # hand-built diff frames.
  for (smp in unique(as.character(diff_data$sample))) {
    kd <- diff_data[diff_data$sample == smp, , drop = FALSE]
    kd <- kd[order(kd[[x_col]]), , drop = FALSE]
    col <- "#999999"
    if ("sample_color" %in% names(kd) && !is.na(kd$sample_color[1])) {
      col <- kd$sample_color[1]
    } else {
      si <- match(smp, labels)
      if (!is.na(si)) {
        if (!is.null(names(colors)) && smp %in% names(colors)) {
          col <- unname(colors[[smp]])
        } else if (si <= length(colors)) {
          col <- colors[si]
        }
      }
    }
    L[[length(L) + 1]] <- ggplot2::geom_line(
      data = kd,
      ggplot2::aes(x = .data[[x_col]], y = .data$yplot),
      color = col, linewidth = phased_linewidth,
      alpha = phasediff_alpha, na.rm = TRUE)
  }

  # Frame box (the band's rule; every band frames itself)
  L[[length(L) + 1]] <- ggplot2::annotate("rect",
    xmin = fx1, xmax = fx2, ymin = yb, ymax = yt,
    fill = NA, color = "#444444", linewidth = 0.3)

  # Rotated panel name in the LADDER gutter - this band now draws a numeric
  # ladder, so the name must clear it (same slot the Coverage name uses; the
  # narrow slot put the name on top of the tick numbers). Yields to a
  # composer's shared label column like every other band.
  if (!no_text && is.null(track_labels)) {
    L[[length(L) + 1]] <- ggplot2::annotate("text",
      x = locus_gutter_x(gutter[["name_ladder"]], frame_xlim, r_start, r_end),
      y = (yb + yt) / 2, label = "Phasediff", angle = 90,
      size = panel_label_size, color = "#333333", hjust = 0.5)
  }
  if (!is.null(track_labels) && length(track_labels) > 0 &&
      "sample" %in% names(diff_data)) {
    lab_x <- locus_gutter_x(gutter[["name"]], frame_xlim, r_start, r_end)
    lab_h <- graphics::strwidth("M", units = "inches", cex = 7.5 / ggplot2::.pt)
    pd_samples <- unique(as.character(diff_data$sample))
    y <- vapply(pd_samples, function(fs) {
      mean(range(diff_data$yplot[diff_data$sample == fs]))
    }, numeric(1))
    y <- rev(spread_track_labels(rev(y), range(diff_data$yplot), lab_h))
    for (i in seq_along(pd_samples)) {
      idx <- match(pd_samples[i], track_labels)
      nm <- track_labels[if (is.na(idx)) 1 else idx]
      if (!is.na(nm) && nzchar(nm)) {
        L[[length(L) + 1]] <- ggplot2::annotate("text",
          x = lab_x, y = y[i], label = nm,
          size = 7.5 / ggplot2::.pt, fontface = "bold", hjust = 1,
          vjust = 0.5, color = "#333333")
      }
    }
  }

  L
}

# Variant strip (27-11 PDF): the shared-VCF markers on a thin band directly
# above the reads panel - one row unphased, HP1/HP2 two rows phased (thin
# dashed separator). Fill and shape arrive pre-computed on the table (fill =
# per-type palette, or the phase colours phased; shape = per-type pch). Not
# exported; panel_phasediff is the precedent for internal band builders.
panel_variants <- function(variants, r_start, r_end, yb, yt, variants_h,
    frame_xlim = NULL,
    hilites = NULL, highlight_alpha = 0.25,
    two_rows = FALSE,
    variant_size = 4,
    band_mm = NULL,
    gutter = NULL, track_labels = NULL, no_text = FALSE,
    panel_label_size = 3.5) {
  L <- list()
  gutter <- gutter %||% .LOCUS_GUTTER_DEFAULT
  fx1 <- frame_xlim[1] %||% r_start
  fx2 <- frame_xlim[2] %||% r_end

  # Highlight background rects
  for (h in hilites) {
    L[[length(L) + 1]] <- ggplot2::annotate("rect",
      xmin = h$start, xmax = h$end, ymin = yb, ymax = yt,
      fill = h$color, alpha = highlight_alpha)
  }

  pad <- variants_h * (if (two_rows) 0.07 else 0.18)
  y0 <- yb + pad
  y1 <- yt - pad
  cell_h <- NULL
  if (two_rows) {
    # Rows split the FULL band at its midpoint and each glyph centres in its
    # own true half. Centring inside the padded halves (pad carved off the
    # outer edges only) left every row anchor a full `pad` closer to the
    # central dash than to the frames, so both rows read as pinned to the
    # separator with all the slack at the outer edges. Clearance from the
    # lines comes from the glyph size cap below, not from moving anchors.
    # HP1 keeps the BOTTOM row: reads pack bottom-up (sample 1 / HP1 lowest,
    # HP2 above), so the strip counting hp_row from the band floor shares
    # the reads panel's reading order.
    cell_h <- (yt - yb) / 2
    mid <- yb + cell_h
    hp <- if (!is.null(variants$hp_row) && !any(is.na(variants$hp_row)))
      variants$hp_row else rep(1L, nrow(variants))
    variants$marker_y <- ifelse(hp == 1L, yb + cell_h * 0.5, mid + cell_h * 0.5)
    L[[length(L) + 1]] <- ggplot2::annotate("segment",
      x = fx1, xend = fx2, y = mid, yend = mid,
      color = "#CCCCCC", linewidth = 0.2, linetype = "dashed")
    # HP row tags at the frame's right edge, inside the band
    L[[length(L) + 1]] <- ggplot2::annotate("text",
      x = fx2 - (fx2 - fx1) * 0.006, y = yb + cell_h * 0.5,
      label = "HP1", hjust = 1, vjust = 0.5, size = 2.2, color = "#666666")
    L[[length(L) + 1]] <- ggplot2::annotate("text",
      x = fx2 - (fx2 - fx1) * 0.006, y = mid + cell_h * 0.5,
      label = "HP2", hjust = 1, vjust = 0.5, size = 2.2, color = "#666666")
  } else {
    variants$marker_y <- (y0 + y1) / 2
  }

  # Marker diameter caps at a fixed share of the CELL height (ggplot point
  # size reads ~1 mm per size unit): a fixed `variant_size` on a thin band
  # draws glyphs as tall as the row itself, so the triangle ink - widest at
  # its base - lands 1-2 px from the separator and the frame no matter how
  # the rows are centred. `band_mm` is millimetres per DATA unit, so the
  # cell's millimetre height is band_mm * its data extent. 55 percent leaves
  # ~0.2 of the cell clear on each side - symmetric against the dash AND the
  # frames; a smaller `variant_size` still wins.
  sz <- variant_size
  if (!is.null(band_mm) && band_mm > 0) {
    row_mm <- band_mm * (if (two_rows) cell_h else y1 - y0)
    sz <- min(variant_size, 0.55 * row_mm)
  }

  # R's triangle glyphs carry their ink box r/4 off the anchor (r = glyph
  # radius, 0.584*sz mm measured on a device): down-pointing pch (6, 25)
  # hang r/4 LOW (flat edge +r/2, apex -r), up-pointing (2, 17, 24) sit
  # r/4 HIGH. Moving the anchor by r/4 (~0.15*sz mm) toward the missing
  # half re-centres the box - top edge and apex equidistant from the cell
  # centre. `band_mm` converts the nudge into data units; other shapes
  # centre exactly and stay untouched.
  sh <- if (!is.null(variants$shape)) variants$shape else 25L
  tri <- which(sh %in% c(2L, 6L, 17L, 24L, 25L))
  if (length(tri) > 0 && !is.null(band_mm) && band_mm > 0) {
    down <- sh[tri] %in% c(6L, 25L)
    variants$marker_y[tri] <- variants$marker_y[tri] +
      ifelse(down, 0.15, -0.15) * sz / band_mm
  }

  fl <- if (!is.null(variants$fill)) variants$fill else
    (if (!is.null(variants$color)) variants$color else "#E41A1C")
  sh <- if (!is.null(variants$shape)) variants$shape else 25L
  # Only the fillable pch (21-25) split fill (type/phase colour) from stroke;
  # pch 0-20 ignore `fill` and are drawn entirely by `colour`, so they take
  # the type colour directly - a solid `triangle` (17) used to come out black
  # against its own palette entry. Neutral stroke on 21-25 keeps filled keys
  # crisp against the band.
  border_col <- ifelse(!is.na(sh) & sh >= 21 & sh <= 25, "#333333", fl)
  L[[length(L) + 1]] <- ggplot2::geom_point(
    data = variants,
    ggplot2::aes(x = .data$pos, y = .data$marker_y),
    fill = fl, shape = sh, size = sz,
    color = border_col, stroke = 0.3)

  # Frame box (every band frames itself; the band's own rule)
  L[[length(L) + 1]] <- ggplot2::annotate("rect",
    xmin = fx1, xmax = fx2, ymin = yb, ymax = yt,
    fill = NA, color = "#444444", linewidth = 0.3)

  # Rotated panel name in the narrow (no-ladder) gutter slot
  if (!no_text && is.null(track_labels)) {
    L[[length(L) + 1]] <- ggplot2::annotate("text",
      x = locus_gutter_x(gutter[["name"]], frame_xlim, r_start, r_end),
      y = (yb + yt) / 2, label = "Variants", angle = 90,
      size = panel_label_size, color = "#333333", hjust = 0.5)
  }

  L
}

#' Smoothed methylation fraction panel
#'
#' @param smooth_data data.frame with genomic_pos, meth_frac, sample, yplot columns.
#' @param x_col Column holding the drawn x positions (`"x_mod"` when the panel
#'   sits below the mod-link fan, i.e. in mod space); `"genomic_pos"` default.
#' @param sample_order Character vector of sample display order.
#' @param labels Named character vector mapping sample IDs to display labels.
#' @param colors Named character vector mapping sample IDs to colors.
#' @param r_start,r_end Region bounds for x-axis.
#' @param yb,yt Panel y bounds (bottom, top).
#' @param ymin,smax Methylation fraction axis range.
#' @param smoothed_h Panel height in plot units.
#' @param frame_xlim Drawn x limits of the frame; `NULL` = `c(r_start, r_end)`.
#' @param hilites List of highlight regions (`start`, `end`, `color`) drawn
#'   behind the curves.
#' @param highlight_alpha Fill transparency for `hilites`.
#' @param show_meth_heatmap If TRUE, render as geom_tile instead of geom_line.
#' @param ht_color,ht_range Heatmap-mode colour gradient and its value range.
#' @param multi_mod If TRUE, curves are coloured by the mod registry
#'   (`mod_colors`) instead of the sample colour.
#' @param mod_colors Mod-name-to-colour vector used when `multi_mod = TRUE`.
#' @param smooth_linewidth,smooth_line_alpha Line styling.
#' @param track_labels Right-aligned sample names drawn just left of the frame
#'   (one per sample, centred on the sample line's own y window): the label
#'   column a composer such as [plot_multiomics()] shares across every band.
#'   `NULL` (default) draws none. Length must match the samples; entries set
#'   to `""` or `NA` skip that sample's label.
#' @param no_text If TRUE, suppress panel labels.
#' @param gutter Left-gutter offsets (tick marks, ladder labels, panel names) as
#'   fractions of the drawn span: `c(tick, text, name, name_ladder)`. `NULL`
#'   falls back to `.LOCUS_GUTTER_DEFAULT` - the constants a 10-inch-wide
#'   figure used to get. [plot_locus()] derives them from the plot width and
#'   the text it measures, so the gutter hugs the frame whatever the region
#'   size.
#' @return A list of ggplot2 layers.
#' @export
panel_smooth <- function(smooth_data, sample_order, labels, colors,
    r_start, r_end, yb, yt, ymin, smax, smoothed_h,
    frame_xlim = NULL,
    hilites = NULL, highlight_alpha = 0.25,
    show_meth_heatmap = FALSE, smooth_linewidth = 1, smooth_line_alpha = 1,
    ht_color = NULL, ht_range = NULL,
    multi_mod = FALSE, no_text = FALSE, mod_colors = MOD_COLORS,
    x_col = "genomic_pos",
    gutter = NULL, track_labels = NULL) {
  L <- list()
  gutter <- gutter %||% .LOCUS_GUTTER_DEFAULT


  # Highlight background rects
  for (h in hilites) {
    L[[length(L) + 1]] <- ggplot2::annotate("rect",
      xmin = h$start, xmax = h$end, ymin = yb, ymax = yt,
      fill = h$color, alpha = highlight_alpha)
  }

  fx1 <- frame_xlim[1] %||% r_start
  fx2 <- frame_xlim[2] %||% r_end

  if (!is.null(smooth_data) && nrow(smooth_data) > 0) {
    L[[length(L) + 1]] <- ggplot2::annotate("segment",
      x = fx1, xend = fx2, y = yb, yend = yb,
      color = "#666666", linewidth = 0.25)

    if (show_meth_heatmap) {
      hl <- layer_smoothed_heatmap(smooth_data, yb, yt,
        sample_order = sample_order,
        ht_color = ht_color, ht_range = ht_range, x_col = x_col)
      for (hlayer in hl) L[[length(L) + 1]] <- hlayer
    } else {
      # Axis ticks from the FULL window inclusive of both endpoints (inner
      # levels stay strict); the endpoints are always added as explicit
      # ticks so a c(0, 0.7) window reads 0.00 ... 0.70 even though pretty()
      # would stop at 0.60 (gxh 26-9-10).
      f_ticks <- pretty(c(ymin, smax), n = 5)
      f_ticks <- unique(signif(c(ymin, smax, f_ticks), 10))
      f_ticks <- sort(f_ticks[f_ticks >= ymin - 1e-9 & f_ticks <= smax + 1e-9])
      # In-panel horizontal gridlines are GONE (gxh 26-10-11): the gutter
      # ticks + numbers are the only y reference.
      for (ft in f_ticks) {
        fy_pos <- yb + (ft - ymin) / (smax - ymin) * smoothed_h
        fy_pos <- pmin(yt, pmax(yb, fy_pos))
        # The gutter ticks + numbers give way when sample names occupy the
        # name column (a composer's shared label column, gxh 26-9-25): one
        # slot cannot hold both, and the bigWig tracks above draw no ladder.
        if (is.null(track_labels)) {
          L[[length(L) + 1]] <- ggplot2::annotate("segment",
            x = locus_gutter_x(gutter[["tick"]], frame_xlim, r_start, r_end),
            xend = locus_gutter_x(0, frame_xlim, r_start, r_end),
            y = fy_pos, yend = fy_pos, color = "#666666", linewidth = 0.25)
          # The band boundary is shared with the neighbouring band, which prints
          # its own edge label on it, so two numbers landed on top of each other
          # (the raw-probability band's 0.00 under this band's 1.00). Nudge the
          # top label half a text line into its own band instead of sitting it on
          # the boundary (gxh 26-9-14).
          label_y <- if (ft >= max(f_ticks) - 1e-9) fy_pos - 0.045 else fy_pos
          L[[length(L) + 1]] <- ggplot2::annotate("text",
            x = locus_gutter_x(gutter[["text"]], frame_xlim, r_start, r_end), y = label_y,
            label = sprintf("%.2f", ft), hjust = 1, size = 2.2, color = "#333333")
        }
      }
      if (multi_mod) {
        for (mn in unique(smooth_data$mod_name)) {
          sd_smooth <- smooth_data[smooth_data$mod_name == mn, , drop = FALSE]
          if (nrow(sd_smooth) > 0) {
            sd_smooth$yplot <- pmax(yb + smoothed_h * 0.04, pmin(yt - smoothed_h * 0.04, sd_smooth$yplot))
            L[[length(L) + 1]] <- ggplot2::geom_line(
              data = sd_smooth,
              ggplot2::aes(x = .data[[x_col]],
                           y = .data$yplot,
                           color = .data$mod_name,
                           linetype = .data$sample),
              linewidth = smooth_linewidth, alpha = smooth_line_alpha)
          }
        }
        L[[length(L) + 1]] <- ggplot2::scale_color_manual(
          values = mod_colors, name = "Modification", drop = TRUE,
          )
      } else {
        for (s in sample_order) {
          sd_smooth <- smooth_data[smooth_data$sample == labels[s], , drop = FALSE]
          if (nrow(sd_smooth) > 0) {
            sd_smooth$yplot <- pmax(yb + smoothed_h * 0.04, pmin(yt - smoothed_h * 0.04, sd_smooth$yplot))
            L[[length(L) + 1]] <- ggplot2::geom_line(
              data = sd_smooth,
              ggplot2::aes(x = .data[[x_col]], y = .data$yplot, color = .data$sample),
              linewidth = smooth_linewidth, alpha = smooth_line_alpha,
              linetype = strand_linetype(labels[s]))
          }
        }
      }
    }
    L[[length(L) + 1]] <- ggplot2::annotate("rect",
      xmin = frame_xlim[1] %||% r_start, xmax = frame_xlim[2] %||% r_end,
      ymin = yb, ymax = yt,
      fill = NA, color = "#444444", linewidth = 0.3)
  } else {
    L[[length(L) + 1]] <- ggplot2::annotate("segment",
      x = fx1, xend = fx2, y = yb, yend = yb,
      color = "#666666", linewidth = 0.25)
    L[[length(L) + 1]] <- ggplot2::annotate("rect",
      xmin = frame_xlim[1] %||% r_start, xmax = frame_xlim[2] %||% r_end,
      ymin = yb, ymax = yt,
      fill = NA, color = "#444444", linewidth = 0.3)
    if (!no_text) {
      L[[length(L) + 1]] <- ggplot2::annotate("text",
        x = (r_start + r_end) / 2, y = (yb + yt) / 2,
        label = "Insufficient coverage", size = 3, color = "#666666", hjust = 0.5)
    }
  }

  # Optional per-sample names in the shared left label column (right-aligned
  # against the frame): one row per sample, centred on the sample line's own
  # y window so the name sits beside the line it names. Per-sample y windows
  # overlap heavily in practice (the lines share one scale), so the centres
  # get a one-dimensional de-collision pass: sort by y, then push overlapping
  # labels apart to a minimum pitch of one line height, clamped to the band.
  # Needs a numeric yplot - in heatmap mode the tiles have none, so labels
  # are skipped.
  if (!is.null(track_labels) && !is.null(smooth_data) && nrow(smooth_data) > 0 &&
      !is.null(smooth_data$yplot)) {
    lab_x <- locus_gutter_x(gutter[["name"]], frame_xlim, r_start, r_end)
    n_s <- max(length(sample_order), length(labels))
    track_labels <- rep_len(track_labels, n_s)
    keep <- sample_order[vapply(sample_order, function(s) {
      nm <- track_labels[s]
      !is.na(nm) && nzchar(nm) &&
        length(smooth_data$yplot[smooth_data$sample %in% labels[s]]) > 0
    }, logical(1))]
    if (length(keep) > 0) {
      lab_h <- graphics::strwidth("M", units = "inches", cex = 7.5 / ggplot2::.pt)
      band <- range(smooth_data$yplot)
      # Own-window centres first, then the shared de-collision pass: labels
      # keep the declared sample order (top of the stack = the first sample).
      y <- vapply(keep, function(s) {
        ys <- smooth_data$yplot[smooth_data$sample %in% labels[s]]
        mean(range(ys))
      }, numeric(1))
      # The reads panel packs sample 1 at the BOTTOM of its block stack, so
      # the shared label column reads bottom-up like the read blocks: spread
      # in reversed order (last sample = topmost label) and map back.
      y <- rev(spread_track_labels(rev(y), band, lab_h))
      for (i in seq_along(keep)) {
        s <- keep[i]
        L[[length(L) + 1]] <- ggplot2::annotate("text",
          x = lab_x, y = y[i], label = track_labels[s],
          size = 7.5 / ggplot2::.pt, fontface = "bold", hjust = 1,
          vjust = 0.5, color = "#333333")
      }
    }
  }

  L
}


#' Raw probability / LLR panel
#'
#' @param meth_data data.frame with pos, probability, y_rawstat columns.
#' @param x_col Column holding the drawn x positions (`"x_mod"` when the panel
#'   sits below the mod-link fan); `"pos"` default.
#' @param r_start,r_end Region bounds.
#' @param yb,yt Panel y bounds.
#' @param frame_xlim Drawn x limits of the frame; `NULL` = `c(r_start, r_end)`.
#' @param hilites List of highlight regions (`start`, `end`, `color`) drawn
#'   behind the panel.
#' @param highlight_alpha Fill transparency for `hilites`.
#' @param mod_prob_label Y-axis label text.
#' @param no_text If TRUE, suppress label.
#' @param panel_label_size Panel label text size.
#' @param size,color Dot size and colour (ramp if length >= 2, else flat) for the
#'   probability dots.
#' @param alpha Dot transparency; `NULL` maps the probability onto alpha.
#' @param raw_color Legacy colour argument, used only when `color` is `NULL`
#'   (`"gradient"` = the diverging blue (0) to red (1) ramp).
#' @param x_col Column holding the drawn x positions (`"x_mod"` when the panel
#'   sits below the mod-link fan); `"pos"` default.
#' @param track_labels Named label vector drawn in the gutter beside the
#'   panel; `NULL` hides them.
#' @param gutter Left-gutter offsets (tick marks, ladder labels, panel names) as
#'   fractions of the drawn span: `c(tick, text, name, name_ladder)`. `NULL`
#'   falls back to `.LOCUS_GUTTER_DEFAULT` - the constants a 10-inch-wide
#'   figure used to get. [plot_locus()] derives them from the plot width and
#'   the text it measures, so the gutter hugs the frame whatever the region
#'   size.
#' @return A list of ggplot2 layers.
#' @export
panel_raw_prob <- function(meth_data, r_start, r_end, yb, yt,
    frame_xlim = NULL,
    hilites = NULL, highlight_alpha = 0.25,
    mod_prob_label = "LLR/Prob", size = 0.6, color = NULL, alpha = NULL,
    no_text = FALSE,
    raw_color = "gradient", gutter = NULL, panel_label_size = 2.8,
    x_col = "pos", track_labels = NULL) {
  L <- list()
  gutter <- gutter %||% .LOCUS_GUTTER_DEFAULT


  for (h in hilites) {
    L[[length(L) + 1]] <- ggplot2::annotate("rect",
      xmin = h$start, xmax = h$end, ymin = yb, ymax = yt,
      fill = h$color, alpha = highlight_alpha)
  }

  # Probability reference LINES with axis ticks: y_rawstat maps probability
  # 0-1 onto the yb-yt band. In-panel gridlines are GONE (gxh 26-10-11) -
  # only the baseline stays, the ticks + small numeric labels (outside the
  # panel, in the left margin) make the band readable as an axis.
  p_ticks <- c(0, 0.5, 1)
  for (p in p_ticks) {
    if (p == 0) {
      L[[length(L) + 1]] <- ggplot2::annotate("segment",
        x = frame_xlim[1] %||% r_start, xend = frame_xlim[2] %||% r_end,
        y = yb, yend = yb, color = "#BBBBBB", linewidth = 0.15)
    }
    # One gutter slot cannot hold both a numeric ladder and the composer's
    # sample names, so the ticks + numbers yield to the names - same rule
    # as the smooth band (gxh 26-9-28).
    if (is.null(track_labels)) {
      L[[length(L) + 1]] <- ggplot2::annotate("segment",
        x = locus_gutter_x(gutter[["tick"]], frame_xlim, r_start, r_end),
            xend = locus_gutter_x(0, frame_xlim, r_start, r_end),
        y = yb + p * (yt - yb), yend = yb + p * (yt - yb),
        color = "#666666", linewidth = 0.25)
      # Edge labels are nudged half a text line into the band so they do not sit
      # on the shared boundary line: 0.00 under the smoothed band's 1.00, 1.00
      # against the link fan's frame above. Symmetric top and bottom, or the band
      # reads lopsided (gxh 26-9-14).
      label_y <- yb + p * (yt - yb)
      if (p <= 1e-9) label_y <- yb + 0.045
      if (p >= 1 - 1e-9) label_y <- yt - 0.045
      L[[length(L) + 1]] <- ggplot2::annotate("text",
        x = locus_gutter_x(gutter[["text"]], frame_xlim, r_start, r_end),
        y = label_y,
        label = sprintf("%.2f", p), hjust = 1, size = 2.2, color = "#333333")
    }
  }

  raw_data <- meth_data[!is.na(meth_data$y_rawstat), , drop = FALSE]
  if (nrow(raw_data) > 0) {
    # Dots are coloured by their probability (blue = canonical end, red =
    # modified end) unless the caller pins one colour, so the colour itself
    # carries the value, not just the height. Colours are baked per point via
    # I() (identity scale) because the figure's single colour aesthetic belongs
    # to the sample legend - a ggplot colour scale here would collide with it
    # (and a continuous one aborts the draw against the discrete sample scale).
    cols <- color %||% if (identical(raw_color, "gradient"))
      c("#2166AC", "#F4A582", "#D7301F") else raw_color
    if (length(cols) >= 2L)
      raw_data$dot_col <- I(grDevices::colorRampPalette(cols)(101)[
        pmin(101, pmax(1, round(raw_data$probability * 100 + 1)))])
    # alpha unset = the probability is the transparency; set = one fixed value
    # for every dot (the mapping is dropped with it).
    mp <- if (is.null(alpha))
      ggplot2::aes(x = .data[[x_col]], y = .data$y_rawstat, alpha = .data$probability)
    else
      ggplot2::aes(x = .data[[x_col]], y = .data$y_rawstat)
    # `alpha = NULL` in the geom's own arguments counts as an empty aesthetic
    # and makes ggplot2 warn on every draw, so it is only passed when set.
    point_args <- list(data = raw_data, mapping = mp, size = size,
                       shape = 19, show.legend = FALSE,
                       color = if (length(cols) >= 2L) raw_data$dot_col else cols)
    if (!is.null(alpha)) point_args$alpha <- alpha
    L[[length(L) + 1]] <- do.call(ggplot2::geom_point, point_args)
  }
  L[[length(L) + 1]] <- ggplot2::annotate("rect",
    xmin = frame_xlim[1] %||% r_start, xmax = frame_xlim[2] %||% r_end,
    ymin = yb, ymax = yt,
    fill = NA, color = "#444444", linewidth = 0.3)
  if (!no_text) {
    L[[length(L) + 1]] <- ggplot2::annotate("text",
      x = locus_gutter_x(gutter[["name_ladder"]], frame_xlim, r_start, r_end), y = (yb + yt) / 2,
      label = mod_prob_label, angle = 90, size = panel_label_size, color = "#333333",
      hjust = 0.5)
  }

  L
}


#' Mod-space link panel
#'
#' Draws diagonal gray connector lines between the reads panel (genomic
#' coordinates, top) and the smoothed-frequency panel (mod-space
#' compressed coordinates, bottom). The
#' top edge of the link panel aligns
#' with genomic positions while the bottom edge follows the compressed
#' mod-space rank positions, creating the characteristic diagonal
#' "fan" pattern.
#'
#' The bottom edge is `mod_frame_x()` - the same map the panels below the fan
#' are drawn with - so a connector terminates on the point of the curve it
#' refers to.
#'
#' @param link_data data.frame with x_top, x_bot, yb, yt columns.
#' @param r_start,r_end Region bounds.
#' @param yb,yt Panel y bounds.
#' @param hilites Highlight rectangles, one list per entry with start/end/color.
#' @param highlight_alpha Alpha of the highlight rectangles.
#' @param frame_xlim Drawn x range; the frame rect and gutter labels anchor on
#'   it (falls back to `r_start`/`r_end`).
#' @param gutter Left-gutter offsets (tick/text/name fractions of the span);
#'   `NULL` falls back to `.LOCUS_GUTTER_DEFAULT`.
#' @param panel_label_size Font size for the rotated panel name.
#' @param no_text If TRUE, suppress the panel name.
#' @return A list of ggplot2 layers.
#' @export
panel_mod_link <- function(link_data, r_start, r_end, yb, yt,
    hilites = NULL, highlight_alpha = 0.25,
    frame_xlim = NULL, gutter = NULL,
    panel_label_size = 2.2, no_text = FALSE) {
  gutter <- gutter %||% .LOCUS_GUTTER_DEFAULT
  L <- list()

  if (nrow(link_data) > 0) {
    # Split links: those with x_top inside any highlight region get
    # recoloured with the highlight tint; the rest stay gray.
    in_hl <- rep(FALSE, nrow(link_data))
    hl_color <- rep(NA_character_, nrow(link_data))
    for (h in hilites) {
      mask <- link_data$x_top >= h$start & link_data$x_top <= h$end
      in_hl <- in_hl | mask
      hl_color[mask] <- h$color
    }

    if (any(!in_hl)) {
      L[[length(L) + 1]] <- ggplot2::geom_segment(
        data = link_data[!in_hl, , drop = FALSE],
        ggplot2::aes(x = .data$x_top, xend = .data$x_bot,
                     y = .data$yt,  yend = .data$yb),
        color = "#AAAAAA", alpha = 0.5, linewidth = 0.25)
    }
    if (any(in_hl)) {
      hl_df <- link_data[in_hl, , drop = FALSE]
      hl_df$hl_color <- hl_color[in_hl]
      L[[length(L) + 1]] <- ggplot2::geom_segment(
        data = hl_df,
        ggplot2::aes(x = .data$x_top, xend = .data$x_bot,
                     y = .data$yt,  yend = .data$yb,
                     color = I(.data$hl_color)),
        alpha = 0.8, linewidth = 0.3)
    }
  }

  # Panel frame + rotated name. Every band frames itself (the theme's border
  # is blanked). The fan's connectors deliberately OVERFLOW the band by the
  # inter-panel GAP on both ends - their whole point is to bridge the reads
  # panel above to the aggregate panels below - so the frame anchors on the
  # INK extent, not the band: it sits flush against the neighbours' frames and
  # no line pokes outside it (a band-tight frame left the connector ends
  # crossing the border into the gaps, gxh 26-9-25).
  fyb <- if (nrow(link_data) > 0) min(link_data$yb) else yb
  fyt <- if (nrow(link_data) > 0) max(link_data$yt) else yt
  L[[length(L) + 1]] <- ggplot2::annotate("rect",
    xmin = frame_xlim[1] %||% r_start, xmax = frame_xlim[2] %||% r_end,
    ymin = fyb, ymax = fyt,
    fill = NA, color = "#444444", linewidth = 0.3)
  if (!no_text) {
    L[[length(L) + 1]] <- ggplot2::annotate("text",
      x = locus_gutter_x(gutter[["name"]], frame_xlim, r_start, r_end),
      y = (fyb + fyt) / 2,
      label = "Links", angle = 90, size = panel_label_size,
      color = "#333333", hjust = 0.5)
  }

  L
}


# Strand-split line style: the `+` track keeps the caller's style, the `-`
# track is dashed. A light/dark pair of the same hue was not readable at a
# glance (gxh 26-9-10), so strand identity rides the line style as well as the
# colour. Labels without a strand suffix (or `split_strand = FALSE`) are
# returned unchanged, so single-strand plots look exactly as before.
strand_linetype <- function(label, base = "solid") {
  if (length(label) == 0L || is.na(label)) return(base)
  if (grepl("_-$", label)) "dashed" else base
}

#' Coverage track panel
#'
#' @param coverage_data data.frame with pos, count, and optionally sample
#'   columns (a sample column switches the panel to per-sample lines).
#' @param x_col Column holding the drawn x positions (`"x_mod"` when the panel
#'   sits below the mod-link fan, where the per-bin track has already been
#'   resampled onto the called sites); `"pos"` default.
#' @param r_start,r_end Region bounds.
#' @param yb,yt Panel y bounds.
#' @param coverage_h Panel height.
#' @param coverage_ylim Coverage y-axis range `c(min, max)`; `NULL`/`NA` leaves
#'   an end automatic. Numeric tick labels are drawn in the left gutter.
#' @param coverage_linetype,coverage_linewidth Per-sample coverage line styling.
#' @param coverage_smooth Smoothing window (in bins) for the per-bin track; 1
#'   or below draws raw bins.
#' @param coverage_nbins Number of bins used to resample the per-bin coverage
#'   track before drawing.
#' @param frame_xlim Drawn x-range; `NULL` derives it from r_start/r_end. The
#'   fan's mod-space panels pass their own mapped limits here.
#' @param hilites Highlight rectangles, one list per entry with start/end/color.
#' @param highlight_alpha Alpha of the highlight rectangles.
#' @param no_text If TRUE, suppress label.
#' @param panel_label_size Size of the panel name text in the left gutter.
#' @param cov_colors Named colour vector for per-sample coverage lines; unnamed
#'   samples fall back to the default palette.
#' @param gutter Left-gutter offsets (tick marks, ladder labels, panel names) as
#'   fractions of the drawn span: `c(tick, text, name, name_ladder)`. `NULL`
#'   falls back to `.LOCUS_GUTTER_DEFAULT` - the constants a 10-inch-wide
#'   figure used to get. [plot_locus()] derives them from the plot width and
#'   the text it measures, so the gutter hugs the frame whatever the region
#'   size.
#' @param x_col Column holding the drawn x positions (`"x_mod"` when the panel
#'   sits below the mod-link fan, where the per-bin track has already been
#'   resampled onto the called sites); `"pos"` default.
#' @param split_tracks If TRUE, strand-split coverage tracks render as two rows
#'   (`+` above `-`).
#' @param track_labels Labels for split coverage tracks; `NULL` keeps the
#'   sample labels.
#' @param coverage_style `"bar"` draws per-bin bars, `"line"` a stepped line.
#' @return A list of ggplot2 layers.
#' @export
panel_coverage <- function(coverage_data, r_start, r_end, yb, yt, coverage_h,
    frame_xlim = NULL,
    hilites = NULL, highlight_alpha = 0.25,
    coverage_ylim = NULL,
    coverage_linetype = "solid", coverage_linewidth = 1,
    coverage_smooth = 3,
    coverage_nbins = 500,
    no_text = FALSE,
    panel_label_size = 3.5, cov_colors = NULL, gutter = NULL,
    x_col = "pos", split_tracks = FALSE, track_labels = NULL,
    coverage_style = c("bar", "line")) {
  L <- list()
  gutter <- gutter %||% .LOCUS_GUTTER_DEFAULT


  for (h in hilites) {
    L[[length(L) + 1]] <- ggplot2::annotate("rect",
      xmin = h$start, xmax = h$end, ymin = yb, ymax = yt,
      fill = h$color, alpha = highlight_alpha)
  }

  cov_data <- coverage_data
  # Per-bin smoothing only serves the continuous "line" style (gxh 26-10-11:
  # the default is now "bar" - one thin stem per bin from the baseline, no
  # connecting stroke, introns stay empty; smoothing a stem plot would
  # misreport every depth).
  coverage_style <- match.arg(coverage_style)
  if (coverage_style == "line" &&
      !is.null(coverage_smooth) && !isFALSE(coverage_smooth) &&
      length(coverage_smooth) == 1L && is.finite(coverage_smooth) &&
      coverage_smooth > 1 && "sample" %in% names(cov_data)) {
    w <- max(3L, as.integer(coverage_smooth))
    cov_data <- do.call(rbind, lapply(split(cov_data, cov_data$sample), function(d) {
      d <- d[order(d$pos), , drop = FALSE]
      if (nrow(d) >= 3L) {
        k <- min(w, nrow(d))
        if (k %% 2 == 0) k <- k - 1L
        if (k >= 3L) {
          sm <- as.numeric(stats::filter(d$count, rep(1 / k, k), sides = 2))
          # filter() leaves the (k-1)/2 edge positions NA; keeping the raw
          # count there avoids a fake drop to zero at both ends of the panel.
          d$count <- ifelse(is.na(sm), d$count, sm)
        }
      }
      d
    }))
    cov_data <- cov_data[order(cov_data$pos), , drop = FALSE]
  }
  cov_hi <- if (!is.null(coverage_ylim) && length(coverage_ylim) >= 2L &&
                is.finite(coverage_ylim[2])) coverage_ylim[2] else NULL
  cov_lo <- if (!is.null(coverage_ylim) && length(coverage_ylim) >= 1L &&
                is.finite(coverage_ylim[1])) coverage_ylim[1] else NULL
  # A single explicit value is a lower bound (the old `coverage_ymin`), so the
  # top still follows the data.
  if (!is.null(coverage_ylim) && length(coverage_ylim) == 1L && is.null(cov_lo))
    cov_hi <- NULL
  cov_max <- if (!is.null(cov_hi)) cov_hi else max(cov_data$count, 1)
  cov_min <- if (!is.null(cov_lo)) cov_lo else 0
  cov_range <- max(cov_max - cov_min, 1)
  fx1 <- frame_xlim[1] %||% r_start
  fx2 <- frame_xlim[2] %||% r_end

  # Per-bin depth BARS (gxh 26-10-11 review, 3rd round): depth-panel anatomy
  # - one vertical bar per covered BIN, no connecting stroke, no coverage =
  # empty. Two earlier attempts failed: hairline geom_segments fuse at 300dpi,
  # and per-SITE bars fuse because canonical sites sit ~2bp apart in exons
  # (sub-pixel pitch). Binning to the coverage grid (~coverage_nbins over the
  # window) gives every bar a constant pitch; each bin reports its PEAK site's
  # depth.
  #
  # Width: the bar spans its WHOLE bin (gxh 27-11). The old 20% width - and a
  # second `0.25 * min(bin_w, span) / 2` cap that halved it again, to 12.5% -
  # drew sub-pixel hairlines at 500 bins over a 30 kb window, so a covered exon
  # read as a comb of single lines instead of a solid depth block. A 1%
  # overlap keeps neighbouring rects fused: the bin pitch is ~2 px at typical
  # device sizes, and a deliberate seam there rasterises as a white stripe.
  cov_bar_rects <- function(d, col, y0, bin_w) {
    d <- d[d$count > 0, , drop = FALSE]
    if (nrow(d) == 0) return(NULL)
    # FORCE the loop-carried values now (gxh 26-10-11): aes() quotes y0/col,
    # and unresolved promises would all read the LAST iteration's tb/colour
    # at build time - the first track's bars hung from the second lane's base.
    y0 <- as.numeric(y0)[1]
    span <- max(fx2 - fx1, 1)
    bin_w <- min(as.numeric(bin_w)[1], span)
    half <- 0.505 * bin_w          # full bin, 1% overlap: solid block
    ggplot2::geom_rect(
      data = d,
      ggplot2::aes(xmin = .data[[x_col]] - half,
                   xmax = .data[[x_col]] + half,
                   ymin = y0, ymax = .data$yplot),
      fill = col, color = NA, na.rm = TRUE)
  }
  if (coverage_style == "bar" && nrow(cov_data) > 0) {
    bin_w <- (fx2 - fx1) / max(1L, coverage_nbins)
    cov_data$.bin <- pmax(0L, pmin(coverage_nbins - 1L,
      floor((cov_data[[x_col]] - fx1) / bin_w)))
    # Group by bin (and sample when the column exists - direct panel_coverage
    # calls from tests/other packages pass a plain frame without one).
    gvars <- if ("sample" %in% names(cov_data))
      list(cov_data$.bin, cov_data$sample) else list(cov_data$.bin)
    cov_data <- do.call(rbind, lapply(
      split(cov_data, gvars, drop = TRUE),
      function(g) g[which.max(g$count), , drop = FALSE]))
    cov_data$.bin <- NULL
    cov_data <- cov_data[order(cov_data[[x_col]]), , drop = FALSE]
  }

  # Comparison layout (gxh req 26-10-4): split_tracks stacks ONE bigwig-style
  # ribbon+line track per sample inside the band - browser coverage lanes, the
  # webui bigwig panel-5 look. All tracks share ONE depth scale (a comparison
  # needs a common axis - no per-track ylim); the global cov_min/cov_max
  # above stays the single source of the window, and each track's yplot is a
  # translated sub-window of it. Ticks/gridlines ride the FIRST track only.
  split_tracks <- isTRUE(split_tracks) && "sample" %in% names(cov_data) &&
    length(unique(as.character(cov_data$sample))) > 1L
  # In-frame depth-window label ("[0-115]") for the RNA styles that carry
  # per-track labels instead of a gutter ladder: one shared scale, so every
  # lane says which window it is drawn on. Also the single-track RNA lane
  # (one sample, no stack) needs it - a caller-supplied track_labels
  # suppresses the ladder there, which used to leave the lane unlabelled.
  cov_range_label <- function(y0, h) {
    ggplot2::annotate("text",
      x = fx1 + 0.008 * (fx2 - fx1),
      y = y0 + h - 0.06 * h,
      label = paste0("[", fmt_range(c(cov_min, cov_min + cov_range))[1],
                     "-", fmt_range(c(cov_min, cov_min + cov_range))[2], "]"),
      hjust = 0, vjust = 1, size = 2.2, color = "#333333")
  }
  cov_ticks <- pretty(c(cov_min, cov_min + cov_range), n = 5)
  cov_ticks <- unique(signif(c(cov_min, cov_min + cov_range, cov_ticks), 10))
  cov_ticks <- sort(cov_ticks[cov_ticks >= cov_min - 1e-9 &
                              cov_ticks <= cov_min + cov_range + 1e-9])
  # Thin the ladder for a lane stack: pretty() plus the exact window edges can
  # leave two ticks a hair apart (60 next to a 65 top), which print on top of
  # each other once the band is split into short lanes. Endpoints always stay
  # (they ARE the lane bounds); an interior tick closer than 12% of the window
  # to either neighbour is dropped.
  if (length(cov_ticks) > 2L && cov_range > 0) {
    keep <- rep(TRUE, length(cov_ticks))
    for (ti in 2:(length(cov_ticks) - 1L)) {
      gap <- min(cov_ticks[ti] - cov_ticks[ti - 1L],
                 cov_ticks[ti + 1L] - cov_ticks[ti])
      if (gap < 0.12 * cov_range) keep[ti] <- FALSE
    }
    cov_ticks <- cov_ticks[keep]
  }

  if (split_tracks) {
    cov_samples <- unique(as.character(cov_data$sample))
    # Track order follows `labels` when the samples are a subset of it (the
    # reads panel's order, sample 1 packed at the BOTTOM) - the freq band
    # reorders the same way; unique() once read the lanes top-down in the
    # reverse of the reads stack and the colours told the opposite story
    # (gxh 26-10-4). Unknown samples keep first-seen order after the known.
    if (!is.null(track_labels)) {
      known <- track_labels[track_labels %in% cov_samples]
      cov_samples <- c(known, cov_samples[!cov_samples %in% known])
    }
    n_tr <- length(cov_samples)
    tr_h <- coverage_h / n_tr
    # Unequal stack: a sample with no data in the window leaves no hole.
    tr_slot <- vapply(cov_samples, function(cs) {
      any(cov_data$sample == cs)
    }, logical(1))
    tr_cum <- cumsum(tr_slot) - 1L
    if (is.null(cov_colors)) cov_colors <- palette_colors("mako", n_tr)
    if (length(cov_colors) < n_tr) cov_colors <- rep(cov_colors, length.out = n_tr)
    # Named colours win over position: the caller keys them by sample label,
    # so the reorder above can't scramble which sample gets which colour
    # (a positional vector once painted the swapped lanes' lines).
    if (is.null(names(cov_colors))) names(cov_colors) <- cov_samples
    cov_colors <- cov_colors[cov_samples]
    for (i in seq_len(n_tr)) {
      if (!tr_slot[i]) next
      cs <- cov_samples[i]
      sd <- cov_data[cov_data$sample == cs, , drop = FALSE]
      tb <- yb + tr_cum[i] * tr_h
      # Clamped to the lane like the bigwig panels: a count above the window
      # (coverage_ylim cap, or another sample's bigger peak under the shared
      # scale) must flat-top at the lane edge instead of flooding the track
      # above - an unclamped ribbon painted over its neighbour (gxh 26-10-5).
      sd$yplot <- pmin(tb + tr_h, pmax(tb,
        tb + ((sd$count - cov_min) / cov_range) * tr_h))
      for (h in hilites) {
        L[[length(L) + 1]] <- ggplot2::annotate("rect",
          xmin = h$start, xmax = h$end, ymin = tb, ymax = tb + tr_h,
          fill = h$color, alpha = highlight_alpha)
      }
      # Per-bin depth BARS (gxh 26-10-11 review): see cov_bar_rects() -
      # one narrow rect per covered bin at the coverage-grid pitch, introns
      # stay empty. Rect widths replace stroke widths, so coverage_linewidth
      # has no say in bar style.
      if (coverage_style == "bar") {
        g <- cov_bar_rects(sd, cov_colors[[cs]], tb, bin_w)
        if (!is.null(g)) L[[length(L) + 1]] <- g
      } else {
        # bigwig-style signal LINE only (gxh 26-10-4): the reviewer read the
        # filled ribbon's baseline-to-peak body as an area chart - RNA coverage
        # tracks draw the outline stroke, no fill, exactly how a bigwig signal
        # reads in line mode. (geom_area would fill to the band's coordinate
        # zero, painting over every track below this one - keep the lane.)
        L[[length(L) + 1]] <- ggplot2::geom_line(
          data = sd,
          ggplot2::aes(x = .data[[x_col]], y = .data$yplot),
          color = cov_colors[[cs]], linewidth = coverage_linewidth,
          linetype = strand_linetype(cs, coverage_linetype), na.rm = TRUE)
      }
      L[[length(L) + 1]] <- ggplot2::annotate("rect",
        xmin = fx1, xmax = fx2, ymin = tb, ymax = tb + tr_h,
        fill = NA, color = "#444444", linewidth = 0.3)
      # In-frame depth range label per lane, bigwig-style (gxh 26-10-21):
      # "[0-94]" at the lane's top-left. Same reason as the freq band - the
      # stacked lanes share boundaries, so gutter numbers collided; the range
      # text says the depth window without repeating one label per lane edge.
      if (!no_text && cov_range > 0)
        L[[length(L) + 1]] <- cov_range_label(tb, tr_h)
      # Bold sample label per track, right-aligned in the name column.
      if (!no_text && !is.null(track_labels) && length(track_labels) > 0) {
        lab_x <- locus_gutter_x(gutter[["name"]], frame_xlim, r_start, r_end)
        idx <- match(cs, track_labels)
        nm <- track_labels[if (is.na(idx)) 1 else idx]
        if (!is.na(nm) && nzchar(nm)) {
          L[[length(L) + 1]] <- ggplot2::annotate("text",
            x = lab_x, y = tb + tr_h / 2, label = nm,
            size = 7.5 / ggplot2::.pt, fontface = "bold", hjust = 1,
            vjust = 0.5, color = "#333333")
        }
      }
    }
    cov_name_x <- if (!is.null(track_labels))
      locus_gutter_x(gutter[["name"]], frame_xlim, r_start, r_end) else
      locus_gutter_x(gutter[["name_ladder"]], frame_xlim, r_start, r_end)
    if (!no_text && is.null(track_labels)) {
      L[[length(L) + 1]] <- ggplot2::annotate("text",
        x = cov_name_x, y = (yb + yt) / 2,
        label = "Coverage", angle = 90, size = panel_label_size,
        color = "#333333", hjust = 0.5)
    }
    return(L)
  }

  # Legacy single-track draw: the whole band is one track, so yplot spans
  # the full coverage_h with the SHARED cov_min/cov_range above.
  cov_data$yplot <- yb + ((cov_data$count - cov_min) / cov_range) * coverage_h
  cov_top <- cov_min + cov_range
  cov_tick_y <- pmin(yt, pmax(yb, yb + ((cov_ticks - cov_min) / cov_range) * coverage_h))
  # In-panel horizontal gridlines are GONE (gxh 26-10-11).

  if ("sample" %in% names(cov_data) &&
      length(unique(cov_data$sample)) > 1) {
    # Per-sample coverage: "bar" = thin per-bin stems from the baseline
    # (gxh 26-10-11, the reviewer's panel-5 look); "line" = the old
    # continuous envelope. Drawn with FIXED colours (one geom per
    # sample) rather than a mapped colour aesthetic, because the smoothed
    # panel already owns the plot's single colour scale (per-sample for
    # single-mod, per-mod for multi-mod).
    cov_samples <- unique(as.character(cov_data$sample))
    n_cov <- length(cov_samples)
    if (is.null(cov_colors)) cov_colors <- palette_colors("mako", n_cov)
    if (length(cov_colors) < n_cov) cov_colors <- rep(cov_colors, length.out = n_cov)
    names(cov_colors) <- cov_samples
    for (cs in cov_samples) {
      sd <- cov_data[cov_data$sample == cs, , drop = FALSE]
      if (coverage_style == "bar") {
        g <- cov_bar_rects(sd, cov_colors[[cs]], yb, bin_w)
        if (!is.null(g)) L[[length(L) + 1]] <- g
      } else {
        L[[length(L) + 1]] <- ggplot2::geom_line(
          data = sd,
          ggplot2::aes(x = .data[[x_col]], y = .data$yplot),
          color = cov_colors[[cs]], linewidth = coverage_linewidth,
          linetype = strand_linetype(cs, coverage_linetype), na.rm = TRUE)
      }
    }
  } else {
    cov_col <- if (!is.null(cov_colors)) unname(cov_colors[1]) else palette_colors("mako", 1)[1]
    if (coverage_style == "bar") {
      g <- cov_bar_rects(cov_data, cov_col, yb, bin_w)
      if (!is.null(g)) L[[length(L) + 1]] <- g
    } else {
      L[[length(L) + 1]] <- ggplot2::geom_area(
        data = cov_data,
        ggplot2::aes(x = .data[[x_col]], y = .data$yplot),
        fill = cov_col, alpha = 0.15)
      L[[length(L) + 1]] <- ggplot2::geom_line(
        data = cov_data,
        ggplot2::aes(x = .data[[x_col]], y = .data$yplot),
        color = cov_col, linewidth = coverage_linewidth,
        linetype = coverage_linetype)
    }
  }
  L[[length(L) + 1]] <- ggplot2::annotate("rect",
    xmin = frame_xlim[1] %||% r_start, xmax = frame_xlim[2] %||% r_end,
    ymin = yb, ymax = yt,
    fill = NA, color = "#444444", linewidth = 0.3)
  # Label column supplied by the caller (RNA): the ladder is skipped below, so
  # the shared depth window has to be printed inside the frame instead.
  if (!no_text && !is.null(track_labels) && cov_range > 0)
    L[[length(L) + 1]] <- cov_range_label(yb, yt - yb)
  # Coverage tick marks and labels (0 / max by default) in the left gutter,
  # matching the frequency track's own labels. They yield to a composer's
  # sample names (in-panel gridlines stay), like every other laddered band
  # (gxh 26-9-28).
  if (is.null(track_labels)) {
    for (i in seq_along(cov_ticks)) {
      ty <- cov_tick_y[i]
      L[[length(L) + 1]] <- ggplot2::annotate("segment",
        x = locus_gutter_x(gutter[["tick"]], frame_xlim, r_start, r_end),
            xend = locus_gutter_x(0, frame_xlim, r_start, r_end),
        y = ty, yend = ty, color = "#666666", linewidth = 0.25)
      L[[length(L) + 1]] <- ggplot2::annotate("text",
        x = locus_gutter_x(gutter[["text"]], frame_xlim, r_start, r_end),
        y = ty,
        # Round the labels - the raw data maximum used to print as "29.3333" -
        # and hang the topmost one below its line: the band above draws its own
        # bottom label ("0.00") on the same boundary, and the two used to
        # overwrite each other in the gutter.
        label = format(signif(cov_ticks[i], 3), big.mark = ",",
                       scientific = FALSE, trim = TRUE),
        size = 2.2, color = "#333333", hjust = 1,
        vjust = if (i == length(cov_ticks)) 1 else 0.5)
    }
  }
  # Shared label column: the Coverage name yields to per-sample track labels
  # when a composer supplies them (one slot, one kind of text). With no
  # labels it keeps its own name, anchored in the ladder column - the band
  # draws a numeric ladder, so its name must clear it.
  cov_name_x <- if (!is.null(track_labels))
    locus_gutter_x(gutter[["name"]], frame_xlim, r_start, r_end) else
    locus_gutter_x(gutter[["name_ladder"]], frame_xlim, r_start, r_end)
  if (!no_text && is.null(track_labels)) {
    L[[length(L) + 1]] <- ggplot2::annotate("text",
      x = cov_name_x, y = (yb + yt) / 2,
      label = "Coverage", angle = 90, size = panel_label_size, color = "#333333", hjust = 0.5)
  }
  if (!is.null(track_labels)) {
    lab_x <- cov_name_x
    if ("sample" %in% names(coverage_data) &&
        length(unique(as.character(coverage_data$sample))) > 1) {
      cov_s <- unique(as.character(coverage_data$sample))
      # `coverage_data$sample` holds the DISPLAY labels (the caller builds it
      # as `labels[s]`), and the only caller that passes track_labels passes
      # the very same vector - a bare `labels` here resolved to base::labels
      # (a function), so the match died the first time this branch ran
      # (gxh 26-9-28).
      idx <- match(cov_s, track_labels)
      keep <- which(!is.na(idx) & !is.na(track_labels[idx]) &
                      nzchar(track_labels[idx]) &
                      vapply(cov_s, function(cs) {
                        any(cov_data$sample == cs)
                      }, logical(1)))
      if (length(keep) > 0) {
        lab_h <- graphics::strwidth("M", units = "inches", cex = 7.5 / ggplot2::.pt)
        y <- vapply(keep, function(k) {
          mean(range(cov_data$yplot[cov_data$sample == cov_s[k]]))
        }, numeric(1))
        # Same bottom-up reading order as the reads/smooth stacks: the last
        # sample takes the top label slot.
        y <- rev(spread_track_labels(rev(y), range(cov_data$yplot), lab_h))
        for (k in seq_along(keep)) {
          L[[length(L) + 1]] <- ggplot2::annotate("text",
            x = lab_x, y = y[k], label = track_labels[idx[keep[k]]],
            size = 7.5 / ggplot2::.pt, fontface = "bold", hjust = 1,
            vjust = 0.5, color = "#333333")
        }
      }
    } else {
      nm <- track_labels[1]
      if (!is.na(nm) && nzchar(nm)) {
        L[[length(L) + 1]] <- ggplot2::annotate("text",
          x = lab_x, y = (yb + yt) / 2, label = nm,
          size = 7.5 / ggplot2::.pt, fontface = "bold", hjust = 1,
          vjust = 0.5, color = "#333333")
      }
    }
  }

  L
}


#' Gene model + BED annotation panel
#'
#' @param gene_model List of gene model data from load_gtf_genes().
#' @param bed_data BED annotation data.frame (or NULL).
#' @param r_start,r_end Region bounds.
#' @param yb,yt Panel y bounds.
#' @param gene_h Panel height in plot units.
#' @param frame_xlim Drawn x-range; `NULL` derives it from r_start/r_end. The
#'   fan's mod-space panels pass their own mapped limits here.
#' @param hilites Highlight rectangles, one list per entry with start/end/color.
#' @param highlight_alpha Alpha of the highlight rectangles.
#' @param gene_palette Palette name for gene colors.
#' @param exon_color_palette Palette for `exon_color_by`; `NULL` follows
#'   `gene_palette` (the locus default).
#' @param gene_color Named vector of gene-to-color mapping.
#' @param exon_height Exon rectangle height (as a fraction of the row height).
#' @param exon_color_by Color exons by "gene_name", "gene_id", "transcript_name".
#' @param fill_override Named vector overriding exon fills; names may be gene
#'   ids/names depending on `exon_color_by`.
#' @param exon_color Exon fill colour (NULL = gene palette).
#' @param utr_height_ratio UTR rect height as a fraction of the exon height;
#'   auto-rises toward 1 when rows fall below ~0.3 mm.
#' @param intron_color,intron_width,intron_linetype Intron styling.
#' @param arrow_color,arrow_size,arrow_type Strand arrow styling.
#' @param arrow_height_ratio Chevron/arrow height as a fraction of the row
#'   height (`arrow_size` sets the overall scale).
#' @param gene_label Label type: "gene_name", "gene_id", "transcript_name", "none".
#' @param hide_gene_labels If TRUE, draw no gene/isoform labels (same as
#'   `gene_label = "none"`).
#' @param text_pos Label position along the feature: "middle", "start" or
#'   "end".
#' @param rel_text_dist Label distance from the backbone as a fraction of the
#'   row height.
#' @param label_headroom Headroom reserved above the top row for labels, as a
#'   fraction of the panel height; `NULL` auto-sizes.
#' @param panel_label_size Size of the panel name text in the left gutter.
#' @param panel_name Panel name drawn in the left gutter; `NULL` keeps the
#'   default.
#' @param gene_label_size Label font size (mm); NULL uses 2.2 or the caller's
#'   auto-fit value for dense panels.
#' @param transcript_style "collapse" or "expand".
#' @param transcript_show Transcript names to keep in expand mode
#'   (NULL = all).
#' @param bed_label If FALSE, suppress BED labels.
#' @param no_text If TRUE, suppress panel labels.
#' @param gutter Left-gutter offsets (tick marks, ladder labels, panel names) as
#'   fractions of the drawn span: `c(tick, text, name, name_ladder)`. `NULL`
#'   falls back to `.LOCUS_GUTTER_DEFAULT` - the constants a 10-inch-wide
#'   figure used to get. [plot_locus()] derives them from the plot width and
#'   the text it measures, so the gutter hugs the frame whatever the region
#'   size.
#' @return A list of ggplot2 layers.
#' @export
panel_genes <- function(gene_model, bed_data = NULL,
    r_start, r_end, yb, yt, gene_h,
    frame_xlim = NULL,
    hilites = NULL, highlight_alpha = 0.25,
    gene_palette = "browser", gene_color = NULL,
    exon_color = NULL,
    fill_override = NULL,
    exon_height = 0.6,
    utr_height_ratio = 0.5,
    exon_color_by = NULL,
    exon_color_palette = NULL,
    intron_color = NULL, intron_width = 0.5,
    intron_linetype = "solid",
    arrow_color = NULL, arrow_size = 1,
    arrow_type = "open",
    arrow_height_ratio = 0.1,
    gene_label = "gene_name", hide_gene_labels = FALSE,
    gene_label_size = NULL,
    text_pos = "middle", rel_text_dist = 0.4,
    transcript_style = "collapse", transcript_show = NULL,
    label_headroom = 0,
    bed_label = TRUE, no_text = FALSE,
    panel_label_size = 3.5,
    panel_name = "Genes", gutter = NULL) {
  L <- list()
  gutter <- gutter %||% .LOCUS_GUTTER_DEFAULT


  for (h in hilites) {
    L[[length(L) + 1]] <- ggplot2::annotate("rect",
      xmin = h$start, xmax = h$end, ymin = yb, ymax = yt,
      fill = h$color, alpha = highlight_alpha)
  }

  gene_cols <- palette_colors(gene_palette, length(gene_model))
  gene_matched <- rep(FALSE, length(gene_model))
  # Case-insensitive label matching for gene_color against BED row labels:
  # exact label first, then a label that STARTS WITH the key ("Pomc-LINE1"
  # answers to "Pomc"). Returns the matched lowercased key per row
  # (NA = no match). The lowercased keys index a lowercased copy of
  # gene_color - indexing the original names case-sensitively returned NA
  # and dropped every match.
  bed_label_keys <- function(df, keys_lc) {
    hit <- rep(NA_character_, nrow(df))
    if (is.null(df) || nrow(df) == 0L || !"label" %in% names(df) ||
        length(keys_lc) == 0L) return(hit)
    lab <- tolower(ifelse(is.na(df$label), "", as.character(df$label)))
    exact <- lab %in% keys_lc
    hit[exact] <- lab[exact]
    for (i in which(!exact & nzchar(lab))) {
      k <- which(startsWith(lab[i], keys_lc))
      if (length(k) > 0L) hit[i] <- keys_lc[k[1]]
    }
    hit
  }
  if (!is.null(gene_color) && length(gene_color) > 0) {
    # Keys match gene_name OR gene_id, case-insensitively, and a key is also
    # accepted as a PREFIX of either (a versioned id such as
    # ENSMUSG00000020660.5 answers to the bare accession). The old exact,
    # case-sensitive gene_name lookup silently dropped "pomc" and every id
    # key. An unnamed vector applies positionally, like every other colour
    # vector in the package (`gene_color = "red"` colours the first gene).
    gm_keys <- lapply(gene_model, function(gm) {
      ks <- c(as.character(gm$gene_name %||% NA_character_),
              as.character(gm[["gene_id"]] %||% gm[["id"]] %||% NA_character_))
      tolower(ks[!is.na(ks) & nzchar(ks)])
    })
    if (is.null(names(gene_color))) {
      pos <- seq_len(min(length(gene_color), length(gene_model)))
      gene_cols[pos] <- unname(gene_color[pos])
      gene_matched[pos] <- TRUE
    } else {
      keys_lc <- tolower(names(gene_color))
      for (gi in seq_along(gene_model)) {
        hit <- which(keys_lc %in% gm_keys[[gi]])
        if (length(hit) == 0L && length(gm_keys[[gi]]) > 0L) {
          hit <- which(vapply(keys_lc, function(k)
            any(startsWith(gm_keys[[gi]], k)), logical(1)))
        }
        if (length(hit) > 0L) {
          gene_cols[gi] <- unname(gene_color[hit[1]])
          gene_matched[gi] <- TRUE
        }
      }
      if (!any(gene_matched) &&
          all(is.na(bed_label_keys(bed_data, keys_lc)))) {
        warning("gene_color: none of (", paste(names(gene_color), collapse = ", "),
                ") match the genes drawn (",
                paste(vapply(gene_model, function(gm)
                  as.character(gm$gene_name %||% ""), character(1)),
                  collapse = ", "), ")")
      }
    }
  }
  # exon_color fills the exons when set (single colour); otherwise
  # the gene palette colours apply. A matched gene_color entry wins over both
  # exon_color and exon_color_by for that gene - it is the more specific
  # request, and letting the blanket colour override it is why
  # gene_color = c("Pomc" = "red") looked like it did nothing.
  gene_fill <- if (!is.null(exon_color)) {
    rep(exon_color, length(gene_model))
  } else {
    gene_cols
  }
  gene_override <- NULL
  if (any(gene_matched)) {
    gene_override <- rep(NA_character_, length(gene_model))
    gene_override[gene_matched] <- gene_cols[gene_matched]
  }

  gene_layers <- layer_gene_model(gene_model,
    y_position = yb, gene_height = gene_h,
    exon_color = gene_fill,
    exon_height = exon_height,
    utr_height_ratio = utr_height_ratio,
    intron_color = intron_color, intron_width = intron_width,
    intron_linetype = intron_linetype,
    arrow_color = arrow_color, arrow_size = arrow_size,
    arrow_type = arrow_type,
    arrow_height_ratio = arrow_height_ratio,
    gene_label = if (hide_gene_labels) "none" else gene_label,
    label_size = gene_label_size %||% 2.2,
    show_gene_len = FALSE,
    text_pos = text_pos, rel_text_dist = rel_text_dist,
    view_start = r_start, view_end = r_end,
    exon_color_by = exon_color_by,
    exon_color_palette = exon_color_palette %||% gene_palette,
    transcript_style = transcript_style,
    transcript_show = transcript_show,
    fill_override = gene_override,
    label_headroom = label_headroom)
  for (gl in gene_layers) L[[length(L) + 1]] <- gl

  # Panel border
  L[[length(L) + 1]] <- ggplot2::annotate("rect",
    xmin = frame_xlim[1] %||% r_start, xmax = frame_xlim[2] %||% r_end,
    ymin = yb, ymax = yt,
    fill = NA, color = "#444444", linewidth = 0.3)
  if (!no_text) {
    L[[length(L) + 1]] <- ggplot2::annotate("text",
      x = locus_gutter_x(gutter[["name"]], frame_xlim, r_start, r_end), y = (yb + yt) / 2,
      label = panel_name, angle = 90, size = panel_label_size, color = "#333333", hjust = 0.5)
  }

  if (!is.null(bed_data) && nrow(bed_data) > 0) {
    # Stack BED rows at fixed spacing within the panel: pack returns integer
    # row indices (ypos 0,1,2,...) which must be scaled to panel units or
    # multi-row annotations spread one full data-unit apart (outside the panel).
    # The rows are offset by the panel base `yb`: layer_bed_annotations() takes
    # absolute y, and without the offset the track was drawn at y ~ 0 - i.e. at
    # the bottom of the figure, through the smoothed panel (gxh 26-9-10).
    # Clip to the drawn window: BED intervals are stored with their full span
    # (a gene can run past the region), and an over-long rect widens the x-scale
    # so every panel gets squeezed into a fraction of the canvas (gxh 26-9-10).
    bed_plot <- bed_data
    bed_x0 <- frame_xlim[1] %||% r_start
    bed_x1 <- frame_xlim[2] %||% r_end
    bed_starts <- pmax(as.numeric(bed_data$start), bed_x0)
    bed_ends   <- pmin(as.numeric(bed_data$end),   bed_x1)
    bed_keep   <- bed_ends > bed_starts
    bed_plot   <- bed_data[bed_keep, , drop = FALSE]
    if (nrow(bed_plot) == 0) return(L)
    bed_plot$start <- bed_starts[bed_keep]
    bed_plot$end   <- bed_ends[bed_keep]
    # BED rows sit ABOVE the gene row in a band of their own at the top of the
    # panel, instead of a sliver stacked at the panel base (the old 0.2 *
    # gene_h row pitch and 0.15 * gene_h height read as "bottom-most and too
    # short"). The band is a fixed share of the panel so multi-row tracks stay
    # inside it, and row pitch/height follow from it.
    n_bed_rows <- max(bed_data$ypos[bed_keep]) + 1
    bed_band  <- gene_h * 0.32
    bed_pitch <- bed_band / max(n_bed_rows, 1)
    bed_plot$ypos <- (yt - bed_band) + (bed_data$ypos[bed_keep] + 0.5) * bed_pitch
    # `gene_color` covers the BED rows too: a bedMethyl/repeat track labelled
    # "Pomc" is easy to mistake for the gene row, and the reviewer expected
    # gene_color = c("Pomc" = "red") to recolour it (gxh 26-9-10).
    if (!is.null(gene_color) && length(gene_color) > 0 &&
        "label" %in% names(bed_plot)) {
      gc <- stats::setNames(unname(gene_color), tolower(names(gene_color)))
      hit_key <- bed_label_keys(bed_plot, names(gc))
      keep <- which(!is.na(hit_key))
      if (length(keep) > 0L) {
        if (!"color" %in% names(bed_plot)) bed_plot$color <- NA_character_
        bed_plot$color[keep] <- unname(gc[hit_key[keep]])
      }
    }
    bed_layers <- layer_bed_annotations(bed_plot,
      height = bed_pitch * 0.55,
      show_labels = bed_label)
    for (bl in bed_layers) L[[length(L) + 1]] <- bl
  }

  L
}


#' Read alignment + modification marks panel
#'
#' @param all_data List of per-sample data (each has $reads, $meth, $label, $color, $n_reads).
#' @param sample_order Character vector of sample display order.
#' @param labels Named character vector mapping sample IDs to display labels.
#' @param colors Named character vector mapping sample IDs to display colors.
#' @param r_start,r_end Region bounds.
#' @param yb,yt Panel y bounds.
#' @param reads_h Panel height in plot units.
#' @param frame_xlim Drawn x limits of the frame; `NULL` = `c(r_start, r_end)`.
#' @param hilites List of highlight regions (`start`, `end`, `color`) drawn
#'   behind the reads.
#' @param highlight_alpha Fill transparency for `hilites`.
#' @param read_linewidth,read_line_alpha,read_line_color,read_line_type Read backbone styling.
#' @param show_read_lines If FALSE, hide read backbones.
#' @param Read_splice Draw spliced reads as thick exon blocks joined by thin
#'   intron lines.
#' @param read_newstyle Logical; accessible-chromatin colouring mode - modified
#'   and canonical marks take the `newstyle_*` fills instead of the registry
#'   colours.
#' @param multi_mod If TRUE, marks are coloured by the mod registry
#'   (`mod_colors`/`mod_shapes`) instead of the sample colour.
#' @param mod_colors,mod_shapes Mod-name-to-colour/shape vectors used when
#'   `multi_mod = TRUE`.
#' @param xlim Drawn x limits overriding `frame_xlim` (the caller's zoom);
#'   `NULL` derives it from `r_start`/`r_end`.
#' @param newstyle_meth_fill Fill colour for modified marks in `read_newstyle`
#'   mode.
#' @param newstyle_unmeth_fill Fill colour for canonical marks in
#'   `read_newstyle` mode.
#' @param newstyle_meth_shape Shape for modified marks in `read_newstyle` mode.
#' @param newstyle_unmeth_shape Shape for canonical marks in `read_newstyle`
#'   mode.
#' @param newstyle_mark_size Mark size in `read_newstyle` mode; `NULL` scales
#'   from `read_marker_size`.
#' @param newstyle_mark_alpha Mark transparency in `read_newstyle` mode.
#' @param read_marker_size,read_marker_alpha Mod marker size and alpha.
#' @param shape_family Global marker shape family (see `plot_locus(read_marker_shape)`).
#' @param meth_shape,unmeth_shape Exact pch override for modified / canonical
#'   marks: pch integer or name; `NULL` uses the shape family variant.
#' @param meth_color,meth_fill Uniform color/fill overrides for modified marks.
#' @param meth_size,meth_alpha Modified mark size/alpha; `NULL` follows
#'   `read_marker_size` (scaled by 0.55) and `read_marker_alpha`.
#' @param unmeth_fill,unmeth_color,unmeth_alpha,unmeth_size Canonical mark
#'   styling (`unmeth_color` overrides the per-sample edge colour).
#' @param show_canonical If FALSE, hide canonical marks.
#' @param show_ambiguous Show between-threshold ("ambiguous") marks.
#' @param ambig_shape,ambig_color,ambig_size,ambig_alpha Ambiguous mark
#'   styling.
#' @param sample_label_size,sample_label_family,sample_label_face,sample_label_angle Label styling.
#' @param sample_label_position "left" or "none".
#' @param sample_label_hjust,sample_label_vjust Label justification.
#' @param track_labels Right-aligned sample names drawn just left of the frame
#'   in the gutter; `NULL` hides them.
#' @param variants Variant data.frame (or NULL); a list of per-sample
#'   data.frames (aligned with \code{labels}) draws sample-specific markers.
#' @param variant_size Variant marker size.
#' @param panel_label_size Panel label text size.
#' @param no_text If TRUE, suppress panel labels.
#' @param raster_reads Rasterise the panel's data ink (backbones + marks) into
#'   a bitmap; see [plot_locus()].
#' @param raster_dpi Raster resolution in dots per inch.
#' @param gutter Left-gutter offsets (tick marks, ladder labels, panel names) as
#'   fractions of the drawn span: `c(tick, text, name, name_ladder)`. `NULL`
#'   falls back to `.LOCUS_GUTTER_DEFAULT` - the constants a 10-inch-wide
#'   figure used to get. [plot_locus()] derives them from the plot width and
#'   the text it measures, so the gutter hugs the frame whatever the region
#'   size.
#' @return A list of ggplot2 layers.
#' @export
panel_reads <- function(all_data, sample_order, labels, colors,
    r_start, r_end, yb, yt, reads_h,
    frame_xlim = NULL,
    hilites = NULL, highlight_alpha = 0.25,
    read_linewidth = 0.6, read_line_alpha = 0.4,
    read_line_color = NULL, read_line_type = "solid",
    show_read_lines = TRUE,
    read_newstyle = FALSE,
    multi_mod = FALSE,
    mod_colors = MOD_COLORS, mod_shapes = MOD_SHAPES,
    xlim = NULL,
    newstyle_meth_fill = "#DC267F",
    newstyle_unmeth_fill = "#648FFF",
    newstyle_meth_shape = 19L,
    newstyle_unmeth_shape = 1L,
    newstyle_mark_size = NULL,
    newstyle_mark_alpha = 0.8,
    read_marker_size = NULL, read_marker_alpha = 1,
    shape_family = "circle",
    meth_shape = NULL, unmeth_shape = NULL,
    meth_color = "#000000", meth_fill = NULL,
    meth_size = NULL, meth_alpha = NULL,
    unmeth_fill = NA, unmeth_color = NULL,
    unmeth_alpha = 0.45, unmeth_size = NULL,
    show_canonical = TRUE,
    show_ambiguous = TRUE, ambig_shape = NULL, ambig_color = "#999999",
    ambig_size = NULL, ambig_alpha = 0.5,
    sample_label_size = 7, sample_label_family = "",
    sample_label_face = "plain", sample_label_angle = 0,
    sample_label_position = "none",
    sample_label_hjust = 1, sample_label_vjust = 0.5,
    track_labels = NULL,
    variants = NULL, variant_size = 4,
    no_text = FALSE, gutter = NULL, panel_label_size = 2.8,
    raster_reads = FALSE, raster_dpi = 300,
    Read_splice = FALSE) {
  L <- list()
  gutter <- gutter %||% .LOCUS_GUTTER_DEFAULT


  # Marker shape resolution: `shape_family` picks a filled/hollow pch pair
  # (modified = filled, canonical = hollow); meth_shape/unmeth_shape override
  # with an exact pch - either an integer (0-25) or a name resolved to its
  # standard filled variant.
  SHAPE_FAMILY <- list(circle = c(19L, 1L), triangle = c(17L, 2L),
                       square = c(15L, 0L), diamond = c(18L, 5L))
  NAME_TO_PCH <- c(circle = 16L, triangle = 17L, square = 15L, diamond = 18L)
  resolve_shape <- function(val, fallback) {
    if (is.null(val)) return(fallback)
    if (is.numeric(val)) return(as.integer(val))
    key <- tolower(val[1])
    # the CLI passes numeric flags as strings ("17")
    if (grepl("^[0-9]+$", key)) return(as.integer(key))
    hit <- unname(NAME_TO_PCH[match(key, names(NAME_TO_PCH))])
    if (is.na(hit))
      stop("unknown shape name: ", val, " (use circle/triangle/square/diamond or a pch integer)")
    hit
  }
  fam <- SHAPE_FAMILY[[shape_family]]
  m_shape <- resolve_shape(meth_shape, fam[1])
  u_shape <- resolve_shape(unmeth_shape, fam[2])
  marker_size <- read_marker_size %||% 2
  # Proportionality off one anchor: the filled modified dot
  # is 0.55× (the documented `read_marker_size` scale), the hollow canonical
  # mark 0.65× (a hollow glyph needs the extra mm to read). meth_size/
  # unmeth_size override either one directly; meth_alpha defaults to
  # read_marker_alpha and unmeth_alpha keeps its own grey-ish default (a solid
  # black row would hide the reads underneath).
  m_size <- if (!is.null(meth_size)) meth_size else marker_size * 0.55
  u_size <- if (!is.null(unmeth_size)) unmeth_size else marker_size * 0.65
  m_alpha <- if (!is.null(meth_alpha)) meth_alpha else read_marker_alpha


  # Collect read backbones and mod marks across all samples
  all_reads <- list()
  all_marks <- list()
  variant_rows <- NULL  # per-sample VCF markers (vcf_file supplied per bam)
  per_sample_vcf <- is.list(variants) && !is.data.frame(variants)
  for (s in sample_order) {
    sd <- all_data[[s]]
    rd <- sd$reads
    if (nrow(rd) == 0) next
    # True alignment start BEFORE clamping: the splice walker anchors the
    # CIGAR walk here. Clamping first (the old order) re-walked reads whose
    # true start is left of the window from the clamped start, throwing every
    # fragment far past r_end and dragging the whole figure's shared x scale
    # with it (the broken RNA figure in gxh's 26-10-5 review).
    rd$aln_start <- rd$start
    rd$start <- pmax(rd$start, r_start)
    rd$end   <- pmin(rd$end, r_end)
    # Clip reads to display limits when user zooms (otherwise reads overflow
    # the panel border with clip="off").
    if (!is.null(xlim)) {
      rd$start <- pmax(rd$start, xlim[1])
      rd$end   <- pmin(rd$end, xlim[2])
      # Drop reads that are completely outside xlim (no visible segment)
      rd <- rd[rd$start <= rd$end, , drop = FALSE]
    }
    rd$sample <- sd$label
    all_reads[[length(all_reads) + 1]] <- rd
    if (nrow(sd$meth) > 0) {
      mk <- sd$meth
      mk$sample <- sd$label
      all_marks[[length(all_marks) + 1]] <- mk
    }
    # Per-sample VCF markers sit just above the sample's read block
    if (per_sample_vcf) {
      vi <- which(labels == sd$label)
      if (length(vi) == 0)
        vi <- which(gsub("_[+-]$", "", labels) == gsub("_[+-]$", "", sd$label))
      if (length(vi) > 0 && !is.null(variants[[vi[1]]]) &&
          nrow(variants[[vi[1]]]) > 0) {
        vd <- variants[[vi[1]]]
        variant_rows <- rbind(variant_rows, cbind(vd,
          marker_y = max(rd$yplot) + (yt - yb) * 0.012))
      }
    }
  }

  # Highlight background rects - drawn behind reads
  for (h in hilites) {
    L[[length(L) + 1]] <- ggplot2::annotate("rect",
      xmin = h$start, xmax = h$end, ymin = yb, ymax = yt,
      fill = h$color, alpha = highlight_alpha)
  }
  # Emit the opacity-state reset unconditionally when rasterising: the base
  # pdf() device's fill-opacity (`ca`) survives across layers, so ANY
  # preceding translucent fill (highlight rects here, or one in an earlier
  # panel) would silently multiply the raster images' pixels and wash the
  # whole reads panel out. The zero-area opaque fill forces ca=1 first; a
  # no-op grob on cairo/screen devices. See raster_state_reset().
  if (isTRUE(raster_reads)) {
    L[[length(L) + 1]] <- raster_state_reset(
      (frame_xlim[1] %||% r_start) + ((frame_xlim[2] %||% r_end) -
        (frame_xlim[1] %||% r_start)) * 1e-5,
      yb + (yt - yb) * 0.5)
  }

  # Vector-range tracking: everything added between here and the end of the
  # marks block (backbones + marks, plus the multi-mod shape scale) is data
  # ink eligible for rasterisation; the frame rect and the rotated panel name
  # after it stay vector so frames and labels never blur.
  n_vec_start <- length(L) + 1

  # Read backbone lines. Splice-aware mode (RNA): a spliced read's backbone
  # is thick exon blocks joined by thin intron connectors - one
  # straight start→end line draws the intron as solid backbone, which is
  # wrong wherever N CIGAR ops exist. Exon rows carry the read's own y so
  # marks (yplot matched per read id) land on them; intron connectors get a
  # y a fraction of a row below so they hug the block bottoms.
  # The walk anchors on the TRUE alignment start (aln_start, kept above the
  # clamp loop): reads partially clipped out of the window must advance the
  # CIGAR from their real POS, or every fragment lands a whole offscreen
  # span to the right of the window (the broken RNA figure - the x scale
  # ballooned and the panels squeezed into the left corner). Fragments are
  # clamped to the window afterwards, like every other panel's data.
  splice_splits <- NULL
  if (isTRUE(Read_splice) && length(all_reads) > 0) {
    exon_rows <- list(); intron_rows <- list()
    for (i in seq_along(all_reads)) {
      rd <- all_reads[[i]]
      if (nrow(rd) == 0 || !"cigar" %in% names(rd) || !"aln_start" %in% names(rd)) next
      has_N <- grepl("N", rd$cigar, fixed = TRUE)
      if (!any(has_N)) next
      sp <- rd[has_N, , drop = FALSE]
      ex_l <- vector("list", nrow(sp)); in_l <- vector("list", nrow(sp))
      for (j in seq_len(nrow(sp))) {
        ops <- parse_cigar_ops(sp$cigar[j])
        pos <- sp$aln_start[j]   # real POS, not the window-clamped start
        blocks <- NULL; introns <- NULL
        for (r in seq_len(nrow(ops))) {
          olen <- ops$len[r]
          if (ops$op[r] == "N") {
            introns <- rbind(introns, data.frame(
              id = sp$id[j], start = pos, end = pos + olen - 1L,
              stringsAsFactors = FALSE))
            pos <- pos + olen
          } else if (ops$op[r] %in% c("M", "=", "X", "D")) {
            # Deletions stay INSIDE the block (drawn as ticks on it)
            if (ops$op[r] != "D") {
              if (is.null(blocks) || blocks$end[nrow(blocks)] + 1L != pos) {
                blocks <- rbind(blocks, data.frame(
                  id = sp$id[j], start = pos, end = pos + olen - 1L,
                  stringsAsFactors = FALSE))
              } else {
                blocks$end[nrow(blocks)] <- pos + olen - 1L
              }
            }
            pos <- pos + olen
          }
          # I/S/H consume query only - no reference advance
        }
        ex_l[[j]] <- blocks; in_l[[j]] <- introns
      }
      ex <- do.call(rbind, ex_l); inr <- do.call(rbind, in_l)
      # Window clip AFTER the walk (fragments from partially-clipped reads
      # begin left of r_start): clamp coords, drop fully-offscreen fragments.
      if (!is.null(xlim)) {
        clip_lo <- xlim[1]; clip_hi <- xlim[2]
      } else {
        clip_lo <- r_start; clip_hi <- r_end
      }
      if (!is.null(ex)) {
        ex <- ex[ex$end >= clip_lo & ex$start <= clip_hi, , drop = FALSE]
        if (nrow(ex) > 0) {
          ex$start <- pmax(ex$start, clip_lo)
          ex$end   <- pmin(ex$end, clip_hi)
        }
      }
      if (!is.null(inr)) {
        inr <- inr[inr$end >= clip_lo & inr$start <= clip_hi, , drop = FALSE]
        if (nrow(inr) > 0) {
          inr$start <- pmax(inr$start, clip_lo)
          inr$end   <- pmin(inr$end, clip_hi)
        }
      }
      if (!is.null(ex) && nrow(ex) > 0) {
        ex$yplot <- sp$yplot[match(ex$id, sp$id)]
        ex$sample <- sp$sample[match(ex$id, sp$id)]
        exon_rows[[length(exon_rows) + 1L]] <- ex
      }
      if (!is.null(inr) && nrow(inr) > 0) {
        inr$yplot <- sp$yplot[match(inr$id, sp$id)] - 0.12
        inr$sample <- sp$sample[match(inr$id, sp$id)]
        intron_rows[[length(intron_rows) + 1L]] <- inr
      }
      # Spliced reads draw as blocks: drop their straight backbone rows
      all_reads[[i]] <- rd[!has_N, , drop = FALSE]
    }
    if (length(exon_rows) > 0)
      splice_splits$exons <- do.call(rbind, exon_rows)
    if (length(intron_rows) > 0)
      splice_splits$introns <- do.call(rbind, intron_rows)
  }

  # Read backbone lines
  if (show_read_lines && length(all_reads) > 0) {
    backbone_lw <- read_linewidth * 0.4
    if (!is.null(splice_splits$exons)) {
      # Spliced reads: thick exon blocks per sample colour + thin connectors.
      # Blocks first (read order), then unspliced straight backbones, then
      # the intron connectors on top.
      ex_all <- splice_splits$exons
      inr_all <- splice_splits$introns
      for (i in seq_along(all_reads)) {
        rd <- all_reads[[i]]
        samp_color <- colors[match(rd$sample[1], labels)]
        ex <- ex_all[ex_all$sample == rd$sample[1], , drop = FALSE]
        if (nrow(ex) > 0) L[[length(L) + 1]] <- ggplot2::geom_segment(
          data = ex,
          ggplot2::aes(x = start, xend = end, y = yplot, yend = yplot),
          color = samp_color, linewidth = backbone_lw * 3.2,
          alpha = pmin(1, read_line_alpha + 0.25), lineend = "butt")
        if (nrow(rd) > 0) L[[length(L) + 1]] <- layer_read_segments(
          data = rd, color = samp_color, linewidth = backbone_lw,
          alpha = read_line_alpha,
          linetype = strand_linetype(rd$sample[1], read_line_type))
      }
      if (!is.null(inr_all) && nrow(inr_all) > 0) {
        for (s in unique(inr_all$sample)) {
          isd <- inr_all[inr_all$sample == s, , drop = FALSE]
          L[[length(L) + 1]] <- ggplot2::geom_segment(
            data = isd,
            ggplot2::aes(x = start, xend = end, y = yplot, yend = yplot),
            color = colors[match(s, labels)], linewidth = backbone_lw * 0.55,
            alpha = read_line_alpha,
            linetype = strand_linetype(s, read_line_type))
        }
      }
    } else if (is.null(read_line_color)) {
      for (i in seq_along(all_reads)) {
        rd <- all_reads[[i]]
        samp_color <- colors[match(rd$sample[1], labels)]
        L[[length(L) + 1]] <- layer_read_segments(
          data = rd,
          color = samp_color,
          linewidth = backbone_lw,
          alpha = read_line_alpha,
          linetype = strand_linetype(rd$sample[1], read_line_type))
      }
    } else {
      combined_reads <- do.call(rbind, all_reads)
      L[[length(L) + 1]] <- layer_read_segments(
        data = combined_reads,
        color = read_line_color,
        linewidth = backbone_lw,
        alpha = read_line_alpha,
        linetype = read_line_type)
    }
  }

  # Modification marks:
  #   1. Canonical marks: hollow circles with sample-specific edge color, white fill
  #   2. Modified marks: black filled circles rendered ON TOP of canonicals
  #   Read backbones carry sample identity via colour (already done above).
  if (length(all_marks) > 0) {
    combined_marks <- do.call(rbind, all_marks)
    # Spliced mode: call sites inside a split read's INTRON belong to no
    # exon block - drawing them on the empty row gap (or wherever) reads as
    # floating dots in blank canvas. A mark keeps its row only when its
    # genomic position lies inside one of its read's exon fragments; the
    # matched block's y is the same yplot the fragment carries, so this is a
    # position-in-interval lookup per (id, pos).
    if (!is.null(splice_splits) && !is.null(splice_splits$exons) &&
        nrow(combined_marks) > 0) {
      exs <- splice_splits$exons[, c("id", "start", "end", "yplot")]
      # A mark can only sit on its OWN read's blocks - a global findOverlaps
      # over all marks x all read blocks explodes on deep RNA windows (every
      # mark also hits the identical-interval blocks of thousands of other
      # reads; 25k reads x 1.8M marks OOM'd the process). Expand marks by
      # their read's block slice instead: ~blocks-per-read rows per mark.
      bord <- order(exs$id)
      brle <- rle(exs$id[bord])
      bstart <- exs$start[bord]
      bend <- exs$end[bord]
      byplot <- exs$yplot[bord]
      ord <- order(combined_marks$id)
      mid <- combined_marks$id[ord]
      mrun <- match(mid, brle$values)
      has_blk <- !is.na(mrun)   # unspliced reads have no block rows: every
      # mark sits on their single exon span, so they keep their y as-is
      # (the old global-overlap form dropped them along with intron calls)
      blk_of_read <- brle$lengths[mrun[has_blk]]
      first_blk <- cumsum(c(0L, brle$lengths[-length(brle$lengths)]))[mrun[has_blk]] + 1L
      mi <- rep(seq_len(sum(has_blk)), blk_of_read)
      kk <- rep(first_blk, blk_of_read) + sequence(blk_of_read) - 1L
      mpos <- combined_marks$pos[ord][has_blk][mi]
      sel <- which(bstart[kk] <= mpos & mpos <= bend[kk])
      # Blocks are disjoint per read, so a surviving mark hits exactly one
      # block; its yplot moves onto that block's row (identical to its own,
      # but this also repairs any drift) and intron calls drop entirely.
      hit_rows <- ord[has_blk][mi[sel]]
      combined_marks$yplot[hit_rows] <- byplot[kk[sel]]
      keep <- sort(c(ord[!has_blk], hit_rows))
      combined_marks <- combined_marks[keep, , drop = FALSE]
    }
    # Clip mark positions to panel bounds so dots don't exceed frame
    xlim1 <- if (!is.null(xlim)) xlim[1] else r_start
    xlim2 <- if (!is.null(xlim)) xlim[2] else r_end
    x_margin <- (xlim2 - xlim1) * 0.003
    y_margin <- (yt - yb) * 0.04
    combined_marks$pos <- pmax(xlim1 + x_margin,
                               pmin(xlim2 - x_margin, combined_marks$pos))
    combined_marks$yplot <- pmax(yb + y_margin,
                                  pmin(yt - y_margin, combined_marks$yplot))
    # Drop marks outside the visible x-range when zoomed
    if (!is.null(xlim)) {
      combined_marks <- combined_marks[
        combined_marks$pos >= xlim1 & combined_marks$pos <= xlim2, , drop = FALSE
      ]
    }

    if (read_newstyle) {
      ns_size <- newstyle_mark_size %||% m_size
      meth_mod <- combined_marks[combined_marks$call == "modified", , drop = FALSE]
      if (nrow(meth_mod) > 0) {
        L[[length(L) + 1]] <- ggplot2::geom_point(
          data = meth_mod,
          ggplot2::aes(x = .data$pos, y = .data$yplot),
          size = ns_size, alpha = newstyle_mark_alpha,
          shape = newstyle_meth_shape,
          color = newstyle_meth_fill)
      }
      if (show_canonical) {
        meth_can <- combined_marks[combined_marks$call == "canonical", , drop = FALSE]
        if (nrow(meth_can) > 0) {
          L[[length(L) + 1]] <- ggplot2::geom_point(
            data = meth_can,
            ggplot2::aes(x = .data$pos, y = .data$yplot),
            size = ns_size, alpha = newstyle_mark_alpha * 0.4,
            shape = newstyle_unmeth_shape,
            color = newstyle_unmeth_fill, stroke = 0.3)
        }
      }
      if (show_ambiguous) {
        meth_amb <- combined_marks[combined_marks$call == "ambiguous", , drop = FALSE]
        if (nrow(meth_amb) > 0) {
          L[[length(L) + 1]] <- ggplot2::geom_point(
            data = meth_amb,
            ggplot2::aes(x = .data$pos, y = .data$yplot),
            size = ambig_size %||% ns_size, alpha = ambig_alpha,
            shape = ambig_shape %||% 19L, color = ambig_color)
        }
      }
    } else {
      # Default rendering:
      # Step 1 - canonical (unmodified) marks: hollow, sample edge colour
      # (unmeth_color overrides with one uniform colour for every sample)
      meth_can <- combined_marks[combined_marks$call == "canonical", , drop = FALSE]
      if (show_canonical && nrow(meth_can) > 0) {
        meth_can$edge_color <- if (!is.null(unmeth_color)) unmeth_color else
          colors[match(meth_can$sample, labels)]
        L[[length(L) + 1]] <- ggplot2::geom_point(
          data = meth_can,
          ggplot2::aes(x = .data$pos, y = .data$yplot),
          color = meth_can$edge_color,
          size = u_size, alpha = unmeth_alpha,
          shape = u_shape, fill = unmeth_fill, stroke = 0.5)
      }

      # Between-threshold marks: small solid gray dots, never in statistics
      meth_amb <- combined_marks[combined_marks$call == "ambiguous", , drop = FALSE]
      if (show_ambiguous && nrow(meth_amb) > 0) {
        L[[length(L) + 1]] <- ggplot2::geom_point(
          data = meth_amb,
          ggplot2::aes(x = .data$pos, y = .data$yplot),
          size = ambig_size %||% u_size, alpha = ambig_alpha,
          shape = ambig_shape %||% 19L, color = ambig_color)
      }

      # Step 2 - modified marks: filled, shape-differentiated by mod type when
      # several mods are shown together (registry shapes + legend); an explicit
      # meth_shape collapses all types to one uniform mark.
      meth_mod <- combined_marks[combined_marks$call == "modified", , drop = FALSE]
      if (nrow(meth_mod) > 0) {
        if (multi_mod && is.null(meth_shape)) {
          meth_mod$mod_name <- factor(meth_mod$mod_name,
            levels = intersect(names(mod_colors), unique(meth_mod$mod_name)))
          shapes <- mod_shapes[levels(meth_mod$mod_name)]
          shapes <- shapes[!is.na(shapes)]
          if (length(shapes) == 0) shapes <- c(`default` = 19L)
          L[[length(L) + 1]] <- ggplot2::geom_point(
            data = meth_mod,
            ggplot2::aes(x = .data$pos, y = .data$yplot, shape = .data$mod_name),
            size = m_size, alpha = m_alpha,
            color = meth_color, fill = meth_fill %||% meth_color)
          L[[length(L) + 1]] <- ggplot2::scale_shape_manual(
            values = shapes, name = "Modification", drop = TRUE,
            # After the sample colour keys in the merged bottom row
            # (gxh 26-10-4).
            guide = ggplot2::guide_legend(order = 2))
        } else {
          L[[length(L) + 1]] <- ggplot2::geom_point(
            data = meth_mod,
            ggplot2::aes(x = .data$pos, y = .data$yplot),
            size = m_size, alpha = m_alpha,
            shape = m_shape, color = meth_color,
            fill = meth_fill %||% meth_color)
        }
      }
    }
  }

  # Rasterise the data-ink range in one pass (see n_vec_start above); the
  # opacity reset sits before it (after the highlight rects)
  if (isTRUE(raster_reads)) {
    n_vec_end <- length(L)
    for (li in seq.int(n_vec_start, max(n_vec_start - 1L, n_vec_end))) {
      L[[li]] <- rasterize_layer(L[[li]], raster_dpi)
    }
  }

  # Panel border (stays vector: frames and labels must never blur)
  L[[length(L) + 1]] <- ggplot2::annotate("rect",
    xmin = frame_xlim[1] %||% r_start, xmax = frame_xlim[2] %||% r_end,
    ymin = yb, ymax = yt,
    fill = NA, color = "#444444", linewidth = 0.3)

  # Reads panel y-axis label - it yields the name slot to a composer's
  # track labels (track_labels set = the label column is owned elsewhere);
  # standalone plot_locus keeps the name via its fitted no_text flag.
  if (!no_text && is.null(track_labels)) {
    L[[length(L) + 1]] <- ggplot2::annotate("text",
      x = locus_gutter_x(gutter[["name"]], frame_xlim, r_start, r_end), y = (yb + yt) / 2,
      label = "Reads", angle = 90, size = panel_label_size, color = "#333333",
      hjust = 0.5)
  }

  # Per-sample names in the shared left label column (same slot the smooth
  # band uses): one row per sample block, centred on the block's own y window.
  # The samples stack in panel order without de-collision (blocks never
  # overlap by construction). Gated on track_labels alone - no_text is
  # derived from the fitted panel-name width, which is NA under a composer
  # that owns the gutter.
  if (!is.null(track_labels)) {
    lab_x <- locus_gutter_x(gutter[["name"]], frame_xlim, r_start, r_end)
    for (s in sample_order) {
      sd <- all_data[[s]]
      if (sd$n_reads == 0) next
      nm <- track_labels[s]
      if (is.na(nm) || !nzchar(nm)) next
      srd <- sd$reads
      if (nrow(srd) == 0) next
      L[[length(L) + 1]] <- ggplot2::annotate("text",
        x = lab_x, y = mean(range(srd$yplot)), label = nm,
        size = 7.5 / ggplot2::.pt, fontface = "bold", hjust = 1, vjust = 0.5,
        color = "#333333")
    }
  }

  # Right-edge sample labels stay opt-in: the default figure keys samples by
  # the bottom colour legend, and a composer owning the left gutter for
  # track names passes them explicitly per band.
  if (sample_label_position != "none") {
    n_visible <- sum(vapply(all_data, function(x) x$n_reads > 0, logical(1)))
    if (n_visible > 0) {
      n_samples <- length(all_data)
      pad_y <- (yt - yb) * 0.04
      lab_h <- (yt - yb) * 0.055
      # Labels stack vertically at the right edge, outside the panel box
      lab_x <- r_end + (r_end - r_start) * 0.008
      for (s in seq_len(n_samples)) {
        sd <- all_data[[s]]
        if (sd$n_reads == 0) next
        vis_below <- sum(vapply(
          all_data[seq_len(s - 1)], function(x) x$n_reads > 0, logical(1)
        ))
        lab_y <- yb + pad_y + (n_visible - 1 - vis_below) * lab_h
        L[[length(L) + 1]] <- ggplot2::annotate("point",
          x = lab_x, y = lab_y, size = 2.5, shape = 1L,
          color = sd$color, fill = NA, stroke = 0.8)
        L[[length(L) + 1]] <- ggplot2::annotate("text",
          x = lab_x + (r_end - r_start) * 0.012, y = lab_y,
          label = sd$label,
          size = sample_label_size * 0.42, family = sample_label_family,
          fontface = sample_label_face,
          hjust = 0, vjust = 0.5, color = "#333333")
      }
    }
  }

  # Per-sample VCF markers (27-11 PDF): each sample's variants stay just
  # above its own read block, inside the reads band - shared single-VCF
  # markers moved to the dedicated panel_variants strip above the panel.
  # Fill/shape arrive per-row from the type maps computed in plot_locus().
  if (per_sample_vcf && !is.null(variant_rows) && nrow(variant_rows) > 0) {
    vr <- variant_rows
    vr$marker_y <- pmin(vr$marker_y, yt - (yt - yb) * 0.012)
    sh <- if (!is.null(vr$shape)) vr$shape else 25L
    fl <- if (!is.null(vr$fill)) vr$fill else
      (if (!is.null(vr$color)) vr$color else "#E41A1C")
    # Same fill/colour split as panel_variants: pch 0-20 ignore `fill` and
    # are drawn by `colour`, so they take the type/phase colour; only the
    # fillable 21-25 keep a neutral stroke.
    border_col <- ifelse(!is.na(sh) & sh >= 21 & sh <= 25, "#333333", fl)
    L[[length(L) + 1]] <- ggplot2::geom_point(
      data = vr,
      ggplot2::aes(x = .data$pos, y = .data$marker_y),
      fill = fl, shape = sh, size = variant_size,
      color = border_col, stroke = 0.3)
  }

  L
}


# ---- plot_locus private helpers (factored from the body) ----

# Variant marker shape resolution: a pch integer (0-25, the CLI passes
# numeric flags as strings) or one of the standard filled names. Shares the
# NAME_TO_PCH table with panel_reads' mod marks.
resolve_variant_shape <- function(val) {
  if (is.numeric(val)) return(as.integer(val))
  key <- tolower(as.character(val[1]))
  if (grepl("^[0-9]+$", key)) return(as.integer(key))
  hit <- unname(c(circle = 16L, triangle = 17L, square = 15L,
                  diamond = 18L, `inverted-triangle` = 25L)[key])
  if (is.na(hit))
    stop("unknown variant_shape: ", val,
         " (use circle/triangle/square/diamond/inverted-triangle or a pch integer)",
         call. = FALSE)
  hit
}

# Parse highlight specifiers (character vector / CSV string / BED file / list
# of c(start, end) pairs) into a uniform list of data.frame(start, end, color).
parse_locus_highlights <- function(highlight_regions = NULL,
                                    highlight_color = "#FFE066",
                                    chrom = NULL, r_start = NULL, r_end = NULL) {
  if (is.null(highlight_regions)) return(list())

  ranges <- list()
  if (is.character(highlight_regions)) {
    if (length(highlight_regions) == 1 && file.exists(highlight_regions)) {
      bed_df <- read_bed_annotations(highlight_regions, chrom, r_start, r_end)
      if (nrow(bed_df) > 0) {
        ranges <- lapply(seq_len(nrow(bed_df)),
          function(i) c(bed_df$start[i], bed_df$end[i]))
      }
    } else {
      # Any number of "chr:start-end" / "start-end" tokens, given either as a
      # character vector or comma-separated within each element.
      tokens <- trimws(unlist(strsplit(highlight_regions, ",")))
      for (tk in tokens) {
        if (!nzchar(tk)) next
        parts <- strsplit(tk, ":")[[1]]
        if (length(parts) == 2 && !identical(parts[1], chrom)) {
          warning("highlight region '", tk, "' is on chromosome '", parts[1],
            "' but the plotted region is on '", chrom, "'; skipping")
          next
        }
        if (length(parts) > 1) tk <- parts[2]
        coords <- suppressWarnings(as.integer(strsplit(tk, "-")[[1]]))
        if (length(coords) == 2 && !anyNA(coords) && coords[1] < coords[2]) {
          ranges[[length(ranges) + 1]] <- coords
        } else {
          warning("invalid highlight region '", tk,
            "' (expected start-end with start < end); skipping")
        }
      }
    }
  # Data.frame form (xmin/xmax or start/end columns - e.g. a BED file already
  # read upstream, or the interval table a composer passes through). Checked
  # BEFORE the list branch: a data.frame IS a list, and the list branch would
  # iterate its COLUMNS, reading the first two values of column 1 as the
  # interval - the outermost highlight silently vanished (gxh 26-9-25).
  } else if (is.data.frame(highlight_regions)) {
    hr <- highlight_regions
    if (!all(c("start", "end") %in% names(hr))) {
      if (all(c("xmin", "xmax") %in% names(hr))) {
        hr$start <- hr$xmin
        hr$end   <- hr$xmax
      } else {
        stop("highlight_regions data.frame must have 'start'/'end' ",
             "or 'xmin'/'xmax' columns")
      }
    }
    ranges <- lapply(seq_len(nrow(hr)),
                     function(i) c(hr$start[i], hr$end[i]))
  } else if (is.list(highlight_regions)) {
    # Each element is a c(start, end) pair - tolerate a one-row data.frame
    # slipped in as an element.
    ranges <- lapply(highlight_regions, function(rng) {
      if (is.data.frame(rng)) {
        if (all(c("start", "end") %in% names(rng))) {
          rng <- c(rng$start[1], rng$end[1])
        } else if (all(c("xmin", "xmax") %in% names(rng))) {
          rng <- c(rng$xmin[1], rng$xmax[1])
        }
      }
      rng
    })
  }

  cols <- rep_len(highlight_color, length(ranges))
  Map(function(rng, col)
    data.frame(start = rng[1], end = rng[2], color = col,
               stringsAsFactors = FALSE),
    ranges, cols)
}


# Build the mod-link fan: the top edge is the called site's genome position
# (shared with the reads panel above), the bottom edge its mod-space rank on the
# same frame (`mod_frame_x()`), which is exactly where the aggregate panels
# below draw it (`x_col = "x_mod"`). Mapping the rank into the SMOOTH DATA's
# extent instead - as this did - leaned the whole fan left wherever CpG density
# departed from the regional average (worst at the CGI, where it is densest) and
# shifted it bodily whenever that extent differed from the drawn window (the
# webui's cached windows), so the connectors stopped pointing at the curve
# points they describe (gxh 26-9-20).
build_locus_link_data <- function(mod_map, show_mod_link,
                                  y_modlink_base, modlink_h, GAP,
                                  r_start, r_end) {
  if (!show_mod_link || is.null(mod_map) || nrow(mod_map) == 0) {
    return(data.frame(
      x_top = numeric(0), x_bot = numeric(0),
      yt = numeric(0), yb = numeric(0)
    ))
  }
  data.frame(
    x_top = mod_map$genomic_pos,
    x_bot = mod_frame_x(mod_map$mod_space_pos,
                        max(mod_map$mod_space_pos, na.rm = TRUE),
                        r_start, r_end),
    yt    = y_modlink_base + modlink_h + GAP,
    yb    = y_modlink_base - GAP,
    stringsAsFactors = FALSE
  )
}


# Resample a per-genomic-bin coverage track onto the called sites: the coverage
# panel sits below the fan, i.e. in mod space, where a genomic bin has no
# position. One row per site, `pos` kept for ordering/`coverage_smooth` (both
# monotone with the rank) and `x_mod` as the drawn x (gxh 26-9-20).
coverage_to_mod_space <- function(cov_data, mod_map, max_rank, r_start, r_end) {
  x_mod <- mod_frame_x(mod_map$mod_space_pos, max_rank, r_start, r_end)
  samples <- if ("sample" %in% names(cov_data)) unique(as.character(cov_data$sample)) else ""
  out <- lapply(samples, function(cs) {
    d <- if (nzchar(cs)) cov_data[cov_data$sample == cs, , drop = FALSE] else cov_data
    d <- d[order(d$pos), , drop = FALSE]
    d <- d[!is.na(d$pos) & !is.na(d$count), , drop = FALSE]
    count <- if (nrow(d) >= 2L) {
      stats::approx(d$pos, d$count, xout = mod_map$genomic_pos, rule = 2)$y
    } else {
      rep(d$count, length.out = length(x_mod))
    }
    data.frame(pos = mod_map$genomic_pos, x_mod = x_mod, count = count,
               sample = d$sample[1L] %||% cs, stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}


# Left-gutter x position for tick marks, tick labels and panel names.
# The gutter hugs the drawn FRAME (`frame_xlim`), not the requested region: with
# `x_axis_limits` wider than the region the frame edges sit outside r_start/
# r_end, and anchoring the labels on r_start would drop them inside the data
# area (gxh 26-9-10).
locus_gutter_x <- function(frac, frame_xlim = NULL, r_start, r_end) {
  x0 <- if (!is.null(frame_xlim) && length(frame_xlim) >= 1L && is.finite(frame_xlim[1]))
    frame_xlim[1] else r_start
  x1 <- if (!is.null(frame_xlim) && length(frame_xlim) >= 2L && is.finite(frame_xlim[2]))
    frame_xlim[2] else r_end
  x0 - (x1 - x0) * frac
}


# Fallback gutter fractions (shares of the span) for a panel function called
# directly, outside `plot_locus()`, which cannot know the plot width. These are
# the pre-26-9-14 constants, i.e. what a 10-in-wide figure used to get.
.LOCUS_GUTTER_DEFAULT <- c(tick = 0.0025, text = 0.008, name = 0.042,
                           name_ladder = 0.042)


# De-collide a stack of right-aligned track labels: the declared order is kept
# (first sample = top of the stack) and overlapping neighbours are pushed apart
# to one line of pitch (`lab_in` = label height in inches), clamped inside the
# band's y window; a band shorter than the whole stack distributes the labels
# evenly. Shared by the smooth/reads/coverage panels' label columns.
spread_track_labels <- function(y, band, lab_in) {
  n <- length(y)
  if (n <= 1L) return(y)
  pitch <- lab_in * 1.25
  top_lim <- band[2] - pitch / 2
  bot_lim <- band[1] + pitch / 2
  if ((n - 1) * pitch > top_lim - bot_lim) {
    return(seq(top_lim, bot_lim, length.out = n))
  }
  for (i in 2:n) y[i] <- min(y[i], y[i - 1] - pitch)
  under <- bot_lim - y[n]
  if (under > 0) {
    y <- y + min(under, top_lim - y[1])
    for (i in 2:n) y[i] <- min(y[i], y[i - 1] - pitch)
  }
  y
}


# Clip panel data to the visible x-range (prevents overflow with clip="off").
# Returns a list(smooth_data, combined_meth, coverage_data, gene_model).
# Internally keyed on `x_axis_limits` (the pre-rename `x_limits` name).
clip_panels_to_xlim <- function(x_axis_limits, eff_xlim, smooth_data, combined_meth,
                                coverage_data, gene_model, diff_data = NULL) {
  if (is.null(x_axis_limits)) {
    return(list(smooth_data = smooth_data, combined_meth = combined_meth,
                coverage_data = coverage_data, gene_model = gene_model,
                diff_data = diff_data))
  }
  if (!is.null(smooth_data) && nrow(smooth_data) > 0) {
    smooth_data <- smooth_data[
      smooth_data$genomic_pos >= eff_xlim[1] &
      smooth_data$genomic_pos <= eff_xlim[2], , drop = FALSE
    ]
  }
  if (nrow(combined_meth) > 0) {
    combined_meth <- combined_meth[
      combined_meth$pos >= eff_xlim[1] & combined_meth$pos <= eff_xlim[2], , drop = FALSE
    ]
  }
  if (!is.null(coverage_data) && nrow(coverage_data) > 0) {
    coverage_data <- coverage_data[
      coverage_data$pos >= eff_xlim[1] & coverage_data$pos <= eff_xlim[2], , drop = FALSE
    ]
  }
  if (!is.null(gene_model)) {
    gene_model <- Filter(function(g) {
      if (is.null(g$exons) || nrow(g$exons) == 0) return(FALSE)
      g$exons <- g$exons[g$exons$end >= eff_xlim[1] & g$exons$start <= eff_xlim[2], , drop = FALSE]
      if (nrow(g$exons) == 0) return(FALSE)
      g$start       <- max(g$start, eff_xlim[1])
      g$end         <- min(g$end,   eff_xlim[2])
      g$exons$start <- pmax(g$exons$start, eff_xlim[1])
      g$exons$end   <- pmin(g$exons$end,   eff_xlim[2])
      TRUE
    }, gene_model)
  }
  if (!is.null(diff_data) && nrow(diff_data) > 0) {
    diff_data <- diff_data[
      diff_data$genomic_pos >= eff_xlim[1] &
      diff_data$genomic_pos <= eff_xlim[2], , drop = FALSE
    ]
  }
  list(smooth_data = smooth_data, combined_meth = combined_meth,
       coverage_data = coverage_data, gene_model = gene_model,
       diff_data = diff_data)
}


# --------------------------------------------------------------------------
# Per-modification threshold helpers (gxh 26-9-10)
#
# The C classifier (parse_mod_calls / classify_calls) takes one meth_thresh
# and one can_thresh for every modification in the file, so a per-mod threshold
# vector cannot be pushed down to C. Instead the parsers run with the loosest
# requested value (so no call is thrown away) and `recode_calls_by_mod()`
# re-derives each row's call from its probability with that modification's own
# thresholds, in R. Plot paths that never pass a named vector (bedMethyl, the
# layer API) get a scalar, and the recode is a no-op.
thresh_for <- function(thresh, mod_name) {
  if (is.null(thresh) || length(thresh) <= 1L) return(thresh)
  hit <- thresh[match(mod_name, names(thresh))]
  hit[is.na(hit)] <- thresh[[1]]
  unname(as.numeric(hit))
}

# Loosest threshold in a (possibly named) vector: the value to hand to C so it
# keeps the union of what any per-mod rule would keep. `meth_thresh` is a lower
# bound on probability, so the loosest is the minimum; `can_thresh` is an upper
# bound, so the loosest is the maximum.
loosest_meth_thresh <- function(thresh) {
  if (is.null(thresh)) return(thresh)
  if (length(thresh) == 1L) return(as.numeric(thresh))
  min(as.numeric(thresh))
}
loosest_can_thresh <- function(thresh) {
  if (is.null(thresh)) return(thresh)
  if (length(thresh) == 1L) return(as.numeric(thresh))
  max(as.numeric(thresh))
}

# Re-derive call / call_code from probability under per-mod thresholds.
# `md` needs columns probability (0-1 or 0-100) and mod_name; when the vector is
# unnamed or a scalar this returns `md` untouched.
recode_calls_by_mod <- function(md, meth_thresh, can_thresh, show_ambiguous) {
  if (is.null(md) || !is.data.frame(md) || nrow(md) == 0) return(md)
  if (!all(c("probability", "mod_name") %in% names(md))) return(md)
  thresh_vec <- length(meth_thresh) > 1L || length(can_thresh) > 1L
  if (!thresh_vec) return(md)
  prob <- as.numeric(md$probability)
  # The C path hands back 0-100; the R-only paths use 0-1.
  prob01 <- if (max(prob, na.rm = TRUE) > 1.5) prob / 100 else prob
  mt <- if (is.null(meth_thresh)) 0.5 else thresh_for(meth_thresh, md$mod_name)
  ct <- if (is.null(can_thresh)) 1 - 0.5 else thresh_for(can_thresh, md$mod_name)
  cl <- ifelse(prob01 >= mt, "modified",
        ifelse(1 - prob01 >= ct, "canonical", "ambiguous"))
  keep <- cl != "ambiguous" | isTRUE(show_ambiguous)
  md <- md[keep, , drop = FALSE]
  md$call <- cl[keep]
  # Same encoding as the C path (modparse.c): 1 modified, -1 canonical, 0 ambiguous
  md$call_code <- ifelse(md$call == "modified", 1L,
                  ifelse(md$call == "canonical", -1L, 0L))
  md
}

# Merge user-supplied per-mod colours over the package defaults. `NULL` (or a
# vector with no usable names) leaves `.env_mod_colors` alone.
# Parse one CIGAR string into a data.frame(op, len) of its operations.
# `Read_splice` backbones walk this to split spliced reads into exon blocks
# (M/=/X/D consume reference; N produces a connector; I/S/H are query-only).
parse_cigar_ops <- function(cigar) {
  if (is.na(cigar) || !nzchar(cigar) || cigar == "*")
    return(data.frame(op = character(0), len = integer(0)))
  m <- regmatches(cigar, gregexpr("[0-9]+[MIDNSHP=X]", cigar))[[1]]
  if (!length(m))
    return(data.frame(op = character(0), len = integer(0)))
  data.frame(op = sub("^[0-9]+", "", m),
             len = as.integer(sub("[MIDNSHP=X]$", "", m)),
             stringsAsFactors = FALSE)
}

merge_mod_colors <- function(defaults, mod_colors) {
  if (is.null(mod_colors) || length(mod_colors) == 0) return(defaults)
  out <- defaults
  nm <- names(mod_colors)
  if (is.null(nm) || all(!nzchar(nm))) return(defaults)
  for (k in nm[nzchar(nm)]) out[[k]] <- mod_colors[[k]]
  out
}


#' DNA / RNA variants of [plot_locus()]
#'
#' gxh 26-9-10 review: split the DNA and RNA read-level viewers into named
#' entry points instead of a boolean `RNA_mode` flag. Both forward `...` to
#' [plot_locus()] - the implementation, CLI flags and webui codegen all stay
#' in the one function, so the wrappers can never drift from it.
#'
#' `plot_locus_dna()` is the default behaviour (CpG-style DNA
#' modifications, smoothed-frequency panel on). `plot_locus_rna()` sets
#' `RNA_mode = TRUE`: mod codes rename to m6A/m5C/..., the RNA colour/shape
#' registries apply, exon-only GTF filtering turns on, and the smoothed panel
#' defaults OFF (RNA mods are discrete sites; pass `show_meth_smooth = TRUE` to
#' force it back on).
#'
#' @section RNA-mode differences:
#' What changes under `RNA_mode = TRUE` (each overridden by passing the
#' argument explicitly):
#' 
#' | Parameter | DNA default | RNA default | Why |
#' |---|---|---|---|
#' | `show_meth_smooth` | `TRUE` | `FALSE` | RNA mods are discrete sparse sites; a smoothed curve misleads |
#' | `Show_mod_freq` | `FALSE` | `TRUE` | per-modification frequency panel replaces the smooth track |
#' | `Freq_style` | `"bar"` | `"bar"` | a frequency site is a measurement, so each one draws its own bar; `"spike"`/`"heatmap"` stay available, the old `"line"` is retired (gxh 26-10-21) |
#' | `Freq_color_by` | `"mod"` (multi-mod) | `"sample"` (single-mod) | one mod would paint every sample the same registry colour |
#' | `Read_splice` | `FALSE` | `TRUE` | reads bridge introns; backbones split into exon blocks + thin connectors |
#' | `RNA_coverage` | - | `TRUE` | the RNA figure draws a CIGAR-aware depth band; `FALSE` drops it (`coverage_ylim`/`RNA_cov_ylim` set its window) |
#'
#' DNA parameters with no RNA meaning (accepted but unused - do not set
#' them in RNA mode): `motif`/`motif_size` (CpG-context filtering is
#' DNA-only), `show_meth_heatmap`/`meth_ht_color`/`meth_ht_range`
#' (smooth-panel extras, panel is off), `smooth_*` styling (same). The
#' coverage panel (`show_coverage`, `coverage_*`) works in both modes, its
#' depth comes from the CIGAR-aligned blocks (so spliced reads cover each of
#' their exons), and in RNA it aggregates over exons and is switched by
#' `RNA_coverage` / `RNA_cov_ylim`. Conversely `Exon_filter`, `Read_splice`,
#' `RNA_coverage` and `RNA_cov_ylim` are RNA-only - see the RNA-only
#' parameters section on [plot_locus()].
#'
#' @param ... All [plot_locus()] arguments except `RNA_mode`.
#' @return A ggplot object with attributes `width` and `height` (see
#'   [plot_locus()]).
#' @seealso [plot_locus()]
#' @examples
#' \dontrun{
#' plot_locus_dna("dna.bam", "chr19:56172382-56187168", mods = "5mC")
#' plot_locus_rna("rna.bam", "chr8:75545000-75565000", mods = "m6A",
#'   gtf_file = "genes.gtf.gz")
#' }
#' @rdname plot_locus_dna
#' @export
plot_locus_dna <- function(...) {
  dots <- list(...)
  if (!is.null(dots$RNA_mode)) {
    warning("`RNA_mode` is ignored by plot_locus_dna(); ",
            "use plot_locus_rna() for RNA input.")
    dots$RNA_mode <- NULL
  }
  do.call(plot_locus, dots)
}

#' @rdname plot_locus_dna
#' @export
plot_locus_rna <- function(...) {
  dots <- list(...)
  if (!is.null(dots$RNA_mode) && !isTRUE(dots$RNA_mode)) {
    warning("`RNA_mode = FALSE` is ignored by plot_locus_rna(); ",
            "use plot_locus_dna() for DNA input.")
  }
  dots$RNA_mode <- TRUE
  do.call(plot_locus, dots)
}


#' 6mA A/G-substitution locus viewer
#'
#' Convenience entry point for the A-to-G conversion chemistry (DNA 6mA),
#' a thin wrapper over [plot_locus()] that already knows the input is an
#' `agbam_files` source. It differs from the plain call in three defaults,
#' each overridable:
#'
#' \itemize{
#'   \item `mods = "6mA"` - an A/G library only ever reports this one mark.
#'   \item `show_meth_smooth = FALSE` - 6mA is a discrete, sparse mark; a
#'     smoothed frequency curve over neighbouring adenines misleads (pass
#'     `TRUE` to force it back on).
#'   \item `show_mod_prob = TRUE` - the per-call probability dot panel is
#'     the natural companion to the conversion state, showing the
#'     confidence behind each `modified` / `canonical` call.
#' }
#'
#' All other arguments, return value and attribute conventions are those of
#' [plot_locus()]. The BAM must carry MD tags (reads without MD yield no
#' calls); forward molecules call on the reference `A` and reverse molecules
#' on the reference `T`, decided per read, so a one-strand `..._forward` /
#' `..._reverse` file contributes only its own strand.
#'
#' @param agbam_files A/G substitution BAM path (or paths) - see
#'   [plot_locus()].
#' @param region Region string `"chr:start-end"` (1-based inclusive).
#' @param ... Any other [plot_locus()] arguments.
#' @return A ggplot object with attributes `width` and `height`.
#' @seealso [plot_locus()], [read_ag_bam()]
#' @examples
#' \dontrun{
#' plot_locus_6ma("hg38_chrM_6mA_AtoG_forward.bam", "chrM:2500-3500")
#' plot_locus_6ma(c(fwd, rev), "chrM:2500-3500",
#'   bam_labels = c("6mA fwd (A>G)", "6mA rev (T>C)"))
#' }
#' @export
plot_locus_6ma <- function(agbam_files, region, ...) {
  dots <- list(...)
  dots$agbam_files <- agbam_files
  dots$region <- region
  if (is.null(dots$mods)) dots$mods <- "6mA"
  if (is.null(dots$show_meth_smooth)) dots$show_meth_smooth <- FALSE
  if (is.null(dots$show_mod_prob)) dots$show_mod_prob <- TRUE
  do.call(plot_locus, dots)
}
