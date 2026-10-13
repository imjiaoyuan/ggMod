# Modification Types and Call Classification

This is the complete reference for how ggMod names, selects, classifies and colours base modifications. The short version lives in the README ("Modification names and registry"); this page adds the full registry table, the default colour/shape assignments, how `mods` behaves with each input source, the dual-threshold classification rule, and what the locus progress counters mean. For function-level help see `?plot_locus`; for the CLI flags see [cli-reference.md](cli-reference.md).

## The registry

Every reader (`read_mod_bam()`, `read_rna_bam()`, `read_ct_bam()`, `read_ag_bam()`, `read_modkit_extract()`, `read_bedmethyl()`) and every plot filters modifications through one registry defined in `R/const.R`, keyed by the SAM `MM` mod-code token (the part after the base in `C+m`, `A+a`, `C+21839`). At package load the mapping is pushed to the C parsing layer (`C_set_mod_mapping`), so registration is global: readers, plots, the `.modcalls`/`.modpos` intermediates and the CLI all see the same set.

| MM token | Code | ChEBI | Base | DNA name | RNA name |
|----------|------|-------|------|----------|----------|
| `C+m`    | `m`     | 27551 | C | `5mC`      | `m5C`    |
| `C+h`    | `h`     | 76792 | C | `5hmC`     | `5hmC`   |
| `C+f`    | `f`     | 76794 | C | `5fC`      | `5fC`    |
| `C+c`    | `c`     | 76793 | C | `5caC`     | `5caC`   |
| `T+g`    | `g`     | 16964 | T | `5hmU`     | `5hmU`   |
| `T+e`    | `e`     | 80961 | T | `5fU`      | `5fU`    |
| `T+b`    | `b`     | 17477 | T | `5caU`     | `5caU`   |
| `A+a`    | `a`     | 28871 | A | `6mA`      | `m6A`    |
| `G+o`    | `o`     | 44605 | G | `8oxoG`    | `8oxoG`  |
| `N+n`    | `n`     | 18107 | N | `Xao`      | `Xao`    |
| `C+21839`| `21839` | 21839 | C | `4mC`      | `4mC`    |
| `A+17596`| `17596` | 17596 | A | `Inosine`  | `Inosine`|
| `U+17802`| `17802` | 17802 | T | `pseU`     | `pseU`   |
| `C+19228`| `19228` | 19228 | C | `2OmeC`    | `2OmeC`  |
| `A+69426`| `69426` | 69426 | A | `2OmeA`    | `2OmeA`  |
| `G+19229`| `19229` | 19229 | G | `2OmeG`    | `2OmeG`  |
| `U+19227`| `19227` | 19227 | T | `2OmeU`    | `2OmeU`  |

RNA bases are reported as their DNA complement (U counted under T), so a `U+17802` call and a `T+g` call share one base column. The RNA name column only differs where a letter code is DNA/RNA-shared: `m` and `a` flip from `5mC`/`6mA` to `m5C`/`m6A`. Everything else keeps its canonical name in both modes.

## How to spell the names

`mods =` accepts, in any case:

- canonical names: `"5mC"`, `"5hmC"`, `"6mA"`, `"4mC"`, `"2OmeG"`, ...
- RNA aliases for the shared letter codes: `"m6A"` (= DNA `6mA`),   `"m5C"` (= DNA `5mC`)
- raw SAM letter codes: `"m"`, `"h"`, `"a"`, `"o"`, ...
- raw numeric ChEBI tokens as they appear in the MM tag: `"21839"`,   `"17596"`, `"17802"`, ...
- synonyms: `"Inosine"`/`"inosine"`, `"pseU"`/`"PseU"`

So `mods = "6mA"`, `mods = "6ma"`, `mods = "m6A"` and `mods = "a"` are the same request, and `mods = c("5mC", "5hmC")` selects both cytosine variants. Unknown names make `plot_locus()` warn with the valid list (via `canonical_mod_names()`, which handles the case-insensitive matching and the synonym table); unknown names passed directly to the readers must match the canonical token exactly. Codes that exist in the BAM but are absent from the registry are dropped silently by the C parsing path, which is why a new basecaller mod needs a `const.R` entry (see "Adding a new mod type" below) before it appears anywhere.

## Default colours and shapes

Modified marks are drawn filled, canonical marks hollow (same pch family), ambiguous marks as small gray dots. When several mod types share a plot, modified marks are additionally shape-differentiated by type using `MOD_SHAPES` (DNA) or `RNA_MOD_SHAPES` (RNA). These defaults can be changed per mark class with `meth_shape`/`unmeth_shape`/`meth_color`/`meth_fill`/ `unmeth_fill` in `plot_locus()`; an explicit `meth_shape` collapses all mod types to one uniform mark, otherwise the multi-type shapes come from the registry tables.

| Mod | DNA colour | DNA pch | RNA colour | RNA pch |
|-----|-----------|---------|------------|---------|
| 5mC / m5C   | `#E69F00` orange    | 19 filled circle    | `#E69F00` orange    | 19 |
| 5hmC        | `#56B4E9` sky blue  | 15 filled square    | `#56B4E9` sky blue  | 15 |
| 5fC         | `#009E73` green     | 18 filled diamond   | `#009E73` green     | 18 |
| 5caC        | `#F0E442` yellow    | 17 filled triangle  | `#F0E442` yellow    | 17 |
| 5hmU        | `#0072B2` blue      | 15 filled square    | `#0072B2` blue      | 15 |
| 5fU         | `#D55E00` vermillion| 18 filled diamond   | `#D55E00` vermillion| 18 |
| 5caU        | `#CC79A7` reddish purple | 17 filled triangle | `#CC79A7` reddish purple | 17 |
| 6mA / m6A   | `#E41A1C` red       | 17 filled triangle  | `#E41A1C` red       | 17 |
| 8oxoG       | `#984EA3` purple    | 23 filled diamond   | `#984EA3` purple    | 23 |
| Xao         | `#999999` grey      | 4 cross             | `#999999` grey      | 4 |
| 4mC         | `#F0E442` yellow    | 17 filled triangle  | `#F0E442` yellow    | 17 |
| Inosine     | `#009E73` green     | 18 filled diamond   | `#009E73` green     | 18 |
| pseU        | `#CC79A7` reddish purple | 15 filled square | `#CC79A7` reddish purple | 15 |
| 2OmeC       | `#56B4E9` sky blue  | 19 filled circle    | `#56B4E9` sky blue  | 19 |
| 2OmeA       | `#0072B2` blue      | 17 filled triangle  | `#0072B2` blue      | 17 |
| 2OmeG       | `#D55E00` vermillion| 18 filled diamond   | `#D55E00` vermillion| 18 |
| 2OmeU       | `#882255` dark reddish purple | 15 filled square | `#882255` dark reddish purple | 15 |

The palette is Okabe-Ito (colour-blind safe) for the DNA tables; the RNA tables mirror it (m6A keeps 6mA's red, m5C keeps 5mC's orange) so the same modification is recognisable across modes.

## Where `mods` applies

`mods = NULL` (default) keeps every registered type found in the input. When set, each source filters as follows:

- **`bam_files`** (`read_mod_bam()`): only reads carrying the selected MM   codes contribute calls; the filter runs in the C batch parser, so   unselected types never cross the R/C boundary.
- **`ctbam_files`** (`read_ct_bam()`, C/T-substitution mode): bisulfite- or   EM-seq-style data has no MM tags; methylation status is inferred at   reference CpG dinucleotides (located via the MD tag) from the query base of   the cytosine each molecule carries, the reference `C` for top-strand   molecules (`C`/`T`), the complementary cytosine paired with the reference   `G` for bottom-strand ones (`G`/`A`), the class being decided per read from   the direction its conversions run. Calls land on the cytosine they describe   and are always reported as `5mC`, so there is no other type for `mods` to   select.
- **`agbam_files`** (`read_ag_bam()`, A/G-substitution mode): the 6mA mirror   of C/T, for A-to-G conversion libraries. Adenines are located via the MD tag   and the state is read off the adenine the molecule carries, forward molecules   at the reference `A` (`A` = 6mA, `G` = canonical), reverse molecules at the   reference `T` (`T` = 6mA, `C` = canonical), the class decided per read. No   dinucleotide requirement. Calls are always reported as `6mA` with the called   adenine's strand. `plot_locus_6ma()` wraps `plot_locus()` for this chemistry   (`mods = "6mA"`, no smoothed curve, raw-probability panel on).
- **`extract_files`** (`read_modkit_extract()`, modkit extract text): the   per-read text is streamed in C and rows are filtered by canonical   `mod_name` before assembly.
- **`modcalls`** (replayed `.modcalls` directory): the filter runs on the   stored per-call rows at replay time, so one cache directory can serve   different `mods` subsets.
- **`bedmethyl_files`** (modkit pileup): pileup rows whose mod code resolves   to an unselected name are dropped before aggregation.
- **CLI**: `--mods 5mC,5hmC` maps to the `mods` parameter of the active   mode; `--rna` switches to the RNA naming tables.

### Multi-mod plots

With a **single sample** and several mods, `plot_locus()` expands the mods into virtual sample lanes (one reads block per mod, labelled by mod name) so packing, labels and smooth lines all work per mod. With **several samples** the mods overlay on the same read backbone per sample: modified marks are shape-differentiated by mod type (`MOD_SHAPES`), and the smoothed panel draws one line per sample and mod. The per-lane progress line (see below) prints once per lane in the single-sample case.

## Call classification (dual threshold)

Each mod call carries the mod-call probability `p` from the `ML` tag (or the modkit equivalent). Classification is

- `p >= meth_thresh` → **modified** (filled mark)
- `p <= 1 - can_thresh` → **canonical** / unmodified (hollow mark)
- otherwise → **ambiguous** (gray mark)

with defaults `meth_thresh = 0.8`, `can_thresh = 0.8`, so probabilities in (0.2, 0.8) are ambiguous. The CLI shorthand `--min-prob P` sets `meth_thresh = P, can_thresh = 1.0`, which removes the ambiguous band entirely. Ambiguous calls are drawn (gray, `ambig_shape`/`ambig_color`/ `ambig_size`/`ambig_alpha`) when `show_ambiguous = TRUE`, the `plot_locus()` default; the bare readers default to `keep_ambiguous = FALSE` and drop them at read time, so library callers must opt in. The raw probability panel (`show_mod_prob = TRUE`) shows the same `p` values as small red dots over reference lines at 0/0.5/1, a per-call view of exactly what the thresholds cut.

## What "marks" counts

The per-sample progress line from `plot_locus()`, e.g. `197 reads, 5170 marks, 42 rows`, reports:

- **reads**: reads overlapping the region
- **marks**: every retained mod call for the selected mod type(s) in the   window, i.e. modified + canonical + ambiguous together, not only the   modified ones
- **rows**: read rows the packed layout needs for that sample

Because ambiguous calls count too, lowering `meth_thresh` (say 0.8 → 0.1) does not change the mark total on current versions; it only reclassifies the middle band from gray (ambiguous) to modified. On versions before ambiguous calls were kept, the same change raised the count because calls previously dropped in (0.2, 0.8) were suddenly retained.

## rna_mode specifics

`rna_mode = TRUE` (CLI `--rna`) changes more than the display names:

- the ambiguous letter codes display as RNA names (`m6A`, `m5C`) and the   colour/shape tables switch to the RNA variants
- GTF gene models can be filtered to exonic calls (`exon_filter = TRUE`,   default on), because RNA reads align spliced and per-base marks outside   exons are usually uninformative
- the smoothed panel defaults off (RNA modifications are discrete sites;   pass `show_meth_smooth = TRUE` to force it back), and DNA-only machinery such   as CpG motif filtering does not apply

## Adding a new mod type

Register the code in `R/const.R` in every table it touches, `MOD_NAMES` (and `RNA_NAMES` if the display name differs), `NAME_TO_CODE` (so the display name resolves back to the code), `MOD_BASE`, `MOD_CHEBI`, `MOD_COLORS`, `MOD_SHAPES`, then reinstall. `.onLoad` pushes the updated mapping to the C layer automatically; no C changes are needed for a new type, only for a new encoding. Until registered, the code is silently dropped on the C path.
