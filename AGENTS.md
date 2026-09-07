# Repository Guidelines

## Project Structure

ggMod is an R package with a C backend (pure R C API + zlib, no Rcpp despite the `RcppExports.R` filename) for nanopore methylation and RNA-modification visualization. `R/` modules are prefix-named: `const.R` (mod registry, loads first), `io-*`, `mod-*`, `proc-*`, `calc-*`, `xfm-*`, `pl-*` (plotting/themes), `RcppExports.R` (C bridge), `cli.R` (last). C lives in `src/`. The Shiny app in `inst/webui/` ships inside the installed package and drives the **installed** library in-process (`ggMod::run_webui()`).

## Critical Build Rules

- After editing **C**, `devtools::load_all()` does NOT recompile — you must `R CMD INSTALL .` (use `--clean` after C changes). This is the top cause of "my change didn't take effect".
- Any bare `Rscript` run (CLI, webui, `tests/run_test.R`, `testthat::test_local()`) loads the **installed** library, not `R/` sources. After R edits, reinstall before Rscript-based verification; use `load_all()` + `test_file()` for fast iteration.
- Adding a **C function** touches 3 files: implementation in `src/`, registration in `src/init.c` (`CallEntries[]`), R wrapper in `R/RcppExports.R` (or beside its reader). New C functions use `C_*` naming.
- Adding/renaming an **R file** requires updating the `Collate` field in DESCRIPTION (R CMD check fails on mismatch). `NAMESPACE` is hand-maintained (`Config/roxygen2/namespace: false`): new exports need both `@export` and an `export()` line; some internals stay exported only because tests use them via `library(ggMod)`.

```sh
R CMD INSTALL .                     # after C changes or file additions/renames
Rscript -e 'devtools::load_all(); testthat::test_dir("tests/testthat/")'
Rscript -e 'devtools::load_all(); testthat::test_file("tests/testthat/test-io-bed.R")'
R -e 'roxygen2::roxygenize()'       # regenerates man/ only, never NAMESPACE
Rscript ggMod.R --help              # CLI smoke test (needs installed pkg)
Rscript tests/run_test.R            # standalone declarative driver, writes output/
```

Full check (as CI does via `rcmdcheck --no-manual --as-cran`, Linux×3 R versions/macOS/Windows): first `rm -f src/*.o src/*.so src/symbols.rds` (leftover artifacts cause a WARNING; they are gitignored but persist locally), set `TMPDIR` to a roomy disk (`/tmp` may be a small tmpfs), then build and check the **tarball**, not the source dir (a source-dir check runs `tests/run_test.R`, which fails without `test/` in cwd).

## Testing & Fixtures

Tests are `tests/testthat/test-<module>.R`, mirroring `R/` prefixes; self-contained with `skip()` when data is absent. Large fixtures are gitignored and may not exist on a given machine: `test/` (~44 GB, human/mouse/zebrafish) and `inst/extdata/` (must be created locally; without it 7 unit tests skip). Internal, non-exported C wrappers are only visible via `load_all()`. `tests/run_test.R` is not testthat — it `stop()`s if `test/` data is missing.

## Conventions

- 2-space indent, ≤100 cols, `snake_case`, `<-`. Long signatures: one arg per line, aligned defaults. No lintr/styler — match surrounding code.
- CLI flags are kebab-case and map 1:1 to function parameters (`--bams` ↔ `bam_files`); unknown flags/invalid values `stop()`. 7 modes routed in `cli.R`; some library functions have no CLI mode.
- New mod types must be registered in the `MOD_*` registry in `R/const.R` — unregistered SAM codes are silently dropped in the C path.
- Prefer the batch `.Call()` pattern (loop in C over one call, not per-read R loops) for read/interval hot paths.
- Plots: save via `save_plot(p, file)` (functions attach width/height attrs); legends bottom of the whole figure, no `axis.line`; pre-filter data to the zoom range before packing. Full invariants in CLAUDE.md — verify them when touching `pl-*`.

## Commit & PR

Conventional Commits, single line, module scope: `feat(bigwig): ...`, `fix(locus): ...`. Commit/push only when asked. Regenerate README figures after changing plot appearance: `Rscript docs/regenerate_assets.R`.

## Deeper References

`CLAUDE.md` is the authoritative deep-dive: build pitfalls, C integration, webui state/cache model, intermediate `.modcalls`/`.modpos` formats, per-plot invariants, and test-data paths. In `docs/`, only `cli-reference.md`, `data-requirements.md`, and `modifications.md` are current — `pipeline.md` and `modules.md` predate the CLI/API refactor. README and function help pages (`?plot_locus`) are authoritative for the live API.
