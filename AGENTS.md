# Repository Guidelines

## Project Structure & Module Organization

ggMod is an R package with a C backend for nanopore methylation and RNA-modification visualization. Source lives in `R/` as prefixed modules: `const.R` (mod registry), `io-*` (readers/writers), `mod-*` (classification/motifs), `proc-*` (pipelines), `calc-*` (aggregation/stats), `xfm-*` (transforms), `pl-*` (plotting/themes), `cli.R` (CLI), and `RcppExports.R` (C bridge). C sources live in `src/` (pure R C API, zlib only); `man/` holds roxygenized docs. Tests are in `tests/testthat/` as `test-<module>.R` files, with a declarative API driver at `tests/run_test.R`. Large gitignored fixtures are under `test/` (human/mouse/zebrafish); `docs/` holds guides, and the Shiny app lives in `inst/webui/` so it ships inside the installed package.

## Build, Test, and Development Commands

```sh
R CMD INSTALL .                       # install; required after C or R changes
Rscript -e 'devtools::load_all()'     # fast R-only iteration
Rscript -e 'devtools::load_all(); testthat::test_dir("tests/testthat/")'
Rscript tests/run_test.R              # end-to-end API driver, writes to output/
R -e 'roxygen2::roxygenize()'         # regenerate man/ Rd pages
Rscript ggMod.R --help                # CLI smoke test
```

Run `R CMD check --as-cran` from a built tarball (as CI does); remove `src/*.o src/*.so` first and set `TMPDIR` to a disk with space. `NAMESPACE` and the `Collate` field in `DESCRIPTION` are maintained by hand — update both when adding exports or R files.

## Coding Style & Naming Conventions

Use 2-space indentation, ≤100 columns, `snake_case`, `<-` assignment, and spaces around operators. Comments explain why, not what. For long signatures, put one argument per line with aligned defaults. No lintr/styler config exists — match surrounding code. R files and tests mirror module prefixes (`test-io-bed.R`); C functions use `C_*` naming; CLI flags are kebab-case and map 1:1 to function parameters.

## Testing Guidelines

Use testthat (`testthat::test_local()`). Name tests `test_that("<function> <behavior>", ...)` and keep them self-contained, using `skip()` when fixtures are absent. Add tests for every new feature or fix; internal C wrappers require `devtools::load_all()` plus `test_file()`. Coverage is not enforced, but CI runs a full R CMD check matrix (Linux/macOS/Windows, multiple R versions) on every PR.

## Commit & Pull Request Guidelines

Commits follow Conventional Commits: `type(scope): summary` using `feat`, `fix`, `docs`, or `init`, with scopes such as `io`, `locus`, `bigwig`, `mod` (e.g. `fix(io): support csi-indexed bams`). Pull requests should describe the behavior change, link the relevant issue, note figure/data changes (regenerate README figures via `docs/regenerate_assets.R`), and keep CI green.

## Deeper References

`CLAUDE.md` documents build pitfalls, architecture, and plot invariants; `docs/modules.md` is the module reference. README and function help pages are authoritative for the live API.
