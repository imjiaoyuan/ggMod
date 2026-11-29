# shinyapps.io entry point.
#
# ggMod is not on CRAN and the GitHub repo is private, so a pre-built install
# ships inside the bundle (prebuilt/ggMod_lib.tar.gz). It is unpacked into a
# writable library under tempdir() and prepended to the library path. The C
# shared object is jammy x86_64 — same platform as the shinyapps build image.
lib_dir <- file.path(tempdir(), "Rlib")
dir.create(lib_dir, showWarnings = FALSE, recursive = TRUE)
pkg_dir <- file.path(lib_dir, "ggMod")
if (!dir.exists(pkg_dir)) {
  utils::untar(file.path(getwd(), "prebuilt", "ggMod_lib.tar.gz"),
               exdir = lib_dir)
}
.libPaths(c(lib_dir, .libPaths()))
stopifnot(requireNamespace("ggMod", quietly = TRUE))

shiny::runApp(".", launch.browser = FALSE)
