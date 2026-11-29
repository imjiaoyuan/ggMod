#!/bin/sh
set -e
cd "$(dirname "$0")/.."
IMG=docker.io/rocker/r-ver:4.6.2
podman pull -q "$IMG" || podman pull "$IMG"
podman run --rm \
  -v "$(pwd)":/src \
  -v ggmod_buildlib:/usr/local/lib/R/site-library \
  "$IMG" \
  sh -c '
    set -e
    if [ ! -d /usr/local/lib/R/site-library/BiocManager ]; then
      Rscript -e "install.packages(\"BiocManager\", repos = \"https://cloud.r-project.org\")"
    fi
    Rscript -e "
      deps <- c(\"ggplot2\", \"jsonlite\", \"patchwork\", \"scales\", \"Rsamtools\",
                \"GenomicRanges\", \"IRanges\", \"S4Vectors\")
      miss <- deps[!vapply(deps, requireNamespace, logical(1), quietly = TRUE)]
      if (length(miss)) BiocManager::install(miss, update = FALSE, ask = FALSE)
    "
    cd /tmp
    R CMD build /src --no-manual --no-build-vignettes
    R CMD INSTALL -l /usr/local/lib/R/site-library ggMod_*.tar.gz
    tar -czf /src/deploy/prebuilt/ggMod_lib.tar.gz -C /usr/local/lib/R/site-library ggMod
  '
echo "built deploy/prebuilt/ggMod_lib.tar.gz ($(du -h deploy/prebuilt/ggMod_lib.tar.gz | cut -f1))"
