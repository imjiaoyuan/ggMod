sc <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (!length(sc)) stop("run with: Rscript deploy/deploy.R [--dry] [--force]")
args <- commandArgs(TRUE)
dry <- "--dry" %in% args
force <- "--force" %in% args
deploy_dir <- dirname(normalizePath(sub("^--file=", "", sc[1])))
repo <- dirname(deploy_dir)
webui <- file.path(repo, "inst", "webui")
bundle <- file.path(deploy_dir, "bundle")
fixtures <- file.path(deploy_dir, "fixtures")
lib_tar <- file.path(deploy_dir, "prebuilt", "ggMod_lib.tar.gz")

if (!file.exists(file.path(webui, "global.R")) ||
    !file.exists(file.path(webui, "server.R")) ||
    !file.exists(file.path(webui, "ui.R")) ||
    !dir.exists(file.path(webui, "www")))
  stop("inst/webui incomplete -- expected global.R, ui.R, server.R and www/")
if (!dir.exists(fixtures)) stop("missing ", fixtures)
if (!file.exists(lib_tar)) stop("missing ", lib_tar, " -- run: bash deploy/build_lib.sh")

repo_version <- read.dcf(file.path(repo, "DESCRIPTION"), "Version")[1]
tmp <- file.path(tempdir(), "ggmod_lib_version")
dir.create(tmp, showWarnings = FALSE, recursive = TRUE)
untar(lib_tar, files = "ggMod/DESCRIPTION", exdir = tmp)
lib_version <- read.dcf(file.path(tmp, "ggMod", "DESCRIPTION"), "Version")[1]
if (!identical(lib_version, repo_version) && !force)
  stop("prebuilt lib holds ggMod ", lib_version, " but the repo is ", repo_version,
       "\n  rebuild first:  bash deploy/build_lib.sh\n  or override:    Rscript deploy/deploy.R --force")

unlink(bundle, recursive = TRUE)
dir.create(file.path(bundle, "prebuilt"), recursive = TRUE)
dir.create(file.path(bundle, "test"))
ok <- c(
  file.copy(file.path(webui, "global.R"), bundle),
  file.copy(file.path(webui, "ui.R"), bundle),
  file.copy(file.path(webui, "server.R"), bundle),
  file.copy(file.path(webui, "www"), bundle, recursive = TRUE),
  file.copy(file.path(deploy_dir, "app.R"), bundle),
  file.copy(file.path(deploy_dir, "DESCRIPTION"), bundle),
  file.copy(file.path(deploy_dir, "demo_enrich_regions.bed"), bundle),
  file.copy(list.files(fixtures, full.names = TRUE), file.path(bundle, "test"), recursive = TRUE),
  file.copy(lib_tar, file.path(bundle, "prebuilt"))
)
if (!all(ok)) stop("bundle assembly failed -- some file.copy() returned FALSE")

if (dry) {
  cat("bundle ready:", bundle, "\n")
  files <- list.files(bundle, all.files = TRUE, recursive = TRUE, full.names = TRUE)
  cat(sprintf("files: %d   size: %.1f MB   lib: ggMod %s\n",
              length(files), sum(file.info(files)$size) / 1e6, lib_version))
  quit(save = "no", status = 0)
}

if (!requireNamespace("rsconnect", quietly = TRUE))
  stop("install.packages('rsconnect') first")
acc <- tryCatch(rsconnect::accounts(), error = function(e) NULL)
if (is.null(acc) || !nrow(acc) || !"ggmod" %in% acc[["name"]])
  stop("shinyapps.io account not configured on this machine -- one-time setup:\n",
       "  rsconnect::setAccountInfo(name = 'ggmod', token = <TOKEN>, secret = <SECRET>)\n",
       "  tokens: https://www.shinyapps.io/admin/#/tokens")

cat("deploying ", bundle, " -> ggmod.shinyapps.io/ggmod-demo\n", sep = "")
options(renv.config.snapshot.validate = FALSE, renv.consent = TRUE,
        renv.verbose = FALSE, repos = c(CRAN = "https://cloud.r-project.org"))
invisible(renv::dependencies(bundle, root = bundle, quiet = TRUE))
invisible(renv::snapshot(bundle, prompt = FALSE))
lock <- jsonlite::fromJSON(file.path(bundle, "renv.lock"), simplifyVector = FALSE)
lock$Packages <- Filter(function(p) !identical(p$Source, "unknown"), lock$Packages)
write(jsonlite::toJSON(lock, auto_unbox = TRUE, pretty = TRUE), file.path(bundle, "renv.lock"))
cat(sprintf("renv.lock: %d packages (ggMod served by the prebuilt lib)\n", length(lock$Packages)))
rsconnect::deployApp(appDir = bundle, appName = "ggmod-demo",
                     account = "ggmod", server = "shinyapps.io",
                     forceUpdate = TRUE, launch.browser = FALSE)
cat("done: https://ggmod.shinyapps.io/ggmod-demo/\n")
