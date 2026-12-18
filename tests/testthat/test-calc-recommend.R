# AI orchestration (plan_analysis): catalogue integrity, prompt assembly,
# heuristic-plan dispatch and script synthesis are all offline; the network
# call only runs behind the explicit opt-in gate (GG_MOD_AI_TEST=1), matching
# test-calc-interpret.R.

test_that("mod_capability_catalogue lists only functions that exist", {
  cat0 <- mod_capability_catalogue()
  expect_gte(length(cat0), 40L)
  expect_true(all(vapply(cat0, function(e)
    identical(sort(names(e)), c("args", "fun", "role", "when")), logical(1))))
  # every entry resolves in the package namespace (allow-list, not inventions)
  funs <- vapply(cat0, function(e) e$fun, character(1))
  expect_true(all(vapply(funs, function(f)
    exists(f, envir = asNamespace("ggMod"), inherits = FALSE), logical(1))))
  expect_false(any(duplicated(funs)))
})

test_that("qvec quotes character vectors as R source", {
  expect_identical(qvec(character(0)), "c()")
  expect_identical(qvec("a"), 'c("a")')
  expect_identical(qvec(c("a", "b")), 'c("a", "b")')
  expect_identical(qvec(c('x"y')), 'c("x\\"y")')
})

test_that("build_recommendation_prompt embeds inventory, goal and JSON spec", {
  p <- build_recommendation_prompt(
    inventory = list(list(path = "ko.bam", size_mb = 100),
                     list(path = "wt.bam", size_mb = 100)),
    goal = "find DMRs", species = "mouse", genome = "mm10")
  expect_match(p, "ko\\.bam")
  expect_match(p, "find DMRs")
  expect_match(p, "mouse")
  expect_match(p, "STRICT JSON", ignore.case = TRUE)
  # the capability allow-list rides along
  expect_match(p, "read_mod_bam")
  # truncation caps the prompt and marks the cut
  short <- build_recommendation_prompt(
    inventory = list(list(path = "ko.bam")), goal = "g", max_chars = 2000)
  expect_lte(nchar(short), 2100)
  expect_match(short, "truncat", ignore.case = TRUE)
})

test_that("plan_analysis heuristic path builds a parseable script", {
  inv <- list(list(path = "ko.bam"), list(path = "wt.bam"),
              list(path = "genes.gtf.gz"), list(path = "regions.bed"))
  plan <- plan_analysis(inventory = inv,
                        goal = "find DMRs between KO and WT",
                        samples = c("KO", "WT"),
                        species = "mouse", genome = "mm10", ai = FALSE)
  expect_s3_class(plan, "ggMod_plan")
  expect_identical(attr(plan, "source"), "heuristic")
  expect_gte(length(plan$steps), 8L)   # full read->QC->locus->segmeth->enrich chain
  expect_length(plan$script, 1L)
  # the script must be real R code
  expect_error(parse(text = plan$script), NA)
  expect_true(all(vapply(plan$steps, function(s) s[["function"]],
                        character(1)) %in%
    vapply(mod_capability_catalogue(), function(e) e$fun, character(1))))
  # markdown renders with steps
  expect_match(attr(plan, "md"), "## Step 1")
  expect_output(print(plan), "ggMod analysis plan", fixed = TRUE)
})

test_that("heuristic plan scales with the inventory kind", {
  bam_only <- plan_analysis(inventory = list(list(path = "s.bam")),
                            goal = "QC one sample", ai = FALSE)
  expect_true(all(grepl("read_mod_bam|write_modcalls|plot_summary|plot_locus",
                        bam_only$steps[["function"]])))
  bw_only <- plan_analysis(inventory = list(list(path = "sig.bw")),
                           goal = "browse signal", ai = FALSE)
  expect_identical(vapply(bw_only$steps, function(s) s[["function"]],
                          character(1)), "plot_bigwig")
  pileup <- plan_analysis(inventory = list(list(path = "mods.bedMethyl")),
                          goal = "aggregate", ai = FALSE)
  expect_identical(vapply(pileup$steps, function(s) s[["function"]],
                          character(1)), "read_bedmethyl")
  empty <- plan_analysis(inventory = list(), goal = "nothing yet", ai = FALSE)
  expect_length(empty$steps, 1L)
})

test_that("plan_analysis requires a goal", {
  expect_error(plan_analysis(inventory = list(list(path = "a.bam")), goal = "",
                             ai = FALSE),
               "goal is required")
})

test_that("plan_analysis AI path stops without a key", {
  # also hide a real user ai.conf (ggmod_ai_setup) from the resolution
  withr::local_envvar(c(GG_MOD_AI_API_KEY = "", ANTHROPIC_API_KEY = "",
                        OPENAI_API_KEY = "",
                        GG_MOD_AI_CONFIG = tempfile(fileext = ".conf")))
  expect_error(plan_analysis(inventory = list(list(path = "a.bam")),
                             goal = "g", ai = TRUE),
               "no AI API key found")
})

test_that("parse_recommendation_json validates against the catalogue", {
  # well-formed model output with a fenced block
  good <- '```json
  {"steps": [{"function": "read_mod_bam", "title": "Parse",
              "why": "need calls", "args": {"bam_path": "ko.bam"}},
             {"function": "plot_locus", "title": "Look",
              "why": "evidence", "args": {}}],
   "script": "x <- 1",
   "notes": "adjust regions"}'
  out <- parse_recommendation_json(good)
  expect_length(out$steps, 2L)
  expect_identical(out$script, "x <- 1")

  # unknown functions are dropped with a warning, not kept
  bad <- '{"steps": [{"function": "not_a_ggMod_fun", "title": "x",
                      "why": "", "args": {}}], "script": ""}'
  expect_warning(out2 <- parse_recommendation_json(bad), "not_a_ggMod_fun")
  expect_length(out2$steps, 0L)
})

test_that("CLI recommend parsing validates goal, files and samples", {
  tf <- tempfile(fileext = ".bam"); file.create(tf)
  on.exit(unlink(tf), add = TRUE)
  tf2 <- tempfile(fileext = ".bam"); file.create(tf2)
  on.exit(unlink(tf2), add = TRUE)

  # positional inventory + flags
  p <- parse_recommend_args(c(paste0(tf, ",", tf2), "--goal", "find DMRs",
                              "--samples", "KO,WT", "--no-ai"))
  expect_length(p$files, 2L)
  expect_identical(p$samples, c("KO", "WT"))
  expect_false(p$ai)

  # goal required
  expect_error(parse_recommend_args(c(tf)), "--goal is required")
  # missing file rejected up front
  expect_error(parse_recommend_args(c(tf, "--goal", "g",
                                      "--output", "/tmp/x/ok")), NA)
  expect_error(parse_recommend_args(c("definitely_missing.bam", "--goal", "g")),
               "not found")
  # more labels than files is a user error
  expect_error(parse_recommend_args(c(paste0(tf, ",", tf2), "--goal", "g",
                                      "--samples", "A,B,C")), "labels")
  # default stem is dated under the cwd
  p2 <- parse_recommend_args(c(tf, "--goal", "g", "--no-ai"))
  expect_match(basename(p2$output_stem), "^plan_[0-9]{8}$")
})

test_that(".run_recommend_cli writes plan md + script", {
  tf <- tempfile(fileext = ".bam"); file.create(tf)
  on.exit(unlink(tf), add = TRUE)
  stem <- tempfile("plan")
  p <- parse_recommend_args(c(tf, "--goal", "QC the sample", "--no-ai",
                              "--output", stem))
  plan <- .run_recommend_cli(p)
  expect_true(file.exists(paste0(stem, "_plan.md")))
  expect_true(file.exists(paste0(stem, "_plan.R")))
  expect_error(parse(text = readLines(paste0(stem, "_plan.R"))), NA)
  unlink(paste0(stem, "_plan.md")); unlink(paste0(stem, "_plan.R"))
})

test_that("heuristic plan does not emit two-group steps for one BAM", {
  bed <- tempfile(fileext = ".bed"); writeLines("chr1\t1\t2", bed)
  on.exit(unlink(bed), add = TRUE)
  plan <- plan_analysis(
    inventory = list(list(path = "ko.bam"), list(path = bed),
                     list(path = "genes.gtf")),
    goal = "QC one sample", samples = c("A", "B"), ai = FALSE, verbose = FALSE)
  funs <- vapply(plan$steps, function(s) s[["function"]], character(1))
  expect_false(any(funs %in% c("plot_meth_scatter", "dmr_test",
                               "plot_dmr_volcano", "plot_dmr_heatmap",
                               "annotate_regions", "assign_region_genes",
                               "enrich_features")))
  expect_true("run_segmeth" %in% funs)
  expect_error(parse(text = plan$script), NA)
  expect_false(grepl("pairwise_test", plan$script, fixed = TRUE))
  expect_false(grepl("predict_dmr", plan$script, fixed = TRUE))
  expect_match(plan$script, 'labels = c("A")', fixed = TRUE)
})

test_that("heuristic plan escapes Windows paths through qstr", {
  plan <- plan_analysis(
    inventory = list(list(path = "C:\\data\\ko.bam"),
                     list(path = "C:\\data\\wt.bam"),
                     list(path = "C:\\data\\regions.bed"),
                     list(path = "C:\\data\\genes.gtf")),
    goal = "find DMRs", samples = c("KO", "WT"), ai = FALSE, verbose = FALSE)
  expect_error(parse(text = plan$script), NA)
  expect_true(grepl('gtf_file = "C:\\\\data\\\\genes.gtf"', plan$script, fixed = TRUE))
  expect_true(grepl('intervals_bed = "C:\\\\data\\\\regions.bed"', plan$script, fixed = TRUE))
})

test_that("every heuristic step validates against the ggMod formals", {
  bed <- tempfile(fileext = ".bed"); writeLines("chr1\t1\t2", bed)
  on.exit(unlink(bed), add = TRUE)
  inv <- list(list(path = "ko.bam"), list(path = "wt.bam"),
              list(path = "genes.gtf.gz"), list(path = bed),
              list(path = "sig.bw"), list(path = "mods.bedMethyl"))
  plan <- plan_analysis(inventory = inv, goal = "full chain",
                        samples = c("KO", "WT"), ai = FALSE, verbose = FALSE)
  for (st in plan$steps)
    expect_true(validate_plan_args(st[["function"]], st$args),
                info = st[["function"]])
  expect_error(parse(text = plan$script), NA)
})

test_that("parse_recommendation_json normalises object args and validates", {
  obj_txt <- '{"steps": [{"function": "read_mod_bam", "title": "Parse",
    "args": {"bam_path": ["ko.bam", "wt.bam"], "max_reads": 500},
    "why": "need calls"}], "script": "x <- 1"}'
  out <- parse_recommendation_json(obj_txt)
  expect_identical(out$steps[[1]]$args,
                   'bam_path = c("ko.bam", "wt.bam"), max_reads = 500')
  expect_identical(out$steps[[1]]$id, 1L)
  md <- format_recommendation_md(out)
  expect_match(md, 'ggMod::read_mod_bam(bam_path = c("ko.bam", "wt.bam"), max_reads = 500)',
               fixed = TRUE)

  # unknown argument drops the step; bad script falls back to a skeleton
  bad <- paste0('{"steps": [',
    '{"function": "read_mod_bam", "title": "Parse", "args": {"no_such_arg": 1}},',
    '{"function": "plot_locus", "title": "Look", "args": {"region": "chr1:1-9"}}',
    '], "script": "ggMod::definitely_not_a_function()"}')
  expect_warning(out2 <- parse_recommendation_json(bad),
                 "unknown argument")
  expect_warning(out2 <- parse_recommendation_json(bad),
                 "unknown function")
  expect_length(out2$steps, 1L)
  expect_identical(out2$steps[[1]]$id, 1L)
  expect_match(out2$script, 'ggMod::plot_locus(region = "chr1:1-9")',
               fixed = TRUE)

  # unparsable args drop the step
  expect_warning(
    out3 <- parse_recommendation_json(paste0('{"steps": [',
      '{"function": "plot_locus", "args": "region = "}],',
      ' "script": ""}')),
    "empty argument value")
  expect_length(out3$steps, 0L)
})

# Live network smoke: opt-in only (needs a key AND GG_MOD_AI_TEST=1)
test_that("plan_analysis live AI call", {
  skip_on_cran()
  skip_if_not(identical(Sys.getenv("GG_MOD_AI_TEST"), "1"))
  plan <- plan_analysis(
    inventory = list(list(path = "ko.bam"), list(path = "wt.bam")),
    goal = "find DMRs between two samples", samples = c("KO", "WT"))
  expect_identical(attr(plan, "source"), "ai")
  expect_gte(nrow(plan$steps), 1L)
  expect_error(parse(text = plan$script), NA)
})
