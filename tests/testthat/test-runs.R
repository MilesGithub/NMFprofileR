test_that("fingerprints include data order, parameters and filter contents", {
  key <- NMFprofileR:::batch_key
  x <- matrix(1:6, 3)
  path <- tempfile()
  on.exit(unlink(path))
  writeLines("g1", path)
  opts <- list(nmf_seed = 5, gene_list_filter_file = path)
  a <- key(x, "A", opts)
  expect_identical(a, key(x, "A", opts))
  expect_false(identical(a, key(x[, 2:1], "A", opts)))
  expect_false(identical(a, key(x, "B", opts)))
  expect_false(identical(a, key(x, "A", c(opts, list(variance_scale = "log")))))
  writeLines("g2", path)
  expect_false(identical(a, key(x, "A", opts)))
})

test_that("batch rejects ambiguous output names", {
  expect_error(run_nmf_batch(list("A B" = 1, A_B = 2), tempdir()), "distinct")
  expect_error(run_nmf_batch(list(A = 1, a = 2), tempdir()), "distinct")
})

test_that("verified batches resume, and modified files or settings trigger a new attempt", {
  out <- tempfile()
  on.exit(unlink(out, recursive = TRUE))
  calls <- 0L
  mock <- function(expression_data, output_prefix, run_id, ...) {
    calls <<- calls + 1L
    dirs <- NMFprofileR:::setup_directories(output_prefix)
    bundle <- file.path(dirs$main, "A_nmf_profile.rds")
    paths <- c(file.path(dirs$sample_assignments,
                         c("Activity_Rank_k2.tsv", "Activity_Summary_Rank_k2.tsv")),
               bundle, file.path(dirs$nmf_core, "NMF_Result_Object_Rank_k2.rds"),
               file.path(dirs$summaries, c("Consolidated_Summary.tsv", "Enrichment_Status.tsv")))
    for (f in paths) writeLines("fixture", f)
    NMFprofileR:::write_output_manifest(dirs)
    list(output_dirs = dirs, consolidated_summary_df = data.frame(
      Run_ID = run_id, Rank = 2, Factor = c("Factor_1", "Factor_2")),
      enrichment = list(status = data.frame(Status = "hits")),
      provenance = list(run_parameters = list(nmf_rank = 2), output_complete = TRUE,
                        files = list(profile_bundle = bundle)))
  }
  testthat::local_mocked_bindings(NMFprofileR = mock, .package = "NMFprofileR")
  run <- function(seed) run_nmf_batch(list(A = matrix(1:6, 3)), out, nmf_seed = seed, nmf_rank = 2)
  a <- run(1)
  b <- run(1)
  expect_equal(calls, 1L)
  expect_equal(b$skipped, "A")
  expect_equal(a$consolidated, b$consolidated)
  writeLines("changed", file.path(a$directories["A"], "Summaries", "Consolidated_Summary.tsv"))
  c1 <- run(1)
  expect_equal(calls, 2L)
  expect_false(identical(a$directories, c1$directories))
  expect_length(run(2)$skipped, 0)
  expect_equal(calls, 3L)
  expect_true(file.exists(file.path(out, "Batch_Runs.tsv")))
})

test_that("rank rows identify missing or duplicated factors", {
  rows <- NMFprofileR:::valid_rank_rows
  df <- data.frame(Run_ID = "A", Rank = 2, Factor = c("Factor_1", "Factor_2"))
  expect_true(rows(df, "A", 2))
  expect_false(rows(df, "A", 2:3))
  expect_false(rows(df[c(1, 1), ], "A", 2))
  expect_false(rows(df, "B", 2))
})

test_that("sequential survey reuse agrees with the legacy fit on seeded data", {
  set.seed(8)
  x <- matrix(runif(240, 1, 20), 20, dimnames = list(paste0("g", 1:20), paste0("s", 1:12)))
  testthat::local_mocked_bindings(with_retry = function(...) NULL, .package = "NMFprofileR")
  run <- function(strategy) NMFprofileR(x, 2:3, tempfile(), expression_threshold = 0,
    variance_quantile = 0, nmf_nrun = 2, nmf_seed = 17, rank_strategy = strategy,
    write_files = FALSE)
  reused <- run("reuse")
  legacy <- run("refit")
  direct <- run("direct")
  expect_equal(unname(reused$provenance$rank_fit_sources), rep("survey", 2))
  expect_equal(unname(direct$provenance$rank_fit_sources), rep("direct", 2))
  expect_equal(nrow(direct$rank_metrics), 0)
  for (k in c("2", "3")) {
    expect_equal(NMF::basis(reused$fits[[k]]), NMF::basis(legacy$fits[[k]]))
    expect_equal(NMF::coef(reused$fits[[k]]), NMF::coef(direct$fits[[k]]))
    expect_null(NMFprofileR:::survey_candidate(list(fit = reused$fits), k, x[, 12:1]))
  }
  expect_equal(reused$sample_assignments, legacy$sample_assignments)
  expect_equal(reused$provenance$run_parameters$input_sha256,
               direct$provenance$run_parameters$input_sha256)
})

test_that("real direct fits resume only after complete disk output", {
  out <- tempfile()
  on.exit(unlink(out, recursive = TRUE))
  set.seed(10)
  x <- matrix(runif(240, 1, 15), 20, dimnames = list(paste0("g", 1:20), paste0("s", 1:12)))
  testthat::local_mocked_bindings(
    with_retry = function(...) list(result = data.frame()),
    generate_rank_plots = function(...) NULL,
    generate_global_plots = function(...) NULL,
    .package = "NMFprofileR"
  )
  run <- function() run_nmf_batch(list(pilot = x), out, nmf_rank = 2, nmf_nrun = 2,
    stability_nboot = 2,
    expression_threshold = 0, variance_quantile = 0, rank_strategy = "direct",
    on_error = "stop")
  first <- run()
  expect_equal(nrow(first$consolidated), 2L)
  draws <- file.path(first$directories["pilot"], "Summaries", "Stability_Draws_Rank_k2.tsv")
  expect_equal(nrow(utils::read.delim(draws)), 4L)
  expect_equal(first$consolidated$Valid_Refits, c(2, 2))
  again <- run()
  expect_identical(again$skipped, "pilot")
  expect_equal(first$consolidated, again$consolidated)
  unlink(file.path(first$directories["pilot"], "Sample_Assignments", "Activity_Rank_k2.tsv"))
  expect_length(run()$skipped, 0L)
})
