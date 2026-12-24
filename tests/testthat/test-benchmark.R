test_that("synthetic cohorts have reproducible truth and paired perturbations", {
  generate <- NMFprofileR:::benchmark_data
  set.seed(3)
  old <- .Random.seed
  a <- generate(12, 0, "A", 2, 17)
  b <- generate(12, 1, "A", 2, 17)
  expect_identical(old, .Random.seed)
  expect_equal(a$x, a$w %*% a$h)
  expect_equal(a$w, b$w)
  expect_equal(a$h, b$h)
  expect_true(all(b$x > a$x))
  expect_equal(generate(12, 0, "B", 2, 17)$truth, c(1, 2, 6))
  expect_equal(generate(12, 0, "B", 0, 17)$truth, 4:6)
})

test_that("truth matching penalizes missing and duplicated factors", {
  match_truth <- NMFprofileR:::benchmark_match
  w <- diag(6)[, 1:3]
  expect_equal(match_truth(w, w[, 3:1])$index, 3:1)
  expect_equal(match_truth(w, w[, 1:2])$score, c(1, 1, 0))
  expect_equal(match_truth(w, w[, c(1, 1, 2)])$score, c(1, 1, 0))
  expect_equal(match_truth(w, matrix(1, 6, 3))$score, c(0, 0, 0))
})

test_that("grid validation precedes any fitting", {
  expect_error(nmf_benchmark(samples = 5), "samples")
  expect_error(nmf_benchmark(noise = -1), "noise")
  expect_error(nmf_benchmark(shared = 4), "shared")
  expect_error(nmf_benchmark(seed = .Machine$integer.max), "Seed")
  expect_error(nmf_benchmark(output_dir = tempdir()), "new output")
})

test_that("a complete benchmark persists fit and program denominators", {
  path <- tempfile()
  on.exit(unlink(path, recursive = TRUE))
  x <- nmf_benchmark(samples = 12, noise = .1, replicates = 1, nrun = 1,
                     nboot = 0, output_dir = path)
  expect_equal(nrow(x$fits), 6)
  expect_true(all(x$fits$Status == "ok"))
  expect_equal(nrow(x$factors), 18)
  expect_equal(x$summary$Attempts, rep(2, 3))
  expect_true(all(x$fits$Recovery >= 0 & x$fits$Recovery <= 1))
  expect_true(all(x$fits$Fit_MiB > 0))
  expect_true(all(is.na(x$factors$Stability)))
  expect_equal(x$programs$True_Positive + x$programs$False_Negative, 2)
  expect_equal(x$programs$True_Positive + x$programs$False_Positive, x$programs$Predicted)
  expect_equal(readRDS(file.path(path, "benchmark.rds")), x)
  expect_true(file.exists(file.path(path, "calibration.tsv")))
})
