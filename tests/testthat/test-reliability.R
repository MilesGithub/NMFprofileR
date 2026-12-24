test_that("matching is global, exclusive and direction sensitive", {
  match_fun <- NMFprofileR:::positive_assignment
  m <- match_fun(rbind(c(.95, .8), c(.9, -.99)))
  expect_equal(m$index, c(2L, 1L))
  expect_equal(m$score, c(.8, .9))
  m <- match_fun(rbind(c(.95, -.99), c(.9, NA)))
  expect_equal(m$index, c(1L, NA_integer_))
  expect_equal(m$score, c(.95, 0))
  expect_true(all(is.na(match_fun(matrix(-1, 2, 2))$index)))
})

test_that("factor permutations and repeated draws preserve known programs", {
  w <- rbind(c(3, 0), c(2, 0), c(0, 3), c(0, 2))
  h <- rbind(c(1, 2, 3, 4), c(4, 3, 2, 1))
  cols <- c(3, 1, 3, 2)
  prep <- NMFprofileR:::stability_basis
  ref <- prep(nmf_normalize(w, h))
  alt <- prep(nmf_normalize(w[, 2:1], h[2:1, cols]))
  compare <- NMFprofileR:::compare_stability
  m <- compare(ref, alt, cols)
  expect_equal(m$Match, c(2L, 1L))
  expect_equal(m$Score, c(1, 1))
  expect_equal(m$Gene_Jaccard, c(1, 1))
  expect_equal(m$Activity_Rho, c(1, 1))
  alt$W[,] <- 1
  expect_equal(compare(ref, alt, cols)$Status, rep("unmatched", 2))
})

test_that("recovery includes unmatched zeros and excludes failed fits", {
  x <- data.frame(Factor = rep("A", 3), Score = c(.8, 0, NA),
                  Status = c("matched", "unmatched", "fit_failed"),
                  Gene_Jaccard = c(.5, NA, NA), Activity_Rho = NA_real_,
                  stringsAsFactors = FALSE)
  summarize <- NMFprofileR:::summarize_stability
  s <- summarize(x, .8)
  expect_equal(s$Stability, .4)
  expect_equal(s$Recovery, .5)
  expect_equal(s$Failed_Refits, 1)
  expect_equal(s$Unmatched, 1)
  expect_equal(s$Gene_N, 1)
  expect_equal(s$Activity_N, 0)
  expect_equal(s$Recovery_Lower95, .0945312, tolerance = 1e-5)
  expect_equal(s$Recovery_Upper95, .9054688, tolerance = 1e-5)
  expect_true(is.na(summarize(x[3, ], .8)$Recovery))
  expect_equal(summarize(x[1, ], .8)$Recovery_Upper95, 1)
  expect_equal(summarize(x[2, ], .8)$Recovery_Lower95, 0)
})

test_that("invalid stability options fail before fitting", {
  m <- matrix(1, 10, 10)
  expect_error(nmf_stability(m, 2, nboot = 0), "nboot")
  expect_error(nmf_stability(m, 2, subsample_frac = .2), "subsample_frac")
  expect_error(nmf_stability(m, 2, threshold = 0), "threshold")
  expect_error(nmf_stability(m, 2, seed = .Machine$integer.max), "seed")
})

test_that("seeded bootstrap and pipeline share the same reference and draws", {
  set.seed(77)
  m <- matrix(runif(360, 1, 20), 20, dimnames = list(paste0("g", 1:20), paste0("s", 1:18)))
  testthat::local_mocked_bindings(with_retry = function(...) NULL, .package = "NMFprofileR")
  p <- NMFprofileR(m, 2, tempfile(), expression_threshold = 0, variance_quantile = 0,
    nmf_nrun = 2, nmf_seed = 17, rank_strategy = "direct", write_files = FALSE,
    stability_nboot = 3, stability_sampling = "bootstrap", stability_threshold = .7)
  x <- nmf_preprocess(m, expression_threshold = 0, variance_quantile = 0)
  b <- nmf_stability(x, 2, nrun = 2, seed = 17, nboot = 3,
                     sampling = "bootstrap", threshold = .7, details = TRUE)
  expect_equal(nrow(b$draws), 6)
  expect_equal(b$summary$Valid_Refits, c(3, 3))
  expect_equal(b$draws, p$stability_draws[["2"]])
  expect_equal(b$summary$Stability, p$stability[["2"]]$Stability)
  expect_equal(unique(b$draws$Fit_Seed), c(19, 21, 23))
  expect_equal(p$provenance$run_parameters$stability_sampling, "bootstrap")
})
