test_that("stressors modify only intended parts of the paired simulation", {
  simulate <- function(s, id = "A") NMFprofileR:::robustness_data(40, 3, id, s, 17)
  set.seed(45)
  old <- .Random.seed
  a <- simulate("baseline")
  expect_identical(old, .Random.seed)
  expect_equal(simulate("drift")$x, a$x)
  expect_false(identical(simulate("drift", "B")$w, simulate("baseline", "B")$w))
  expect_equal(simulate("null", "B")$truth, 4:6)
  expect_type(simulate("null", "B")$truth, "integer")
  expect_equal(sum(simulate("rare")$h[1, ] > 0), 4)
  expect_equal(simulate("weak")$h[1, ], .15 * a$h[1, ])
  expect_true(all(simulate("noise")$x > a$x))
  expect_equal(simulate("batch")$x[, a$batch == 0], a$x[, a$batch == 0])
  expect_equal(simulate("overlap")$h, a$h)
  h <- simulate("correlated")$h
  expect_gt(stats::cor(h[1, ], h[2, ]), .9)
  for (s in NMFprofileR:::robustness_scenarios()) {
    d <- simulate(s)
    expect_equal(unname(colSums(d$w)), rep(1, 3))
    expect_true(all(is.finite(d$x) & d$x >= 0))
  }
})

test_that("link thresholds are independent of truth recovery", {
  w <- diag(12)
  rownames(w) <- paste0("g", 1:12)
  a <- list(status = "ok", basis = w[, 1:2], labels = c(1L, 2L))
  b <- list(status = "ok", basis = w[, 1:2], labels = c(1L, 4L))
  b$basis[, 1] <- b$basis[, 1] + .6 * w[, 3]
  links <- NMFprofileR:::robustness_links
  x <- links(list(A = a, B = b), .7, 1)
  y <- links(list(A = a, B = b), .95, 1)
  expect_equal(x$TP, 1)
  expect_equal(x$FP, 1)
  expect_equal(y$TP, 0)
  expect_equal(y$FN, 1)
  b$status <- "fit_failed"
  expect_true(is.na(links(list(A = a, B = b), .7, 1)$Recall))
})

test_that("invalid robustness inputs fail before fitting", {
  expect_error(nmf_robustness(ranks = 1), "ranks")
  expect_error(nmf_robustness(samples = 7, ranks = 4), "samples")
  expect_error(nmf_robustness(thresholds = 0), "thresholds")
  expect_error(nmf_robustness(methods = c("lee", "lee")), "methods")
  expect_error(nmf_robustness(scenarios = "unknown"), "scenarios")
  expect_error(nmf_robustness(seed = .Machine$integer.max), "seed")
})

test_that("paired solver runs use identical inputs and produce figures", {
  out <- tempfile()
  on.exit(unlink(out, recursive = TRUE))
  set.seed(4)
  old <- .Random.seed
  x <- nmf_robustness(samples = 16, ranks = 3, replicates = 1,
    scenarios = c("baseline", "null"), nrun = 1, output_dir = out)
  expect_identical(old, .Random.seed)
  expect_equal(nrow(x$fits), 8)
  expect_equal(nrow(x$links), 12)
  expect_true(all(x$fits$Status == "ok"))
  expect_equal(x$fits$Input_SHA256[x$fits$Method == "lee"],
               x$fits$Input_SHA256[x$fits$Method == "brunet"])
  expect_equal(x$fits$Fit_Seed[x$fits$Method == "lee"],
               x$fits$Fit_Seed[x$fits$Method == "brunet"])
  expect_true(all(is.na(x$links$Recall[x$links$Scenario == "null"])))
  expect_true(all(is.na(x$differences$Delta_SE)))
  expect_equal(nrow(x$factors), 24)
  expect_true(all(file.exists(file.path(out, c("recovery.pdf", "thresholds.pdf")))))
  expect_equal(readRDS(file.path(out, "robustness.rds")), x)
})
