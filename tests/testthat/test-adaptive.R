test_that("adaptive matching accepts partial overlap and treats null ties conservatively", {
  w <- matrix(0, 100, 2, dimnames = list(paste0("g", 1:100), NULL))
  w[1:20, 1] <- 1
  w[21:40, 2] <- 1
  v <- w
  v[1:6, 1] <- 0
  v[41:46, 1] <- 1
  x <- list(A = w, B = v)
  fixed <- nmf_conservation(x)
  expect_equal(sum(fixed$comparisons$Same_Program), 1)
  set.seed(8)
  old <- .Random.seed
  a <- nmf_conservation(x, matching = "adaptive", seed = 42)
  expect_identical(old, .Random.seed)
  expect_equal(sum(a$comparisons$Same_Program), 2)
  expect_equal(sum(a$comparisons$Partial_Candidate), 1)
  expect_equal(a$comparisons$Score, .75 * a$comparisons$Correlation +
                   .25 * a$comparisons$Gene_Jaccard)
  expect_true(all(is.na(a$programs$P_Max)))
  expect_length(a$null_scores, 199)
  expect_equal(a$comparisons$Pair_P_Max,
    vapply(a$comparisons$Score, function(s) (1 + sum(a$null_scores >= s - 1e-12)) / 200,
           numeric(1)))
  expect_equal(a, nmf_conservation(rev(x), matching = "adaptive", seed = 42))
  expect_error(nmf_conservation(x, matching = "adaptive", nperm = 18), "nperm")
  expect_error(nmf_conservation(x, matching = "adaptive", alpha = 0), "alpha")
  sparse <- diag(10)
  rownames(sparse) <- letters[1:10]
  tied <- nmf_conservation(list(A = sparse, B = sparse), matching = "adaptive", nperm = 19)
  expect_true(all(tied$comparisons$Pair_P_Max == 1))
  expect_false(any(tied$comparisons$Same_Program))
})

test_that("covariate screening aligns sample IDs and handles missing evidence", {
  h <- rbind(1:8, 8:1)
  colnames(h) <- letters[1:8]
  z <- nmf_normalize(diag(2), h)
  d <- data.frame(trend = 1:8, batch = rep(c("A", "B"), each = 4),
                  constant = 1, few = c(1, 2, rep(NA, 6)),
                  sparse = factor(c(rep(1, 7), 2)), row.names = colnames(h))
  a <- nmf_confounders(z, d)
  expect_equal(a, nmf_confounders(z, d[8:1, ]))
  expect_equal(a$Effect[1:2], c(1, -1))
  expect_equal(a$Effect[3:4], rep(sqrt(32/42), 2))
  expect_true(all(a$Flag[1:4]))
  expect_true(all(is.na(a$Flag[5:10])))
  expect_equal(unique(a$Status), c("ok", "constant", "too_few", "sparse_groups"))
  expect_error(nmf_confounders(z, d[-1, ]), "sample IDs")
  expect_error(nmf_confounders(z, d, 1.1), "flag_threshold")
})

test_that("adaptive diagnostics share the fixed benchmark fits", {
  out <- tempfile()
  on.exit(unlink(out, recursive = TRUE))
  x <- nmf_robustness(samples = 16, ranks = 3, replicates = 1, nrun = 1,
    scenarios = c("baseline", "batch"), methods = "brunet", thresholds = .7,
    adaptive_nperm = 19, output_dir = out)
  expect_equal(nrow(x$fits), 4)
  expect_equal(nrow(x$adaptive), 4)
  expect_equal(nrow(x$fixed_screened), nrow(x$links))
  expect_true(all(x$fixed_screened$TP <= x$links$TP))
  expect_true(all(x$fixed_screened$FP <= x$links$FP))
  expect_true(all(x$adaptive$Status == "ok"))
  a <- x$adaptive[x$adaptive$Rule == "adaptive", ]
  b <- x$adaptive[x$adaptive$Rule == "screened", ]
  expect_equal(a$TP + a$FP - b$TP - b$FP, a$Flagged + a$Unknown)
  expect_true(file.exists(file.path(out, "adaptive.tsv")))
  expect_error(nmf_robustness(adaptive_nperm = 1), "adaptive_nperm")
})
