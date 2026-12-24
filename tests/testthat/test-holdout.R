test_that("held-out cohorts are reproducible with disjoint null identities", {
  make <- NMFprofileR:::holdout_data
  set.seed(13)
  old <- .Random.seed
  a <- make("A", "null_batch", 10L)
  b <- make("B", "null_batch", 12L)
  expect_identical(.Random.seed, old)
  expect_identical(a, make("A", "null_batch", 10L))
  expect_equal(c(ncol(a$x), ncol(b$x)), c(32, 72))
  expect_equal(c(sum(a$batch), sum(b$batch)), c(16, 36))
  expect_length(intersect(a$truth, b$truth), 0)
  expect_equal(colnames(a$x), colnames(a$h))
  expect_true(all(a$x >= 0 & a$x == floor(a$x)))
})

test_that("paired resampling preserves ties and rejects incomplete comparisons", {
  x <- expand.grid(Pair = 1:4, Method = c("brunet", "lee"),
    Rule = c("fixed7", "fixed5", "adaptive", "fixed7_screen", "fixed5_screen", "screened"),
    stringsAsFactors = FALSE)
  x$Scenario <- ifelse(x$Pair <= 2, "clean", "null_batch")
  x$HashA <- paste0("a", x$Pair)
  x$HashB <- paste0("b", x$Pair)
  x$TP <- ifelse(x$Pair <= 2, x$Pair, 0)
  x$FN <- ifelse(x$Pair <= 2, 3 - x$TP, 0)
  x$FP <- 1
  summarize <- NMFprofileR:::holdout_summary
  y <- summarize(x, 50L)
  expect_equal(y$pooled$F1, rep(12/26, 6))
  expect_true(all(y$contrasts[, -1] == 0))
  expect_error(summarize(x[-1, ], 50L))
  x$HashA <- "duplicate"
  expect_error(summarize(x, 50L))
})
