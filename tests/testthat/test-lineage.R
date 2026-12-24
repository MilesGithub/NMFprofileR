test_that("lineage preserves branches while primary paths are exclusive", {
  w <- diag(8)
  rownames(w) <- letters[1:8]
  a <- w[, 1]
  b <- w[, 2]
  c1 <- w[, 3]
  x <- cbind(a, b)
  y <- cbind(a, a + .1 * c1, c1)
  z <- cbind(c1, a, w[, 4:5])
  g <- nmf_lineage(list(z, x, y), .9)
  expect_equal(nrow(g$nodes), 9L)
  expect_equal(nrow(g$comparisons), 18L)
  expect_equal(sum(g$edges$Split), 2)
  expect_equal(sum(g$edges$Merge), 2)
  expect_equal(g$nodes$Fate[1:2], c("split", "loss"))
  expect_equal(g$nodes$Origin[3:5], c("refinement", "refinement", "emergence"))
  expect_equal(g$nodes$Origin[7], "merge")
  primary <- g$edges[g$edges$Primary, ]
  expect_false(anyDuplicated(primary$Parent) > 0)
  expect_false(anyDuplicated(primary$Child) > 0)
  expect_equal(g$nodes$Persistence[c(1, 2, 5)], c(1, 0, .5))
  expect_equal(g$paths$Length[1], 3)
  expect_equal(g, nmf_lineage(list(x, y[8:1, ] * 2, z), .9))
  expect_equal(length(ggplot2::ggplot_build(nmf_lineage_plot(g))$data), 3L)
})

test_that("gaps, anti-correlations and undefined comparisons cannot form paths", {
  w <- diag(6)
  rownames(w) <- letters[1:6]
  gap <- nmf_lineage(list(w[, 1:2], w[, 1:4]))
  expect_equal(nrow(gap$edges), 0)
  expect_true(all(is.na(gap$nodes$Persistence)))
  expect_true(all(gap$nodes$Origin == "boundary"))
  expect_no_warning(built <- ggplot2::ggplot_build(nmf_lineage_plot(gap)))
  expect_equal(nrow(built$data[[1]]), 0)
  g <- nmf_lineage(list(w[, 1, drop = FALSE], cbind(1 - w[, 1], 1)))
  expect_equal(nrow(g$edges), 0)
  expect_equal(g$nodes$Origin, c("boundary", "emergence", "undefined"))
  expect_true(is.na(g$nodes$Persistence[3]))
  expect_error(nmf_lineage(list(w, w)), "distinct")
  expect_error(nmf_lineage(list(w, w[-1, 1:3])), "same gene")
  expect_error(nmf_lineage(list(w, unname(w[, 1:3]))), "identifiers")
  expect_error(nmf_lineage(list(w, w[, 1:3]), 0), "threshold")
})

test_that("saved lineage outputs participate in verified batch resumption", {
  out <- tempfile()
  on.exit(unlink(out, recursive = TRUE))
  set.seed(37)
  x <- matrix(runif(240, 1, 15), 20, dimnames = list(paste0("g", 1:20), paste0("s", 1:12)))
  testthat::local_mocked_bindings(
    with_retry = function(...) list(result = data.frame()),
    generate_rank_plots = function(...) NULL, generate_global_plots = function(...) NULL,
    .package = "NMFprofileR")
  run <- function() run_nmf_batch(list(A = x), out, nmf_rank = 2:3, nmf_nrun = 2,
    expression_threshold = 0, variance_quantile = 0, rank_strategy = "direct",
    lineage_threshold = .7, on_error = "stop")
  first <- run()
  root <- first$directories["A"]
  expect_equal(nrow(first$consolidated), 5)
  expect_true(all(c("Path", "Persistence", "Origin", "Fate") %in% names(first$consolidated)))
  expect_true(file.exists(file.path(root, "Plots", "Factor_Lineage.pdf")))
  pairs <- file.path(root, "Summaries", "Lineage_comparisons.tsv")
  expect_equal(nrow(utils::read.delim(pairs)), 6)
  expect_equal(run()$skipped, "A")
  unlink(pairs)
  expect_length(run()$skipped, 0L)
})
