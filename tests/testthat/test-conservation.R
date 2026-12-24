cohort_fixture <- function() {
  w <- diag(12)
  rownames(w) <- paste0("gene", 1:12)
  list(A = w[, 1:2], B = w[12:1, c(3, 1)] * 2, C = w[, c(1, 4)])
}

test_that("recurrence is cohort weighted, gene aligned and scale invariant", {
  x <- cohort_fixture()
  g <- nmf_conservation(x)
  expect_equal(g$programs$Cohorts, c(3, 1, 1, 1))
  expect_equal(g$programs$Recurrence, c(1, 1/3, 1/3, 1/3))
  expect_equal(g$programs$Class[1], "shared")
  expect_equal(g$consensus["gene1", "P1"], 1)
  expect_equal(unname(colSums(g$consensus)), rep(1, 4))
  expect_equal(nrow(g$comparisons), 12)
  expect_equal(g$comparisons$Gene_Jaccard[g$comparisons$Same_Program], rep(1, 3))
  expect_true(all(is.na(g$programs$P_Max)))
  expect_equal(g, nmf_conservation(rev(x)))
  x$B[, 2] <- x$B[, 2] * 3
  expect_equal(g$consensus, nmf_conservation(x)$consensus)
  for (type in c("heatmap", "network"))
    expect_no_warning(ggplot2::ggplot_build(nmf_conservation_plot(g, type)))
})

test_that("duplicates, bridging factors and anti-correlations cannot inflate support", {
  x <- cohort_fixture()
  x$A <- cbind(x$A, x$A[, 1], 0)
  g <- nmf_conservation(x)
  expect_equal(nrow(g$excluded), 1)
  expect_false(anyDuplicated(g$members[c("Cohort", "Program")]) > 0)
  expect_true(all(g$programs$Recurrence <= 1))
  a <- x$A[, 1, drop = FALSE]
  b <- x$A[, 2, drop = FALSE]
  bridge <- nmf_conservation(list(X = a, Y = a + b, Z = b), threshold = .6)
  expect_equal(max(bridge$programs$Cohorts), 2)
  expect_equal(sum(bridge$comparisons$Qualified), 2)
  opposite <- nmf_conservation(list(A = a, B = 1 - a))
  expect_equal(opposite$comparisons$Correlation, -1)
  expect_false(opposite$comparisons$Same_Program)
  expect_no_warning(ggplot2::ggplot_build(nmf_conservation_plot(opposite, "network")))
})

test_that("permutations reproduce the maximum-size null and restore RNG", {
  x <- cohort_fixture()
  set.seed(42)
  before <- .Random.seed
  g <- nmf_conservation(x, nperm = 19, seed = 12)
  expect_identical(.Random.seed, before)
  expect_equal(g$null_max, nmf_conservation(x, nperm = 19, seed = 12)$null_max)
  expect_length(g$null_max, 19)
  expect_true(all(g$null_max %in% 1:3))
  expect_equal(g$programs$P_Max[1], (1 + sum(g$null_max >= 3)) / 20)
  expect_equal(g$programs$P_Max[2], 1)
})

test_that("rank selection, common genes and cohort eligibility are explicit", {
  x <- cohort_fixture()
  x$C <- x$C[-12, ]
  expect_equal(nrow(nmf_conservation(x)$consensus), 11)
  expect_error(nmf_conservation(x, min_genes = 12), "shared")
  expect_error(nmf_conservation(unname(x)), "named")
  expect_error(nmf_conservation(x, ranks = c(A = 2, B = 2)), "rank")
  expect_error(nmf_conservation(x, threshold = 0), "threshold")
  expect_error(nmf_conservation(x, nperm = -1), "nperm")
  x$B <- structure(list(fits = list("2" = x$B, "1" = x$B[, 2, drop = FALSE])),
                   class = "nmf_profile")
  expect_error(nmf_conservation(x), "Select one rank")
  expect_equal(nmf_conservation(x, ranks = c(C = 2, B = 1, A = 2))$coverage$Rank, c(2, 1, 2))
  x$A[,] <- 0
  expect_error(nmf_conservation(x, ranks = 2), "variable")
})

test_that("active batch directories and exported tables round trip", {
  root <- tempfile()
  on.exit(unlink(root, recursive = TRUE))
  x <- cohort_fixture()
  dirs <- stats::setNames(file.path(root, names(x)), names(x))
  for (id in names(x)) {
    folder <- file.path(dirs[id], "NMF_Core_Objects")
    dir.create(folder, recursive = TRUE)
    saveRDS(x[[id]], file.path(folder, "NMF_Result_Object_Rank_k2.rds"))
  }
  out <- file.path(root, "export")
  g <- nmf_conservation(dirs, ranks = 2, output_dir = out)
  expect_equal(g, nmf_conservation(x))
  expect_equal(readRDS(file.path(out, "conservation.rds")), g)
  expect_equal(nrow(utils::read.delim(file.path(out, "consensus.tsv"))), 12)
  expect_error(nmf_conservation(dirs, ranks = 2, output_dir = out), "new output")
  expect_error(nmf_conservation(dirs, ranks = 3), "Missing")
})
