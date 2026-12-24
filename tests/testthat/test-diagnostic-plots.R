test_that("rank plots do not interpolate over missing ranks or values", {
  d <- data.frame(rank = c(2, 3, 5, 6, 7), cophenetic = c(.9, .8, .7, NA, .6))
  p <- nmf_rank_plot(d)
  expect_equal(nrow(ggplot2::ggplot_build(p)$data[[1]]), 1)
  expect_equal(nmf_rank_plot(nmf_rank_diagnostics(d))$data, p$data)
  expect_error(nmf_rank_plot(rbind(d, d)), "ranks")
  expect_error(nmf_rank_plot(data.frame()), "nonempty")
})

test_that("failed refits do not become zero recovery", {
  d <- data.frame(Factor = c("Factor_1", "Factor_2"), Recovery = c(0, NA),
    Recovery_Lower95 = c(0, NA), Recovery_Upper95 = c(.3, NA),
    Recovered = 0L, Valid_Refits = c(9, 0), Failed_Refits = c(1, 10))
  p <- nmf_stability_plot(list(summary = d))
  expect_equal(nrow(ggplot2::ggplot_build(p)$data[[2]]), 1)
  expect_equal(p$data$Count[2], "0 / 0   (10)")
  expect_equal(nmf_stability_plot(d)$data, p$data)
  profile <- structure(list(stability = list(transform(d, Rank = 2))), class = "nmf_profile")
  expect_match(as.character(nmf_stability_plot(profile)$data$Row[1]), "k=2")
})

test_that("association flags and missing tests remain distinct", {
  h <- rbind(1:8, 8:1)
  colnames(h) <- letters[1:8]
  x <- nmf_confounders(nmf_normalize(diag(2), h),
    data.frame(trend = 1:8, constant = 1, row.names = letters[1:8]))
  p <- nmf_confounder_plot(x)
  expect_equal(sum(p$data$Label == "NA"), 2)
  expect_equal(nrow(ggplot2::ggplot_build(p)$data[[2]]), 2)
  expect_equal(min(p$data$Effect, na.rm = TRUE), -1)
  expect_error(nmf_confounder_plot(list()), "nonempty")
})

test_that("match decisions and holdout order are preserved", {
  w <- diag(12)
  rownames(w) <- letters[1:12]
  a <- nmf_conservation(list(A = w, B = w))
  a$comparisons$Flag <- NA
  a$comparisons$Flag[1] <- TRUE
  p <- nmf_match_plot(a)
  expect_equal(sum(p$data$Decision == "Flagged"), 1)
  expect_equal(sum(p$data$Decision == "Unknown screen"), 11)
  expect_silent(ggplot2::ggplot_build(p))
  b <- data.frame(Rule = c("screened", "fixed5"), Recall = .5, Precision = NA_real_, F1 = .6)
  v <- nmf_validation_plot(list(pooled = b))
  expect_equal(sum(v$data$Label == "NA"), 2)
  expect_silent(ggplot2::ggplot_build(v))
  expect_error(nmf_validation_plot(rbind(b, b)), "Invalid")
})
