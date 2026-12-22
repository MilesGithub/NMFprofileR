test_that("sample labels follow both coefficient and heatmap order", {
  assignments <- data.frame(SampleID = c("A", "C", "B", "D"),
                            Dominant_Factor = c(1, 1, 2, 2))
  labels <- NMFprofileR:::sample_labels_in_order
  expect_equal(labels(assignments, c("B", "A", "D", "C")), c(2, 1, 2, 1))
  expect_equal(labels(assignments, c("D", "B", "C", "A")), c(2, 2, 1, 1))
  expect_error(labels(assignments, c("A", "B", "C", "E")), "differ")
})

test_that("invalid sample IDs and missing filters fail before fitting", {
  x <- matrix(1:6, 3, dimnames = list(letters[1:3], NULL))
  expect_error(nmf_preprocess(x), "Sample IDs")
  for (id in c("S", " ", NA_character_)) {
    colnames(x) <- c("S", id)
    expect_error(nmf_preprocess(x), "Sample IDs")
  }
  colnames(x) <- c("S", "T")
  expect_error(nmf_preprocess(x, gene_list_filter_file = tempfile()), "does not exist")
})

test_that("consensus alignment handles independently permuted axes", {
  ids <- c("A", "B", "C")
  x <- diag(3)
  dimnames(x) <- list(ids, ids)
  align <- NMFprofileR:::align_consensus
  expect_equal(align(x[3:1, c(2, 3, 1)], ids), x)
  expect_error(align(x, c("A", "B", "D")), "sample IDs")
})

test_that("cache hits restore current factor even after a skipped factor", {
  cache <- tempfile()
  on.exit(unlink(cache, recursive = TRUE), add = TRUE)
  request <- function(...) list(result = data.frame(query = "Factor_1", source = "GO:BP"))
  first <- NMFprofileR:::run_gost_query(
    list(Factor_1 = letters[1:5]), "hsapiens", "GO:BP", "g_SCS", 0.05,
    letters[1:5], 5, cache_dir = cache, request = request
  )
  expect_equal(first$result$query, "Factor_1")
  # Block requests on a cache miss.
  out <- testthat::with_mocked_bindings(
    nmf_enrichment(list(Factor_1 = "a", Factor_2 = letters[1:5]),
                   background_genes = letters[1:5], sources = "GO:BP",
                   enrichment_cache = cache),
    with_retry = function(...) stop("Unexpected request"), .package = "NMFprofileR"
  )
  expect_named(out$per_factor, c("Factor_1", "Factor_2"))
  expect_null(out$per_factor$Factor_1)
  expect_equal(out$per_factor$Factor_2$result$query, "Factor_2")
  expect_equal(out$status$Status, c("too_small", "hits", "same_as_background"))
})

test_that("unavailable, empty and failed queries have distinct outcomes", {
  run <- function(fn) NMFprofileR:::run_gost_query(
    list(Factor_1 = letters[1:5]), "hsapiens", "GO:BP", "g_SCS", 0.05,
    letters, 5, retries = 0, details = TRUE, request = fn
  )
  expect_equal(run(function(...) NULL)$status, "no_result")
  expect_equal(run(function(...) list(result = data.frame()))$status, "empty")
  expect_equal(run(function(...) list(result = 1))$status, "invalid")
  expect_warning(failed <- run(function(...) stop("offline")), "offline")
  expect_equal(failed$status, "failed")
  expect_warning(large <- nmf_enrichment(list(A = letters), letters, max_query_size = 5),
                 "max_query_size")
  expect_equal(large$status$Status[1], "too_large")
})

test_that("summary distinguishes tested zero from unavailable counts", {
  sources <- c("GO:BP", "TF")
  hits <- data.frame(query = "Factor_1", source = "TF")
  counts <- NMFprofileR:::enrichment_counts
  expect_equal(unname(counts(hits, "Factor_1", sources, "hits")), c(0L, 1L))
  expect_equal(unname(counts(hits, "Factor_2", sources, "empty")), c(0L, 0L))
  expect_true(all(is.na(counts(hits, "Factor_2", sources, "failed"))))
  m <- matrix(1:6, 3)
  res <- NMFprofileR:::generate_rank_summary(
    2, m, t(m), data.frame(Dominant_Factor = c("Factor_1", "Factor_2", "Factor_1")),
    list(Factor_1 = "a", Factor_2 = "b"), hits, sources,
    c(Factor_1 = "hits", Factor_2 = "failed")
  )
  expect_equal(res[["GO:BP"]], c(0L, NA_integer_))
  expect_equal(res$TF, c(1L, NA_integer_))
  expect_equal(res$Enrichment_Status, c("hits", "failed"))
})
