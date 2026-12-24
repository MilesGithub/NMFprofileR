coherence_fixture <- function(status = "hits", term = "GO:1", ranks = 2L) {
  w <- diag(12)
  rownames(w) <- paste0("gene", 1:12)
  names(ranks) <- as.character(ranks)
  fits <- lapply(ranks, function(k) w[, seq_len(k), drop = FALSE])
  per <- lapply(ranks, function(k) {
    if (status != "hits") return(data.frame())
    data.frame(query = "Factor_1", source = "GO:BP", term_id = term,
               term_name = paste("Process", term), p_value = .01, stringsAsFactors = FALSE)
  })
  s <- dplyr::bind_rows(lapply(ranks, function(k)
    data.frame(Analysis = "basis", Rank = k, Factor = paste0("Factor_", seq_len(k)),
               Status = c(status, rep("empty", k - 1)), stringsAsFactors = FALSE)))
  params <- list(gprofiler_organism = "hsapiens", gprofiler_sources = c("GO:BP", "REAC"),
    gprofiler_correction = "g_SCS", gprofiler_cutoff = .05, basis_gene_method = "argmax")
  structure(list(fits = fits, enrichment = list(status = s, per_factor = per),
    provenance = list(run_parameters = params, gprofiler_version = "v1")), class = "nmf_profile")
}

test_that("primary paths keep exact source IDs and exclude empty unions", {
  p <- coherence_fixture(ranks = 2:4)
  p$enrichment$per_factor[["2"]]$source <- "REAC"
  g <- nmf_coherence(p)
  expect_equal(g$programs$Coherence[1], 1/3)
  expect_equal(g$programs$Informative_Pairs[1], 3)
  expect_true(is.na(g$programs$Coherence[2]))
  expect_equal(g$programs$Informative_Pairs[2], 0)
  expect_equal(g$programs$Annotation[1], "Process GO:1 (2/3 tested)")
  expect_equal(nrow(g$dictionary), 2)
  expect_no_warning(ggplot2::ggplot_build(nmf_coherence_plot(g)))
  expect_no_warning(ggplot2::ggplot_build(nmf_coherence_plot(g, "support")))
})

test_that("unavailable queries do not dilute recurrence and successful empties do", {
  p <- list(A = coherence_fixture(term = c("GO:1", "GO:1", "GO:2")),
            B = coherence_fixture(), C = coherence_fixture("empty"),
            D = coherence_fixture("failed"))
  cons <- nmf_conservation(p)
  x <- nmf_coherence(p, cons)
  expect_equal(x$programs$Tested, c(3, 4))
  expect_equal(x$programs$Coherence[1], .5/3)
  expect_equal(x$programs$Informative_Pairs[1], 3)
  expect_equal(x$support$Count, c(2, 1))
  expect_equal(x$support$Fraction, c(2/3, 1/3))
  expect_equal(nrow(x$hits), 3)
  expect_true(is.na(x$members$Terms[x$members$Status == "failed"]))
  p$A$fits[["2"]][1, 1] <- 3
  expect_error(nmf_coherence(p, cons), "fingerprint")
})

test_that("GO reduction is optional, source specific and counts each member once", {
  p <- list(A = coherence_fixture(term = c("GO:1", "GO:2")),
            B = coherence_fixture(term = "GO:2"), C = coherence_fixture(term = "GO:1"))
  cons <- nmf_conservation(p)
  sets <- list("GO:1" = letters[1:10], "GO:2" = letters[1:9])
  g <- nmf_coherence(p, cons, go_sets = sets)
  expect_equal(g$programs$Coherence[1], 1)
  expect_equal(g$support$Count, 3)
  expect_equal(nrow(g$hits), 4)
  expect_equal(length(unique(g$dictionary$Representative)), 1)
  expect_equal(nmf_coherence(p, cons, go_sets = sets, redundancy = .95)$programs$Coherence[1], 1/3)
  p$B$enrichment$per_factor[["2"]]$source <- "REAC"
  expect_equal(nrow(nmf_coherence(p, cons, go_sets = sets)$support), 2)
  expect_error(nmf_coherence(p, cons, go_sets = unname(sets)), "go_sets")
})

test_that("no annotations produce explicit missing values and saved diagnostics", {
  p <- coherence_fixture("empty", ranks = 2:3)
  path <- tempfile()
  on.exit(unlink(path, recursive = TRUE))
  g <- nmf_coherence(p, output_dir = path)
  expect_true(all(is.na(g$programs$Coherence)))
  expect_true(all(is.na(g$programs$Annotation)))
  expect_equal(nrow(g$support), 0)
  expect_equal(readRDS(file.path(path, "coherence.rds")), g)
  expect_true(file.exists(file.path(path, "members.tsv")))
  expect_error(nmf_coherence(p, output_dir = path), "new output")
  expect_error(nmf_coherence_plot(g, "support"), "No enriched")
  p$enrichment$status$Status[1] <- "hits"
  expect_error(nmf_coherence(p), "disagrees")
})

test_that("incompatible profiles fail before scoring", {
  p <- list(A = coherence_fixture(), B = coherence_fixture())
  cons <- nmf_conservation(p)
  expect_error(nmf_coherence(p), "conservation")
  p$B$provenance$gprofiler_version <- "v2"
  expect_error(nmf_coherence(p, cons), "versions")
  p$B$provenance$run_parameters$gprofiler_cutoff <- .1
  expect_error(nmf_coherence(p, cons), "settings")
})
