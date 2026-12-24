# Frozen synthetic validation. Internal to avoid expanding the analysis API.
holdout_data <- function(cohort, scenario, seed) {
  n <- if (cohort == "A") 32L else 72L
  mode <- switch(scenario, drift = "drift", null_batch = "null",
                 batch = "baseline", clean = "baseline", stop("Unknown scenario"))
  d <- robustness_data(n, 4L, cohort, mode, seed)
  withr::local_seed(seed + 1L)
  # Random allocation breaks the association between batch and anchor label.
  d$batch <- sample(rep(0:1, n / 2))
  if (scenario %in% c("batch", "null_batch")) {
    nuisance <- as.numeric(seq_len(nrow(d$x)) %% 4L == 0L)
    d$x <- d$x + 6 * mean(d$x) * outer(nuisance, d$batch)
  }
  # Gene-wise count noise with variance mu + mu^2/20.
  mu <- 40 * d$x / mean(d$x)
  d$x[] <- stats::rnbinom(length(mu), size = 20, mu = as.vector(mu))
  d
}

holdout_pair <- function(scenario, id, seed) {
  dat <- list(A = holdout_data("A", scenario, seed),
              B = holdout_data("B", scenario, seed + 2L))
  shared <- dat$A$shared
  hashes <- vapply(dat, function(d) run_hash(d$x), character(1))
  dplyr::bind_rows(lapply(c("brunet", "lee"), function(method) {
    pair <- list(A = robustness_fit(dat$A, method, 2L, seed + 4L, .7),
                 B = robustness_fit(dat$B, method, 2L, seed + 5L, .7))
    if (!all(vapply(pair, function(x) x$status == "ok", logical(1))))
      stop("Holdout fit failed for ", id, " ", method)
    a <- robustness_adaptive(pair, dat, shared, 199L, seed + 6L)
    if (anyNA(a$flags$Flag)) stop("Incomplete batch diagnostics for ", id)
    fixed <- lapply(c(.5, .7), function(t) {
      z <- dplyr::bind_rows(robustness_links(pair, t, shared),
                            robustness_links(pair, t, shared, a$flags))
      z$Rule <- paste0("fixed", t * 10, c("", "_screen"))
      z
    })
    z <- dplyr::bind_rows(a$rows, dplyr::bind_rows(fixed))
    data.frame(Pair = id, Scenario = scenario, Seed = seed, Method = method,
               HashA = unname(hashes[1]), HashB = unname(hashes[2]),
               Recovery = mean(c(pair$A$recovered, pair$B$recovered)),
               ActivityMAE = mean(c(pair$A$activity, pair$B$activity)),
               z[, c("Rule", "TP", "FP", "FN")])
  }))
}

holdout_metrics <- function(counts) {
  tp <- counts[, "TP"]
  fp <- counts[, "FP"]
  fn <- counts[, "FN"]
  ratio <- function(x, y) ifelse(y > 0, x / y, NA_real_)
  cbind(Recall = ratio(tp, tp + fn), Precision = ratio(tp, tp + fp),
        F1 = ratio(2 * tp, 2 * tp + fp + fn))
}

holdout_summary <- function(rows, draws = 2000L) {
  withr::local_seed(851901L)
  rules <- c("fixed7", "fixed5", "adaptive", "fixed7_screen", "fixed5_screen", "screened")
  ids <- sort(unique(rows$Pair))
  stopifnot(setequal(rows$Rule, rules), setequal(rows$Method, c("brunet", "lee")),
            all(table(rows$Pair, rows$Rule, rows$Method) == 1L),
            !anyNA(rows), all(rows$TP + rows$FN == ifelse(rows$Scenario == "null_batch", 0, 3)))
  key <- unique(rows[, c("Pair", "Scenario", "HashA", "HashB")])
  stopifnot(nrow(key) == length(ids), !anyDuplicated(c(key$HashA, key$HashB)))
  # Identical stratified cluster weights across rules and solvers.
  weights <- matrix(0, draws, length(ids))
  for (ix in split(match(key$Pair, ids), key$Scenario))
    weights[, ix] <- t(stats::rmultinom(draws, length(ix), rep(1, length(ix))))
  counts <- lapply(rules, function(rule) {
    d <- rows[rows$Rule == rule, ]
    x <- rowsum(as.matrix(d[, c("TP", "FP", "FN")]), d$Pair)
    rbind(colSums(x), weights %*% x[as.character(ids), , drop = FALSE])
  })
  metrics <- lapply(counts, holdout_metrics)
  delta <- function(i, j) metrics[[i]][, "F1"] - metrics[[j]][, "F1"]
  d <- cbind(adaptive_minus_fixed5 = delta(3, 2),
             screened_adaptive_minus_screened_fixed5 = delta(6, 5),
             screened_minus_raw_adaptive = delta(6, 3))
  stopifnot(all(is.finite(d)))
  list(pooled = data.frame(Rule = rules, do.call(rbind, lapply(counts, function(x) x[1, ])),
                           do.call(rbind, lapply(metrics, function(x) x[1, ]))),
       contrasts = data.frame(Contrast = colnames(d), Difference = d[1, ],
         t(apply(d[-1, , drop = FALSE], 2, stats::quantile, probs = c(.025, .975))),
         row.names = NULL, check.names = FALSE))
}

run_holdout <- function(path) {
  dir.create(path, showWarnings = FALSE, recursive = TRUE)
  scenarios <- rep(c("clean", "drift", "batch", "null_batch"), each = 20L)
  rows <- dplyr::bind_rows(lapply(seq_along(scenarios), function(i)
    holdout_pair(scenarios[i], i, 731000L + 10L * i)))
  stopifnot(nrow(rows) == 960L)
  tables <- c(list(pairs = rows), holdout_summary(rows))
  for (nm in names(tables))
    utils::write.csv(tables[[nm]], file.path(path, paste0(nm, ".csv")), row.names = FALSE)
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(path, "session.txt"))
  print(tables$pooled)
  print(tables$contrasts)
  invisible(tables)
}
