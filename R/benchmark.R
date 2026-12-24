# Six disjoint annotation blocks, three active per cohort. The first
# 'shared' programs recur. Each remaining program has a distinct counterpart.
benchmark_data <- function(n, noise, cohort, shared, seed) {
  withr::local_seed(seed)
  truth <- seq_len(3L)
  if (cohort == "B") truth[truth > shared] <- truth[truth > shared] + 3L
  block <- rep(1:6, each = 12L)
  w <- outer(block, truth, "==") * 1 + .035
  w <- w * matrix(stats::runif(length(w), .75, 1.25), nrow(w))
  w <- sweep(w, 2, colSums(w), "/")
  rownames(w) <- paste0("g", seq_along(block))
  h <- matrix(stats::rexp(3L * n), 3L)
  h[cbind(rep(1:3, length.out = n), seq_len(n))] <-
    h[cbind(rep(1:3, length.out = n), seq_len(n))] + 2
  colnames(h) <- paste0(cohort, seq_len(n))
  signal <- w %*% h
  perturbation <- matrix(stats::rexp(length(signal)), nrow(signal))
  x <- signal + noise * mean(signal) * perturbation
  list(x = x, w = w, h = h, truth = truth, block = block)
}

# Pad underfit solutions so missing truth factors contribute zero.
benchmark_match <- function(truth, estimate) {
  r <- suppressWarnings(stats::cor(truth, estimate))
  if (ncol(r) < nrow(r))
    r <- cbind(r, matrix(0, nrow(r), nrow(r) - ncol(r)))
  positive_assignment(r)
}

benchmark_accuracy <- function(x, labels, truth) {
  pred <- labels[max.col(x, ties.method = "first")]
  mean(!is.na(pred) & pred == truth)
}

benchmark_score <- function(data, fit, cutoff) {
  w <- NMF::basis(fit)
  h <- NMF::coef(fit)
  z <- nmf_normalize(fit)
  match <- benchmark_match(data$w, w)
  labels <- rep(NA_integer_, ncol(w))
  keep <- which(!is.na(match$index))
  labels[match$index[keep]] <- data$truth[keep]
  strong <- labels
  strong[match$index[keep[match$score[keep] < cutoff]]] <- NA_integer_
  active <- data$block %in% data$truth
  samples <- data$truth[max.col(t(data$h), ties.method = "first")]
  metrics <- list(
    Mean_Match = mean(match$score), Recovery = mean(match$score >= cutoff),
    Precision = sum(match$score >= cutoff) / ncol(w),
    Relative_Error = sqrt(sum((data$x - w %*% h)^2) / sum(data$x^2)),
    Raw_Gene = benchmark_accuracy(w[active, , drop = FALSE], labels, data$block[active]),
    Normalized_Gene = benchmark_accuracy(z$W[active, , drop = FALSE], labels, data$block[active]),
    Raw_Sample = benchmark_accuracy(t(h), labels, samples),
    Normalized_Sample = benchmark_accuracy(t(z$A), labels, samples))
  list(metrics = metrics, truth = strong)
}

# Offline over-representation analysis of planted annotation blocks.
# Each query uses all six blocks, with BH adjustment within a factor.
benchmark_profile <- function(fit, block) {
  z <- nmf_normalize(fit)
  bg <- normalized_genes(z$W)
  sets <- split(bg$Gene, bg$Factor)
  hits <- lapply(names(sets), function(f) {
    ix <- match(sets[[f]], rownames(z$W))
    counts <- tabulate(block[ix], nbins = 6L)
    p <- stats::phyper(counts - 1, 12, length(block) - 12, length(ix), lower.tail = FALSE)
    adj <- stats::p.adjust(p, method = "BH")
    d <- data.frame(query = f, source = "SYN", term_id = paste0("T", 1:6),
                    term_name = paste("Block", 1:6), p_value = adj, stringsAsFactors = FALSE)
    d[adj <= .05, , drop = FALSE]
  })
  k <- ncol(z$W)
  status <- data.frame(Analysis = "basis", Rank = k, Factor = names(sets),
    Status = ifelse(vapply(hits, nrow, integer(1)) > 0, "hits", "empty"),
    stringsAsFactors = FALSE)
  key <- as.character(k)
  params <- list(gprofiler_organism = "synthetic", gprofiler_sources = "SYN",
                 gprofiler_correction = "BH", gprofiler_cutoff = .05,
                 basis_gene_method = "normalized")
  structure(list(fits = stats::setNames(list(fit), key),
    enrichment = list(status = status, per_factor = stats::setNames(list(dplyr::bind_rows(hits)), key)),
    provenance = list(run_parameters = params, gprofiler_version = "synthetic-blocks-v1")),
    class = "nmf_profile")
}

benchmark_mean <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_

benchmark_programs <- function(results, shared, cutoff) {
  if (!all(vapply(results, function(x) !is.null(x$fit), logical(1))))
    return(tibble::tibble(Status = "missing_fit"))
  profiles <- lapply(results, function(x) benchmark_profile(x$fit, x$block))
  groups <- nmf_conservation(profiles, threshold = cutoff)
  functional <- nmf_coherence(profiles, groups)
  members <- groups$members
  ids <- vapply(seq_len(nrow(members)), function(i) {
    j <- as.integer(sub("Factor_", "", members$Factor[i], fixed = TRUE))
    results[[members$Cohort[i]]]$truth[j]
  }, integer(1))
  links <- groups$comparisons
  links <- links[links$Same_Program, ]
  a <- match(links$From, members$ID)
  b <- match(links$To, members$ID)
  correct <- !is.na(ids[a]) & !is.na(ids[b]) & ids[a] == ids[b]
  tp <- sum(correct)
  programs <- functional$programs
  scores <- programs$Coherence[match(members$Program[a], programs$Program)]
  key <- paste0("SYN|T", ids[a])
  support <- functional$support
  recovered <- vapply(which(correct), function(i)
    any(support$Program == members$Program[a[i]] & support$Key == key[i] &
          support$Count == 2L), logical(1))
  tibble::tibble(Status = "ok", Predicted = nrow(links), True_Positive = tp,
    False_Positive = nrow(links) - tp, False_Negative = shared - tp,
    Precision = if (nrow(links)) tp / nrow(links) else NA_real_,
    Recall = if (shared) tp / shared else NA_real_,
    Coherence_True = benchmark_mean(scores[correct]),
    Coherence_False = benchmark_mean(scores[!correct]),
    Correct_Term_Pairs = sum(recovered))
}

benchmark_summary <- function(fits) {
  keys <- c("Samples", "Noise", "Rank")
  metrics <- c("Mean_Match", "Recovery", "Precision", "Relative_Error", "Raw_Gene",
               "Normalized_Gene", "Raw_Sample", "Normalized_Sample", "Fit_Seconds", "Fit_MiB")
  for (key in setdiff(metrics, names(fits))) fits[[key]] <- NA_real_
  groups <- split(seq_len(nrow(fits)), interaction(fits[keys], drop = TRUE))
  dplyr::bind_rows(lapply(groups, function(ix) {
    rows <- fits[ix, ]
    out <- rows[1, keys]
    out$Attempts <- nrow(rows)
    out$Failures <- sum(rows$Status != "ok")
    for (key in metrics) out[[key]] <- benchmark_mean(rows[[key]])
    out
  }))
}

#' Benchmark factor recovery and interpretation on synthetic cohorts
#'
#' Generate two cohorts per scenario with three planted programs and fit
#' ranks two through four. Compare raw and normalized assignments on the
#' same fits. Evaluate recurrence and synthetic term recovery at rank three.
#' @param samples Unique sample counts of at least eight per cohort.
#' @param noise Unique nonnegative additive noise multipliers.
#' @param replicates Number of independently generated cohort pairs per setting.
#' @param nrun Number of NMF starts per fit.
#' @param nboot Subsampling refits per rank. Zero skips stability.
#' @param shared Number of shared programs in each pair, from zero to three.
#' @param cutoff Positive correlation threshold up to one for recovery and links.
#' @param seed Nonnegative integer base seed.
#' @param output_dir Optional new directory for TSV tables and an RDS bundle.
#' @return A list of fit results, factor diagnostics, program recovery,
#'   scenario summaries and reproducibility settings.
#' @export
nmf_benchmark <- function(samples = c(24L, 48L), noise = c(0.1, 1.5),
                          replicates = 2L, nrun = 2L, nboot = 3L, shared = 2L,
                          cutoff = 0.7, seed = 123456L, output_dir = NULL) {
  whole <- function(x, low) is.numeric(x) && length(x) == 1L && is.finite(x) &&
    x >= low && x <= .Machine$integer.max && x == floor(x)
  if (!is.numeric(samples) || !length(samples) || anyDuplicated(samples) ||
      !all(vapply(samples, whole, logical(1), low = 8))) stop("Invalid samples grid.")
  if (!is.numeric(noise) || !length(noise) || anyDuplicated(noise) ||
      any(!is.finite(noise) | noise < 0)) stop("Invalid noise grid.")
  if (!whole(replicates, 1) || !whole(nrun, 1) || !whole(nboot, 0) ||
      !whole(shared, 0) || shared > 3 || !whole(seed, 0))
    stop("Invalid replicates, nrun, nboot, shared or seed.")
  if (!is.numeric(cutoff) || length(cutoff) != 1L || !is.finite(cutoff) ||
      cutoff <= 0 || cutoff > 1) stop("Invalid cutoff.")
  stride <- 1 + 3 * (1 + 2 * nboot)
  if (seed + 2 * stride * length(samples) * length(noise) * replicates > .Machine$integer.max)
    stop("Seed range exhausted.")
  if (!is.null(output_dir) && (!is.character(output_dir) || length(output_dir) != 1L ||
      is.na(output_dir) || !nzchar(output_dir) || file.exists(output_dir)))
    stop("Provide a new output directory.")
  withr::local_seed(seed)
  grid <- expand.grid(Samples = samples, Noise = noise, Replicate = seq_len(replicates),
                      KEEP.OUT.ATTRS = FALSE)
  fits <- factors <- programs <- list()
  for (s in seq_len(nrow(grid))) {
    scenario <- grid[s, , drop = FALSE]
    pair <- list()
    for (id in c("A", "B")) {
      # Reuse signal, perturbations and initialization across noise levels.
      cell <- (scenario$Replicate - 1) * length(samples) + match(scenario$Samples, samples) - 1
      start <- seed + stride * (2 * cell + as.integer(id == "B"))
      data <- benchmark_data(scenario$Samples, scenario$Noise, id, shared, start)
      models <- scores <- list()
      for (k in 2:4) {
        key <- as.character(k)
        fit_seed <- start + 1 + (k - 2) * (1 + 2 * nboot)
        elapsed <- system.time({
          fit <- nmf_fit(data$x, k, method = "brunet", nrun = nrun, seed = fit_seed)
        }, gcFirst = FALSE)[["elapsed"]]
        row <- tibble::tibble(!!!scenario, Cohort = id, Rank = k,
          Data_Seed = start, Fit_Seed = fit_seed, Status = if (is.null(fit)) "failed" else "ok",
          Fit_Seconds = elapsed, Fit_MiB = if (is.null(fit)) NA_real_ else
            as.numeric(utils::object.size(fit)) / 2^20)
        if (!is.null(fit)) {
          models[[key]] <- fit
          score <- benchmark_score(data, fit, cutoff)
          row <- dplyr::bind_cols(row, tibble::as_tibble(score$metrics))
          stab <- if (nboot) stability_from_fit(fit, data$x, k, "brunet", nrun,
            fit_seed, nboot, .8, FALSE, NULL, "subsample", cutoff)$summary
          scores[[key]] <- tibble::tibble(!!!scenario, Cohort = id, Rank = k,
            Factor = paste0("Factor_", seq_len(k)), Truth = score$truth,
            Recovered = !is.na(score$truth),
            Stability = if (nboot) stab$Stability else NA_real_,
            Valid_Refits = if (nboot) stab$Valid_Refits else 0L,
            Persistence = NA_real_)
          if (k == 3L) pair[[id]] <- list(fit = fit, block = data$block, truth = score$truth)
        }
        fits[[length(fits) + 1L]] <- row
      }
      if (length(models) == 3L) {
        nodes <- nmf_lineage(models, cutoff)$nodes
        for (key in names(scores)) {
          ix <- nodes$Rank == as.integer(key)
          scores[[key]]$Persistence <- nodes$Persistence[ix]
        }
      }
      factors[[length(factors) + 1L]] <- dplyr::bind_rows(scores)
    }
    outcome <- if (length(pair) == 2L) benchmark_programs(pair, shared, cutoff) else
      tibble::tibble(Status = "missing_fit")
    programs[[s]] <- dplyr::bind_cols(tibble::as_tibble(scenario), outcome)
  }
  fits <- dplyr::bind_rows(fits)
  factors <- dplyr::bind_rows(factors)
  calibration <- if (nrow(factors)) {
    dplyr::bind_rows(lapply(c("Stability", "Persistence"), function(metric) {
      v <- factors[[metric]]
      bin <- cut(v, breaks = c(-Inf, .25, .5, .75, Inf),
                 labels = c("0-0.25", "0.25-0.5", "0.5-0.75", "0.75-1"))
      dplyr::bind_rows(lapply(levels(bin), function(level) {
        ix <- which(bin == level)
        tibble::tibble(Metric = metric, Bin = level, Factors = length(ix),
          Mean_Score = benchmark_mean(v[ix]),
          Recovery_Rate = benchmark_mean(factors$Recovered[ix]))
      }))
    }))
  } else tibble::tibble()
  out <- list(summary = benchmark_summary(fits), fits = fits, factors = factors,
    calibration = calibration, programs = dplyr::bind_rows(programs),
    settings = list(samples = samples, noise = noise, replicates = replicates,
      nrun = nrun, nboot = nboot, shared = shared, cutoff = cutoff, seed = seed,
      method = "brunet", true_rank = 3L, rng = RNGkind(), versions = run_versions()))
  if (!is.null(output_dir)) {
    if (!dir.create(output_dir, recursive = TRUE)) stop("Cannot create output directory.")
    for (part in setdiff(names(out), "settings"))
      readr::write_tsv(out[[part]], file.path(output_dir, paste0(part, ".tsv")))
    saveRDS(out, file.path(output_dir, "benchmark.rds"))
  }
  out
}
