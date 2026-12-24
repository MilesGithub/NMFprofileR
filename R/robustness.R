robustness_scenarios <- function() {
  c("baseline", "overlap", "correlated", "weak", "rare", "noise",
    "batch", "drift", "combined", "null")
}

# Keep the random draws in the same order across all stressors.
robustness_data <- function(n, k, cohort, scenario, seed) {
  withr::local_seed(seed)
  ids <- seq_len(k)
  shared <- if (scenario == "null") 0L else k - 1L
  if (cohort == "B") ids[ids > shared] <- ids[ids > shared] + as.integer(k)
  block <- rep(seq_len(2L * k), each = 12L)
  genes <- paste0("g", seq_along(block))
  w <- outer(block, ids, "==") * 1
  jitter <- matrix(stats::runif(length(w), .75, 1.25), nrow(w))
  h <- matrix(stats::rexp(k * n), k)
  anchors <- rep(seq_len(k), length.out = n)
  idx <- cbind(anchors, seq_len(n))
  h[idx] <- h[idx] + 2
  rare <- sample.int(n, max(1L, round(n * .1)))
  noise <- matrix(stats::rexp(length(block) * n), length(block))
  batch <- as.numeric(anchors == 1L | seq_len(n) %% 4L == 0L)
  combined <- scenario == "combined"
  if (cohort == "B" && (scenario == "drift" || combined)) {
    # Replace four of twelve primary markers for each shared program.
    for (j in seq_len(shared)) {
      w[which(block == j)[1:4], j] <- 0
      w[which(block == j + k)[1:4], j] <- 1
    }
  }
  if (scenario == "overlap" || combined)
    w <- w + .75 * w[, c(2:k, 1L), drop = FALSE]
  w <- (w + .035) * jitter
  w <- sweep(w, 2L, colSums(w), "/")
  rownames(w) <- genes
  if (scenario == "correlated" || combined) h[2, ] <- .9 * h[1, ] + .1 * h[2, ]
  if (scenario == "weak" || combined) h[1, ] <- .15 * h[1, ]
  if (scenario == "rare" || combined) h[1, -rare] <- 0
  colnames(h) <- paste0(cohort, seq_len(n))
  signal <- w %*% h
  x <- signal + (if (scenario == "noise" || combined) 3 else .25) * mean(signal) * noise
  if (scenario == "batch" || combined) {
    # Same nuisance signature across cohorts, correlated with program 1.
    x <- x + 6 * mean(signal) * outer(as.numeric(seq_along(block) %% 4L == 0L), batch)
  }
  list(x = x, w = w, h = h, truth = ids, shared = shared, batch = batch)
}

robustness_fit <- function(data, method, nrun, seed, cutoff) {
  elapsed <- system.time({
    fit <- nmf_fit(data$x, ncol(data$w), method = method, nrun = nrun, seed = seed)
  }, gcFirst = FALSE)[["elapsed"]]
  if (is.null(fit)) return(list(status = "fit_failed", elapsed = elapsed))
  z <- nmf_normalize(fit)
  match <- benchmark_match(data$w, z$W)
  strong <- which(match$score >= cutoff)
  labels <- rep(NA_integer_, ncol(z$W))
  labels[match$index[strong]] <- data$truth[strong]
  # Compare all activity shares, counting missing assignments as zero.
  estimated <- matrix(0, nrow(data$h), ncol(data$h))
  ok <- which(!is.na(match$index))
  estimated[ok, ] <- z$P[match$index[ok], , drop = FALSE]
  truth <- sweep(data$h, 2L, colSums(data$h), "/")
  list(status = "ok", elapsed = elapsed, fit = fit, basis = z$W, labels = labels,
       scores = match$score, recovered = mean(match$score >= cutoff),
       target = as.numeric(match$score[1] >= cutoff),
       activity = mean(abs(truth - estimated)),
       error = sqrt(sum((data$x - z$W %*% z$A)^2) / sum(data$x^2)))
}

robustness_links <- function(pair, threshold, shared, flags = NULL) {
  if (!all(vapply(pair, function(x) x$status == "ok", logical(1))))
    return(tibble::tibble(Status = "missing_fit", TP = NA_integer_, FP = NA_integer_,
                           FN = NA_integer_, Recall = NA_real_, Precision = NA_real_))
  groups <- nmf_conservation(lapply(pair, function(x) x$basis), threshold = threshold)
  if (!is.null(flags)) {
    m <- groups$members
    if (!identical(m$Cohort, flags$Cohort) || !identical(m$Factor, flags$Factor))
      stop("Inconsistent factor IDs across matching rules.")
    e <- groups$comparisons
    groups$comparisons$Flag <- flags$Flag[match(e$From, m$ID)] |
      flags$Flag[match(e$To, m$ID)]
  }
  score_robustness_links(pair, groups, shared, screened = !is.null(flags))
}

score_robustness_links <- function(pair, groups, shared, screened = FALSE) {
  edges <- groups$comparisons
  if (screened) edges <- edges[which(!edges$Flag), ]
  edges <- edges[edges$Same_Program, ]
  m <- groups$members
  ids <- vapply(seq_len(nrow(m)), function(i) {
    j <- as.integer(sub("Factor_", "", m$Factor[i], fixed = TRUE))
    pair[[m$Cohort[i]]]$labels[j]
  }, integer(1))
  a <- ids[match(edges$From, m$ID)]
  b <- ids[match(edges$To, m$ID)]
  tp <- sum(!is.na(a) & !is.na(b) & a == b)
  tibble::tibble(Status = "ok", TP = tp, FP = nrow(edges) - tp, FN = shared - tp,
    Recall = if (shared) tp / shared else NA_real_,
    Precision = if (nrow(edges)) tp / nrow(edges) else NA_real_)
}

# The independent sampling unit is the replicate pair, never a single factor.
robustness_summary <- function(x, keys, metrics) {
  groups <- split(seq_len(nrow(x)), interaction(x[keys], drop = TRUE))
  dplyr::bind_rows(lapply(groups, function(ix) {
    d <- x[ix, ]
    row <- d[1, keys]
    row$Attempts <- nrow(d)
    row$Failed <- sum(d$Status != "ok")
    for (metric in metrics) {
      v <- d[[metric]]
      v <- v[is.finite(v)]
      row[[metric]] <- benchmark_mean(v)
      row[[paste0(metric, "_N")]] <- length(v)
      row[[paste0(metric, "_SE")]] <- if (length(v) > 1L) stats::sd(v) / sqrt(length(v)) else NA_real_
    }
    row
  }))
}

#' Stress-test NMF on paired synthetic cohorts
#'
#' Compare Brunet and Lee NMF on matched simulations. Fit at the known
#' planted rank. Reuse the same inputs for all comparison thresholds.
#' @param samples Number of samples per cohort, at least twice the largest rank.
#' @param ranks Distinct planted ranks of at least two.
#' @param replicates Number of independent cohort pairs at each rank.
#' @param scenarios Optional subset of baseline, overlap, correlated, weak,
#'   rare, noise, batch, drift, combined and null. NULL selects all.
#' @param methods One or both of brunet and lee.
#' @param nrun Starts per fit.
#' @param recovery Minimum positive truth correlation, at most one.
#' @param thresholds Positive cross-cohort cutoffs up to one.
#' @param seed Nonnegative base seed.
#' @param output_dir Optional new directory for tables, figures and RDS.
#' @param adaptive_nperm Set to at least 19 to benchmark adaptive and screened
#'   links on the same fits. Zero disables these comparisons.
#' @return A list of fits, per-factor matches, paired replicates, summaries,
#'   link diagnostics, method differences and settings.
#' @export
nmf_robustness <- function(samples = 48L, ranks = c(3L, 5L), replicates = 5L,
                           scenarios = NULL, methods = c("brunet", "lee"), nrun = 2L,
                           recovery = 0.7, thresholds = c(0.5, 0.7, 0.9),
                           seed = 123456L, output_dir = NULL, adaptive_nperm = 0L) {
  if (is.null(scenarios)) scenarios <- robustness_scenarios()
  valid <- function(x, choices) is.character(x) && length(x) && !anyDuplicated(x) &&
    all(x %in% choices)
  if (!valid(scenarios, robustness_scenarios())) stop("Invalid scenarios.")
  if (!valid(methods, c("brunet", "lee"))) stop("Invalid methods.")
  whole <- function(x, low) is.numeric(x) && length(x) == 1L && is.finite(x) &&
    x >= low && x == floor(x) && x <= .Machine$integer.max
  if (!is.numeric(ranks) || !length(ranks) || anyDuplicated(ranks) ||
      !all(vapply(ranks, whole, logical(1), low = 2)) || !whole(samples, 2 * max(ranks)))
    stop("Invalid ranks or samples.")
  if (!whole(replicates, 1) || !whole(nrun, 1) || !whole(seed, 0) ||
      seed + 4 * length(ranks) * replicates > .Machine$integer.max)
    stop("Invalid replicates, nrun or seed.")
  if (!whole(adaptive_nperm, 0) || (adaptive_nperm > 0 && adaptive_nperm < 19L))
    stop("adaptive_nperm must be zero or at least 19.")
  prob <- function(x) is.numeric(x) && length(x) && !anyDuplicated(x) &&
    all(is.finite(x) & x > 0 & x <= 1)
  if (length(recovery) != 1L || !prob(recovery) || !prob(thresholds))
    stop("Invalid recovery or thresholds.")
  if (!is.null(output_dir) && (!is.character(output_dir) || length(output_dir) != 1L ||
      is.na(output_dir) || !nzchar(output_dir) || file.exists(output_dir)))
    stop("Provide a new output directory.")
  withr::local_seed(seed)
  fits <- factors <- reps <- links <- list()
  adaptive_rows <- screened_rows <- list()
  for (k in ranks) for (b in seq_len(replicates)) for (scenario in scenarios) {
    base <- seed + 4 * ((match(k, ranks) - 1) * replicates + b - 1)
    cohorts <- c("A", "B")
    data <- stats::setNames(lapply(1:2, function(i)
      robustness_data(samples, k, cohorts[i], scenario, base + i - 1)), cohorts)
    shared <- data$A$shared
    for (method in methods) {
      tag <- tibble::tibble(Scenario = scenario, Rank = k, Replicate = b, Method = method)
      pair <- list()
      for (i in 1:2) {
        id <- cohorts[i]
        d <- data[[id]]
        z <- robustness_fit(d, method, nrun, base + i + 1, recovery)
        pair[[id]] <- z
        meta <- tibble::tibble(!!!tag, Cohort = id)
        fits[[length(fits) + 1L]] <- tibble::tibble(!!!meta, Data_Seed = base + i - 1,
          Fit_Seed = base + i + 1, Input_SHA256 = run_hash(d$x), Status = z$status,
          Seconds = z$elapsed, Target_Prevalence = mean(d$h[1, ] > 0),
          Activity_Correlation = stats::cor(d$h[1, ], d$h[2, ]))
        if (z$status == "ok") factors[[length(factors) + 1L]] <- tibble::tibble(
          !!!meta, Truth = d$truth, Score = z$scores, Recovered = z$scores >= recovery)
      }
      good <- all(vapply(pair, function(z) z$status == "ok", logical(1)))
      avg <- function(name) if (good) mean(c(pair$A[[name]], pair$B[[name]])) else NA_real_
      reps[[length(reps) + 1L]] <- tibble::tibble(!!!tag,
        Status = if (good) "ok" else "missing_fit", Recovery = avg("recovered"),
        Target = avg("target"), Activity_MAE = avg("activity"), Error = avg("error"))
      if (adaptive_nperm > 0L) {
        extra <- robustness_adaptive(pair, data, shared, adaptive_nperm, base)
        adaptive_rows[[length(adaptive_rows) + 1L]] <- tibble::tibble(
          !!!tag, Shared = shared, Permutation_Seed = base, !!!extra$rows)
      }
      for (t in thresholds) {
        if (adaptive_nperm > 0L) {
          screened <- robustness_links(pair, t, shared, extra$flags)
          screened_rows[[length(screened_rows) + 1L]] <- tibble::tibble(
            !!!tag, Threshold = t, Shared = shared, !!!screened)
        }
        result <- robustness_links(pair, t, shared)
        links[[length(links) + 1L]] <- tibble::tibble(!!!tag, Threshold = t, Shared = shared, !!!result)
      }
    }
  }
  reps <- dplyr::bind_rows(reps)
  links <- dplyr::bind_rows(links)
  keys <- c("Scenario", "Rank", "Method")
  summary <- robustness_summary(reps, keys, c("Recovery", "Target", "Activity_MAE", "Error"))
  link_summary <- robustness_summary(links, c(keys, "Threshold"), c("Recall", "Precision", "FP"))
  differences <- tibble::tibble()
  if (length(methods) == 2L) {
    a <- reps[reps$Method == "brunet", ]
    b <- reps[reps$Method == "lee", ]
    a$Delta <- a$Recovery - b$Recovery
    a$Status[is.na(a$Delta)] <- "missing_fit"
    differences <- robustness_summary(a, c("Scenario", "Rank"), "Delta")
  }
  out <- list(summary = summary, link_summary = link_summary, differences = differences,
    replicates = reps, fits = dplyr::bind_rows(fits), factors = dplyr::bind_rows(factors),
    links = links, settings = list(samples = samples, ranks = ranks, replicates = replicates,
      scenarios = scenarios, methods = methods, nrun = nrun, recovery = recovery,
      thresholds = thresholds, seed = seed, rng = RNGkind(), versions = run_versions()))
  if (adaptive_nperm > 0L) {
    out$settings$adaptive_nperm <- adaptive_nperm
    out$settings$screen <- "batch_eta_0.7"
    out$fixed_screened <- dplyr::bind_rows(screened_rows)
    out$adaptive <- dplyr::bind_rows(adaptive_rows)
    out$adaptive_summary <- robustness_summary(out$adaptive, c(keys, "Rule"),
      c("Recall", "Precision", "TP", "FP", "FN"))
  }
  if (!is.null(output_dir)) {
    if (!dir.create(output_dir, recursive = TRUE)) stop("Cannot create output directory.")
    saveRDS(out, file.path(output_dir, "robustness.rds"))
    for (part in setdiff(names(out), "settings"))
      if (ncol(out[[part]])) readr::write_tsv(out[[part]], file.path(output_dir, paste0(part, ".tsv")))
    for (view in c("recovery", "thresholds"))
      ggplot2::ggsave(file.path(output_dir, paste0(view, ".pdf")),
        plot = nmf_robustness_plot(out, view), width = 10, height = max(4, length(scenarios) * .6 + 2))
  }
  out
}

#' Plot recovery or link sensitivity in a robustness experiment
#'
#' @param x Output of nmf_robustness.
#' @param type Recovery by scenario or link recall across thresholds.
#' @return A ggplot object.
#' @export
nmf_robustness_plot <- function(x, type = c("recovery", "thresholds")) {
  type <- match.arg(type)
  palette <- c(brunet = "#006B70", lee = "#B94C26")
  theme <- ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold"),
      plot.title = ggplot2::element_text(face = "bold"))
  if (type == "recovery") {
    d <- x$summary
    d$Scenario <- factor(d$Scenario, levels = rev(x$settings$scenarios))
    d$Panel <- paste("Planted rank", d$Rank)
    dodge <- ggplot2::position_dodge(width = .52)
    return(ggplot2::ggplot(d, ggplot2::aes(.data$Scenario, .data$Recovery,
      colour = .data$Method, group = .data$Method)) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = pmax(0, .data$Recovery - .data$Recovery_SE),
        ymax = pmin(1, .data$Recovery + .data$Recovery_SE)),
        position = dodge, width = .18, na.rm = TRUE) +
      ggplot2::geom_point(position = dodge, size = 2.7, na.rm = TRUE) +
      ggplot2::facet_wrap(~Panel, nrow = 1) + ggplot2::coord_flip() +
      ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, .25)) +
      ggplot2::scale_colour_manual(values = palette) +
      ggplot2::labs(x = NULL, y = "Fraction of planted factors recovered", colour = NULL,
        title = "Factor recovery under controlled perturbations",
        caption = "Means across complete cohort pairs. Bars show one standard error, clipped to [0, 1].") +
      theme)
  }
  d <- x$link_summary
  d$Scenario <- factor(d$Scenario, levels = rev(x$settings$scenarios))
  d$Panel <- paste("Rank", d$Rank, "/", d$Method)
  d$Label <- ifelse(is.finite(d$Recall), sprintf("%.2f", d$Recall),
                    ifelse(is.finite(d$FP), sprintf("%.1f FP", d$FP), "NA"))
  d$Ink <- ifelse(is.finite(d$Recall) & d$Recall > .55, "white", "#173343")
  ggplot2::ggplot(d, ggplot2::aes(factor(.data$Threshold), .data$Scenario)) +
    ggplot2::geom_tile(ggplot2::aes(fill = .data$Recall), colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = .data$Label, colour = .data$Ink), size = 3) +
    ggplot2::scale_colour_identity() + ggplot2::facet_wrap(~Panel, nrow = 1) +
    ggplot2::scale_fill_gradient(low = "#EDF5F3", high = "#00535A",
                                 limits = c(0, 1), na.value = "#E7E7E7") +
    ggplot2::labs(x = "Cross-cohort correlation cutoff", y = NULL,
      title = "Cross-cohort link recall", caption = "FP = mean false links per null cohort pair.") +
    theme
}
