# Permute the basis and its exclusive assignments together. Maximizing over
# all off-cohort comparisons accounts for the search under the global null.
adaptive_edges <- function(z, membership, columns, pairs, r, overlap, nperm,
                           seed, alpha, threshold) {
  if (nperm < 1L || 1 / (1 + nperm) > alpha)
    stop("Increase nperm so 1/(nperm + 1) is at most alpha.")
  withr::local_seed(seed)
  counts <- colSums(membership)
  sizes <- counts[pairs[, 1]] + counts[pairs[, 2]]
  score <- function(correlations, jac) {
    jac[is.na(jac)] <- 0
    .75 * correlations + .25 * jac
  }
  observed <- score(r[pairs], overlap)
  maxima <- vapply(seq_len(nperm), function(b) {
    y <- z
    m <- membership
    for (ix in columns[-1L]) {
      perm <- sample.int(nrow(z))
      y[, ix] <- z[perm, ix, drop = FALSE]
      m[, ix] <- membership[perm, ix, drop = FALSE]
    }
    rho <- crossprod(y)[pairs]
    rho[rho > 1 - 1e-14] <- 1
    common <- crossprod(m)[pairs]
    max(score(rho, common / (sizes - common)))
  }, numeric(1))
  # Count ties against the candidate, including roundoff at exact equality.
  below <- findInterval(observed - 1e-12, sort(maxima), left.open = TRUE)
  p <- (1 + nperm - below) / (1 + nperm)
  qualified <- r[pairs] >= threshold & p <= alpha
  weights <- matrix(0, ncol(z), ncol(z))
  weights[pairs] <- ifelse(qualified, observed, 0)
  list(weights = weights + t(weights), scores = observed, p = p,
       qualified = qualified, maxima = maxima)
}

#' Screen factor activity for associations with sample covariates
#'
#' Compare relative factor activities with numeric covariates by Spearman
#' correlation and categorical covariates by the correlation ratio eta.
#' @param fit An NMF fit or the result of nmf_normalize.
#' @param metadata Data frame with explicit sample IDs as row names.
#' @param flag_threshold Minimum absolute association for a review flag.
#' @return A table of complete sample counts, effect sizes, flags and status.
#'   These marginal associations are descriptive and cannot identify causality.
#' @export
nmf_confounders <- function(fit, metadata, flag_threshold = 0.7) {
  p <- if (is.list(fit) && is.matrix(fit$P)) fit$P else nmf_normalize(fit)$P
  if (!is.numeric(flag_threshold) || length(flag_threshold) != 1L ||
      !is.finite(flag_threshold) || flag_threshold <= 0 || flag_threshold > 1)
    stop("flag_threshold must be in (0,1].")
  if (!is.data.frame(metadata) || !ncol(metadata) || anyDuplicated(names(metadata)) ||
      anyNA(names(metadata)) || any(!nzchar(trimws(names(metadata)))) ||
      .row_names_info(metadata, 1L) < 0 || is.null(colnames(p)) ||
      anyDuplicated(colnames(p)) || !setequal(rownames(metadata), colnames(p)))
    stop("Metadata must have unique columns and explicit matching sample IDs.")
  metadata <- metadata[colnames(p), , drop = FALSE]
  dplyr::bind_rows(lapply(names(metadata), function(name) {
    x <- metadata[[name]]
    numeric_var <- is.numeric(x)
    if (!is.null(dim(x)) || !(numeric_var || is.factor(x) || is.character(x) || is.logical(x)))
      stop("Unsupported metadata column: ", name)
    dplyr::bind_rows(lapply(seq_len(nrow(p)), function(j) {
      y <- p[j, ]
      ok <- is.finite(y) & (if (numeric_var) is.finite(x) else !is.na(x))
      u <- x[ok]
      v <- y[ok]
      effect <- NA_real_
      status <- "ok"
      if (length(v) < 4L) {
        status <- "too_few"
      } else if (length(unique(u)) < 2L || length(unique(v)) < 2L) {
        status <- "constant"
      } else if (numeric_var) {
        effect <- stats::cor(u, v, method = "spearman")
      } else if (any(table(droplevels(factor(u))) < 2L)) {
        status <- "sparse_groups"
      } else {
        fitted <- stats::ave(v, u, FUN = mean)
        effect <- sqrt(sum((fitted - mean(v))^2) / sum((v - mean(v))^2))
      }
      tibble::tibble(Factor = paste0("Factor_", j), Covariate = name,
        Method = if (numeric_var) "spearman" else "eta", N = length(v),
        Effect = effect, Flag = abs(effect) >= flag_threshold, Status = status)
    }))
  }))
}

conservation_flags <- function(models, ids, metadata, members, flag_threshold) {
  if (!is.list(metadata) || !setequal(names(metadata), ids) || anyDuplicated(names(metadata)))
    stop("Supply named metadata for every cohort.")
  rows <- dplyr::bind_rows(lapply(seq_along(ids), function(i) {
    if (is.matrix(models[[i]])) stop("Metadata screening requires fits with sample activities.")
    tab <- nmf_confounders(models[[i]], metadata[[ids[i]]], flag_threshold)
    tab$Cohort <- ids[i]
    tab
  }))
  flagged <- vapply(seq_len(nrow(members)), function(i) {
    ix <- rows$Cohort == members$Cohort[i] & rows$Factor == members$Factor[i]
    if (!any(ix)) return(NA)
    any(rows$Flag[ix])
  }, logical(1))
  list(table = rows, flagged = flagged)
}

robustness_adaptive <- function(pair, data, shared, nperm, seed) {
  rules <- c("adaptive", "screened")
  if (!all(vapply(pair, function(x) x$status == "ok", logical(1)))) {
    return(list(flags = NULL, rows = tibble::tibble(Rule = rules, Status = "missing_fit",
      TP = NA_integer_, FP = NA_integer_, FN = NA_integer_, Recall = NA_real_,
      Precision = NA_real_, Flagged = NA_integer_, Unknown = NA_integer_,
      Partial = NA_integer_)))
  }
  metadata <- lapply(data, function(d)
    data.frame(Batch = factor(d$batch), row.names = colnames(d$x)))
  result <- nmf_conservation(lapply(pair, function(x) x$fit), matching = "adaptive",
    nperm = nperm, metadata = metadata, seed = seed)
  edges <- result$comparisons
  chosen <- edges[edges$Same_Program, ]
  rows <- dplyr::bind_rows(lapply(rules, function(rule) {
    row <- score_robustness_links(pair, result, shared, screened = rule == "screened")
    row$Rule <- rule
    row$Flagged <- sum(chosen$Flag, na.rm = TRUE)
    row$Unknown <- sum(is.na(chosen$Flag))
    row$Partial <- sum(chosen$Partial_Candidate)
    row
  }))
  list(rows = rows, flags = result$members[, c("Cohort", "Factor", "Flag")])
}
