#' Normalize NMF factors and measure activity
#'
#' Divide each basis column by its sum and multiply the corresponding
#' coefficient row by that sum. This preserves the product and removes
#' reciprocal factor scaling. Zero basis columns contribute zero.
#' @param fit An NMF fit or a numeric genes-by-factors basis matrix.
#' @param H Numeric factors-by-samples coefficients for a matrix input.
#' @return A list with normalized W, absolute activity A, relative activity
#'   P, scale and inactive (zero basis) flags. P is missing for empty samples.
#' @export
nmf_normalize <- function(fit, H = NULL) {
  if (is.matrix(fit)) {
    W <- fit
  } else {
    if (!is.null(H)) stop("Supply H only with a basis matrix.")
    W <- NMF::basis(fit)
    H <- NMF::coef(fit)
  }
  for (x in list(W, H)) {
    if (!is.matrix(x) || !is.numeric(x) || !length(x) ||
        any(!is.finite(x)) || any(x < 0))
      stop("Expected nonempty finite nonnegative numeric matrices W and H.")
    for (ids in dimnames(x)) {
      if (!is.null(ids) && (anyNA(ids) || anyDuplicated(ids) || any(!nzchar(trimws(ids)))))
        stop("Matrix identifiers must be unique and nonempty.")
    }
  }
  if (ncol(W) != nrow(H)) stop("Incompatible factor dimensions.")
  if (!is.null(colnames(W)) && !is.null(rownames(H)) &&
      !identical(colnames(W), rownames(H))) stop("Factor identifiers differ in order or value.")
  ids <- colnames(W)
  if (is.null(ids)) ids <- rownames(H)
  if (is.null(ids)) ids <- paste0("Factor_", seq_len(ncol(W)))
  colnames(W) <- rownames(H) <- ids
  if (is.null(rownames(W))) rownames(W) <- paste0("Gene_", seq_len(nrow(W)))
  if (is.null(colnames(H))) colnames(H) <- paste0("Sample_", seq_len(ncol(H)))
  s <- colSums(W)
  A <- sweep(H, 1, s, "*")
  total <- colSums(A)
  if (any(!is.finite(s)) || any(!is.finite(total))) stop("Activity overflow.")
  total[total == 0] <- NA_real_
  list(W = sweep(W, 2, ifelse(s == 0, 1, s), "/"), A = A,
       P = sweep(A, 2, total, "/"), scale = s, inactive = s == 0)
}

# Rows are probability vectors. Missing rows represent no measurable mass.
activity_metrics <- function(p) {
  k <- ncol(p)
  i <- max.col(replace(p, is.na(p), 0), ties.method = "first")
  idx <- cbind(seq_len(nrow(p)), i)
  peak <- p[idx]
  rest <- p
  rest[idx] <- 0
  margin <- peak - apply(rest, 1, max)
  tied <- margin <= 1e-12
  i[is.na(peak) | tied] <- NA_integer_
  h <- -rowSums(p * log(replace(p, !is.na(p) & p == 0, 1)))
  data.frame(Dominant_Factor = factor(i, levels = seq_len(k),
                                    labels = paste0("Factor_", seq_len(k))),
             Peak = peak, Margin = margin, Entropy = if (k == 1L) h else h / log(k),
             Effective_Factors = exp(h), Tied = tied, row.names = NULL)
}

#' Quantify normalized sample activity
#'
#' Activity is reconstructed expression mass on the fitted scale.
#' Relative activity is a within-sample share, not a cell fraction.
#' @inheritParams nmf_normalize
#' @param min_margin Minimum gap between the two largest shares in [0,1].
#'   Ties within 1e-12 are always ambiguous. Empty samples are undefined.
#' @return A list of long contributions and a summary with dominant factor,
#'   peak share, margin, normalized Shannon entropy, effective factor count
#'   (exponential of unscaled entropy), tie and ambiguity indicators.
#' @export
nmf_activity <- function(fit, H = NULL, min_margin = 0) {
  activity_from_normalized(nmf_normalize(fit, H), min_margin)
}

validate_activity_margin <- function(min_margin) {
  if (!is.numeric(min_margin) || length(min_margin) != 1L ||
      !is.finite(min_margin) || min_margin < 0 || min_margin > 1)
    stop("min_margin must lie in [0,1].")
  invisible(NULL)
}

activity_from_normalized <- function(z, min_margin) {
  validate_activity_margin(min_margin)
  samples <- colnames(z$A)
  metrics <- activity_metrics(t(z$P))
  metrics$Ambiguous <- metrics$Tied | metrics$Margin < min_margin
  list(contributions = data.frame(
    SampleID = rep(samples, each = nrow(z$A)),
    Factor = rep(paste0("Factor_", seq_len(nrow(z$A))), length(samples)),
    Activity = as.vector(z$A), Share = as.vector(z$P),
    Inactive = rep(unname(z$inactive), length(samples)), stringsAsFactors = FALSE),
    summary = data.frame(SampleID = samples, metrics, stringsAsFactors = FALSE))
}

gene_probabilities <- function(w) {
  total <- rowSums(w)
  total[total == 0] <- NA_real_
  sweep(w, 1, total, "/")
}

normalized_genes <- function(w) {
  f <- activity_metrics(gene_probabilities(w))$Dominant_Factor
  tab <- tibble::tibble(Gene = rownames(w), Factor = f)
  tab[order(f, tab$Gene, na.last = NA), ]
}

#' Rank genes by normalized factor loading
#'
#' A gene can occur in multiple factors. Specificity is one minus the
#' normalized Shannon entropy of its shares across all factors.
#' @inheritParams nmf_normalize
#' @param min_share Minimum within-gene share in [0,1]. Zero loadings are excluded.
#' @param top_n Optional positive integer limit per factor after filtering.
#' @return A long table of gene, factor, loading, share, specificity and
#'   rank by decreasing loading, breaking ties by gene ID.
#' @export
nmf_gene_scores <- function(fit, H = NULL, min_share = 0, top_n = NULL) {
  if (!is.numeric(min_share) || length(min_share) != 1L ||
      !is.finite(min_share) || min_share < 0 || min_share > 1)
    stop("min_share must lie in [0,1].")
  if (!is.null(top_n) && (!is.numeric(top_n) || length(top_n) != 1L ||
      !is.finite(top_n) || top_n < 1 || top_n != floor(top_n)))
    stop("top_n must be a positive integer.")
  w <- nmf_normalize(fit, H)$W
  p <- gene_probabilities(w)
  specificity <- 1 - activity_metrics(p)$Entropy
  dplyr::bind_rows(lapply(seq_len(ncol(w)), function(j) {
    ix <- which(w[, j] > 0 & p[, j] >= min_share)
    ix <- ix[order(-w[ix, j], rownames(w)[ix], method = "radix")]
    if (!is.null(top_n)) ix <- ix[seq_len(min(length(ix), top_n))]
    tibble::tibble(Gene = rownames(w)[ix], Factor = rep(paste0("Factor_", j), length(ix)),
                   Loading = unname(w[ix, j]), Share = unname(p[ix, j]),
                   Specificity = unname(specificity[ix]), Rank = seq_along(ix))
  }))
}

#' Plot sample activity or gene specificity
#'
#' @param x Result of nmf_activity or, for genes, nmf_gene_scores.
#' @param type Plot type. Missing shares are grey in heatmaps and omitted
#'   from bars and distributions.
#' @return A ggplot object.
#' @export
nmf_activity_plot <- function(x, type = c("heatmap", "stacked", "margin", "genes", "activity")) {
  type <- match.arg(type)
  if (type == "genes") {
    return(ggplot2::ggplot(x, ggplot2::aes(.data$Loading, .data$Specificity,
                                            colour = .data$Factor)) +
             ggplot2::geom_point(alpha = 0.5) + ggplot2::theme_minimal())
  }
  if (type == "margin") {
    return(ggplot2::ggplot(x$summary, ggplot2::aes(.data$Margin, fill = .data$Ambiguous)) +
             ggplot2::geom_histogram(bins = 30, na.rm = TRUE) + ggplot2::theme_minimal())
  }
  d <- x$contributions
  d$SampleID <- factor(d$SampleID, levels = unique(d$SampleID))
  d$Factor <- factor(d$Factor, levels = unique(d$Factor))
  if (type == "activity") {
    return(ggplot2::ggplot(d, ggplot2::aes(.data$Factor, .data$Share)) +
             ggplot2::geom_boxplot(na.rm = TRUE) + ggplot2::theme_minimal())
  }
  g <- ggplot2::ggplot(d, ggplot2::aes(x = .data$SampleID)) +
    ggplot2::theme_minimal() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1))
  if (type == "stacked")
    return(g + ggplot2::geom_col(ggplot2::aes(y = .data$Share, fill = .data$Factor),
                                 na.rm = TRUE))
  g + ggplot2::geom_tile(ggplot2::aes(y = .data$Factor, fill = .data$Share)) +
    ggplot2::scale_fill_gradient(low = "white", high = "#15548A", limits = c(0, 1))
}
