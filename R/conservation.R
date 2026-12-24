# One basis per cohort. Batch directories must point to the active generation.
conservation_model <- function(x, k) {
  if (is.character(x)) {
    if (length(x) != 1L || is.na(x) || !nzchar(x) || is.null(k))
      stop("Batch directories require an available path and an explicit rank.")
    path <- file.path(x, "NMF_Core_Objects", paste0("NMF_Result_Object_Rank_k", k, ".rds"))
    if (!file.exists(path)) stop("Missing cohort fit: ", path)
    x <- readRDS(path)
  }
  if (inherits(x, "nmf_profile")) {
    if (is.null(k) && length(x$fits) != 1L)
      stop("Select one rank for each multi-rank profile.")
    x <- if (is.null(k)) x$fits[[1L]] else x$fits[[as.character(k)]]
  }
  if (is.null(x)) stop("Requested cohort fit is unavailable.")
  x
}

conservation_basis <- function(x, k) {
  w <- lineage_basis(conservation_model(x, k))
  if (!is.null(k) && ncol(w) != k) stop("Selected rank differs from basis dimensions.")
  w
}

# Complete linkage constrains every pair, including the same-cohort exclusion.
conservation_groups <- function(r, same, threshold) {
  distance <- 1 - r
  distance[same | !is.finite(r)] <- 2
  tree <- stats::hclust(stats::as.dist(distance), method = "complete")
  unname(stats::cutree(tree, h = 1 - threshold))
}

conservation_null <- function(z, same, columns, threshold, nperm, seed) {
  if (!nperm) return(integer())
  withr::local_seed(seed)
  vapply(seq_len(nperm), function(i) {
    y <- z
    # Hold the first cohort fixed. Preserve within-cohort dependence.
    for (cols in columns[-1L])
      y[, cols] <- z[sample.int(nrow(z)), cols, drop = FALSE]
    r <- crossprod(y)
    r[r > 1 - 1e-14] <- 1
    max(tabulate(conservation_groups(r, same, threshold)))
  }, integer(1))
}

#' Compare factor programs across cohorts
#'
#' Align shared gene IDs, normalize loadings to unit column sum, then use
#' complete linkage of signed Pearson correlations. Each program contains
#' at most one factor from any cohort. Constant factors are excluded.
#' @param cohorts Named list of basis matrices, fits or profiles, or the
#'   named directories vector returned by run_nmf_batch.
#' @param ranks Optional single rank or named vector of one rank per cohort.
#'   Required for directories and multi-rank profiles.
#' @param threshold Minimum positive correlation. Defaults to 0.7 for fixed and 0.4 for adaptive.
#' @param min_genes Minimum number of shared genes, at least three.
#' @param nperm Number of gene-label permutations. Adaptive mode defaults to 199.
#' @param matching Fixed Pearson cutoff or adaptive permutation screening.
#' @param alpha Maximum permitted global-null pair tail probability.
#' @param metadata Optional named list of sample metadata frames, one per cohort.
#' @param flag_threshold Absolute effect threshold for covariate review flags.
#' @param seed Nonnegative integer seed for random permutations.
#' @param output_dir Optional new directory for tables and the result RDS.
#' @return A list of programs, members, comparisons, consensus loadings,
#'   cohort coverage, excluded factors, null maxima and settings.
#'   Recurrence is the fraction of input cohorts represented. P_Max compares
#'   program size with the largest program in each permuted analysis.
#' @export
nmf_conservation <- function(cohorts, ranks = NULL, threshold = 0.7,
                             min_genes = 10L, nperm = 0L, seed = 123456L,
                             output_dir = NULL, matching = c("fixed", "adaptive"),
                             alpha = 0.05, metadata = NULL, flag_threshold = 0.7) {
  matching <- match.arg(matching)
  adaptive <- matching == "adaptive"
  if (adaptive && missing(threshold)) threshold <- .4
  if (adaptive && missing(nperm)) nperm <- 199L
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 1) stop("alpha must be in (0,1).")
  ids <- names(cohorts)
  if (is.character(cohorts)) cohorts <- as.list(cohorts)
  if (!is.list(cohorts) || length(cohorts) < 2L || is.null(ids) ||
      anyNA(ids) || anyDuplicated(ids) || any(!nzchar(trimws(ids))))
    stop("Supply at least two uniquely named cohorts.")
  whole <- function(x, low) is.numeric(x) && length(x) == 1L && is.finite(x) &&
    x >= low && x <= .Machine$integer.max && x == floor(x)
  if (!whole(min_genes, 3)) stop("min_genes must be an integer of at least three.")
  if (!whole(nperm, 0) || !whole(seed, 0)) stop("nperm and seed must be nonnegative integers.")
  if (!is.numeric(threshold) || length(threshold) != 1L || !is.finite(threshold) ||
      threshold <= 0 || threshold > 1) stop("threshold must be in (0,1].")
  if (!is.null(output_dir) && (length(output_dir) != 1L || !is.character(output_dir) ||
      is.na(output_dir) || !nzchar(output_dir) || file.exists(output_dir)))
    stop("Provide a new output directory.")
  ids <- sort(ids, method = "radix")
  if (!is.null(ranks)) {
    if (length(ranks) == 1L && is.null(names(ranks)))
      ranks <- stats::setNames(rep(ranks, length(ids)), ids)
    if (!setequal(names(ranks), ids) || length(ranks) != length(ids) ||
        !all(vapply(ranks, whole, logical(1), low = 1)))
      stop("Supply a single rank or one named rank per cohort.")
  }
  models <- lapply(ids, function(id) conservation_model(cohorts[[id]], ranks[[id]]))
  bases <- lapply(seq_along(ids), function(i) conservation_basis(models[[i]], ranks[[ids[i]]]))
  genes <- sort(Reduce(intersect, lapply(bases, rownames)), method = "radix")
  if (length(genes) < min_genes) stop("Too few shared genes for comparison.")
  sizes <- vapply(bases, ncol, integer(1))
  coverage <- tibble::tibble(Cohort = ids, Rank = sizes,
    Input_Genes = vapply(bases, nrow, integer(1)), Shared_Genes = length(genes),
    Basis_SHA256 = vapply(bases, run_hash, character(1)))
  w <- do.call(cbind, lapply(bases, function(b) b[genes, , drop = FALSE]))
  colnames(w) <- NULL
  members <- tibble::tibble(Cohort = rep(ids, sizes), Rank = rep(sizes, sizes),
    Factor = paste0("Factor_", sequence(sizes)), ID = seq_len(ncol(w)))
  mass <- colSums(w)
  if (any(!is.finite(mass))) stop("Basis sum overflow.")
  w <- sweep(w, 2, ifelse(mass == 0, 1, mass), "/")
  ok <- apply(w, 2, stats::sd) > 0
  excluded <- members[!ok, ]
  members <- members[ok, ]
  w <- w[, ok, drop = FALSE]
  if (!setequal(members$Cohort, ids)) stop("Every cohort needs a variable shared-gene factor.")
  columns <- lapply(ids, function(id) which(members$Cohort == id))
  coverage$Usable_Factors <- lengths(columns)
  membership <- matrix(0, nrow(w), ncol(w))
  for (ix in columns) {
    tab <- normalized_genes(w[, ix, drop = FALSE])
    membership[cbind(match(tab$Gene, genes), ix[as.integer(tab$Factor)])] <- 1
  }
  z <- scale(w, center = TRUE, scale = FALSE)
  z <- sweep(z, 2, sqrt(colSums(z^2)), "/")
  r <- crossprod(z)
  r[r > 1 - 1e-14] <- 1
  r[r < -1] <- -1
  same <- outer(members$Cohort, members$Cohort, "==")
  pairs <- which(upper.tri(r) & !same, arr.ind = TRUE)
  i <- pairs[, 1]
  j <- pairs[, 2]
  common <- crossprod(membership)[pairs]
  counts <- colSums(membership)
  total <- counts[i] + counts[j] - common
  overlap <- ifelse(total > 0, common / total, NA_real_)
  if (adaptive) {
    test <- adaptive_edges(z, membership, columns, pairs, r, overlap, nperm, seed, alpha, threshold)
    group <- conservation_groups(test$weights, same, .5 * threshold)
    null <- integer()
  } else {
    group <- conservation_groups(r, same, threshold)
    null <- conservation_null(z, same, columns, threshold, nperm, seed)
  }
  members$Program <- paste0("P", group)
  comparisons <- tibble::tibble(From = members$ID[i], To = members$ID[j],
    Correlation = as.vector(r[pairs]), Gene_Jaccard = overlap,
    Qualified = if (adaptive) test$qualified else r[pairs] >= threshold,
    Same_Program = group[i] == group[j])
  if (adaptive) {
    comparisons$Score <- test$scores
    comparisons$Pair_P_Max <- test$p
    comparisons$Partial_Candidate <- comparisons$Same_Program & comparisons$Correlation < .7
  }
  if (!is.null(metadata)) {
    screen <- conservation_flags(models, ids, metadata, members, flag_threshold)
    members$Flag <- screen$flagged
    comparisons$Flag <- members$Flag[i] | members$Flag[j]
  }
  groups <- split(seq_along(group), factor(group, levels = unique(group)))
  programs <- dplyr::bind_rows(lapply(groups, function(ix) {
    size <- length(ix)
    sub <- r[ix, ix, drop = FALSE]
    scores <- sub[upper.tri(sub)]
    tibble::tibble(Program = members$Program[ix[1]], Cohorts = size,
      Recurrence = size / length(ids),
      Class = if (size == 1L) "single_cohort" else "shared",
      Min_Correlation = if (size > 1L) min(scores) else NA_real_,
      Mean_Correlation = if (size > 1L) mean(scores) else NA_real_,
      P_Max = if (!adaptive && nperm > 0L) (1 + sum(null >= size)) / (1 + nperm) else NA_real_)
  }))
  consensus <- do.call(cbind, lapply(groups, function(ix) rowMeans(w[, ix, drop = FALSE])))
  dimnames(consensus) <- list(genes, programs$Program)
  out <- list(programs = programs, members = members, comparisons = comparisons,
    consensus = consensus, coverage = coverage, excluded = excluded, null_max = null,
    settings = list(threshold = threshold, min_genes = min_genes, nperm = nperm,
      seed = seed, rng = RNGkind(), version = as.character(utils::packageVersion("NMFprofileR"))))
  out$settings$matching <- matching
  if (adaptive) {
    out$null_scores <- test$maxima
    out$settings$alpha <- alpha
    out$settings$loading_weight <- .75
  }
  if (!is.null(metadata)) {
    out$confounders <- screen$table
    out$settings$flag_threshold <- flag_threshold
    out$settings$metadata_sha256 <- run_hash(metadata)
  }
  if (!is.null(output_dir)) {
    if (!dir.create(output_dir, recursive = TRUE)) stop("Cannot create output directory.")
    if (!is.null(metadata))
      readr::write_tsv(out$confounders, file.path(output_dir, "confounders.tsv"))
    if (adaptive)
      readr::write_tsv(data.frame(Max_Score = out$null_scores), file.path(output_dir, "null_scores.tsv"))
    for (part in c("programs", "members", "comparisons", "coverage", "excluded"))
      readr::write_tsv(out[[part]], file.path(output_dir, paste0(part, ".tsv")))
    readr::write_tsv(data.frame(Gene = genes, consensus), file.path(output_dir, "consensus.tsv"))
    saveRDS(out, file.path(output_dir, "conservation.rds"))
  }
  out
}

#' Plot cross-cohort similarity or a program network
#'
#' @param x Output of nmf_conservation.
#' @param type Signed similarity heatmap or cohort-by-program network.
#' @return A ggplot. Blank heatmap cells are within-cohort comparisons.
#'   Network lines join factors assigned to the same program.
#' @export
nmf_conservation_plot <- function(x, type = c("heatmap", "network")) {
  type <- match.arg(type)
  m <- x$members
  d <- x$comparisons
  a <- match(d$From, m$ID)
  b <- match(d$To, m$ID)
  m$Number <- sub("Factor_", "", m$Factor, fixed = TRUE)
  if (type == "heatmap") {
    ord <- order(match(m$Program, x$programs$Program), m$ID)
    labels <- paste(m$Program, m$Cohort, m$Number, sep = " / ")
    mat <- tibble::tibble(
      X = factor(labels[c(a, b)], levels = labels[ord]),
      Y = factor(labels[c(b, a)], levels = rev(labels[ord])),
      Value = rep(d$Correlation, 2))
    return(ggplot2::ggplot(mat, ggplot2::aes(.data$X, .data$Y, fill = .data$Value)) +
      ggplot2::geom_tile() +
      ggplot2::scale_fill_gradient2(low = "#9D392F", mid = "white", high = "#106B70",
                                    limits = c(-1, 1), name = "Pearson r") +
      ggplot2::labs(x = NULL, y = NULL, caption = "Program / cohort / factor") +
      ggplot2::theme_minimal() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1)))
  }
  m$Row <- match(m$Program, x$programs$Program)
  m$Column <- match(m$Cohort, x$coverage$Cohort)
  m$Class <- x$programs$Class[m$Row]
  edges <- data.frame(left = m$Column[a], right = m$Column[b], line = m$Row[a])
  edges <- edges[d$Same_Program, , drop = FALSE]
  ggplot2::ggplot() +
    ggplot2::geom_segment(data = edges, ggplot2::aes(x = .data$left, xend = .data$right,
      y = .data$line, yend = .data$line), colour = "#668A9A") +
    ggplot2::geom_point(data = m, ggplot2::aes(.data$Column, .data$Row, fill = .data$Class),
                        size = 7, shape = 21, colour = "#16344D") +
    ggplot2::geom_text(data = m, ggplot2::aes(.data$Column, .data$Row, label = .data$Number),
                       size = 3) +
    ggplot2::scale_fill_manual(values = c(shared = "#80D5CD", single_cohort = "#F4D195")) +
    ggplot2::scale_x_continuous(breaks = seq_len(nrow(x$coverage)), labels = x$coverage$Cohort) +
    ggplot2::scale_y_reverse(breaks = seq_len(nrow(x$programs)), labels = x$programs$Program) +
    ggplot2::labs(x = NULL, y = NULL, fill = NULL, caption = "Numbers identify factors within cohorts") +
    ggplot2::theme_minimal() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}
