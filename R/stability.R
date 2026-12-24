validate_stability <- function(n, rank, nboot, frac, seed, sampling, threshold) {
  scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!scalar(nboot) || nboot < 1 || nboot != floor(nboot))
    stop("nboot must be a positive integer.")
  if (!scalar(rank) || rank < 1 || rank != floor(rank) || rank >= n)
    stop("Stability requires a positive integer rank below the sample count.")
  if (!scalar(seed) || seed < 0 || seed != floor(seed) ||
      seed + 2 * nboot > .Machine$integer.max)
    stop("Provide a nonnegative integer seed with room for two seeds per draw.")
  if (!scalar(threshold) || threshold <= 0 || threshold > 1)
    stop("Recovery threshold must be in (0,1].")
  if (sampling == "bootstrap") return(n)
  if (!scalar(frac) || frac <= 0 || frac >= 1 || floor(n * frac) <= rank)
    stop("subsample_frac must leave out samples and retain more samples than rank.")
  floor(n * frac)
}

# A zero-weight edge is a dummy assignment. It never counts as recovery.
positive_assignment <- function(r) {
  weight <- r
  weight[!is.finite(weight) | weight <= 0] <- 0
  j <- as.integer(clue::solve_LSAP(weight, maximum = TRUE))
  score <- weight[cbind(seq_len(nrow(r)), j)]
  j[score == 0] <- NA_integer_
  list(index = j, score = score)
}

stability_basis <- function(z) {
  genes <- normalized_genes(z$W)
  z$sets <- split(genes$Gene, genes$Factor)
  z
}

compare_stability <- function(ref, alt, cols) {
  if (!identical(rownames(ref$W), rownames(alt$W)) ||
      ncol(ref$W) != ncol(alt$W)) stop("Incompatible basis axes.")
  r <- suppressWarnings(stats::cor(ref$W, alt$W))
  m <- positive_assignment(r)
  # Average repeated bootstrap draws before comparing sample shares.
  ids <- unique(cols)
  sums <- rowsum(t(alt$P), cols, reorder = FALSE)
  shares <- sums / tabulate(match(cols, ids), nbins = length(ids))
  overlap <- concordance <- rep(NA_real_, nrow(r))
  for (i in which(!is.na(m$index))) {
    j <- m$index[i]
    a <- ref$sets[[i]]
    b <- alt$sets[[j]]
    total <- length(union(a, b))
    if (total) overlap[i] <- length(intersect(a, b)) / total
    x <- ref$P[i, ids]
    y <- shares[, j]
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) >= 3L && length(unique(x[ok])) > 1L && length(unique(y[ok])) > 1L)
      concordance[i] <- stats::cor(x[ok], y[ok], method = "spearman")
  }
  tibble::tibble(Match = m$index, Score = m$score, Gene_Jaccard = overlap,
                 Activity_Rho = concordance,
                 Status = ifelse(is.na(m$index), "unmatched", "matched"))
}

summarize_stability <- function(draws, threshold) {
  avg <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
  z <- stats::qnorm(.975)
  dplyr::bind_rows(lapply(unique(draws$Factor), function(id) {
    d <- draws[draws$Factor == id, ]
    x <- d$Score[is.finite(d$Score)]
    n <- length(x)
    hits <- sum(x >= threshold)
    p <- lower <- upper <- NA_real_
    if (n) {
      p <- hits / n
      center <- (hits + z^2 / 2) / (n + z^2)
      half <- z * sqrt(n * p * (1 - p) + z^2 / 4) / (n + z^2)
      lower <- if (hits == 0) 0 else center - half
      upper <- if (hits == n) 1 else center + half
    }
    q <- if (n) stats::quantile(x, c(.025, .5, .975), names = FALSE) else rep(NA_real_, 3)
    tibble::tibble(Factor = id, Stability = avg(x), Score_Q025 = q[1],
      Score_Median = q[2], Score_Q975 = q[3], Valid_Refits = n,
      Failed_Refits = nrow(d) - n, Unmatched = sum(d$Status == "unmatched"),
      Recovered = hits, Recovery = p, Recovery_Lower95 = lower, Recovery_Upper95 = upper,
      Gene_Jaccard = avg(d$Gene_Jaccard), Gene_N = sum(is.finite(d$Gene_Jaccard)),
      Activity_Rho = avg(d$Activity_Rho), Activity_N = sum(is.finite(d$Activity_Rho)))
  }))
}

stability_from_fit <- function(ref_fit, expr_matrix, rank, method, nrun, seed, nboot,
                               subsample_frac, nmf_parallel, n_cores, sampling, threshold) {
  n <- ncol(expr_matrix)
  size <- validate_stability(n, rank, nboot, subsample_frac, seed, sampling, threshold)
  if (is.null(ref_fit)) stop("Reference fit failed.")
  ref <- stability_basis(nmf_normalize(ref_fit))
  if (ncol(ref$W) != rank || ncol(ref$P) != n ||
      (!is.null(colnames(expr_matrix)) &&
       !identical(colnames(ref$P), colnames(expr_matrix)))) stop("Reference axes differ.")
  factors <- paste0("Factor_", seq_len(rank))
  draws <- dplyr::bind_rows(lapply(seq_len(nboot), function(b) {
    draw_seed <- seed + 2 * b - 1
    fit_seed <- draw_seed + 1
    set.seed(draw_seed)
    cols <- sample.int(n, size, replace = sampling == "bootstrap")
    mat <- expr_matrix[, cols, drop = FALSE]
    colnames(mat) <- paste0("Draw_", seq_along(cols))
    fit <- nmf_fit(mat, rank, method, nrun, fit_seed, nmf_parallel, n_cores)
    if (is.null(fit)) {
      result <- tibble::tibble(Match = rep(NA_integer_, rank), Score = NA_real_,
        Gene_Jaccard = NA_real_, Activity_Rho = NA_real_, Status = "fit_failed")
    } else {
      alt <- stability_basis(nmf_normalize(fit))
      if (!identical(colnames(alt$P), colnames(mat))) stop("Refit sample order changed.")
      result <- compare_stability(ref, alt, cols)
    }
    tibble::tibble(Iteration = b, Draw_Seed = draw_seed, Fit_Seed = fit_seed,
      Unique_Samples = length(unique(cols)), Factor = factors, !!!result,
      Recovered = result$Score >= threshold)
  }))
  list(summary = summarize_stability(draws, threshold), draws = draws)
}
