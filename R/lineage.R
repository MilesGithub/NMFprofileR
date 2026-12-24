validate_lineage_threshold <- function(threshold) {
  if (!is.numeric(threshold) || length(threshold) != 1L ||
      !is.finite(threshold) || threshold <= 0 || threshold > 1)
    stop("Lineage threshold must be in (0,1].")
}

lineage_basis <- function(fit) {
  w <- if (is.matrix(fit)) fit else NMF::basis(fit)
  ids <- rownames(w)
  if (!is.matrix(w) || !is.numeric(w) || nrow(w) < 2L || ncol(w) < 1L ||
      any(!is.finite(w)) || any(w < 0))
    stop("Expected a finite nonnegative basis matrix with at least two genes.")
  if (is.null(ids) || anyNA(ids) || anyDuplicated(ids) || any(!nzchar(trimws(ids))))
    stop("Each basis needs unique nonempty gene identifiers.")
  w
}

#' Trace factor relationships across consecutive NMF ranks
#'
#' Compare gene-aligned basis columns by signed Pearson correlation. Keep
#' every qualifying edge for split and merge detection. Maximize the sum
#' of qualifying correlations under one-to-one assignment for primary paths.
#' @param fits An nmf_profile or list of NMF fits or numeric basis matrices
#'   with identical gene sets and distinct ranks inferred from column counts.
#' @param threshold Minimum positive correlation for a link, at most one.
#' @return A list with nodes, edges, paths, comparisons and threshold.
#'   Persistence divides primary path transitions by all possible transitions
#'   in the contiguous block. Isolated ranks have undefined persistence.
#'   Splits and merges are similarity patterns, not causal ancestry.
#' @export
nmf_lineage <- function(fits, threshold = 0.7) {
  validate_lineage_threshold(threshold)
  if (inherits(fits, "nmf_profile")) fits <- fits$fits
  if (!is.list(fits) || length(fits) < 2L) stop("Supply at least two ranks.")
  bases <- unname(lapply(fits, lineage_basis))
  ranks <- vapply(bases, ncol, integer(1))
  if (anyDuplicated(ranks)) stop("Supply distinct ranks.")
  bases <- bases[order(ranks)]
  ranks <- sort(ranks)
  genes <- rownames(bases[[1]])
  bases <- lapply(bases, function(w) {
    if (!setequal(genes, rownames(w))) stop("All ranks must have the same gene set.")
    w[genes, , drop = FALSE]
  })
  blocks <- cumsum(c(TRUE, diff(ranks) != 1L))
  nodes <- tibble::tibble(
    Rank = rep(ranks, ranks), Index = sequence(ranks),
    Factor = paste0("Factor_", sequence(ranks)), Node = paste0("k", rep(ranks, ranks), "_Factor_", sequence(ranks)),
    Block = rep(blocks, ranks), Path = seq_len(sum(ranks)),
    Variable = unlist(lapply(bases, function(w) apply(w, 2, stats::sd) > 0),
                      use.names = FALSE),
    Parents = NA_integer_, Children = NA_integer_,
    Origin = "boundary", Fate = "boundary")
  comparisons <- list()
  for (b in seq_len(length(ranks) - 1L)) {
    if (blocks[b] != blocks[b + 1L]) next
    i <- which(nodes$Rank == ranks[b])
    j <- which(nodes$Rank == ranks[b + 1L])
    r <- suppressWarnings(stats::cor(bases[[b]], bases[[b + 1L]]))
    eligible <- is.finite(r) & r >= threshold
    weight <- r
    weight[!eligible] <- 0
    primary <- positive_assignment(weight)$index
    keep <- which(!is.na(primary))
    nodes$Path[j[primary[keep]]] <- nodes$Path[i[keep]]
    valid <- 1 * eligible
    valid[!is.finite(r)] <- NA_real_
    degree <- function(x) {
      count <- as.integer(rowSums(x, na.rm = TRUE))
      count[rowSums(is.finite(x)) == 0L] <- NA_integer_
      count
    }
    out <- degree(valid)
    inc <- degree(t(valid))
    nodes$Children[i] <- out
    nodes$Parents[j] <- inc
    nodes$Origin[j] <- ifelse(is.na(inc), "undefined",
      ifelse(inc == 0, "emergence", ifelse(inc > 1, "merge", "continuation")))
    nodes$Fate[i] <- ifelse(is.na(out), "undefined",
      ifelse(out == 0, "loss", ifelse(out > 1, "split", "continuation")))
    a <- rep(seq_along(i), length(j))
    z <- rep(seq_along(j), each = length(i))
    link <- as.vector(eligible)
    split <- link & out[a] > 1
    merge <- link & inc[z] > 1
    nodes$Origin[j[unique(z[split & !merge])]] <- "refinement"
    nodes$Fate[i[unique(a[merge & !split])]] <- "merged"
    comparisons[[length(comparisons) + 1L]] <- tibble::tibble(
      Parent = nodes$Node[i[a]], Child = nodes$Node[j[z]],
      Correlation = as.vector(r), Linked = link,
      Primary = link & !is.na(primary[a]) & primary[a] == z,
      Split = split, Merge = merge)
  }
  pairs <- if (length(comparisons)) dplyr::bind_rows(comparisons) else
    tibble::tibble(Parent = character(), Child = character(), Correlation = numeric(),
                   Linked = logical(), Primary = logical(), Split = logical(), Merge = logical())
  edges <- pairs[pairs$Linked, ]
  nodes$Path <- match(nodes$Path, unique(nodes$Path))
  paths <- dplyr::bind_rows(lapply(unique(nodes$Path), function(id) {
    part <- nodes[nodes$Path == id, ]
    span <- sum(blocks == part$Block[1])
    scores <- edges$Correlation[edges$Primary & edges$Child %in% part$Node]
    tibble::tibble(Path = id, Start = min(part$Rank), End = max(part$Rank),
      Length = nrow(part), Block_Ranks = span,
      Persistence = if (span > 1 && all(part$Variable) && any(!is.na(part$Parents) | !is.na(part$Children))) (nrow(part) - 1) / (span - 1) else NA_real_,
      Mean_Correlation = if (length(scores)) mean(scores) else NA_real_)
  }))
  nodes$Persistence <- paths$Persistence[match(nodes$Path, paths$Path)]
  list(nodes = nodes, edges = edges, paths = paths, comparisons = pairs, threshold = threshold)
}

#' Plot primary paths and secondary links across ranks
#'
#' @param x Output of nmf_lineage.
#' @return A ggplot with factor indices on nodes and one row per primary path.
#' @export
nmf_lineage_plot <- function(x) {
  n <- x$nodes
  e <- x$edges
  from <- match(e$Parent, n$Node)
  to <- match(e$Child, n$Node)
  e$x <- n$Rank[from]
  e$y <- n$Path[from]
  e$xend <- n$Rank[to]
  e$yend <- n$Path[to]
  e$Link <- c("Secondary", "Primary")[1L + e$Primary]
  ggplot2::ggplot() +
    ggplot2::geom_segment(data = e, ggplot2::aes(x = .data$x, y = .data$y,
      xend = .data$xend, yend = .data$yend, linetype = .data$Link),
      colour = "#527082") +
    (if (nrow(e)) ggplot2::scale_linetype_manual(values = c(Primary = "solid", Secondary = "dashed"))) +
    ggplot2::geom_point(data = n, ggplot2::aes(.data$Rank, .data$Path, fill = .data$Origin),
                        shape = 21, size = 7, colour = "#244354") +
    ggplot2::scale_fill_manual(values = c(boundary = "#DFE7EC", continuation = "#A0DAD5",
      refinement = "#FFCA82", merge = "#D0BBF5", emergence = "#A9D5FF", undefined = "#FFFFFF")) +
    ggplot2::geom_text(data = n, ggplot2::aes(.data$Rank, .data$Path, label = .data$Index),
                       size = 3, colour = "#102D40") +
    ggplot2::scale_x_continuous(breaks = unique(n$Rank)) +
    ggplot2::scale_y_reverse(breaks = unique(n$Path)) +
    ggplot2::labs(x = "NMF rank", y = "Primary path", fill = "Origin", linetype = "Link",
                  caption = "Numbers identify factors within each rank") +
    ggplot2::theme_minimal()
}
