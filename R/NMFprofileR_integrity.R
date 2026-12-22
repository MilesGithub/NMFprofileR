# Sample assignments are sorted for display. Never transfer labels by position.
validate_sample_ids <- function(ids) {
  if (!length(ids) || anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids)) {
    stop("Sample IDs must be unique, non-empty column names.", call. = FALSE)
  }
  invisible(ids)
}

sample_labels_in_order <- function(assignments, ids) {
  validate_sample_ids(ids)
  validate_sample_ids(assignments$SampleID)
  if (!setequal(ids, assignments$SampleID)) {
    stop("Sample IDs differ between assignments and matrix.", call. = FALSE)
  }
  assignments$Dominant_Factor[match(ids, assignments$SampleID)]
}

enrichment_counts <- function(results, factor_id, sources, status) {
  sources <- unique(sources)
  if (!length(sources)) return(integer())
  if (!status %in% c("hits", "empty")) {
    return(stats::setNames(rep(NA_integer_, length(sources)), sources))
  }
  hits <- if (status == "empty") character() else results$source[results$query == factor_id]
  stats::setNames(tabulate(match(hits, sources), nbins = length(sources)), sources)
}

query_status <- function(per_factor, combined, markers = NULL) {
  rows <- function(kind, status) {
    if (!length(status)) return(NULL)
    data.frame(Analysis = kind, Factor = names(status), Status = unname(status),
               stringsAsFactors = FALSE)
  }
  dplyr::bind_rows(
    rows("basis", attr(per_factor, "status")),
    rows("combined", c(All = attr(combined, "status"))),
    rows("markers", attr(markers, "status"))
  )
}

align_consensus <- function(x, ids) {
  validate_sample_ids(ids)
  if (nrow(x) != length(ids) || ncol(x) != length(ids)) {
    stop("Consensus dimensions differ from the coefficient matrix.", call. = FALSE)
  }
  # Some NMF backends omit one or both axes on a symmetric matrix.
  if (is.null(rownames(x))) rownames(x) <- if (is.null(colnames(x))) ids else colnames(x)
  if (is.null(colnames(x))) colnames(x) <- rownames(x)
  if (!setequal(rownames(x), ids) || !setequal(colnames(x), ids)) {
    stop("Consensus sample IDs differ from the coefficient matrix.", call. = FALSE)
  }
  x[ids, ids, drop = FALSE]
}
