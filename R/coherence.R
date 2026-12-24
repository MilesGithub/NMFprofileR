# Match enrichment to the same fit and factor that defined each program.
coherence_members <- function(profiles, conservation, threshold) {
  if (is.null(conservation)) {
    if (length(profiles) != 1L) stop("Supply a conservation result for multiple cohorts.")
    nodes <- nmf_lineage(profiles[[1]], threshold)$nodes
    return(tibble::tibble(Cohort = names(profiles)[1], Rank = nodes$Rank,
      Factor = nodes$Factor, Program = paste0("Path_", nodes$Path)))
  }
  cov <- conservation$coverage
  if (!is.data.frame(cov) || !setequal(cov$Cohort, names(profiles)) ||
      anyDuplicated(cov$Cohort)) stop("Conservation cohorts differ from profiles.")
  for (i in seq_len(nrow(cov))) {
    w <- conservation_basis(profiles[[cov$Cohort[i]]], cov$Rank[i])
    if (!identical(run_hash(w), cov$Basis_SHA256[[i]]))
      stop("Conservation basis fingerprint mismatch for ", cov$Cohort[i])
  }
  m <- conservation$members[, c("Cohort", "Rank", "Factor", "Program")]
  if (!nrow(m) || anyNA(m) || anyDuplicated(m[c("Program", "Cohort")]) ||
      anyDuplicated(m[c("Cohort", "Rank", "Factor")]) ||
      !all(m$Cohort %in% cov$Cohort) ||
      any(m$Rank != cov$Rank[match(m$Cohort, cov$Cohort)]))
    stop("Invalid conservation membership.")
  tibble::as_tibble(m)
}

coherence_terms <- function(profile, rank, factor_id, member) {
  s <- profile$enrichment$status
  if (!all(c("Analysis", "Factor", "Rank", "Status") %in% names(s)))
    stop("Profiles need per-rank enrichment status.")
  ix <- which(s$Analysis == "basis" & s$Rank == rank & s$Factor == factor_id)
  if (length(ix) != 1L || is.na(s$Status[ix])) stop("Missing or duplicate factor status.")
  status <- as.character(s$Status[ix])
  d <- profile$enrichment$per_factor[[as.character(rank)]]
  if (!is.null(d) && nrow(d)) {
    if (!"query" %in% names(d)) stop("Missing enrichment query IDs.")
    d <- d[which(d$query == factor_id), , drop = FALSE]
  }
  if ((status == "hits") != (!is.null(d) && nrow(d) > 0L))
    stop("Enrichment status disagrees with results.")
  if (status != "hits") return(list(status = status, hits = NULL))
  fields <- c("source", "term_id", "term_name", "p_value")
  if (!all(fields %in% names(d)) || anyNA(d[fields]) ||
      any(!nzchar(trimws(d$source))) || any(!nzchar(trimws(d$term_id))) ||
      !is.numeric(d$p_value) || any(!is.finite(d$p_value) | d$p_value < 0 | d$p_value > 1))
    stop("Invalid enrichment terms or adjusted p-values.")
  t <- tibble::tibble(Member = member, Source = as.character(d$source),
    Term = as.character(d$term_id), Name = as.character(d$term_name), Adjusted_P = d$p_value)
  t <- t[order(t$Adjusted_P, t$Source, t$Term, t$Name, method = "radix"), ]
  list(status = status, hits = t[!duplicated(t[c("Source", "Term")]), ])
}

# Greedy representative selection uses direct annotation overlap, never
# transitive closure. Only terms in the same GO source can be collapsed.
coherence_dictionary <- function(hits, go_sets, redundancy) {
  key <- paste(hits$Source, hits$Term, sep = "|")
  groups <- split(seq_len(nrow(hits)), key)
  d <- dplyr::bind_rows(lapply(groups, function(ix) {
    first <- ix[which.min(hits$Adjusted_P[ix])]
    tibble::tibble(Key = key[first], Source = hits$Source[first], Term = hits$Term[first],
      Name = hits$Name[first], Support = length(ix), Best_P = hits$Adjusted_P[first])
  }))
  d <- d[order(-d$Support, d$Best_P, d$Key, method = "radix"), ]
  d$Representative <- d$Key
  if (is.null(go_sets)) return(d)
  if (!is.list(go_sets) || is.null(names(go_sets)) || anyDuplicated(names(go_sets)) ||
      anyNA(names(go_sets)) || any(!nzchar(names(go_sets))) ||
      !all(vapply(go_sets, function(x) is.character(x) && length(x) > 0 &&
        !anyNA(x) && all(nzchar(trimws(x))), logical(1))))
    stop("go_sets must be a named list of nonempty character gene sets.")
  for (i in which(startsWith(d$Term, "GO:") & d$Term %in% names(go_sets))) {
    candidates <- which(seq_len(nrow(d)) < i & d$Key == d$Representative &
      d$Source == d$Source[i] & startsWith(d$Term, "GO:") & d$Term %in% names(go_sets))
    a <- go_sets[[d$Term[i]]]
    for (j in candidates) {
      b <- go_sets[[d$Term[j]]]
      if (length(intersect(a, b)) / length(union(a, b)) >= redundancy) {
        d$Representative[i] <- d$Key[j]
        break
      }
    }
  }
  d
}

#' Measure functional coherence of primary paths or conserved programs
#'
#' Compare significant primary basis enrichment terms across ranks within
#' one profile or across cohorts in a conservation result.
#' @param profiles One nmf_profile or a named list of profiles.
#' @param conservation Optional nmf_conservation result for the supplied profiles.
#' @param lineage_threshold Cutoff for recomputing primary paths in one profile.
#' @param go_sets Optional named list of gene ID vectors keyed by GO accession.
#' @param redundancy Minimum annotation Jaccard for same-source GO grouping.
#' @param output_dir Optional new directory for tables and result RDS.
#' @return A list of program summaries, members, pairwise similarities, term
#'   support, original hits, dictionary and settings. Coherence is mean
#'   defined within-program Jaccard. Missing tests and empty unions are undefined.
#' @export
nmf_coherence <- function(profiles, conservation = NULL, lineage_threshold = 0.7,
                          go_sets = NULL, redundancy = 0.8, output_dir = NULL) {
  if (inherits(profiles, "nmf_profile")) profiles <- list(Profile = profiles)
  if (!is.list(profiles) || !length(profiles) || is.null(names(profiles)) ||
      anyNA(names(profiles)) || anyDuplicated(names(profiles)) ||
      any(!nzchar(trimws(names(profiles)))) ||
      !all(vapply(profiles, inherits, logical(1), "nmf_profile")))
    stop("Supply a profile or uniquely named profiles.")
  if (!is.numeric(redundancy) || length(redundancy) != 1L ||
      !is.finite(redundancy) || redundancy <= 0 || redundancy > 1)
    stop("redundancy must be in (0,1].")
  settings <- lapply(profiles, function(p) {
    a <- p$provenance$run_parameters
    list(organism = a$gprofiler_organism, sources = sort(unique(a$gprofiler_sources)),
         correction = a$gprofiler_correction, cutoff = a$gprofiler_cutoff,
         method = a$basis_gene_method)
  })
  if (any(lengths(settings[[1]]) == 0L) || anyNA(unlist(settings[[1]])) ||
      !all(vapply(settings, identical, logical(1), settings[[1]])))
    stop("Missing or incompatible enrichment settings.")
  versions <- vapply(profiles, function(p) {
    v <- p$provenance$gprofiler_version
    if (length(v) == 1L) as.character(v) else NA_character_
  }, character(1))
  if (length(unique(versions[!is.na(versions)])) > 1L)
    stop("Incompatible g:Profiler database versions.")
  m <- coherence_members(profiles, conservation, lineage_threshold)
  m$Member <- seq_len(nrow(m))
  records <- lapply(m$Member, function(i)
    coherence_terms(profiles[[m$Cohort[i]]], m$Rank[i], m$Factor[i], i))
  m$Status <- vapply(records, function(x) x$status, character(1))
  m$Tested <- m$Status %in% c("hits", "empty")
  hits <- dplyr::bind_rows(lapply(records, function(x) x$hits))
  dictionary <- tibble::tibble(Key = character(), Source = character(), Term = character(),
    Name = character(), Support = integer(), Best_P = numeric(), Representative = character())
  if (nrow(hits)) {
    dictionary <- coherence_dictionary(hits, go_sets, redundancy)
    hits$Representative <- dictionary$Representative[
      match(paste(hits$Source, hits$Term, sep = "|"), dictionary$Key)]
  } else {
    hits <- tibble::tibble(Member = integer(), Source = character(), Term = character(),
      Name = character(), Adjusted_P = numeric(), Representative = character())
  }
  sets <- lapply(m$Member, function(i) unique(hits$Representative[hits$Member == i]))
  m$Terms <- ifelse(m$Tested, lengths(sets), NA_integer_)
  pairs <- tibble::tibble(Program = character(), From = integer(), To = integer(),
                          Shared = integer(), Union = integer(), Jaccard = numeric())
  support <- tibble::tibble(Program = character(), Key = character(), Name = character(),
                            Count = integer(), Tested = integer(), Fraction = numeric())
  summaries <- list()
  for (id in unique(m$Program)) {
    ix <- which(m$Program == id)
    n <- sum(m$Tested[ix])
    values <- numeric()
    if (length(ix) > 1L) {
      ij <- utils::combn(ix, 2)
      a <- ij[1, ]
      b <- ij[2, ]
      common <- vapply(seq_along(a), function(j)
        length(intersect(sets[[a[j]]], sets[[b[j]]])), integer(1))
      common[!m$Tested[a] | !m$Tested[b]] <- NA_integer_
      total <- m$Terms[a] + m$Terms[b] - common
      scores <- ifelse(total > 0, common / total, NA_real_)
      values <- scores[is.finite(scores)]
      pairs <- dplyr::bind_rows(pairs, tibble::tibble(Program = id, From = a, To = b,
        Shared = common, Union = total, Jaccard = scores))
    }
    terms <- table(as.character(unlist(sets[ix], use.names = FALSE)))
    label <- NA_character_
    if (length(terms)) {
      counts <- as.integer(terms)
      keys <- names(terms)
      names0 <- dictionary$Name[match(keys, dictionary$Key)]
      ord <- order(-counts, keys, method = "radix")
      support <- dplyr::bind_rows(support, tibble::tibble(Program = id, Key = keys[ord],
        Name = names0[ord], Count = counts[ord], Tested = n, Fraction = counts[ord] / n))
      best <- ord[1]
      if (counts[best] >= 2L && counts[best] > n / 2) {
        family <- sum(dictionary$Representative == keys[best]) > 1L
        label <- paste0(names0[best], if (family) " [GO group]" else "",
                        " (", counts[best], "/", n, " tested)")
      }
    }
    summaries[[length(summaries) + 1L]] <- tibble::tibble(Program = id, Members = length(ix),
      Tested = n, Informative_Pairs = length(values),
      Coherence = if (length(values)) mean(values) else NA_real_, Annotation = label)
  }
  out <- list(programs = dplyr::bind_rows(summaries), members = m, pairs = pairs,
    support = support, hits = hits, dictionary = dictionary,
    settings = list(enrichment = settings[[1]], versions = versions,
      package_version = as.character(utils::packageVersion("NMFprofileR")),
      filtered_sha256 = lapply(profiles, function(p) p$provenance$run_parameters$filtered_sha256),
      lineage_threshold = if (is.null(conservation)) lineage_threshold,
      conservation_threshold = conservation$settings$threshold,
      conservation_settings = conservation$settings,
      redundancy = redundancy, go_sha256 = if (!is.null(go_sets)) run_hash(go_sets)))
  if (!is.null(output_dir)) {
    if (!is.character(output_dir) || length(output_dir) != 1L || is.na(output_dir) ||
        !nzchar(output_dir) || file.exists(output_dir) || !dir.create(output_dir, recursive = TRUE))
      stop("Provide a new output directory.")
    for (part in setdiff(names(out), "settings"))
      readr::write_tsv(out[[part]], file.path(output_dir, paste0(part, ".tsv")))
    saveRDS(out, file.path(output_dir, "coherence.rds"))
  }
  out
}

#' Visualize functional similarity or consensus term support
#'
#' @param x Result of nmf_coherence.
#' @param type Pairwise Jaccard within programs or term support by program.
#' @param top_n Maximum number of terms per program in the support view.
#' @return A ggplot object. Grey tiles represent undefined comparisons.
#' @export
nmf_coherence_plot <- function(x, type = c("similarity", "support"), top_n = 5L) {
  type <- match.arg(type)
  if (type == "support") {
    if (!is.numeric(top_n) || length(top_n) != 1L || !is.finite(top_n) ||
        top_n < 1 || top_n != floor(top_n)) stop("top_n must be a positive integer.")
    d <- x$support
    if (!nrow(d)) stop("No enriched terms to display.")
    d <- d[stats::ave(seq_len(nrow(d)), d$Program, FUN = seq_along) <= top_n, ]
    d$Label <- paste0(d$Name, " [", d$Key, "]")
    return(ggplot2::ggplot(d, ggplot2::aes(.data$Program, .data$Label,
      size = .data$Count, colour = .data$Fraction)) +
      ggplot2::geom_point() +
      ggplot2::scale_colour_gradient(low = "#9DBCCB", high = "#004D51", limits = c(0, 1)) +
      ggplot2::labs(x = NULL, y = NULL, size = "Members", colour = "Support") +
      ggplot2::theme_minimal() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)))
  }
  d <- x$pairs
  if (!nrow(d)) stop("No program contains a pair of members.")
  m <- x$members
  labels <- paste(m$Cohort, paste0("k", m$Rank), m$Factor, sep = " / ")
  tiles <- tibble::tibble(X = labels[c(d$From, d$To)], Y = labels[c(d$To, d$From)],
                           Score = rep(d$Jaccard, 2), Program = rep(d$Program, 2))
  ggplot2::ggplot(tiles, ggplot2::aes(.data$X, .data$Y, fill = .data$Score)) +
    ggplot2::geom_tile() + ggplot2::facet_wrap(~Program, scales = "free") +
    ggplot2::scale_fill_gradient(low = "#F1F8F8", high = "#006C70",
                                  limits = c(0, 1), na.value = "grey75") +
    ggplot2::labs(x = NULL, y = NULL, fill = "Jaccard", caption = "Grey indicates unavailable similarity") +
    ggplot2::theme_minimal() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1))
}
