diagnostic_theme <- function() {
  ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 16, colour = "#173352"),
      plot.subtitle = ggplot2::element_text(colour = "#426078", margin = ggplot2::margin(b = 12)),
      plot.caption = ggplot2::element_text(hjust = 0, colour = "#426078"),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "#E4EBEF"),
      strip.text = ggplot2::element_text(face = "bold", colour = "#173352"),
      axis.title = ggplot2::element_text(colour = "#173352"),
      legend.position = "bottom", plot.margin = ggplot2::margin(14, 18, 12, 14))
}

check_plot_table <- function(d, fields) {
  if (!is.data.frame(d) || !nrow(d) || !all(fields %in% names(d)))
    stop("Expected nonempty results containing ", paste(fields, collapse = ", "), ".")
}

#' Visualize rank diagnostics
#' @param x Profile, rank metrics table or long output of nmf_rank_diagnostics.
#' @param metrics Metric names for a profile or wide table. Long tables use all rows.
#' @return An editable ggplot. Panels have independent vertical scales.
#' @export
nmf_rank_plot <- function(x, metrics = c("cophenetic", "dispersion", "silhouette")) {
  d <- if (is.data.frame(x) && all(c("rank", "metric", "value") %in% names(x)))
    x else nmf_rank_diagnostics(x, metrics)
  check_plot_table(d, c("rank", "metric", "value"))
  if (anyDuplicated(d[c("rank", "metric")]) || any(!is.finite(d$rank)) ||
      !any(is.finite(d$value))) stop("Check ranks and metric values.")
  d <- d[order(d$metric, d$rank), ]
  d$previous <- c(NA, d$value[-nrow(d)])
  adjacent <- c(FALSE, diff(d$rank) == 1 & as.character(d$metric[-1]) == as.character(d$metric[-nrow(d)]))
  seg <- d[adjacent & is.finite(d$value) & is.finite(d$previous), ]
  ggplot2::ggplot(d, ggplot2::aes(.data$rank, .data$value)) +
    ggplot2::geom_segment(data = seg, ggplot2::aes(xend = .data$rank - 1,
      yend = .data$previous), colour = "#519994") +
    ggplot2::geom_point(size = 2.6, colour = "#006B69", na.rm = TRUE) +
    ggplot2::facet_wrap(~metric, scales = "free_y", ncol = 1) +
    ggplot2::scale_x_continuous(breaks = sort(unique(d$rank))) +
    ggplot2::labs(title = "Rank diagnostics", x = "NMF rank", y = NULL,
      subtitle = "Each panel uses its own scale. Gaps indicate unobserved values.") +
    diagnostic_theme()
}

#' Show recovery and uncertainty for each factor
#' @param x Stability summary, detailed nmf_stability result or profile with stability.
#' @return A ggplot with conditional Wilson intervals and successful refit counts.
#' @export
nmf_stability_plot <- function(x) {
  d <- if (inherits(x, "nmf_profile")) dplyr::bind_rows(x$stability) else
    if (is.data.frame(x)) x else x$summary
  check_plot_table(d, c("Factor", "Recovery", "Recovery_Lower95", "Recovery_Upper95",
                        "Recovered", "Valid_Refits", "Failed_Refits"))
  label <- if ("Rank" %in% names(d)) paste0("k=", d$Rank, " / ", d$Factor) else d$Factor
  if (anyDuplicated(label)) stop("Factor labels must be unique within rank.")
  d$Row <- factor(label, levels = rev(label))
  d$Count <- sprintf("%d / %d   (%d)", d$Recovered, d$Valid_Refits, d$Failed_Refits)
  ok <- d[is.finite(d$Recovery), ]
  ggplot2::ggplot(d, ggplot2::aes(y = .data$Row)) +
    ggplot2::geom_segment(data = ok, ggplot2::aes(x = .data$Recovery_Lower95,
      xend = .data$Recovery_Upper95, yend = .data$Row), colour = "#448C91", linewidth = 1) +
    ggplot2::geom_point(data = ok, ggplot2::aes(x = .data$Recovery), size = 3, colour = "#073C59") +
    ggplot2::geom_text(ggplot2::aes(x = 1.16, label = .data$Count), size = 3.4) +
    ggplot2::scale_x_continuous(limits = c(0, 1.32), breaks = (0:4)/4) +
    ggplot2::labs(title = "Factor recovery", subtitle = "Counts show recovered / valid refits (failed refits)",
      x = "Recovery probability", y = NULL,
      caption = "95% Wilson intervals condition on the reference and valid refits. Empty rows have no estimate.") +
    diagnostic_theme()
}

#' Review covariate associations
#' @param x Output of nmf_confounders or nmf_conservation with metadata.
#' @return A ggplot with signed Spearman correlations or unsigned eta. Flags are descriptive.
#' @export
nmf_confounder_plot <- function(x) {
  d <- if (is.data.frame(x)) x else x$confounders
  check_plot_table(d, c("Factor", "Covariate", "Method", "Effect", "Flag"))
  row <- if ("Cohort" %in% names(d)) paste(d$Cohort, d$Factor, sep = " / ") else d$Factor
  d$Row <- factor(row, levels = rev(unique(row)))
  d$Column <- paste0(d$Covariate, "\n", ifelse(d$Method == "eta", "eta", "Spearman"))
  d$Label <- ifelse(is.finite(d$Effect), sprintf("%.2f", d$Effect), "NA")
  ggplot2::ggplot(d, ggplot2::aes(.data$Column, .data$Row)) +
    ggplot2::geom_tile(ggplot2::aes(fill = .data$Effect), colour = "white") +
    ggplot2::geom_tile(data = d[which(d$Flag), ], fill = NA, colour = "#142D43", linewidth = 1) +
    ggplot2::geom_text(ggplot2::aes(label = .data$Label,
      colour = ifelse(abs(.data$Effect) > .65 & is.finite(.data$Effect), "white", "#142D43"))) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_fill_gradient2(low = "#A33D15", mid = "#FAFCFB", high = "#00636B",
      limits = c(-1, 1), na.value = "#DFE5EB") +
    ggplot2::labs(title = "Covariate associations", subtitle = "Outlined cells are flagged for review. Grey cells are unavailable.",
      x = NULL, y = NULL, fill = "Effect", caption = "Eta is unsigned. Association alone does not establish a cause.") +
    diagnostic_theme()
}

#' Compare loading similarity with assignment overlap
#' @param x Result of nmf_conservation.
#' @return A ggplot distinguishing selected pairs from other comparisons.
#' @export
nmf_match_plot <- function(x) {
  d <- x$comparisons
  check_plot_table(d, c("Correlation", "Gene_Jaccard", "Same_Program"))
  d$Decision <- ifelse(d$Same_Program, "Selected", "Other")
  if ("Flag" %in% names(d)) {
    d$Decision[d$Same_Program & is.na(d$Flag)] <- "Unknown screen"
    d$Decision[which(d$Same_Program & d$Flag)] <- "Flagged"
  }
  keep <- is.finite(d$Gene_Jaccard) & is.finite(d$Correlation)
  z <- d[keep, ]
  z <- z[order(z$Same_Program), ]
  ggplot2::ggplot(z, ggplot2::aes(.data$Correlation, .data$Gene_Jaccard)) +
    ggplot2::geom_vline(xintercept = x$settings$threshold, linetype = 2, colour = "#556B7A") +
    ggplot2::geom_point(ggplot2::aes(colour = .data$Decision, shape = .data$Decision), size = 2.6, alpha = .85) +
    ggplot2::scale_colour_manual(values = c(Other = "#899DAC", Selected = "#006B69",
      Flagged = "#B94411", "Unknown screen" = "#704B95")) +
    ggplot2::scale_shape_manual(values = c(Other = 1, Selected = 16, Flagged = 17, "Unknown screen" = 4)) +
    ggplot2::coord_cartesian(xlim = c(-1, 1), ylim = c(0, 1)) +
    ggplot2::labs(title = "Cross-cohort factor matches",
      subtitle = sprintf("Dashed line marks the correlation floor (%.2f). Selection follows the fitted rule.", x$settings$threshold),
      x = "Pearson correlation of loadings", y = "Gene membership Jaccard", colour = NULL, shape = NULL,
      caption = sprintf("%d of %d pairs shown. Flags annotate selected links without removing them.", sum(keep), nrow(d))) +
    diagnostic_theme()
}

#' Display pooled synthetic holdout performance
#' @param x Pooled table from pooled.csv or a list containing pooled.
#' @return A ggplot of recall, precision and F1 with one row per matching rule.
#' @export
nmf_validation_plot <- function(x) {
  d <- if (is.data.frame(x)) x else x$pooled
  check_plot_table(d, c("Rule", "Recall", "Precision", "F1"))
  labels <- c(fixed7 = "Fixed 0.7", fixed5 = "Fixed 0.5", adaptive = "Adaptive",
              fixed7_screen = "Fixed 0.7 + screen", fixed5_screen = "Fixed 0.5 + screen",
              screened = "Adaptive + screen")
  if (anyDuplicated(d$Rule) || !all(d$Rule %in% names(labels))) stop("Invalid holdout rules.")
  d$Rule <- factor(labels[as.character(d$Rule)], levels = rev(unname(labels)))
  values <- c("Recall", "Precision", "F1")
  z <- dplyr::bind_rows(lapply(values, function(m)
    data.frame(Rule = d$Rule, Metric = m, Score = d[[m]])))
  z$Metric <- factor(z$Metric, levels = values)
  z$Label <- ifelse(is.finite(z$Score), sprintf("%.3f", z$Score), "NA")
  ggplot2::ggplot(z, ggplot2::aes(y = .data$Rule)) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$Score, yend = .data$Rule),
                          colour = "#C5DDDF", linewidth = 2, na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(x = .data$Score, colour = .data$Metric), size = 3, na.rm = TRUE) +
    ggplot2::geom_text(ggplot2::aes(x = 1.24, label = .data$Label), size = 3) +
    ggplot2::scale_x_continuous(limits = c(0, 1.45), breaks = c(0, .5, 1)) +
    ggplot2::scale_colour_manual(values = c(Recall = "#176497", Precision = "#006B69", F1 = "#A33D15"),
                                 guide = "none") +
    ggplot2::facet_wrap(~Metric, nrow = 1) +
    ggplot2::labs(title = "Synthetic holdout performance", x = NULL, y = NULL,
      subtitle = "Screened rules withhold links associated with batch after matching.",
      caption = "Pooled estimates include both solvers. See paired contrasts for uncertainty.") +
    diagnostic_theme()
}
