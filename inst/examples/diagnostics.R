# Run from the folder containing pooled.csv. Pages 1-4 use example inputs.
library(NMFprofileR)
ranks <- data.frame(rank = 2:9,
  cophenetic = c(.82,.89,.96,.91,.87,.82,.83,.79),
  dispersion = c(.64,.72,.85,.81,.82,.77,.72,.68),
  silhouette = c(.48,.53,.67,.65,NA,.51,.53,.49))
set.seed(47)
draws <- do.call(rbind, lapply(1:6, function(i) {
  score <- pmin(1, pmax(0, rnorm(50, .99 - .046 * i, .09)))
  if (i == 5) score[1:6] <- NA
  data.frame(Factor = paste0("Factor_", i), Score = score,
    Status = ifelse(is.na(score), "failed", "matched"),
    Gene_Jaccard = NA_real_, Activity_Rho = NA_real_)
}))
stab <- NMFprofileR:::summarize_stability(draws, .8)
h <- matrix(rexp(240), 6)
colnames(h) <- paste0("s", 1:40)
batch <- rep(c("A", "B"), each = 20)
h[1, batch == "A"] <- h[1, batch == "A"] + 7
z <- nmf_normalize(diag(6), h)
meta <- data.frame(Batch = batch, Depth = h[2, ], Quality = -h[4, ],
                   Site = rep(letters[1:4], 10), Constant = 1, row.names = colnames(h))
screen <- nmf_confounders(z, meta)
w <- matrix(rexp(720), 120, 6, dimnames = list(paste0("g", 1:120), NULL))
cohorts <- lapply(c(0, .35, .65, 1.2), function(a) w + a * matrix(rexp(720), 120))
names(cohorts) <- LETTERS[1:4]
matches <- nmf_conservation(cohorts, matching = "adaptive", seed = 19)
panels <- list(nmf_rank_plot(ranks), nmf_stability_plot(stab),
               nmf_confounder_plot(screen), nmf_match_plot(matches))
pdf("diagnostics.pdf", width = 10, height = 5.8, useDingbats = FALSE)
for (p in panels) print(p + ggplot2::labs(tag = "Illustrative example") +
  ggplot2::theme(plot.tag = ggplot2::element_text(size = 9, colour = "#426078"),
                 plot.tag.position = "topright"))
print(nmf_validation_plot(read.csv("pooled.csv")))
dev.off()
