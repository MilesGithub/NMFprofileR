# Ordered hashes: sample order, row names and parameter values are significant.
# The unordered enrichment cache key is deliberately separate.
run_hash <- function(x) digest::digest(x, algo = "sha256", serializeVersion = 2)

filter_hash <- function(path) {
  if (is.null(path) || identical(path, "")) return(NULL)
  if (!file.exists(path)) stop("Gene filter file does not exist: ", path, call. = FALSE)
  digest::digest(file = path, algo = "sha256")
}

run_versions <- function() {
  packages <- c("clue", "NMFprofileR", "NMF", "gprofiler2", "cluster", "uwot", "ComplexHeatmap")
  versions <- vapply(packages, function(pkg) as.character(utils::packageVersion(pkg)),
                     character(1))
  c(R = R.version.string, platform = R.version$platform, versions)
}

batch_key <- function(x, id, options) {
  run_hash(list(schema = 1L, id = id, input = run_hash(x), options = options,
                filter = filter_hash(options$gene_list_filter_file),
                versions = run_versions(), rng = RNGkind()))
}

# Check identity before accepting a survey fit, including order on both axes.
survey_candidate <- function(survey, k, x) {
  tryCatch({
    fit <- survey$fit[[as.character(k)]]
    if (is.null(fit)) return(NULL)
    w <- NMF::basis(fit)
    h <- NMF::coef(fit)
    if (ncol(w) != k || nrow(h) != k ||
        !identical(rownames(w), rownames(x)) ||
        !identical(colnames(h), colnames(x))) return(NULL)
    fit
  }, error = function(e) NULL)
}

# Digest the files listed by a finished run, including the manifest itself.
# Reading checksums avoids deserializing every NMF model on a resume.
output_hashes <- function(root) {
  manifest <- file.path(root, "Summaries", "manifest.tsv")
  listed <- utils::read.delim(manifest, stringsAsFactors = FALSE, colClasses = "character")
  rel <- c("Summaries/manifest.tsv", listed$file)
  paths <- file.path(root, rel)
  if (!all(file.exists(paths)) || anyDuplicated(rel)) stop("Incomplete output manifest")
  stats::setNames(unname(tools::md5sum(paths)), rel)
}

valid_rank_rows <- function(df, id, ranks) {
  if (!is.data.frame(df) || !all(c("Rank", "Run_ID", "Factor") %in% names(df)) ||
      !nrow(df) || anyNA(df[c("Rank", "Run_ID", "Factor")]) || !all(df$Run_ID == id) ||
      !setequal(df$Rank, ranks) || anyDuplicated(df[c("Rank", "Factor")])) return(FALSE)
  all(vapply(ranks, function(k) {
    setequal(as.character(df$Factor[df$Rank == k]), paste0("Factor_", seq_len(k)))
  }, logical(1)))
}

read_checkpoint <- function(path, key, id) {
  if (!file.exists(path)) return(NULL)
  tryCatch({
    saved <- readRDS(path)
    if (!identical(saved$key, key) ||
        !valid_rank_rows(saved$summary, id, saved$ranks) ||
        !identical(saved$hashes, output_hashes(saved$root))) return(NULL)
    saved
  }, error = function(e) NULL)
}

write_checkpoint <- function(path, key, id, result) {
  root <- result$output_dirs$main
  ranks <- result$provenance$run_parameters$nmf_rank
  summary <- result$consolidated_summary_df
  status <- result$enrichment$status
  if (is.null(root) || !length(ranks) || !valid_rank_rows(summary, id, ranks) ||
      !is.data.frame(status) || !nrow(status) ||
      any(status$Status %in% c("failed", "invalid", "no_result")) ||
      !isTRUE(result$provenance$output_complete)) return(FALSE)
  hashes <- output_hashes(root)
  required <- c("Summaries/Consolidated_Summary.tsv", "Summaries/Enrichment_Status.tsv",
                paste0("Sample_Assignments/Activity_Rank_k", ranks, ".tsv"),
                paste0("Sample_Assignments/Activity_Summary_Rank_k", ranks, ".tsv"),
                basename(result$provenance$files$profile_bundle),
                paste0("NMF_Core_Objects/NMF_Result_Object_Rank_k", ranks, ".rds"))
  if (isTRUE(result$provenance$run_parameters$stability_nboot > 0))
    required <- c(required, paste0("Summaries/Stability_Draws_Rank_k", ranks, ".tsv"))
  if (!is.null(result$provenance$run_parameters$lineage_threshold))
    required <- c(required, "Plots/Factor_Lineage.pdf",
      paste0("Summaries/Lineage_", c("nodes", "edges", "paths", "comparisons"), ".tsv"))
  if (anyNA(hashes) || !all(required %in% names(hashes))) return(FALSE)
  tmp <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(list(key = key, ranks = ranks, summary = summary,
               root = normalizePath(root, winslash = "/"), hashes = hashes), tmp)
  if (!file.rename(tmp, path)) stop("Could not publish batch checkpoint")
  TRUE
}
