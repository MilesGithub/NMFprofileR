# Changelog

## NMFprofileR 0.15.0

- Add editable ggplots for rank diagnostics, recovery intervals,
  covariate flags, match selection and pooled validation. Analysis
  defaults are unchanged.

## NMFprofileR 0.14.0

- Freeze matching defaults and add a paired synthetic holdout with
  unequal cohort sizes, independent batch allocation and stratified
  bootstrap F1 contrasts. No changes to production analysis or
  historical results.

## NMFprofileR 0.13.0

- Add opt-in adaptive cross-cohort matching with joint gene-label
  permutations, maximum-score calibration, partial candidate flags and
  auditable settings.
- Screen sample metadata with nmf_confounders and report endpoint flags.
- Compare fixed, adaptive and screened links on identical simulated
  fits. Existing fixed matching and historical results remain unchanged.

## NMFprofileR 0.12.0

- Compare Brunet and Lee across paired synthetic perturbations and
  planted ranks. Track recovery, target sensitivity, activity errors,
  method differences and cross-cohort link precision and recall at
  multiple cutoffs.
- Add vector PDF figures and a dedicated robustness job with archived
  results. Existing benchmark and analysis defaults are unchanged.

## NMFprofileR 0.11.0

- Add nmf_benchmark for seeded offline validation of recovery,
  assignments, stability, persistence, cross-cohort matching and term
  overlap.
- Include paired noise scenarios, a no-shared-program control, runtime
  and retained size metrics, plus a Linux workflow with archived
  results.

## NMFprofileR 0.10.0

- Compare primary enrichment results across ranks and conserved programs
  with nmf_coherence. Report member coverage, pairwise Jaccard scores,
  term support and majority annotations.
- Add optional annotation-based GO reduction, a term dictionary, two
  plot modes and offline exports. Preserve existing analysis defaults.

## NMFprofileR 0.9.0

- Add nmf_conservation for cohort-exclusive complete-linkage matching,
  normalized consensus profiles, gene overlap and recurrence.
- Add optional permutation tests against the largest null program size,
  signed heatmaps and cohort-by-program networks.
- Support active batch directories and per-cohort rank selection. Export
  comparisons, membership, coverage, exclusions, consensus and settings.

## NMFprofileR 0.8.0

- Trace primary paths and secondary relationships between consecutive
  ranks with nmf_lineage and nmf_lineage_plot. Report candidate splits,
  merges, emergence, loss and persistence within uninterrupted rank
  blocks.
- Set lineage_threshold to enable pipeline exports, summary columns,
  provenance and batch verification. Default runs leave tracking
  disabled.

## NMFprofileR 0.7.0

- Replace independent absolute best matches in nmf_stability with
  optimal one-to-one positive Pearson matching. Stability scores change
  definition. The clue package is now required.
- Add full-size bootstrap, recovery rates with Wilson intervals, score
  quantiles, gene Jaccard overlap and sample activity correlations.
- Export individual draws, seeds and fit status. Reject invalid
  subsample sizes and prevent checkpoint reuse after incomplete
  resampling.

## NMFprofileR 0.6.0

- Add L1 basis normalization, continuous factor activity, ambiguity
  metrics, per-rank activity exports and checkpoint validation.
- Add optional normalized primary gene assignment and on-demand ranked,
  overlapping gene sets with loading, share and entropy specificity.
- Add activity and gene plots. Preserve legacy assignments by default.

## NMFprofileR 0.5.2

- Reuse compatible sequential survey fits by default. Added refit and
  direct modes, reuse of stability references, and in-memory global
  plotting.
- Track input and filtered matrix fingerprints, filter contents,
  preprocessing, enrichment, stability and plotting options, software
  versions and fit origins.
- Batch resumption validates completion and file checksums. Older output
  trees remain intact. Batch_Runs.tsv identifies the current generation.
- Detect cohort directory collisions before fitting and report partial
  failures.

## NMFprofileR 0.5.1

- Sample labels follow unique sample IDs through consensus silhouettes,
  UMAP and coefficient-ordered factor heatmaps. Missing or duplicate
  sample names and missing gene filter files now fail early.
- Gene-based g:Profiler cache hits use the current factor label. Skipped
  factors no longer shift the names of subsequent Manhattan plots.
- Query outcomes are recorded in `enrichment$status` and in
  `Summaries/Enrichment_Status.tsv`. Unavailable tests have missing
  counts. The pooled query is skipped when its genes equal the
  background.
- NMF fitting, raw dominant-factor assignments and selection thresholds
  are unchanged. Regenerate plots and summaries in a fresh output path.

## NMFprofileR 0.5.0

### New features

- [`align_factors()`](https://milesgithub.github.io/NMFprofileR/reference/align_factors.md)
  matches NMF factors across runs (cohorts, ranks, resamples) by
  basis-loading correlation to a reference run, returning the full
  correlation table plus a one-to-one matching (`greedy` by default;
  `hungarian` via
  [`clue::solve_LSAP()`](https://rdrr.io/pkg/clue/man/solve_LSAP.html)
  when the `clue` package is installed).
- [`nmf_project()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_project.md)
  scores new samples against an existing factorization by solving for
  their coefficients with the basis matrix held fixed (non-negative
  multiplicative updates), returning per-sample factor scores and
  assignments.
- [`nmf_stability()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_stability.md)
  assesses factor reproducibility by refitting on subsamples of the
  samples and reporting each factor’s mean best-match correlation to the
  full-data fit. `NMFprofileR(stability_nboot = N)` runs it per rank
  (opt-in, off by default), adding a `Stability` column to the
  consolidated summary and a `$stability` element to the result.
- `basis_gene_method` selects how genes are assigned to factors for the
  primary output: `"argmax"` (the default, unchanged) or `"specificity"`
  (Kim-Park markers).

## NMFprofileR 0.4.0

### New features

- [`run_nmf_batch()`](https://milesgithub.github.io/NMFprofileR/reference/run_nmf_batch.md)
  runs
  [`NMFprofileR()`](https://milesgithub.github.io/NMFprofileR/reference/NMFprofileR.md)
  over a named list of cohorts, writing each to its own subdirectory and
  returning a single consolidated per-factor summary tagged by cohort
  `Run_ID`. It is resilient (`on_error = "continue"`), resumable
  (`skip_existing` reloads finished cohorts from disk), and writes a
  `Batch_Consolidated_Summary.tsv`.
- Opt-in parallel NMF: `nmf_parallel = TRUE` (with optional `nmf_cores`)
  spreads the consensus runs across a local cluster. The cluster loads
  NMF on each worker, so it works when called from inside a package, and
  for a fixed `nmf_seed` it returns the same factorization as the
  sequential path. The default remains sequential.
- g:Profiler hardening: an oversized-query guard (`max_query_size`),
  automatic retry with backoff on transient network failures, and an
  optional on-disk result cache (`enrichment_cache`) keyed by query hash
  so re-runs and batches skip the network.

### Infrastructure

- New “Batch analysis across many cohorts” vignette.

## NMFprofileR 0.3.0

### Breaking changes

- `emit_marker_genes` now defaults to `FALSE` (previously `TRUE`).
  Specificity marker genes and their enrichment are now opt-in, halving
  the g:Profiler network work of a default run. Set
  `emit_marker_genes = TRUE` to restore the previous behaviour. The
  return value still always carries the `marker_genes` and
  `enrichment$markers` elements (empty when markers are off).

### New features

- Themeable plots:
  [`NMFprofileR()`](https://milesgithub.github.io/NMFprofileR/reference/NMFprofileR.md)
  gains `custom_theme` (a `ggplot2` theme applied to the ggplot-based
  plots) and `factor_palette` (a colour vector for factors), so figures
  can match a project’s house style without editing the package.
- `umap_n_neighbors` parametrizes the sample-coefficient UMAP. The
  embedding is drawn whenever the cohort has more samples than this
  value, and the neighbour count is capped at `n_samples - 1`, so
  smaller cohorts now get a UMAP too.
- Self-describing outputs: an optional `run_id` is stamped as a leading
  `Run_ID` column in the consolidated summary and recorded in the
  manifest; the whole `nmf_profile` result is saved as a single
  `<prefix>_nmf_profile.rds` bundle; and a `Summaries/manifest.tsv`
  lists every file a run produced with its type.
- Failed ranks are reported: the result gains a `failures` data frame
  (rank and reason) and [`print()`](https://rdrr.io/r/base/print.html)
  lists any failed ranks, instead of ranks silently vanishing from the
  output.

## NMFprofileR 0.2.0

### New features

- The pipeline is now available as composable, exported stages that
  return results in memory:
  [`nmf_preprocess()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_preprocess.md),
  [`nmf_fit()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_fit.md),
  [`nmf_basis_genes()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_basis_genes.md),
  [`nmf_marker_genes()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_marker_genes.md),
  [`nmf_sample_assignments()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_sample_assignments.md),
  [`nmf_enrichment()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_enrichment.md),
  and
  [`nmf_rank_diagnostics()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_rank_diagnostics.md).
  [`NMFprofileR()`](https://milesgithub.github.io/NMFprofileR/reference/NMFprofileR.md)
  orchestrates them.
- [`NMFprofileR()`](https://milesgithub.github.io/NMFprofileR/reference/NMFprofileR.md)
  returns an S3 `nmf_profile` object (with
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) methods) carrying
  the fitted objects, gene assignments, and enrichment tables in memory,
  not just file paths.
- `write_files = FALSE` runs the pipeline entirely in memory, creating
  no files.
- Up-front input validation with actionable errors, plus explicit
  duplicate gene-symbol handling via `on_duplicate_genes` (default
  `"collapse_max"`).
- Factor-specific marker genes
  ([`NMF::extractFeatures`](https://rdrr.io/pkg/NMF/man/scores.html),
  Kim-Park specificity) are emitted alongside the argmax basis-gene
  assignment (`emit_marker_genes`, default `TRUE`).
- `variance_scale` selects raw- or log-scale variance for
  highly-variable-gene selection (default `"raw"`, preserving previous
  behaviour).
- Reproducibility hardening: each run records a manifest, the g:Profiler
  database version, and session information; the UMAP embedding is
  seeded.

### Bug fixes and consistency

- The global expression heatmap now groups genes by the same assignment
  used for the exported basis-gene table (previously the figure and
  table could disagree).
- Cleared ggplot2 (\>= 3.4) `linewidth` deprecation warnings.
- `capture_plot()` no longer leaks a graphics device if a plot
  expression fails.
- Clear error (instead of an opaque NMF crash) when fewer than two genes
  survive filtering.

### Infrastructure

- Added a testthat (edition 3) test suite, modernized the R-CMD-check
  workflow (r-lib/actions matrix), and added a test-coverage workflow.

## NMFprofileR 0.1.0

- Initial version.
