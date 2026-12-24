# Package index

## Diagnostic figures

- [`nmf_rank_plot()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_rank_plot.md)
  : Visualize rank diagnostics
- [`nmf_stability_plot()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_stability_plot.md)
  : Show recovery and uncertainty for each factor
- [`nmf_confounder_plot()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_confounder_plot.md)
  : Review covariate associations
- [`nmf_match_plot()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_match_plot.md)
  : Compare loading similarity with assignment overlap
- [`nmf_validation_plot()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_validation_plot.md)
  : Display pooled synthetic holdout performance

## Pipeline

The end-to-end orchestrator and batch driver.

- [`NMFprofileR()`](https://milesgithub.github.io/NMFprofileR/reference/NMFprofileR.md)
  : Perform a Full Multi-Rank NMF and Functional Enrichment Analysis
- [`run_nmf_batch()`](https://milesgithub.github.io/NMFprofileR/reference/run_nmf_batch.md)
  : Run NMFprofileR over many cohorts and consolidate the results

## Composable stages

Individual, in-memory pipeline steps.

- [`nmf_preprocess()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_preprocess.md)
  : Preprocess an expression matrix for NMF
- [`nmf_fit()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_fit.md)
  : Fit consensus NMF at a single rank
- [`nmf_basis_genes()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_basis_genes.md)
  : Assign genes to their dominant NMF factor
- [`nmf_marker_genes()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_marker_genes.md)
  : Extract factor-specific marker genes by specificity score
- [`nmf_sample_assignments()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_sample_assignments.md)
  : Assign samples to their dominant NMF factor with silhouette widths
- [`nmf_enrichment()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_enrichment.md)
  : Run g:Profiler enrichment on NMF factor gene sets
- [`nmf_rank_diagnostics()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_rank_diagnostics.md)
  : Tidy NMF rank-selection diagnostics

## Factor activity and gene assignment

Normalize factors, quantify sample activity, rank genes and visualize
results.

- [`nmf_normalize()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_normalize.md)
  : Normalize NMF factors and measure activity
- [`nmf_activity()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_activity.md)
  : Quantify normalized sample activity
- [`nmf_gene_scores()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_gene_scores.md)
  : Rank genes by normalized factor loading
- [`nmf_activity_plot()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_activity_plot.md)
  : Plot sample activity or gene specificity

## Multi-rank relationships

- [`nmf_lineage()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_lineage.md)
  : Trace factor relationships across consecutive NMF ranks
- [`nmf_lineage_plot()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_lineage_plot.md)
  : Plot primary paths and secondary links across ranks

## Cross-cohort conservation

- [`nmf_conservation()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_conservation.md)
  : Compare factor programs across cohorts
- [`nmf_confounders()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_confounders.md)
  : Screen factor activity for associations with sample covariates
- [`nmf_conservation_plot()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_conservation_plot.md)
  : Plot cross-cohort similarity or a program network

## Functional coherence

- [`nmf_coherence()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_coherence.md)
  : Measure functional coherence of primary paths or conserved programs
- [`nmf_coherence_plot()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_coherence_plot.md)
  : Visualize functional similarity or consensus term support

## Synthetic validation

- [`nmf_benchmark()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_benchmark.md)
  : Benchmark factor recovery and interpretation on synthetic cohorts
- [`nmf_robustness()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_robustness.md)
  : Stress-test NMF on paired synthetic cohorts
- [`nmf_robustness_plot()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_robustness_plot.md)
  : Plot recovery or link sensitivity in a robustness experiment

## Cross-run and validation

Compare, project, and assess the stability of factors.

- [`align_factors()`](https://milesgithub.github.io/NMFprofileR/reference/align_factors.md)
  : Align NMF factors across runs by basis-loading correlation
- [`nmf_project()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_project.md)
  : Project new samples onto learned NMF factors
- [`nmf_stability()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_stability.md)
  : Assess NMF factor stability by resampling

## Result object

The nmf_profile S3 object.

- [`print(`*`<nmf_profile>`*`)`](https://milesgithub.github.io/NMFprofileR/reference/print.nmf_profile.md)
  : Print an NMFprofileR result
- [`summary(`*`<nmf_profile>`*`)`](https://milesgithub.github.io/NMFprofileR/reference/summary.nmf_profile.md)
  : Summarize an NMFprofileR result

## Data

- [`example_expression_data`](https://milesgithub.github.io/NMFprofileR/reference/example_expression_data.md)
  : Example Expression Data for NMFprofileR
