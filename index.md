# NMFprofileR

[![R-CMD-check](https://github.com/MilesGithub/NMFprofileR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/MilesGithub/NMFprofileR/actions/workflows/R-CMD-check.yaml)  
[![License:
MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://milesgithub.github.io/NMFprofileR/LICENSE)

------------------------------------------------------------------------

## Overview

**NMFprofileR** is an R package for comprehensive multi-rank
Non-negative Matrix Factorization (NMF) analysis of transcriptomic data.
It provides automated rank estimation, factor-specific gene assignment,
gene set enrichment analysis, and publication-quality plots for
consolidated summary and consensus maps.

------------------------------------------------------------------------

## Adaptive matching and confounder review in 0.13.0

Fixed matching at 0.7 remains the default. Use the same saved fits for
an exploratory sensitivity analysis. Each metadata frame needs sample
IDs as row names. Use factors for categorical batch codes.

``` r

profiles <- list(A = profile_a, B = profile_b)
meta <- list(A = metadata_a, B = metadata_b)
fixed <- nmf_conservation(profiles, ranks = 3)
adaptive <- nmf_conservation(profiles, ranks = 3, matching = "adaptive",
                             metadata = meta, nperm = 999, seed = 42)
subset(adaptive$comparisons, Same_Program)
adaptive$confounders
nmf_confounders(profile_a$fits[["3"]], metadata_a)
```

**Adaptive rule.** Weight signed Pearson correlation by 0.75 and
exclusive gene-set Jaccard by 0.25. Empty unions contribute zero
overlap. Shuffle shared gene labels jointly for loadings and memberships
within each cohort except the first. Record the maximum score over all
cross-cohort pairs on each draw. Pair_P_Max is (1 + number of maxima at
least as large as the observed score) / (1 + nperm), with numerical ties
counted against a match. This estimates a tail probability under a
global gene-exchangeability null. The effective score cutoff changes
with the cohort collection. By default require Pair_P_Max at most 0.05
and correlation at least 0.4. Complete linkage uses only eligible edges
and enforces one factor per cohort. Partial_Candidate identifies
selected links below the legacy 0.7 cutoff. This flag alone cannot
establish partial biological conservation.

The adaptive default uses 199 permutations. Increase this for more
precise tail estimates. Program P_Max is unavailable in adaptive mode.
Correlated genes, shared nuisance effects and repeated tuning can
undermine null calibration. Treat weights, cutoffs and covariate flags
as exploratory.

**Review flags.** Relative activity is compared with each covariate by
Spearman correlation for numeric columns and correlation ratio eta for
categorical columns. Absolute effects of at least 0.7 flag the factor.
Fewer than four complete samples, constant variables or singleton groups
yield unknown effects. A positive flag at either endpoint flags the
link. With no positive flag, any unknown effect keeps the link status
unknown. No adjustment is applied. Biological variation may track the
same covariate.

**Paired benchmark.** Set adaptive_nperm = 199 in nmf_robustness to add
adaptive, adaptive_summary and fixed_screened tables. Both sensitivity
analyses keep only unflagged links with complete diagnostics, without
rematching. It uses the same categorical batch proxy in every scenario.
The proxy is associated with program 1 even when no technical signal was
added. Compare TP and FP against the fixed rules in links and
fixed_screened. Flagged, Unknown and Partial counts refer to the
original adaptive links for both rows.

## Paired robustness experiments in 0.12.0

``` r

x <- nmf_robustness(output_dir = "robustness-results")
x$summary
x$differences
x$link_summary
nmf_robustness_plot(x)
nmf_robustness_plot(x, "thresholds")
```

The default experiment fits two methods at planted ranks 3 and 5 with 48
samples per cohort, five independent cohort pairs per rank, ten
scenarios and two starts per fit. The same matrices and fit seeds are
used for both methods. Each rank and replicate reuses random draws
across scenarios. There are 400 fits. The link cutoff sweep reuses those
fits. For a quick run set ranks = 3, replicates = 2 and scenarios =
c(“baseline”, “weak”). Use nmf_benchmark separately to study
misspecified ranks.

| Scenario | Change from baseline |
|----|----|
| baseline | Rank k, 2k disjoint 12-gene blocks, k-1 shared programs |
| overlap | Add 75% of the next block to each program before jitter |
| correlated | Replace activity 2 by 90% activity 1 plus 10% activity 2 |
| weak | Multiply activity 1 by 0.15 |
| rare | Retain activity 1 in a random 10% of samples, rounded |
| noise | Increase exponential noise multiplier from 0.25 to 3 |
| batch | Add six times mean signal to every fourth gene in a sample subset associated with program 1 |
| drift | Replace four of twelve markers per shared program in cohort B |
| combined | Apply all seven stressors together |
| null | No shared programs, otherwise baseline generation |

As in the original benchmark, loadings have a 0.035 background and
uniform multiplicative jitter from 0.75 to 1.25 before L1 normalization.
Independent unit-rate exponential activities receive rotating two-unit
boosts. Noise is scaled by mean pre-batch signal. The batch subset
combines samples boosted for program 1 and every fourth sample. Both
cohorts share this technical effect. The combined case applies
correlation before attenuation and rarity. Ranks change the number of
genes as well as the true dimension.

Recovery uses one-to-one positive Pearson matching to the planted basis
at the chosen truth cutoff. Target tracks program 1 separately.
Activity_MAE compares true and matched relative activities before
thresholding, with unmatched estimates set to zero. Error is relative
Frobenius error. The link analysis uses complete linkage across cohorts.
A predicted pair counts as correct only if both factors recover the same
planted identity. Recall is undefined under the null and precision is
undefined without predictions.

Each complete replicate contributes one pair average. Delta is Brunet
minus Lee recovery on complete matched replicates. Standard errors are
sample SD divided by the square root of the reported metric count. Five
replicates are exploratory. Scores across cutoffs and scenarios are
paired, so pooling those cells as independent observations would
overstate precision. The workflow archives tables, the RDS bundle and
two vector PDF figures.

## Synthetic validation in 0.11.0

Run a small, offline experiment with known truth. A second run with no
shared programs measures spurious cross-cohort links.

``` r

b <- nmf_benchmark(samples = c(24, 48), noise = c(0.1, 1.5),
                   replicates = 2, nrun = 2, nboot = 3, shared = 2,
                   output_dir = "benchmark")
b$summary
b$calibration
b$programs
control <- nmf_benchmark(shared = 0, nboot = 0)
```

Each cohort has three true programs and 72 genes in six disjoint blocks.
An active block has baseline loading 1.035 versus 0.035 elsewhere,
multiplied by uniform jitter from 0.75 to 1.25 and normalized to unit
column sum. Unit-rate exponential activities receive a rotating two-unit
boost. Independent exponential noise is multiplied by the specified
noise level and mean signal. Noise comparisons reuse latent data and
starting seeds. The cohorts share the first specified blocks and have
distinct remaining blocks. The default is a small diagnostic run. Larger
studies should increase independent replicates, starts and refits and
vary the cutoff.

- **Recovery.** Fit Brunet NMF at ranks 2, 3 and 4. Match to truth by
  maximum total positive Pearson correlation, scoring unmatched truth
  factors zero. Recovery divides qualifying matches by three. Precision
  divides them by fitted rank. Relative_Error is relative Frobenius
  error.
- **Assignment baseline.** Compare raw W and H argmax with L1-normalized
  loadings and adjusted activities on the same fit. Both use the same
  positive matches before thresholding. Unmatched winners are incorrect.
  Gene accuracy covers the 36 active genes. Sample accuracy uses the
  largest true activity. Ties use the first index.
- **Diagnostics.** Inspect truth recovery within stability and
  persistence bins. These scores are descriptive, not calibrated
  probabilities. Subsampling retains 80% of samples. Missing ranks
  disable persistence. Inspect Valid_Refits and failed attempts before
  interpreting averages.
- **Recurrence.** At rank three, count a link as correct only if both
  factors recover the same planted program at the cutoff. Missing pairs
  remain explicit. Precision without predictions and recall without
  shared truth are undefined.
- **Functional control.** Test normalized gene sets against the six
  planted blocks using upper-tail hypergeometric tests and within-factor
  BH adjustment at 0.05. Correct_Term_Pairs counts correct links where
  both members recover the expected annotation. This tests
  implementation on synthetic truth and cannot establish independent
  biological validity.
- **Resources.** Fit_Seconds excludes downstream scoring and refits.
  Fit_MiB is retained fit size. The Linux benchmark workflow separately
  logs peak resident memory for the complete R process. Machine, package
  versions and load affect timings.

The optional new output directory contains five TSV tables and a
complete RDS bundle. The GitHub benchmark workflow archives both
experiments.

## Functional coherence in 0.10.0

Do factors with similar gene loadings also share enriched processes? Use
saved profiles to answer this question without refitting or calling
g:Profiler. Only primary basis queries are included. Pooled and marker
queries stay separate.

``` r

# Within a cohort, recompute primary paths from existing fits.
paths <- nmf_coherence(profile, lineage_threshold = 0.7)

# Across cohorts, reuse the selected fits and program assignments.
profiles <- list(A = profile_a, B = profile_b, C = profile_c)
groups <- nmf_conservation(profiles, ranks = 3)
x <- nmf_coherence(profiles, groups)
x$programs
x$support
nmf_coherence_plot(x, "similarity")
nmf_coherence_plot(x, "support", top_n = 5)
```

**Coherence** is the mean pairwise Jaccard similarity of significant
term sets within a path or conserved program. Terms match by source and
accession. Two members sharing two terms out of five distinct terms
score 0.4. A completed empty query paired with a hit scores zero. Two
empty queries have an undefined union ratio. Failed, skipped and
unavailable queries are excluded. Always read Tested, Members and
Informative_Pairs alongside the score. A singleton has no pairwise
score.

**Suggested annotations** require support from at least two members and
a strict majority of those tested. Highest support wins, with ties
broken by source and accession. Inspect all terms in support. Labels
summarize enrichment evidence and cannot establish a biological
mechanism. Missing support can reflect differences in power or the gene
universe.

**Optional GO grouping** uses a supplied named list of full annotation
gene sets keyed by GO accession. Pass `go_sets = annotations` and
`redundancy = 0.8`. Use a common organism, annotation release and gene
universe. Terms are ordered globally by member support, best adjusted
p-value and source-qualified ID. A term joins the first retained
representative in its source with annotation Jaccard at or above the
cutoff. Unmapped terms remain distinct. Each member votes once per
group. Inspect dictionary and hits to trace grouped labels. This is
annotation overlap, not ontology graph distance. Compare against
ungrouped scores as a sensitivity check.

Profiles must agree on organism, queried sources, correction, cutoff,
basis method and known database versions. Check unknown versions and
cohort backgrounds separately. Cross-cohort comparisons verify basis
fingerprints. Set output_dir to a new directory to save six TSV tables
and coherence.rds. No new significance tests are performed.

## Cross-cohort conservation in 0.9.0

Compare one fitted rank per cohort without refitting or requesting
enrichment. Use trusted active batch directories, a named list of
profiles, or gene-by-factor basis matrices with unique row names.

``` r

w <- diag(12)
rownames(w) <- paste0("gene", 1:12)
fits <- list(A = w[, 1:2], B = w[, c(3, 1)], C = w[, c(1, 4)])
g <- nmf_conservation(fits, threshold = 0.7, nperm = 99, seed = 42)
g$programs
g$members
nmf_conservation_plot(g, "heatmap")
nmf_conservation_plot(g, "network")

# With an existing batch, specify a common rank or named ranks per cohort.
# g <- nmf_conservation(batch$directories, ranks = 3, output_dir = "comparison")
```

The synthetic first program occurs in all three cohorts. Three other
programs appear once. A single-cohort result can reflect filtering, rank
choice or limited power. It does not establish cancer specificity.

1.  **Define the comparison.** Use comparable preprocessing and
    prespecify ranks. The common gene intersection is sorted by
    identifier. Review coverage before interpreting results. The default
    minimum of ten genes is a software guard, not a biological
    validation criterion. Constant factors are listed in excluded. A
    cohort with no usable factor stops analysis so the denominator
    cannot shrink silently.
2.  **Match factors.** Normalize columns to unit sum on the shared
    genes. Use complete linkage on one minus signed Pearson correlation
    with same-cohort pairs barred. All members must meet the chosen
    cutoff pairwise. A qualifying pair can be separated by stronger
    competing links. Inspect Qualified and Same_Program in comparisons,
    using From and To to look up member IDs. Ties may depend on factor
    order.
3.  **Describe programs.** Recurrence is represented cohorts divided by
    input cohorts. Consensus weights average member columns equally.
    Jaccard overlap uses exclusive maximum normalized loading within
    each cohort, omitting ties and zero rows. Empty unions yield missing
    values. This overlap is a separate diagnostic. It does not drive
    clustering.
4.  **Assess recurrence.** By default testing is off. Each permutation
    fixes the first cohort and independently shuffles gene labels in
    every other cohort, applying one shuffle to all its factors. Repeat
    clustering and retain the largest group size. P_Max is (1 + the
    number of null maxima at least as large as observed support) / (1 +
    nperm). This tests against a global gene-exchangeability null. Gene
    dependence, expression differences and shared technical effects can
    violate that assumption. The procedure does not correct for trying
    multiple ranks or cutoffs. Inspect sensitivity and validate on
    independent data.

An optional new output directory receives six TSV tables and
conservation.rds, including settings, basis fingerprints and null
maxima. No existing analysis directories are modified.

## Multi-rank factor persistence in 0.8.0

Use a saved profile to explore relationships without refitting or
querying enrichment services. Supply an existing result with two or more
ranks.

``` r

g <- nmf_lineage(result, threshold = 0.7)
g$paths
subset(g$edges, Split | Merge)
nmf_lineage_plot(g)
```

Ranks are inferred from basis column counts. Use one cohort and the same
preprocessing throughout. Genes are aligned by ID and must match
exactly. Only k and k + 1 are compared. A missing rank starts a new
block. The comparisons table retains all signed Pearson correlations,
including undefined values for constant columns. The edges table keeps
every finite correlation at or above the cutoff. The default 0.7 is an
exploratory choice. Repeat with several cutoffs to assess sensitivity.

- **Relationships.** Multiple children indicate a candidate split.
  Multiple parents indicate a candidate merge. Both flags can occur on
  one edge. A child of a split with just one parent is a refinement.
  Emergence and loss indicate no qualifying incoming or outgoing link
  where comparison was possible. Boundary and undefined indicate missing
  neighbors and unavailable correlations, respectively.
- **Primary paths.** At each transition, one-to-one assignment maximizes
  total qualifying correlation. Solid links follow those matches. Dashed
  links retain the other relationships. Numbers inside nodes are local
  factor indices. Tied optima can change which path gets the primary
  link.
- **Persistence.** Divide the number of primary links in the path by the
  number of rank transitions in its contiguous block. A path spanning
  ranks 3 through 5 in a block covering 2 through 6 scores 2/4 = 0.5.
  Single-rank blocks and factors without valid comparisons have missing
  scores. Mean_Correlation measures strength separately. Paths that
  start late have fewer opportunities to span the block.

Set `lineage_threshold = 0.7` in NMFprofileR or run_nmf_batch to opt in.
The result adds `$lineage` and consolidated Path, Persistence, Origin
and Fate columns. Files include four Lineage\_\*.tsv tables in Summaries
and Plots/Factor_Lineage.pdf. Path IDs are local to a run. These links
describe similarity across fitted ranks. They do not establish
biological ancestry, independent replication or stability under sample
resampling.

## Factor stability in 0.7.0

Stability remains opt-in. To examine a preprocessed matrix at one rank:

``` r

s <- nmf_stability(m, rank = 3, nboot = 30, sampling = "bootstrap",
                   threshold = 0.8, seed = 123456, details = TRUE)
s$summary
s$draws
```

The default subsample retains 80% of samples without replacement,
rounded down. It must retain more samples than the rank and leave at
least one out. Bootstrap draws the original sample count with
replacement. Preprocessing stays fixed. Each iteration uses separate
seeds for sampling and fitting. The pipeline reuses its own full-data
fit. Set `stability_nboot`, `stability_sampling` and
`stability_threshold` there. Inspect `result$stability_draws[["3"]]` or
`Summaries/Stability_Draws_Rank_k3.tsv`. Match is the refitted factor
index. Factor identifies the reference.

- **Stability** averages matched Pearson correlations of basis columns.
  An optimal one-to-one assignment maximizes total positive correlation.
  Unmatched factors, including undefined correlations, receive zero.
  Failed refits are counted separately and prevent batch reuse. This
  replaces independent maximum absolute correlations. Recompute older
  estimates before comparing them to 0.7.0.
- **Recovery** is the fraction of valid refits scoring at least the
  chosen threshold. The default 0.8 is a configurable convention. The
  95% Wilson interval measures Monte Carlo uncertainty conditional on
  this cohort, reference, settings and successful fits. It cannot
  establish external replication. Score quantiles describe the spread of
  individual scores. Thirty draws give coarse estimates, especially in
  the tails.
- **Gene_Jaccard** compares exclusive L1-normalized gene sets regardless
  of the enrichment method. Empty unions are undefined. **Activity_Rho**
  compares sample activity shares by Spearman correlation over at least
  three distinct sampled IDs with variable shares. Repeat draws of an ID
  are averaged first. Both metrics average defined positive-match
  comparisons only. Read Gene_N and Activity_N alongside recovery.

## Normalized activity and gene assignment in 0.6.0

For a genes-by-factors basis W and factors-by-samples coefficients H,
let s be the column sums of W. Divide each nonzero basis column by its
sum and multiply the corresponding row of H by the same sum. The product
is unchanged. Each adjusted coefficient measures the factor’s
contribution to reconstructed expression summed over the retained genes.
Divide by the sample total for relative activity. These shares describe
the fitted expression scale and depend on filtering and rank. They do
not estimate cell fractions.

``` r

w <- rbind(A = c(3, 0), B = c(0, 3), shared = c(1, 1))
h <- cbind(pure = c(1, 0), mixed = c(2, 3), equal = c(1, 1))
a <- nmf_activity(w, h, min_margin = 0.25)
a$summary
nmf_activity_plot(a, "stacked")
genes <- nmf_gene_scores(w, h, min_share = 0.25, top_n = 10)
nmf_activity_plot(genes, "genes")
```

The mixed sample has shares 0.4 and 0.6. Its margin of 0.2 falls below
the illustrative threshold. The equal sample has two effective factors
and no winner. A zero-total sample has undefined shares and metrics. The
default margin threshold is zero, with ties within 1e-12 always flagged.
Normalized entropy divides Shannon entropy by log(rank), with zero for
rank one. Factor_i refers to position i in the fit. Other plot types are
`heatmap`, `activity` (share distributions) and `margin`.

Each pipeline rank adds `result$activity[["2"]]` (here rank 2) and
writes `Activity_Rank_k2.tsv` and `Activity_Summary_Rank_k2.tsv` in
Sample_Assignments. Set `activity_min_margin` to flag close calls.
Legacy sample assignments, silhouettes and consolidated sample
percentages still use raw H. Compare labels by SampleID because the
legacy table is sorted by factor.

The default gene method remains `"argmax"`. Use
`basis_gene_method = "normalized"` for exclusive assignments by largest
normalized loading, excluding zero rows and tied shares. This changes
enrichment inputs and heatmap groups. The Kim-Park option remains
`"specificity"`. For overlapping sets, call
`nmf_gene_scores(result$fits[["2"]])` on demand. Loading measures weight
within a factor, share measures the fraction of a gene’s normalized
loadings attributed to that factor, and specificity is one minus
normalized entropy across factors. A weak gene can be highly specific.
Inspect both measures. The ranked table is separate from the primary
enrichment workflow.

## Reproducible runs in 0.5.2

The default `rank_strategy = "reuse"` reuses compatible sequential
survey fits. With four ranks and 20 starts this saves 80 additional
starts when all four fits qualify. This is a count of requested starts,
not a timing benchmark. Use `"refit"` for the previous two-pass workflow
or `"direct"` to skip the survey, particularly with parallel fitting.
The latter leaves rank metrics empty. Stability uses the reported fit as
its reference in every mode.

Inspect `result$provenance$rank_fit_sources` and
`result$provenance$run_parameters` for actual fit origins, ordered
expression fingerprints, filter contents hash, settings and software
versions. Use a fresh output prefix for standalone runs. Keep the
original inputs and a dependency lockfile for exact reproduction.

Batch options must be named. The driver reuses a checkpoint only when
the input, options, filter contents, recorded versions and output
checksums match. Changed settings, legacy runs, failed ranks or
unresolved service requests (including NULL responses) require a fresh
attempt. Older results are retained. Use `batch$directories` or
`Batch_Runs.tsv` to locate active outputs, including retries under
`.nmf-checkpoints/`. Keep this directory with the batch. Do not run
concurrent writers against the same batch. To refresh external
annotations use `skip_existing = FALSE` and a new enrichment cache
directory. A local checkpoint cannot detect a remote database update.

## Interpreting enrichment results

Supply unique, non-blank sample column names. Use a fresh output
directory when upgrading. Inspect `result$enrichment$status` or
`Summaries/Enrichment_Status.tsv` before filtering factors. The
standalone
[`nmf_enrichment()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_enrichment.md)
function also returns `$status`.

- `hits` and `empty` identify responses with rows and explicit empty
  tables. Zero counts indicate no returned hits for that requested
  source.
- `too_small`, `too_large`, `failed`, `invalid` and `no_result` retain
  missing counts. A NULL service response can include a query with no
  significant terms, so it is recorded as `no_result` rather than a
  verified zero.
- `same_as_background` skips the uninformative pooled test when its
  query equals the background. Individual factors are still evaluated.

## Features

- Multi-rank NMF with reproducible results (`brunet`, `lee`, and
  others), with an optional parallel backend that still reproduces the
  seeded result.
- Composable, exported pipeline stages returning results in memory, and
  an `nmf_profile` result object.
- Per-factor basis gene assignment (argmax, normalized or Kim-Park
  specificity) plus specificity-scored marker genes.
- Batch processing across many cohorts
  ([`run_nmf_batch()`](https://milesgithub.github.io/NMFprofileR/reference/run_nmf_batch.md))
  — resumable and consolidated into one tagged summary.
- Cross-run factor alignment
  ([`align_factors()`](https://milesgithub.github.io/NMFprofileR/reference/align_factors.md)),
  projection of new samples onto a learned factorization
  ([`nmf_project()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_project.md)),
  and factor stability assessment by subsampling
  ([`nmf_stability()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_stability.md)).
- Automated generation of rank survey/diagnostics plots, consensus maps,
  factor correspondence heatmaps, and consolidated summary metrics;
  themeable plots.
- User-defined gene backgrounds for enrichment, with an oversized-query
  guard, automatic retry, and an optional on-disk result cache.
- Reproducibility: run manifest, single-object result bundle, g:Profiler
  database version, and session info.

------------------------------------------------------------------------

## Installation

Install directly from GitHub using `devtools`. NMFprofileR depends on
the Bioconductor packages `ComplexHeatmap` and `circlize`, so make the
Bioconductor repositories available first (otherwise the install fails
to resolve them):

``` R
# install.packages(c("devtools", "BiocManager"))
setRepositories(ind = c(1, 2))   # enable CRAN + Bioconductor
# or: options(repos = BiocManager::repositories())

devtools::install_github("MilesGithub/NMFprofileR")
```

------------------------------------------------------------------------

## Usage

``` R
library(NMFprofileR)

# Load example expression data (genes x samples)
data("example_expression_data")

# Run the NMFprofileR pipeline
result <- NMFprofileR(
  expression_data          = example_expression_data,
  nmf_rank                 = 2:5,
  output_prefix            = "results/NMF",
  nmf_method               = "brunet",
  nmf_nrun                 = 20,
  gprofiler_organism       = "hsapiens",
  gprofiler_sources        = c("GO:BP","GO:MF","GO:CC","REAC","TF"),
  gprofiler_cutoff         = 0.05
)
```

[`NMFprofileR()`](https://milesgithub.github.io/NMFprofileR/reference/NMFprofileR.md)
returns an `nmf_profile` object that carries the results in memory (in
addition to writing them to disk):

``` R
result                       # compact overview (print method)
summary(result)              # consolidated per-factor metrics across ranks
result$fits[["3"]]           # fitted NMF object for k = 3
result$basis_genes[["3"]]    # gene -> dominant factor table
result$marker_genes[["3"]]   # factor-specific marker genes
```

Set `write_files = FALSE` to compute entirely in memory without creating
files.

The pipeline stages are also exported for composable use:
[`nmf_preprocess()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_preprocess.md),
[`nmf_fit()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_fit.md),
[`nmf_basis_genes()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_basis_genes.md),
[`nmf_marker_genes()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_marker_genes.md),
[`nmf_sample_assignments()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_sample_assignments.md),
[`nmf_enrichment()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_enrichment.md),
and
[`nmf_rank_diagnostics()`](https://milesgithub.github.io/NMFprofileR/reference/nmf_rank_diagnostics.md).

### Batch analysis

Run many cohorts and consolidate the results into one summary tagged by
cohort:

``` R
batch <- run_nmf_batch(
  list(cohort_A = m1, cohort_B = m2),   # named list of expression matrices
  output_dir = "batch_out",
  nmf_rank   = 2:4
)
batch$consolidated
```

The batch driver is resilient (a failing cohort is recorded, not fatal)
and resumable (verified checkpoints are reused). See the *Batch
analysis* vignette.

### Comparing, projecting, and validating factors

``` R
align_factors(list(run_a = fit_a, run_b = fit_b))  # match factors across runs
nmf_project(fit, newdata = m_new)                  # score new samples onto W
nmf_stability(m, rank = 3, nboot = 30)             # factor reproducibility
```

------------------------------------------------------------------------

## Output

With `output_prefix = "results/NMF"` the pipeline writes to
`results/NMF_Results/`:

- `NMF_Core_Objects/` — fitted NMF objects per rank (`.rds`).  
- `Basis_Genes/` — per-factor gene assignments and marker genes.  
- `Enrichment_Results/` — per-factor and combined enrichment tables.  
- `Sample_Assignments/` — sample-to-factor assignments with silhouette
  widths.  
- `Plots/` — heatmaps, consensus/diagnostic maps, UMAP, and enrichment
  plots.  
- `Summaries/` — consolidated summary, run manifest, session info, and a
  `manifest.tsv` listing every file produced.  
- `<prefix>_nmf_profile.rds` — the whole `nmf_profile` result as a
  single object.

------------------------------------------------------------------------

## Example Plots

- **Rank Survey Plot** – metrics across tested ranks.  
- **Consensus Map** – reproducibility of factorization.  
- **Factor Correspondence Heatmap** – identifies similar factors across
  ranks.  
- **Consolidated Summary Heatmap** – combined factor-level metrics for
  all ranks.

------------------------------------------------------------------------

## Citation

``` R
Miles Mee, 2025. NMFprofileR: Comprehensive multi-rank NMF analysis and enrichment in R. GitHub repository: https://github.com/MilesGithub/NMFprofileR
```

Also cite underlying methods:

- Gaujoux, R., & Seoighe, C. (2010). A flexible R package for
  nonnegative matrix factorization. *BMC Bioinformatics*, 11, 367.  
- Raudvere, U., Kolberg, L., Kuzmin, I., Arak, T., Adler, P., Peterson,
  H., & Vilo, J. (2019). g:Profiler: a web server for functional
  enrichment analysis and conversions of gene lists. *Nucleic Acids
  Research*, 47(W1), W191–W198.

------------------------------------------------------------------------

## License

MIT License — see
[LICENSE](https://milesgithub.github.io/NMFprofileR/LICENSE).

------------------------------------------------------------------------

## Contact

Open an issue on GitHub or contact **Miles Mee** at
**<miles.william.mee@gmail.com>**.

## Frozen synthetic validation in 0.14.0

Run `NMFprofileR:::run_holdout("holdout-results")` from this version
after loading the package. The internal replication script writes paired
counts, pooled metrics, paired contrasts and session information. See
R/holdout.R.

We retain Pearson r \>= 0.7 as the primary descriptive rule. Report r
\>= 0.5 and adaptive matching (r \>= 0.4, 199 permutations, alpha 0.05)
as sensitivity analyses. Also report each after withholding links with
either endpoint associated with batch (eta \>= 0.7), without rematching.
Review flagged factors in context. A flag alone cannot identify a
technical cause.

The primary contrast is pooled F1 for screened adaptive minus screened
0.5. Secondary contrasts compare unscreened adaptive to 0.5 and
screening to no screening within adaptive. Report all estimates
regardless of sign. No threshold selection on this holdout. Intervals
are descriptive and unadjusted.

Each of four settings uses 20 new pairs of 32 and 72 samples at known
rank 4. Starting from the previous block generator, add negative
binomial sampling (mean scaled to 40, size 20), with balanced randomized
batch labels. Settings are clean, four of twelve markers replaced per
shared program, shared batch signal, and shared batch signal without
shared programs. The first three have three shared identities each. Fit
Brunet and Lee twice per cohort (nrun = 2), scoring the selected fit. A
true link requires both endpoints to recover the same identity at r \>=
0.7 under one-to-one assignment. Null calls count as false positives.
Each pair uses seed 731000 + 10 \* pair ID, offsets 0/2 for inputs, 1/3
for count and batch draws, 4/5 for fitting and 6 for permutations.
Resample pairs within settings 2,000 times (seed 851901), retaining both
solvers and every rule together for percentile 95% intervals. The 360
positive opportunities include repeated solver evaluations of 180
planted links. This checks new synthetic draws under a related model. It
cannot establish external biological replication or rank selection
accuracy.

## Diagnostic figures in 0.15.0

Use existing results without refitting. Each function returns a ggplot.
For example, load the pooled table from the synthetic holdout archive.

``` r

p <- nmf_validation_plot(read.csv("holdout-results/pooled.csv"))
ggplot2::ggsave("validation.pdf", plot = p, width = 10, height = 5)
```

| Input | Plot | Interpretation |
|----|----|----|
| Profile or rank diagnostics | `nmf_rank_plot(profile)` | Compare neighboring ranks within each metric |
| Stability summary or profile | `nmf_stability_plot(stability)` | Recovery with conditional 95% Wilson intervals and failed refits |
| Covariate table or conservation result with metadata | `nmf_confounder_plot(screen)` | Outlines mark review flags. Eta has no direction |
| Conservation result | `nmf_match_plot(matches)` | Distinguish selected pairs from candidates above the correlation floor |
| Holdout pooled table | `nmf_validation_plot(pooled)` | Compare three pooled scores on common scales |

For many factors, increase the saved figure height or subset the summary
before plotting. The gallery script in inst/examples/diagnostics.R
combines illustrative inputs and measured synthetic validation results.
