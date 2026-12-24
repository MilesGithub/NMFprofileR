# Measure functional coherence of primary paths or conserved programs

Compare significant primary basis enrichment terms across ranks within
one profile or across cohorts in a conservation result.

## Usage

``` r
nmf_coherence(profiles, conservation = NULL, lineage_threshold = 0.7,
              go_sets = NULL, redundancy = 0.8, output_dir = NULL)
```

## Arguments

- profiles:

  One nmf_profile or a named list of profiles.

- conservation:

  Optional nmf_conservation result for the supplied profiles.

- lineage_threshold:

  Cutoff for recomputing primary paths in one profile.

- go_sets:

  Optional named list of gene ID vectors keyed by GO accession.

- redundancy:

  Minimum annotation Jaccard for same-source GO grouping.

- output_dir:

  Optional new directory for tables and result RDS.

## Details

Terms match by source and accession. Optional GO grouping considers
terms in order of decreasing member support, then smallest adjusted
p-value and lexical ID. Each maps to the first qualifying same-source
representative. Term support counts each member once. A suggested
annotation requires a strict majority of tested members and at least two
supporting members. Only hits and empty responses are tested. Pairs
involving unavailable queries or two empty term sets have undefined
similarity. Report tested counts and informative pair counts alongside
coherence. The scores are descriptive and depend on the gene background
and enrichment settings.

## Value

A list of program summaries, members, pairwise similarities, term
support, original deduplicated hits, dictionary and settings. Coherence
is mean defined within-program Jaccard.

## Examples

``` r
if (FALSE) { # \dontrun{
x <- nmf_coherence(profile, lineage_threshold = 0.7)
cohorts <- list(A = profile_a, B = profile_b)
groups <- nmf_conservation(cohorts, ranks = 3)
nmf_coherence(cohorts, groups)
} # }
```
