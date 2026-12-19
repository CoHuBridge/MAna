# MAna - R functions for Metagenomic Analyses and visualization

---------

MAna is a package-like R script including frequently used in-house functions for data analyses and visualization of "typical" metagenomic studies.

## Installation

MAna is compilation-free (up to now). You may simply download the file ***func.R*** and load the functions into your working enviroment by running `source("func.R")` command in R.

However, you may still need to install libraries used by the function(s) you would like to use manually. They are checked at call time, so a missing one is reported together with the `install.packages()` line that fixes it:

| Library | Used by |
|---|---|
| vegan | `b.diver`, `multi.adonis`, `multi.co.adonis`, `nmds.plot`, `pcoa.plot` |
| ggplot2, ggpubr | `b.diver`, `metric.individual`, `metric.overall`, `nmds.plot`, `pcoa.plot` |
| igraph | `build.network` |
| foreach, doParallel | `pathway.cov`, `z.score.rep`, `two.way.test(method = "perm")` |
| perm | `two.way.test(method = "perm")` |

## Usage

Standard input of MAna is a table of profile and another of factors/phenotypes. Both of them should be presented in type of ***data.frame***. which is formatted following rules:

1. Samples in row, while variables in column;
1. With no header nor column of sample ID;
1. Rows and columns should be named properly;
1. Categorical variable should be presented in type of ***factor*** or ***ordered***.

You may check the declaration of spesific function(s) (or even the codes) for more details on usage. Particularly, the parameter ***df*** will always wait for a argument of the profile table metioned above.

When you have multiple profiles for the same set of samples, you may also combine them into a ***list*** to make your working enviroment neat. You may further embed the list of profiles and the table of factors together into a ***nested list*** (that is, a ***dataset***), and perform some simple operation by using `dataset.subset()` and `dataset.trim()`.

### Function overview

| Function | Purpose |
|---|---|
| `two.way.test` | two-group feature-wise test (wilcox / t / permutation), FDR and log2 fold change |
| `multi.way.test` | multi-group feature-wise Kruskal-Wallis with per-group means |
| `anova.test`, `ancova.test` | feature-wise (C)ANOVA with per-group means; `ancova.test` takes its covariates self-contained (data.frame or names) |
| `metric.overall`, `metric.individual` | test of one metric between two groups, overall or within levels of a grouping factor, with a ready-to-use plot |
| `b.diver` | within-group pairwise beta diversity with a significance test and plot |
| `multi.adonis`, `multi.co.adonis` | pairwise PERMANOVA (vegan::adonis2), optionally covariate-adjusted |
| `nmds.plot`, `pcoa.plot` | ordination with confidence ellipses |
| `build.network` | co-occurrence network from correlation and p-value matrices, with centrality colours |
| `dataset.subset`, `dataset.trim` | sample filtering across all tables of a dataset |
| `feature.filter` | feature filtering by prevalence (the documented precondition step for the feature-wise tests) |
| `unique.find` | features unique to one group, with mean and prevalence |
| `pathway.cov`, `z.score.rep` | KO coverage of KEGG pathways and pathway-level Z-score enrichment (`pathway.list.xlsx`) |

### Conventions and notes

- **Wide result tables** (one row per feature: ID / p.value / Adj.p.value / group means / Fold.change) follow the input conventions of the classic ecological statistics stack, so the results feed directly into `p.adjust`, `vegdist`, ggplot and friends.
- **Parameter names** such as `factor` and `subset` deliberately follow the same classic convention. Internally, calls to functions that these names could shadow are explicitly qualified with `base::`/`stats::`, so nothing depends on R's function lookup rules.
- **Statistics** are the lab defaults: FDR = "fdr", log2 ratio of group means as fold change, significance stars ns / \* / \*\* / \*\*\*, palette "Dark2", |r| > 0.6 and adjusted p < 0.05 for network edges. All of them are now regular parameters; the defaults are unchanged (see NEWS.md for the two deliberate changes).
- **Zero means** in a fold-change denominator return `Inf` (or `NA` when both groups are zero) with a warning, never a silent `NaN`.
- **Skipped features** (all-zero columns, rare features in the permutation test, rows dropped by `trim = TRUE`) are counted in a warning instead of being dropped silently.
- **Covariates** (`ancova.test`) are passed self-contained: a covariate data.frame/matrix (one row per sample, any number of columns) or a character vector of names resolved from the columns of `df` (consumed as covariates, excluded from testing) or from the calling environment (the legacy global vector form). No hidden global objects are required.
- **Sparse features**: the feature-wise tests never filter silently. `feature.filter()` is the explicit precondition step, and `two.way.test(method = "t"/"wilcox")` warns about features with a prevalence below 0.1 in at least one group.
- **Reproducibility**: `z.score.rep()` draws one seed per pathway from its `seed` argument, so parallel runs give identical results.
- **Parallel work** (`pathway.cov`, `z.score.rep`, `two.way.test(method = "perm")`) uses `ncore` workers (default: all cores but one, override with `options(mc.cores = n)`), and restores the sequential foreach backend afterwards.
- **`b.diver` caveat**: within-group pairwise distances share samples, so the wilcox/kruskal p-values are anti-conservative (pseudoreplication). The current default is kept for continuity; a `betadisper`-based upgrade is planned.
- **`multi.adonis`**: `by = "terms"` (default) reproduces the sequential sums of squares of the retired `vegan::adonis`; `by = "margin"` gives marginal tests. Requires vegan >= 2.5.

## Testing

Regression tests live in `tests/` and cover the bug fixes recorded in NEWS.md. Run them from the repository root:

```
Rscript tests/run_tests.R
```

The runner uses the ***testthat*** package when it is installed, and falls back to a minimal base-R expectation shim otherwise (set `MANA_NO_TESTTHAT = 1` to force the shim).

## Changes

See [NEWS.md](NEWS.md) for the change log and the two behaviour changes (`paired` default in `two.way.test`, `pathway_list` now a formal argument of `pathway.cov` / `z.score.rep`).

Coding conventions for contributions are documented in [CONTRIBUTING.md](CONTRIBUTING.md).
