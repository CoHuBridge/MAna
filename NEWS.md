# MAna NEWS

## MAna 0.3.0 (2026-12-21)

Engineering wrap-up release: the source tree is split into `R/` modules with a
build script that regenerates the single-file `func.R`, the example dataset
ships as `data/mana_example.rda` with its `data-raw/` generator, `subset()`
gains an NSE method for tagged datasets, and a DESCRIPTION/NAMESPACE skeleton
prepares the packaging stage. `source("func.R")` and every documented call are
unchanged.

### Layout and build

* `func.R` is a generated file now: the code lives in ten `R/` modules
  (utils, classes, example-data, dataset, features, test-stats,
  beta-diversity, ordination, network, pathway) and
  `Rscript tools/build_func.R` concatenates them under the distribution
  header. Edit the modules and rebuild - `tests/test_regression.R` fails when
  the committed `func.R` is out of sync with them. The split is verbatim: an
  object-level comparison against v0.2.1 reports all 41 previous bindings
  identical except the three listed under "Behaviour changes".
* Package skeleton at the repository root: `DESCRIPTION` (0.3.0,
  Authors@R = CoHuBridge, License = GPL-3) and `NAMESPACE` (exports, S3
  methods, `importFrom` for the unqualified `stats`/`utils`/`grDevices`
  calls), plus `LICENSE` (the GNU GPL v3 text) and `.Rbuildignore` keeping
  `func.R`, `tools/`, `data-raw/`, `LICENSE` and `pathway.list.xlsx` out of
  a future `R CMD build`.

### New functions

* `subset.mana_dataset()` - NSE sample filtering for tagged datasets:
  `subset(ds, factor == "Case" & depth > 40, select = profile)`. `subset` is
  an expression over the sample variables (the tagged factor, the
  sample-level metadata entries and the columns of every table); `select`
  keeps or drops dataset elements (tables) by name, `select = -x` drops
  them. As in base::subset, samples where the expression is NA are dropped;
  non-logical, wrong-length or unknown-name expressions stop with an
  explicit message. This is an S3 method - `dataset.subset()` /
  `dataset.trim()` remain the plain-list interface.
* `data(mana_example)` - the synthetic example dataset as a data file,
  written by `data-raw/mana_example.R` from the same deterministic generator
  as `mana_example()` (identical output, caller's RNG state left untouched).

### Behaviour changes

* Sample-level metadata now travels with the rows. In `as_dataset()`,
  `[.mana_dataset()`, `dataset.subset()` and `dataset.trim()`, metadata
  entries with one value per sample (or one table row per sample) are subset
  together with the tables; anything else travels unchanged. Before 0.3.0
  the whole metadata list was copied as-is, which silently left e.g. 24
  sample labels next to 6 rows - exactly the kind of quiet inconsistency the
  project rules out. Vectors that are not one-per-sample are unaffected.

### Tests

* New blocks for the NSE subset, the metadata rule, `data/mana_example.rda`
  and the build sync. The suite runs green on R 4.3.3 and R 4.5.3, through
  both testthat (294 expectations) and the base-R shim (218 expectations).

## MAna 0.2.1 (2026-12-20)

Compatibility fixes for R >= 4.4.0 and for the v0.2.0 return classes.

### Bug fixes

* `metric.overall()`, `metric.individual()` and `two.way.test()` no longer
  pass `paired` to the formula methods of `stats::t.test()` /
  `stats::wilcox.test()`. Since R 4.4.0 those methods reject the argument
  outright ("cannot use 'paired' in formula method", PR#14359 - even
  `paired = FALSE` fails), so every t/wilcox call errored on current R.
  The two groups are now split and tested through the default (vector)
  interface on every R version, which reproduces the pre-4.4 formula
  behaviour exactly.
* Paired tests are explicit about their pairing rule: the i-th row of
  `levels(factor)[1]` is matched with the i-th row of `levels(factor)[2]`
  (the same row-order pairing the formula interface used before R 4.4.0).
  Mismatched group sizes now stop with a clear message instead of the
  generic "'x' and 'y' must have the same length".
* New internal helper `two.group.test()` centralises the two-group
  t/wilcox calls (complete-case rows, paired row-order matching). Test
  defaults, p-values and return shapes are unchanged.
* Tests: the plot-build assertions check
  `inherits(ggplot_build(...), "ggplot_built")` instead of `is.list()`,
  which is FALSE for the S7 return value of ggplot2 >= 4.0. The suite is
  now green on R 4.5.x as well as R 4.3.x.
* `print()` of a test+plot bundle (`metric.overall()`, `metric.individual()`,
  `b.diver()`) draws the plot component again. The v0.2.0 class wrapper had
  replaced the old bare-call behaviour (printing the result list printed
  every element, ggplots included) with a text-only summary, so upgrading
  users saw the statistics but no figure. `plot()` on a `mana_test` draws
  the plot component; a table-shaped result stops with a clear message.

## MAna 0.2.0 (2026-12-20)

Mid-term release: the betadisper default for `b.diver()`, unified return
classes, multi-covariate PERMANOVA, roxygen2 documentation and a synthetic
example dataset. This is the release node at which the return structures
carry classes and metadata (the compatibility promise of 0.1.x); every old
access pattern keeps working.

### Behaviour changes

* `b.diver()` now runs `vegan::betadisper` + `permutest` by default (B6): a
  proper test of the homogeneity of multivariate dispersions, free of the
  pseudoreplication of the pairwise distances. `test = "pairwise"` restores
  the v0.1.x wilcox/kruskal on the within-group pairwise distances (still
  anti-conservative - kept for continuity only). The plot shows the distances
  to the group centroid; `n.perm` controls the permutation count.
* Return objects carry classes and metadata (D8): feature-wise tables and
  test+plot bundles are `mana_test`, ordinations are `mana_ordination` (still
  plain ggplots), `build.network()` returns a `mana_network` with the
  explicit `edges` and `topo` tables. Column access, `$test` / `$plot`
  access and all ggplot operations keep working. `as.data.frame()` tidies
  any result, `print()` gives a method summary, and `attr(x, "method")`
  records the statistics used.
* `multi.co.adonis()` accepts any number of covariates: a covariate
  data.frame/matrix, a single vector (the v0.1.x form), or names resolved in
  the calling environment - the same self-contained forms as
  `ancova.test(covar = )`. The covariates enter the model first; results are
  unchanged for the single-covariate form.

### New functions and classes

* `as_dataset()` validates and tags a dataset (named list of tables,
  samples in rows); `ds[i]` subsets the samples across every table and the
  tagged factor and metadata travel along. `dataset.subset()` /
  `dataset.trim()` are now thin wrappers (plain lists in, plain lists out;
  mana_dataset in, mana_dataset out).
* `mana_example()` returns a deterministic synthetic dataset (profile,
  factor, covariates, ko_list, pathway_list) for the examples and tests.
* Return classes `mana_test` / `mana_ordination` / `mana_network` with
  `print()`, `as.data.frame()` and `plot()` methods.

### Documentation (D9)

* roxygen2 blocks (parameters, return value, runnable examples) on all 18
  public functions; the examples run on `mana_example()` and are covered by
  the regression tests.

## MAna 0.1.2 (2026-12-19)

Short follow-up to 0.1.1 closing the two open correctness items of the code
review (A6, B10): self-contained covariates for `ancova.test()` and an explicit
prevalence filter with sparsity warnings.

### Behaviour changes

* `ancova.test()` accepts a covariate data.frame/matrix (any number of
  columns, one row per sample) or a character vector of names. Names are
  resolved from the columns of `df` first - such columns are consumed as
  covariates and excluded from testing, with a warning - and otherwise from
  the calling environment, so the legacy global vector form keeps working
  unchanged. The hidden requirement that every covariate exists as a global
  vector is gone (A6). Internal: the ANCOVA models are fitted on an explicit
  model frame instead of formula strings that reference `df[, i]`.
* `two.way.test(method = "t"/"wilcox")` warns when a feature has a prevalence
  below 0.1 in at least one group (the same threshold as the prevalence
  filter of `method = "perm"`): such features are still tested - nothing is
  filtered silently - but their p-values rest on heavily tied, zero-inflated
  data. All-zero features keep their separate skip warning (B10).

### New functions

* `feature.filter(df, factor = NULL, min_prevalence = 0.1, min_abund = 0)`
  drops features below a prevalence threshold: per group when `factor` is
  given (a feature is kept only when every group reaches `min_prevalence`),
  overall otherwise. `min_abund` sets the presence threshold. It is the
  documented precondition step for the feature-wise tests (B10).

## MAna 0.1.1 (2026-12-04)

Correctness and compatibility release: every function of the single-file
distribution now runs on current R (>= 4.0) and vegan (>= 2.5, tested with
vegan 2.7.1). Bug fixes follow the defect IDs of the code review; regression
tests in `tests/` cover each of them.

### Behaviour changes

* `two.way.test()` now has `paired = FALSE` (was `TRUE`). The old default broke
  every unpaired design that was not called with `paired = FALSE` explicitly;
  pass `paired = TRUE` to restore the old behaviour of paired designs.
* `pathway.cov()` and `z.score.rep()` take `pathway_list` as an explicit formal
  argument (it was silently read from the global environment and broke as soon
  as the function was called on its own). `z.score.rep()` also moves
  `pathway_list` to the third position: `z.score.rep(df, factor, pathway_list,
  cutoff, cov, n.perm, seed, ncore)`.
* `two.way.test()` passes its `alt` argument to the t and wilcox branches as
  well (it only reached the permutation branch before).
* `dataset.subset()` / `dataset.trim()` treat a `data.frame` element of a
  dataset as one table and filter its rows. (Such elements used to be split
  into columns and put back together as a list of vectors.)

### Bug fixes

* `build.network()` (A1) rebuilt its edge table: ID1 / ID2 / cor / p are now
  taken from the upper-triangle indices by name. The old table mixed variable
  names and correlation values across columns and fed them to the p-value
  filter, so the resulting networks were meaningless. The matrices are checked
  for identical square shape and dimnames first (B9: filter thresholds are now
  the parameters `p.cutoff`, `cor.cutoff`, `cor.perfect`, `p.adjust.method`;
  defaults unchanged).
* `nmds.plot()` (A2) no longer fails on a dangling comma in `labs()`, and (B7)
  its `method` argument finally reaches `metaMDS()`.
* `pathway.cov()` (A3) uses its `pathway_list` argument instead of a global
  variable of the same name.
* `metric.overall()` (A4) runs `method = "kruskal"` again: the unsupported
  `paired` argument is gone, and `paired = TRUE` now has an explicit branch -
  a Friedman test with the new `block` argument (subject IDs), or an
  informative error when no block is given.
* `dataset.subset()` / `dataset.trim()` (A5) filter rows of matrix elements
  (`[[i]]` instead of `[i]`, which silently returned the full table).
* `unique.find()` (B1) computes prevalence as the fraction of target samples
  with a value above zero. The old expression silently reported a wrong
  prevalence whenever the target group held no zeros.
* `two.way.test()` (B2) no longer passes the unknown `var.equal` argument to
  `wilcox.test()` (it was swallowed by `...` and never did anything).
* `multi.adonis()` / `multi.co.adonis()` (B3) are ported to `vegan::adonis2`
  (removed in vegan 2.6), with an explicit `by` argument and the same result
  columns; `strata` is supported for restricted permutations.
* Fold changes (B4) handle zero group means explicitly: `Inf` where the
  denominator is zero, `NA` where both are zero, each with a warning.
* `z.score.rep()` (B5) keeps its zero model reproducible through `seed` and
  `n.perm`, truncates p = 0 before the normal quantile, and adds `p.value` /
  `Adj.p.value` (FDR over pathways) columns to its result.
* Feature-wise tests handle NA inputs and all-zero features consistently
  (`na.rm = TRUE` in the zero checks; skips and `trim = TRUE` drops are counted
  in a warning instead of vanishing).

### Maintenance

* No `library()` calls inside functions: packages are checked with
  `requireNamespace()` and called with `pkg::fn`, so the user's search path is
  left alone.
* Internal helpers `p.signif()`, `check.profile()`, `check.factor()`,
  `group.means()`, `log2.fold.change()`, `row.subset()`, `make.cluster()` /
  `stop.cluster()` replace copy-pasted logic; the function skeletons and the
  wide-table output conventions are unchanged.
* Result columns are written by name (no positional `j - 3` offsets), formulas
  are built inside their loops with `reformulate()`, `T`/`F` abbreviations are
  gone, and parallel clusters are sized by `ncore`, cleaned up with `on.exit()`
  and leave the sequential foreach backend behind.
* Method arguments are validated with `match.arg()`; profile and factor inputs
  are checked up front with actionable error messages.
* Plot aesthetics are built from explicit data columns instead of bare vectors
  inside `aes()` (ggplot2 tidy-eval safe).
* Regression tests (`tests/`, run with `Rscript tests/run_tests.R`) cover the
  fixes above and guard against the silent-tolerance traps (unknown arguments,
  short-name assignment, legacy cluster arguments).
