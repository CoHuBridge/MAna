# Contributing to MAna

MAna is a package-like single script: keep it that way. Every contribution must
survive the two contracts below, then the regression tests.

## 1. Character of the project (keep these)

These are deliberate choices, not accidents. Implementations may be upgraded,
but the ideas stay:

1. **Zero-barrier distribution** - one file, `source("func.R")`, no
   compilation, no mandatory installation step.
2. **One input convention** - profile (rows = samples, columns = variables,
   named) plus factors (categorical variables as `factor`/`ordered`), both
   `data.frame`.
3. **Wide result tables** - one row per feature (ID / p.value / Adj.p.value /
   group means / Fold.change). These tables are the interoperability contract
   with the classic ecological statistics stack (`p.adjust`, `vegdist`,
   ggplot, ...); keep the column names.
4. **Test and plot together** - analysis functions that compare groups return
   `list(test, plot)`, ready for a paper figure.
5. **Lab defaults are the defaults** - FDR = "fdr", log2 ratio of group means,
   stars ns / \* / \*\* / \*\*\*, palette "Dark2", |r| > 0.6, p < 0.05.
   Parameterise them if needed, never change them silently.
6. **Restrained dependencies** - base R plus the classic ecological stack
   (vegan / ggplot2 / ggpubr / igraph / foreach / doParallel / perm). A new
   dependency needs an irreplaceable reason.
7. **Isomorphic skeletons** - the feature-wise tests share one template
   (result table -> column loop -> test -> trim -> FDR -> return) and the
   `result` / `temp` variable habits. Extract helpers for repeated logic, but
   keep the skeleton recognisable.
8. **Step-wise English comments** - `##Prepare a blank data.frame ...`,
   `####ATTENTION: ...` for traps.
9. **Parallel for the heavy work** - permutation tests and pathway enrichment
   use `foreach` `%dopar%`; serial loops stay serial.
10. **Self-consistent style** - dot-separated names (`two.way.test`), explicit
    `return()`.
11. **Human-readable argument names** - `factor`, `subset` and friends follow
    the classic stack vocabulary on purpose. Because of that, any call to a
    function these names could shadow must be explicitly qualified
    (`base::`, `stats::`); never rely on R's function lookup rules.

## 2. New code rules (no silent tolerance)

R is forgiving in ways that hide bugs; the project has been bitten three times
(names padded with NA instead of an error, unknown arguments swallowed by `...`,
`rbind` truncating with a warning). Therefore:

1. Argument names follow the stack convention (see 1.11), but shadowed
   functions are called with explicit `base::` / `stats::`.
2. Validate arguments explicitly (`match.arg()`, `check.profile()`,
   `check.factor()`); never rely on `...` to swallow what you do not use.
3. Nothing disappears silently: skips, drops and truncations leave a
   `warning()` (aggregated per call is fine).
4. Never rely on R's lenient behaviour - short-name assignment, implicit type
   coercion, positional column deletion.
5. Write the minimal regression test **before** fixing a bug, and keep it in
   `tests/`.

## 3. Workflow

1. Create a branch, make the change in the modules under `R/` (never in
   `func.R` - it is generated), and rebuild the distribution file with
   `Rscript tools/build_func.R`. A new module joins the build by being added
   to the `modules` vector of `tools/build_func.R`.
2. Run `Rscript tests/run_tests.R` from the repository root (testthat if
   installed, base-R shim otherwise) and commit the rebuilt `func.R` together
   with the modules - one test block fails when the two are out of sync.
3. Old function names and old default values must keep their behaviour. If a
   change cannot avoid altering behaviour, declare it in `NEWS.md` and say how
   to restore the old behaviour.
4. Extend `tests/test_regression.R` for every bug fix and every new function;
   add a one-line entry to `NEWS.md`.
5. Keep the README table of functions current.

## 4. Roadmap

The medium-term plan (S3 container `mana_dataset`, unified return classes
`mana_test` / `mana_ordination` / `mana_network`, roxygen2 documentation,
example data) has landed; what remains is the packaging stage: roxygen2 takes
over the NAMESPACE and the Rd files, then `R CMD check`, r-universe and CRAN
with a frozen 1.0.0 API. `func.R` stays the single-file distribution for
`source()` consumers throughout.
