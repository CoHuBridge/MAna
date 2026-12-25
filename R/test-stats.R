##MAna module: test-stats.R
##One of the R/ modules concatenated into the single-file distribution
##  func.R by tools/build_func.R; edit the modules, then rebuild.



##ancova.test: feature-wise ANCOVA, testing `factor` with covariates `covar`
##Usage: ancova.test(df, factor, covar, trim = TRUE)
##`covar` is a covariate data.frame/matrix (any number of columns, one row per
##  sample) or a non-empty character vector of names. Names are resolved from
##  the columns of `df` first - such columns are consumed as covariates and
##  excluded from testing - and otherwise from the calling environment (the
##  legacy global vector form, still supported). Nothing outside the arguments
##  is required (A6).
##' Feature-wise ANCOVA: tests `factor` with covariates `covar` on every
##' column of `df`.
##' @param df profile table (rows = samples, columns = features).
##' @param factor grouping factor, one value per sample.
##' @param covar covariates: a data.frame/matrix (any number of columns, one
##'   row per sample), or a character vector of names resolved from the
##'   columns of `df` first (such columns are consumed as covariates and
##'   excluded from testing) and otherwise from the calling environment.
##' @param trim drop features without a p value (default TRUE).
##' @return A mana_test data.frame: ID / p.value / Adj.p.value / group means.
##' @examples
##' ex <- mana_example()
##' ancova.test(ex$profile, ex$factor, ex$covariates)
ancova.test <- function(df, factor, covar, trim = TRUE) {
  check.profile(df)
  check.factor(factor, nrow(df), reserved = c("ID", "p.value", "Adj.p.value"))
  cv <- resolve.covar(covar, n = nrow(df), df = df, env = parent.frame())
  cov_df <- cv$data
  if (length(cv$from_df) > 0) {
    warning(length(cv$from_df), " covariate column(s) taken from `df` and ",
            "excluded from testing: ", paste(cv$from_df, collapse = ", "),
            call. = FALSE)
  }
  features <- setdiff(colnames(df), cv$from_df)
  if (length(features) == 0) {
    stop("no feature column left to test: every column of df was taken as a ",
         "covariate", call. = FALSE)
  }
  ##Prepare a blank data.frame for results
  result <-
    data.frame(
      "ID" = features,
      "p.value" = NA_real_,
      "Adj.p.value" = NA_real_,
      stringsAsFactors = FALSE
    )
  for (lv in levels(factor)) {
    result[[lv]] <- NA_real_
  }
  skipped <- 0L
  ##Perform ANCOVA column by column
  for (i in seq_along(features)) {
    values <- df[[features[i]]]
    if (sum(values, na.rm = TRUE) == 0) {
      skipped <- skipped + 1L
      next()
    }
    ##Model frame + formulas built inside the loop, response is this feature
    md <- data.frame(.resp = values, .grp = factor, cov_df, check.names = FALSE)
    fml_w_factor <- reformulate(c(".grp", colnames(cov_df)), response = ".resp")
    fml_wo_factor <- reformulate(colnames(cov_df), response = ".resp")
    temp <- stats::anova(stats::lm(fml_w_factor, data = md),
                         stats::lm(fml_wo_factor, data = md))
    result$p.value[i] <- temp[["Pr(>F)"]][2]
    m <- group.means(values, factor)
    result[i, names(m)] <- m
  }
  if (skipped > 0) {
    warning(skipped, " all-zero feature(s) skipped", call. = FALSE)
  }
  if (trim) {
    keep <- !is.na(result$p.value)
    if (sum(!keep) > 0) {
      warning("trim = TRUE: ", sum(!keep), " feature(s) without p-value dropped", call. = FALSE)
    }
    result <- result[keep, , drop = FALSE]
  }
  result$Adj.p.value <- stats::p.adjust(result$p.value, method = "fdr")

  return(mana_test(result, method = "ANCOVA (feature-wise)", p.adjust = "fdr", call = match.call()))
}

##anova.test: feature-wise one-way ANOVA on `factor`
##Usage: anova.test(df, factor, trim = TRUE)
##' Feature-wise one-way ANOVA on `factor`.
##' @param df profile table (rows = samples, columns = features).
##' @param factor grouping factor, one value per sample.
##' @param trim drop features without a p value (default TRUE).
##' @return A mana_test data.frame: ID / p.value / Adj.p.value / group means.
##' @examples
##' ex <- mana_example()
##' anova.test(ex$profile, ex$factor)
anova.test <- function(df, factor, trim = TRUE) {
  check.profile(df)
  check.factor(factor, nrow(df), reserved = c("ID", "p.value", "Adj.p.value"))
  ##Prepare a blank data.frame for results
  result <-
    data.frame(
      "ID" = colnames(df),
      "p.value" = NA_real_,
      "Adj.p.value" = NA_real_,
      stringsAsFactors = FALSE
    )
  for (lv in levels(factor)) {
    result[[lv]] <- NA_real_
  }
  skipped <- 0L
  ##Perform ANOVA column by column
  for (i in seq_len(ncol(df))) {
    if (sum(df[[i]], na.rm = TRUE) == 0) {
      skipped <- skipped + 1L
      next()
    }
    temp <- stats::anova(stats::lm(df[[i]] ~ factor))
    result$p.value[i] <- temp[["Pr(>F)"]][1]
    m <- group.means(df[[i]], factor)
    result[i, names(m)] <- m
  }
  if (skipped > 0) {
    warning(skipped, " all-zero feature(s) skipped", call. = FALSE)
  }
  if (trim) {
    keep <- !is.na(result$p.value)
    if (sum(!keep) > 0) {
      warning("trim = TRUE: ", sum(!keep), " feature(s) without p-value dropped", call. = FALSE)
    }
    result <- result[keep, , drop = FALSE]
  }
  result$Adj.p.value <- stats::p.adjust(result$p.value, method = "fdr")

  return(mana_test(result, method = "ANOVA (feature-wise)", p.adjust = "fdr", call = match.call()))
}

##metric.individual: two-group test of one metric within each level of `grouping`
##Usage: metric.individual(df, grouping, value, factor, method = "wilcox",
##                        paired = FALSE, ...)
##Returns list(test, plot); `value` names the metric column of df.
##' Two-group test of one metric within each level of `grouping`.
##' @param df table of metrics (rows = samples).
##' @param grouping grouping factor whose levels define the subsets.
##' @param value name of the metric column to test.
##' @param factor two-group factor, one value per sample.
##' @param method "wilcox" (default) or "t".
##' @param paired paired test (default FALSE); the two groups are paired in
##'   row order (the i-th row of each level).
##' @param pal palette for the boxes (default "Dark2").
##' @param lab.x optional x axis label.
##' @param lab.legend optional legend label.
##' @return list(test, plot) of class mana_test: `test` a named list of htest
##'   objects (one per level of `grouping`), `plot` the ggplot.
##' @examples
##' ex <- mana_example()
##' metric.individual(ex$profile, base::factor(rep(c("X", "Y"), 12)),
##'                   "F1", ex$factor)
metric.individual <-
  function(df,
           grouping,
           value,
           factor,
           method = "wilcox",
           paired = FALSE,
           pal = "Dark2",
           lab.x = NULL,
           lab.legend = NULL) {
    need.packages(c("ggplot2", "ggpubr"))
    check.profile(df)
    check.factor(factor, nrow(df))
    method <- match.arg(method, c("t", "wilcox"))
    if (!is.character(value) || !value %in% colnames(df)) {
      stop("value must name a column of df", call. = FALSE)
    }
    if (length(grouping) != nrow(df)) {
      stop("grouping must have length nrow(df)", call. = FALSE)
    }
    if (nlevels(factor) != 2) {
      stop("factor must have exactly 2 levels for metric.individual, got ", nlevels(factor),
           call. = FALSE)
    }

    result <- list()
    groups <- levels(base::factor(grouping))
    ##Perform statistical tests
    if (method == "t") {
      result$test <- lapply(groups, function(i) {
        sel <- grouping == i
        f <- droplevels(factor[sel])
        if (stats::var.test(df[[value]][sel] ~ f)$p.value > 0.05) {
          two.group.test(df[[value]][sel], factor[sel], method = "t",
                         paired = paired, var.equal = TRUE)
        } else {
          two.group.test(df[[value]][sel], factor[sel], method = "t",
                         paired = paired)
        }
      })
      names(result$test) <- groups
    } else if (method == "wilcox") {
      result$test <- lapply(groups, function(i) {
        sel <- grouping == i
        two.group.test(df[[value]][sel], factor[sel], method = "wilcox",
                       paired = paired)
      })
      names(result$test) <- groups
    }
    ##Prepare data for labels of significance
    test <-
      data.frame(
        grouping = groups,
        group1 = levels(factor)[1],
        group2 = levels(factor)[2],
        p = NA_real_,
        y.position = max(df[[value]]) * 1.02,
        p.signif = NA_character_,
        stringsAsFactors = FALSE
      )
    for (i in seq_along(groups)) {
      test$p[i] = result$test[[i]]$p.value
    }
    test$p.signif <- p.signif(test$p)
    ##Plotting
    plot_df <- data.frame(
      grouping = grouping,
      metric = df[[value]],
      factor = factor,
      stringsAsFactors = FALSE
    )
    result["plot"] <- list(
      ggplot2::ggplot(plot_df, ggplot2::aes(x = grouping, y = metric)) +
      ggplot2::scale_fill_brewer(palette = pal) +
      ggplot2::geom_boxplot(ggplot2::aes(fill = factor)) +
      ggplot2::labs(y = value, x = lab.x, fill = lab.legend) +
      ggpubr::stat_pvalue_manual(
        test,
        label = "p.signif",
        x = "grouping",
        hide.ns = TRUE
      )
    )

    return(mana_test(result, method = paste0("metric.individual (", method, ")"), call = match.call()))
  }

##metric.overall: overall test of one metric between two (or more) groups
##Usage: metric.overall(df, value, factor, method = "wilcox", paired = FALSE,
##                     ..., block = NULL)
##method = "kruskal" with paired = TRUE runs a Friedman test and then needs
##  `block` (subject IDs, one per row); without `block` it stops with advice.
##Returns list(test, plot).
##' Overall test of one metric between two (or more) groups.
##' @param df table of metrics (rows = samples).
##' @param value name of the metric column to test.
##' @param factor grouping factor, one value per sample.
##' @param method "wilcox" (default), "t" or "kruskal".
##' @param paired paired test (default FALSE); the two groups are paired in
##'   row order (the i-th row of each level). With method = "kruskal" and
##'   paired = TRUE a Friedman test runs and needs `block`.
##' @param pal palette for the boxes (default "Dark2").
##' @param lab.x optional x axis label.
##' @param lab.legend optional legend label.
##' @param block subject IDs for the Friedman branch (one per sample).
##' @return list(test, plot) of class mana_test.
##' @examples
##' ex <- mana_example()
##' metric.overall(ex$profile, "F1", ex$factor)
metric.overall <-
  function (df,
            value,
            factor,
            method = "wilcox",
            paired = FALSE,
            pal = "Dark2",
            lab.x = NULL,
            lab.legend = NULL,
            block = NULL) {
    need.packages(c("ggplot2", "ggpubr"))
    check.profile(df)
    check.factor(factor, nrow(df))
    method <- match.arg(method, c("t", "wilcox", "kruskal"))
    if (!is.character(value) || !value %in% colnames(df)) {
      stop("value must name a column of df", call. = FALSE)
    }
    if (method != "kruskal" && nlevels(factor) != 2) {
      stop("method = '", method, "' needs exactly 2 levels of factor, got ", nlevels(factor),
           call. = FALSE)
    }

    result <- list()

    if (method == "t") {
      if (stats::var.test(df[[value]] ~ factor)$p.value > 0.05) {
        result["test"] <-
          list(two.group.test(df[[value]], factor, method = "t",
                              paired = paired, var.equal = TRUE))
      } else {
        result["test"] <-
          list(two.group.test(df[[value]], factor, method = "t",
                              paired = paired))
      }
    } else if (method == "wilcox") {
      result["test"] <-
        list(two.group.test(df[[value]], factor, method = "wilcox",
                            paired = paired))
    } else if (method == "kruskal") {
      if (paired) {
        if (is.null(block)) {
          stop("method = 'kruskal' with paired = TRUE needs `block` (subject IDs) for a ",
               "Friedman test; for paired two-group data use method = 'wilcox'", call. = FALSE)
        }
        check.factor(block, nrow(df), arg = "block")
        result["test"] <-
          list(stats::friedman.test(df[[value]] ~ factor | block))
      } else {
        result["test"] <-
          list(stats::kruskal.test(df[[value]] ~ factor))
      }
    }
    ##Plotting
    plot_df <- data.frame(
      group = factor,
      metric = df[[value]],
      stringsAsFactors = FALSE
    )
    plot <- ggplot2::ggplot(plot_df,
                            ggplot2::aes(x = group, y = metric)) +
      ggplot2::scale_fill_brewer(palette = pal) +
      ggplot2::geom_boxplot(ggplot2::aes(fill = group)) +
      ggplot2::labs(y = value, x = lab.x, fill = lab.legend)
    ##Prepare data for labels of significance (two groups only)
    if (nlevels(factor) == 2) {
      test <-
        data.frame(
          group1 = levels(factor)[1],
          group2 = levels(factor)[2],
          p = result$test$p.value,
          y.position = max(df[[value]]) * 1.02,
          p.signif = NA_character_,
          stringsAsFactors = FALSE
        )
      test$p.signif <- p.signif(test$p)

      plot <- plot +
        ggpubr::stat_pvalue_manual(test, label = "p.signif", hide.ns = TRUE)
    }
    result["plot"] <- list(plot)

    return(mana_test(result, method = paste0("metric.overall (", method, ")"), call = match.call()))
  }

##multi.way.test: multi-group feature-wise test (Kruskal-Wallis)
##Usage: multi.way.test(df, factor, method = "kw", trim = TRUE)
##' Feature-wise multi-group test (Kruskal-Wallis) with per-group means.
##' @param df profile table (rows = samples, columns = features).
##' @param factor grouping factor, one value per sample.
##' @param method "kw" (Kruskal-Wallis, the only method so far).
##' @param trim drop features without a p value (default TRUE).
##' @return A mana_test data.frame: ID / p.value / Adj.p.value / group means.
##' @examples
##' ex <- mana_example()
##' multi.way.test(ex$profile, ex$factor)
multi.way.test <- function(df,
                           factor,
                           method = "kw",
                           trim = TRUE) {
  check.profile(df)
  check.factor(factor, nrow(df), reserved = c("ID", "p.value", "Adj.p.value"))
  method <- match.arg(method, "kw")
  ##Prepare a blank data.frame for results
  result <-
    data.frame(
      "ID" = colnames(df),
      "p.value" = NA_real_,
      "Adj.p.value" = NA_real_,
      stringsAsFactors = FALSE
    )
  for (lv in levels(factor)) {
    result[[lv]] <- NA_real_
  }
  skipped <- 0L
  ##Perform the tests
  for (i in seq_len(ncol(df))) {
    if (sum(df[[i]], na.rm = TRUE) == 0) {
      skipped <- skipped + 1L
      next()
    }
    temp <-
      stats::kruskal.test(df[[i]] ~ factor)
    result$p.value[i] <- temp$p.value
    m <- group.means(df[[i]], factor)
    result[i, names(m)] <- m
  }
  if (skipped > 0) {
    warning(skipped, " all-zero feature(s) skipped", call. = FALSE)
  }

  if (trim) {
    keep <- !is.na(result$p.value)
    if (sum(!keep) > 0) {
      warning("trim = TRUE: ", sum(!keep), " feature(s) without p-value dropped", call. = FALSE)
    }
    result <- result[keep, , drop = FALSE]
  }
  result$Adj.p.value <- stats::p.adjust(result$p.value, method = "fdr")

  return(mana_test(result, method = paste0("multi.way.test (", method, ")"), p.adjust = "fdr", call = match.call()))
}

##two.way.test: two-group feature-wise test with FDR and log2 fold change
##Usage: two.way.test(df, factor, method = "wilcox", alt = "two.sided",
##                   paired = FALSE, trim = TRUE, ncore = ...)
##method: "wilcox", "t" or "perm" (permutation, needs the perm package).
####ATTENTION: the permutation test (method = "perm") ignores variables with a
##  prevalence of zeros above 0.9 in either group; such skips are counted in a
##  warning. `alt` is honoured by all three methods.
##' Two-group feature-wise test with FDR and log2 fold change.
##' @param df profile table (rows = samples, columns = features).
##' @param factor two-group factor, one value per sample.
##' @param method "wilcox" (default), "t" or "perm" (permutation, needs perm).
##' @param alt "two.sided" (default), "less" or "greater".
##' @param paired paired test (default FALSE); the two groups are paired in
##'   row order (the i-th row of each level).
##' @param trim drop features without a p value (default TRUE).
##' @param ncore worker count for method = "perm".
##' @return A mana_test data.frame: ID / p.value / Adj.p.value / log2 fold
##'   change. Sparse features (prevalence below 0.1 in a group) are warned
##'   about, never filtered silently - see feature.filter().
##' @examples
##' ex <- mana_example()
##' two.way.test(ex$profile, ex$factor)
two.way.test <- function(df,
                         factor,
                         method = "wilcox",
                         alt = "two.sided",
                         paired = FALSE,
                         trim = TRUE,
                         ncore = default.ncore()) {
  check.profile(df)
  check.factor(factor, nrow(df))
  method <- match.arg(method, c("perm", "t", "wilcox"))
  alt <- match.arg(alt, c("two.sided", "less", "greater"))
  if (nlevels(factor) != 2) {
    stop("factor must have exactly 2 levels for two.way.test, got ", nlevels(factor),
         call. = FALSE)
  }
  if (method %in% c("t", "wilcox")) {
    ##B10: sparsity warning only - nothing is filtered here. The criterion is
    ##  the one of the "perm" branch: prevalence below 0.1 in at least one
    ##  group (all-zero features are already covered by the skip warning).
    prev_ok <- vapply(df, function(x) {
      prev <- group.prevalence(x, factor, 0)
      prev <- prev[!is.na(prev)]
      length(prev) > 0 && min(prev) >= 0.1 && sum(x, na.rm = TRUE) != 0
    }, logical(1))
    sparse <- names(prev_ok)[!prev_ok]
    if (length(sparse) > 0) {
      warning(length(sparse), " sparse feature(s): prevalence below 0.1 in at ",
              "least one group (", paste(utils::head(sparse, 5), collapse = ", "),
              if (length(sparse) > 5) ", ..." else "",
              "); their ", method, " p-values rest on heavily tied/zero-inflated ",
              "data and are unreliable. They are still tested (nothing is ",
              "filtered silently); consider feature.filter() first (B10)",
              call. = FALSE)
    }
  }

  ##Prepare a blank data.frame for results
  fc.name <- paste0("Fold.change.", paste(levels(factor), collapse = "/"))
  result <-
    data.frame(
      "ID" = colnames(df),
      "p.value" = NA_real_,
      "Adj.p.value" = NA_real_,
      stringsAsFactors = FALSE
    )
  result[[fc.name]] <- NA_real_
  skipped <- 0L
  ##Perform the tests
  if (method == "perm") {
    need.packages(c("perm", "foreach", "doParallel"))
    cl <- make.cluster(ncore)
    on.exit(stop.cluster(cl), add = TRUE)
    `%dopar%` <- foreach::`%dopar%`
    test <- foreach::foreach (
      i = seq_len(ncol(df)),
      .packages = "perm",
      .errorhandling = "pass",
      .inorder = TRUE
    ) %dopar% {
      values <- df[[i]]
      rare <- any(vapply(levels(factor), function(lv) {
        gv <- values[factor == lv]
        length(gv) > 0 && mean(gv == 0) > 0.9
      }, logical(1)))
      if (rare) {
        list(p.value = NA_real_, rare = TRUE)
      } else {
        list(p.value = perm::permTS(values ~ factor, alternative = alt)$p.value,
             rare = FALSE)
      }
    }
    err <- vapply(test, inherits, logical(1), "try-error")
    if (any(err)) {
      warning(sum(err), " feature(s) failed in the permutation test and were set to NA: ",
              paste(utils::head(colnames(df)[err], 5), collapse = ", "), call. = FALSE)
    }
    rare <- !err & vapply(test, function(x) isTRUE(x$rare), logical(1))
    if (any(rare)) {
      warning(sum(rare), " rare feature(s) skipped by the prevalence filter of method = 'perm'",
              call. = FALSE)
    }
    for (i in seq_len(ncol(df))) {
      if (err[i] || rare[i]) {
        result$p.value[i] <- NA_real_
      } else {
        result$p.value[i] <- test[[i]]$p.value
      }
    }
  } else if (method == "t") {
    for (i in seq_len(ncol(df))) {
      if (sum(df[[i]], na.rm = TRUE) == 0) {
        skipped <- skipped + 1L
        next()
      }
      if (stats::var.test(df[[i]] ~ factor)$p.value > 0.05) {
        temp <- two.group.test(df[[i]], factor, method = "t", paired = paired,
                               var.equal = TRUE, alternative = alt)
        result$p.value[i] <- temp$p.value
      } else {
        temp <- two.group.test(df[[i]], factor, method = "t", paired = paired,
                               alternative = alt)
        result$p.value[i] <- temp$p.value
      }
    }
  } else if (method == "wilcox") {
    for (i in seq_len(ncol(df))) {
      if (sum(df[[i]], na.rm = TRUE) == 0) {
        skipped <- skipped + 1L
        next()
      }
      temp <-
        two.group.test(df[[i]], factor, method = "wilcox", paired = paired,
                       alternative = alt)
      result$p.value[i] <- temp$p.value
    }
  }
  if (skipped > 0) {
    warning(skipped, " all-zero feature(s) skipped", call. = FALSE)
  }
  ##log2 fold change of the group means, with explicit zero handling
  result[[fc.name]] <- log2.fold.change(df, factor)

  if (trim) {
    keep <- !is.na(result$p.value)
    if (sum(!keep) > 0) {
      warning("trim = TRUE: ", sum(!keep), " feature(s) without p-value dropped", call. = FALSE)
    }
    result <- result[keep, , drop = FALSE]
  }
  result$Adj.p.value <- stats::p.adjust(result$p.value, method = "fdr")

  return(mana_test(result, method = paste0("two-group ", method, " test"), p.adjust = "fdr", call = match.call()))
}
