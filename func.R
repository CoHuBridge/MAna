##MAna - R functions for Metagenomic Analyses and visualization
##Usage: source("func.R")
##
##Standard input of the analysis functions is a profile table (rows = samples,
##  columns = variables, rows/columns named) plus a factor of the same length,
##  the profile being a data.frame and the categorical variables factor/ordered.
####ATTENTION: formal arguments such as `factor` and `subset` deliberately share
##  names with base R functions (classic ecological stack convention, see
##  README.md). Every call to a function that could be shadowed is explicitly
##  qualified with base::/stats::, so nothing here depends on the function
##  lookup rules.
####ATTENTION: required libraries (vegan, ggplot2, ggpubr, igraph, foreach,
##  doParallel, perm) are checked at call time with requireNamespace(); only
##  install what the functions you use actually need.

##Internal helpers ----------------------------------------------------------

need.packages <- function(packages) {
  ##Stop with an actionable message when a suggested package is missing
  for (p in packages) {
    if (!requireNamespace(p, quietly = TRUE)) {
      stop("package '", p, "' is required here; install it with install.packages(\"",
           p, "\")", call. = FALSE)
    }
  }
  invisible(TRUE)
}

check.profile <- function(df, arg = "df") {
  ##Validate the standard profile table (rows = samples, columns = variables)
  if (!is.data.frame(df)) {
    stop(arg, " must be a data.frame", call. = FALSE)
  }
  if (nrow(df) == 0 || ncol(df) == 0) {
    stop(arg, " must have at least one row and one column", call. = FALSE)
  }
  if (is.null(colnames(df)) || any(colnames(df) == "") || anyDuplicated(colnames(df)) > 0) {
    stop(arg, " must have unique, non-empty column names (variable IDs)", call. = FALSE)
  }
  if (!all(vapply(df, is.numeric, logical(1)))) {
    stop(arg, " must have numeric columns only (the profile convention, see README.md)", call. = FALSE)
  }
  if (anyNA(df)) {
    warning(arg, " contains NA values; statistics may drop them or fail", call. = FALSE)
  }
  invisible(df)
}

check.factor <- function(factor, n = NULL, arg = "factor", reserved = NULL) {
  ##Validate a grouping factor; `reserved` guards result column name collisions
  if (!is.factor(factor)) {
    stop(arg, " must be a factor or ordered factor (the input convention, see README.md)",
         call. = FALSE)
  }
  if (!is.null(n) && length(factor) != n) {
    stop(arg, " must have length ", n, ", got ", length(factor), call. = FALSE)
  }
  if (!is.null(reserved) && any(levels(factor) %in% reserved)) {
    stop(arg, " has level names colliding with reserved result columns: ",
         paste(intersect(levels(factor), reserved), collapse = ", "), call. = FALSE)
  }
  invisible(factor)
}

p.signif <- function(p) {
  ##Significance stars shared by every annotation table (ns / * / ** / ***)
  out <- rep(NA_character_, length(p))
  out[!is.na(p) & p >= 0.05] <- "ns"
  out[!is.na(p) & p >= 0.01 & p < 0.05] <- "*"
  out[!is.na(p) & p >= 0.001 & p < 0.01] <- "**"
  out[!is.na(p) & p < 0.001] <- "***"
  out
}

group.means <- function(x, factor) {
  ##Per-level means named by the factor levels; empty levels give NA, not NaN
  vapply(levels(factor), function(lv) {
    sel <- !is.na(factor) & factor == lv
    if (!any(sel)) NA_real_ else mean(x[sel])
  }, numeric(1))
}

log2.fold.change <- function(df, factor) {
  ##log2 ratio of group means (levels(factor)[1] / levels(factor)[2]) per column
  ####ATTENTION: zero group means return Inf (numerator > 0) or NA (both zero)
  ##  with a warning - never a silent NaN.
  lv <- levels(factor)
  sel1 <- !is.na(factor) & factor == lv[1]
  sel2 <- !is.na(factor) & factor == lv[2]
  m1 <- vapply(df, function(x) mean(x[sel1]), numeric(1))
  m2 <- vapply(df, function(x) mean(x[sel2]), numeric(1))
  out <- log2(m1 / m2)
  both.zero <- !is.na(m1) & !is.na(m2) & m1 == 0 & m2 == 0
  out[both.zero] <- NA_real_
  zero.den <- !is.na(m2) & m2 == 0
  if (any(zero.den)) {
    warning("log2 fold change: ", sum(zero.den), " feature(s) have zero mean in group '",
            lv[2], "'; Inf returned where group '", lv[1], "' mean > 0, NA where both are zero",
            call. = FALSE)
  }
  out
}

group.prevalence <- function(x, factor, min_abund = 0) {
  ##Fraction of samples with a value above `min_abund`, per factor level
  vapply(levels(factor), function(lv) {
    gv <- x[!is.na(factor) & factor == lv]
    if (length(gv) == 0) NA_real_ else mean(gv > min_abund)
  }, numeric(1))
}

resolve.covar <- function(covar, df, env = parent.frame()) {
  ##Normalize `covar` to a covariate data.frame (A6). Accepted forms: a
  ##  data.frame/matrix of covariates (one row per sample, any number of
  ##  columns) or a non-empty character vector of names. Names are taken from
  ##  the columns of `df` first (the natural expectation) and otherwise
  ##  resolved in the calling environment (the legacy global vector form).
  ##  Returns list(data, from_df): the covariate table plus the names consumed
  ##  from `df` (those columns are covariates, not features under test).
  reserved <- c(".resp", ".grp")
  from_df <- character(0)
  if (is.matrix(covar)) {
    covar <- as.data.frame(covar, stringsAsFactors = FALSE)
  }
  if (is.data.frame(covar)) {
    cov_df <- covar
  } else if (is.character(covar) && length(covar) >= 1 && !anyNA(covar)) {
    if (anyDuplicated(covar) > 0) {
      stop("covar names must be unique", call. = FALSE)
    }
    from_df <- intersect(covar, colnames(df))
    cols <- lapply(covar, function(nm) {
      if (nm %in% colnames(df)) {
        return(df[[nm]])
      }
      val <- tryCatch(get(nm, envir = env, inherits = TRUE),
                      error = function(e) NULL)
      if (is.null(val)) {
        stop("covariate '", nm, "' is not a column of df and no object of that ",
             "name was found in the calling environment; pass a covariate ",
             "data.frame to `covar` instead", call. = FALSE)
      }
      if (length(val) != nrow(df)) {
        stop("covariate '", nm, "' must have length ", nrow(df),
             " (one per row of df), got ", length(val), call. = FALSE)
      }
      val
    })
    names(cols) <- covar
    cov_df <- data.frame(cols, check.names = FALSE, stringsAsFactors = FALSE)
  } else {
    stop("covar must be a data.frame/matrix of covariates or a non-empty ",
         "character vector of names", call. = FALSE)
  }
  ##Shared validation of the covariate table
  if (nrow(cov_df) != nrow(df)) {
    stop("covar must have ", nrow(df), " rows (one per row of df), got ",
         nrow(cov_df), call. = FALSE)
  }
  if (ncol(cov_df) < 1) {
    stop("covar must contain at least one covariate column", call. = FALSE)
  }
  if (is.null(colnames(cov_df)) || any(colnames(cov_df) == "") ||
      anyDuplicated(colnames(cov_df)) > 0) {
    stop("covar must have unique, non-empty column names", call. = FALSE)
  }
  if (any(colnames(cov_df) %in% reserved)) {
    stop("covar column names collide with internal model names: ",
         paste(intersect(colnames(cov_df), reserved), collapse = ", "),
         call. = FALSE)
  }
  bad <- vapply(cov_df, function(x) {
    !(is.numeric(x) || is.factor(x) || is.character(x) || is.logical(x))
  }, logical(1))
  if (any(bad)) {
    stop("covar columns must be numeric, factor, character or logical: ",
         paste(colnames(cov_df)[bad], collapse = ", "), call. = FALSE)
  }
  ##character columns become factors so lm stays quiet and explicit
  cov_df[] <- lapply(cov_df, function(x) if (is.character(x)) base::factor(x) else x)
  if (anyNA(cov_df)) {
    warning("covar contains NA values; lm will drop the affected rows", call. = FALSE)
  }
  list(data = cov_df, from_df = from_df)
}

row.subset <- function(x, keep) {
  ##Keep rows of a table (or elements of a vector) by a logical vector
  if (is.data.frame(x) || is.matrix(x)) {
    if (length(keep) != nrow(x)) {
      stop("factor length (", length(keep), ") does not match the number of rows of the table (",
           nrow(x), ")", call. = FALSE)
    }
    return(x[keep, , drop = FALSE])
  }
  if (length(keep) != length(x)) {
    stop("factor length (", length(keep), ") does not match the length of the element (",
         length(x), ")", call. = FALSE)
  }
  x[keep]
}

default.ncore <- function() {
  ##Default worker count: option "mc.cores", else all cores but one
  n <- getOption("mc.cores")
  if (!is.null(n)) {
    return(max(1L, as.integer(n)[1]))
  }
  n <- parallel::detectCores()
  if (is.na(n)) {
    n <- 1L
  }
  max(1L, n - 1L)
}

make.cluster <- function(ncore = default.ncore()) {
  ##Start a PSOCK cluster and register it as the foreach backend
  ncore <- as.integer(ncore)[1]
  if (is.na(ncore) || ncore < 1) {
    stop("ncore must be a positive integer", call. = FALSE)
  }
  cl <- parallel::makeCluster(ncore)
  doParallel::registerDoParallel(cl)
  cl
}

stop.cluster <- function(cl) {
  ##Stop the cluster and restore the sequential foreach backend
  parallel::stopCluster(cl)
  foreach::registerDoSEQ()
  invisible(NULL)
}

##Analysis functions (alphabetical) -----------------------------------------

##ancova.test: feature-wise ANCOVA, testing `factor` with covariates `covar`
##Usage: ancova.test(df, factor, covar, trim = TRUE)
##`covar` is a covariate data.frame/matrix (any number of columns, one row per
##  sample) or a non-empty character vector of names. Names are resolved from
##  the columns of `df` first - such columns are consumed as covariates and
##  excluded from testing - and otherwise from the calling environment (the
##  legacy global vector form, still supported). Nothing outside the arguments
##  is required (A6).
ancova.test <- function(df, factor, covar, trim = TRUE) {
  check.profile(df)
  check.factor(factor, nrow(df), reserved = c("ID", "p.value", "Adj.p.value"))
  cv <- resolve.covar(covar, df, env = parent.frame())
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

  return(result)
}

##anova.test: feature-wise one-way ANOVA on `factor`
##Usage: anova.test(df, factor, trim = TRUE)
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

  return(result)
}

##b.diver: within-group pairwise beta diversity with a significance test
##Usage: b.diver(df, factor, method = "bray", ...)
##Returns list(test, plot).
####ATTENTION: the pairwise distances of one group share samples, so the
##  wilcox/kruskal p-values are anti-conservative (pseudoreplication). The
##  default is kept for continuity; a betadisper-based upgrade is planned.
b.diver <-
  function(df,
           factor,
           method = "bray",
           pal = "Dark2",
           lab.x = NULL,
           lab.legend = NULL)
  {
    need.packages(c("vegan", "ggplot2", "ggpubr"))
    check.profile(df)
    check.factor(factor, nrow(df))
    ##Split the input data.frame by the factor
    dist_list <- do.call(rbind, lapply(levels(factor), function(lv) {
      df_sub <- row.subset(df, !is.na(factor) & factor == lv)
      if (nrow(df_sub) < 2) {
        warning("group '", lv, "' has fewer than 2 samples; no within-group distances",
                call. = FALSE)
        return(NULL)
      }
      data.frame(
        dist = as.numeric(vegan::vegdist(df_sub, method = method)),
        group = base::factor(lv, levels = levels(factor)),
        stringsAsFactors = FALSE
      )
    }))
    if (is.null(dist_list) || nrow(dist_list) == 0) {
      stop("no group has enough samples to compute within-group distances", call. = FALSE)
    }

    result <- list()

    if (length(levels(factor)) == 2) {
      ##While there are two groups in the factor
      result["test"] <-
        list(stats::wilcox.test(dist ~ group, data = dist_list))
      test <-
        data.frame(
          group1 = levels(factor)[1],
          group2 = levels(factor)[2],
          p = result$test$p.value,
          y.position = max(dist_list$dist) * 1.02,
          p.signif = NA_character_,
          stringsAsFactors = FALSE
        )
      test$p.signif <- p.signif(test$p)

      result["plot"] <- list(
        ggplot2::ggplot(dist_list, ggplot2::aes(x = group, y = dist)) +
          ggplot2::scale_fill_brewer(palette = pal) +
          ggplot2::geom_boxplot(ggplot2::aes(fill = group)) +
          ggplot2::labs(x = lab.x, y = "Beta Diversity", fill = lab.legend) +
          ggpubr::stat_pvalue_manual(test, label = "p.signif", hide.ns = TRUE)
      )
    } else {
      ##While there are three or more groups in the factor
      result["test"] <-
        list(stats::kruskal.test(dist ~ group, data = dist_list))

      result["plot"] <- list(
        ggplot2::ggplot(dist_list, ggplot2::aes(x = group, y = dist)) +
          ggplot2::scale_fill_brewer(palette = pal) +
          ggplot2::geom_boxplot(ggplot2::aes(fill = group)) +
          ggplot2::labs(x = lab.x, y = "Beta Diversity", fill = lab.legend)
      )
    }

    return(result)
  }

##build.network: co-occurrence network from aligned correlation and p matrices
##Usage: build.network(cor_matrix, p_matrix, p.cutoff = 0.05, cor.cutoff = 0.6,
##                     cor.perfect = 0.9999, p.adjust.method = "BH")
##The two matrices must share the same square shape and dimnames; the upper
##  triangle is turned into an explicit edge table (ID1 / ID2 / cor / p).
build.network <- function(cor_matrix,
                          p_matrix,
                          p.cutoff = 0.05,
                          cor.cutoff = 0.6,
                          cor.perfect = 0.9999,
                          p.adjust.method = "BH") {
  need.packages("igraph")
  cor_matrix <- as.matrix(cor_matrix)
  p_matrix <- as.matrix(p_matrix)
  if (!is.numeric(cor_matrix) || !is.numeric(p_matrix)) {
    stop("cor_matrix and p_matrix must be numeric", call. = FALSE)
  }
  if (nrow(cor_matrix) != ncol(cor_matrix)) {
    stop("cor_matrix must be square", call. = FALSE)
  }
  if (!identical(dim(cor_matrix), dim(p_matrix))) {
    stop("cor_matrix and p_matrix must have identical dimensions", call. = FALSE)
  }
  if (is.null(rownames(cor_matrix)) || is.null(colnames(cor_matrix))) {
    stop("cor_matrix must have row and column names (variable IDs)", call. = FALSE)
  }
  if (!identical(rownames(cor_matrix), colnames(cor_matrix))) {
    stop("cor_matrix row and column names must be identical", call. = FALSE)
  }
  if (!identical(dimnames(cor_matrix), dimnames(p_matrix))) {
    stop("cor_matrix and p_matrix must carry identical dimnames", call. = FALSE)
  }
  ##Build the edge table from the upper triangle, by name and never by position
  idx <- which(upper.tri(cor_matrix), arr.ind = TRUE)
  cor_p_table <- data.frame(
    ID1 = rownames(cor_matrix)[idx[, 1]],
    ID2 = colnames(cor_matrix)[idx[, 2]],
    cor = cor_matrix[idx],
    p = p_matrix[idx],
    stringsAsFactors = FALSE
  )
  cor_p_table$p <- stats::p.adjust(cor_p_table$p, method = p.adjust.method)
  cor_p_table <- subset(cor_p_table, subset = cor_p_table$p < p.cutoff)
  cor_p_table <- subset(cor_p_table, subset = abs(cor_p_table$cor) < cor.perfect)
  cor_p_table <- subset(cor_p_table, subset = abs(cor_p_table$cor) > cor.cutoff)
  if (nrow(cor_p_table) == 0) {
    stop("no pair passes the filters (adjusted p < ", p.cutoff, ", |cor| > ", cor.cutoff,
         ", |cor| < ", cor.perfect, "); relax the cutoffs", call. = FALSE)
  }
  network_graph <-
    igraph::graph_from_edgelist(as.matrix(cor_p_table[, c("ID1", "ID2")]), directed = FALSE)
  network_graph <- igraph::set_edge_attr(network_graph, "weight",
                                         value = abs(cor_p_table$cor))
  network_graph <- igraph::simplify(network_graph)

  fine = 100
  palette = grDevices::colorRampPalette(c("#56B4E9", "#E69F00"))

  eig <- igraph::eigen_centrality(network_graph)$vector
  eigColor <- palette(fine)[as.numeric(cut(eig, breaks = fine))]
  bet <- igraph::betweenness(network_graph)
  betColor <- palette(fine)[as.numeric(cut(bet, breaks = fine))]

  result <- list()
  result["networkGraph"] <- list(network_graph)
  result["eig"] <- list(eig)
  result["eigColor"] <- list(eigColor)
  result["bet"] <- list(bet)
  result["betColor"] <- list(betColor)

  return(result)
}

##dataset.subset: keep the samples where factor %in% subset, in every table
##Usage: dataset.subset(dataset, factor, subset)
##`dataset` is a named (possibly nested) list of profile/factor tables.
dataset.subset <- function (dataset, factor, subset) {
  if (!is.list(dataset) || is.null(names(dataset)) || any(names(dataset) == "")) {
    stop("dataset must be a named (possibly nested) list of tables", call. = FALSE)
  }
  check.factor(factor)
  keep <- factor %in% subset

  result <- list()

  for (i in names(dataset)) {
    if (is.list(dataset[[i]]) && !is.data.frame(dataset[[i]])) {
      result[[i]] <- lapply(dataset[[i]], row.subset, keep = keep)
      names(result[[i]]) = names(dataset[[i]])
    } else {
      result[[i]] <- row.subset(dataset[[i]], keep = keep)
    }
  }

  return(result)
}

##dataset.trim: drop the samples whose factor is NA, in every table
##Usage: dataset.trim(dataset, factor)
dataset.trim <- function (dataset, factor) {
  if (!is.list(dataset) || is.null(names(dataset)) || any(names(dataset) == "")) {
    stop("dataset must be a named (possibly nested) list of tables", call. = FALSE)
  }
  check.factor(factor)
  keep <- !is.na(factor)

  result <- list()

  for (i in names(dataset)) {
    if (is.list(dataset[[i]]) && !is.data.frame(dataset[[i]])) {
      result[[i]] <- lapply(dataset[[i]], row.subset, keep = keep)
      names(result[[i]]) = names(dataset[[i]])
    } else {
      result[[i]] <- row.subset(dataset[[i]], keep = keep)
    }
  }

  return(result)
}

##feature.filter: drop features below a prevalence threshold (B10)
##Usage: feature.filter(df, factor = NULL, min_prevalence = 0.1, min_abund = 0)
##A feature is present in a sample when its value is above `min_abund`; its
##  prevalence is the fraction of samples where it is present. With `factor`
##  a feature is kept only when its prevalence reaches `min_prevalence` in
##  every group (the same criterion as the prevalence filter of
##  two.way.test(method = "perm")); without `factor` the overall prevalence
##  decides. This helper is the documented precondition for the feature-wise
##  tests - nothing is filtered silently inside the test functions (B10).
feature.filter <- function(df, factor = NULL, min_prevalence = 0.1, min_abund = 0) {
  check.profile(df)
  if (!is.numeric(min_prevalence) || length(min_prevalence) != 1 ||
      is.na(min_prevalence) || min_prevalence < 0 || min_prevalence > 1) {
    stop("min_prevalence must be a single number in [0, 1]", call. = FALSE)
  }
  if (!is.numeric(min_abund) || length(min_abund) != 1 || is.na(min_abund)) {
    stop("min_abund must be a single number", call. = FALSE)
  }
  if (is.null(factor)) {
    keep <- vapply(df, function(x) mean(x > min_abund) >= min_prevalence,
                   logical(1))
  } else {
    check.factor(factor, nrow(df))
    keep <- vapply(df, function(x) {
      prev <- group.prevalence(x, factor, min_abund)
      prev <- prev[!is.na(prev)]
      length(prev) > 0 && min(prev) >= min_prevalence
    }, logical(1))
  }
  dropped <- names(keep)[!keep]
  if (length(dropped) > 0) {
    warning("feature.filter: ", length(dropped), " of ", length(keep),
            " feature(s) below the prevalence threshold dropped: ",
            paste(utils::head(dropped, 5), collapse = ", "),
            if (length(dropped) > 5) ", ..." else "",
            call. = FALSE)
  }
  df[, keep, drop = FALSE]
}

##metric.individual: two-group test of one metric within each level of `grouping`
##Usage: metric.individual(df, grouping, value, factor, method = "wilcox",
##                        paired = FALSE, ...)
##Returns list(test, plot); `value` names the metric column of df.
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
        if (stats::var.test(df[[value]] ~ factor, subset = grouping == i)$p.value > 0.05) {
          stats::t.test(
            df[[value]] ~ factor,
            subset = grouping == i,
            paired = paired,
            var.equal = TRUE
          )
        } else {
          stats::t.test(df[[value]] ~ factor,
                        subset = grouping == i,
                        paired = paired)
        }
      })
      names(result$test) <- groups
    } else if (method == "wilcox") {
      result$test <- lapply(groups, function(i) {
        stats::wilcox.test(df[[value]] ~ factor,
                           subset = grouping == i,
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

    return(result)
  }

##metric.overall: overall test of one metric between two (or more) groups
##Usage: metric.overall(df, value, factor, method = "wilcox", paired = FALSE,
##                     ..., block = NULL)
##method = "kruskal" with paired = TRUE runs a Friedman test and then needs
##  `block` (subject IDs, one per row); without `block` it stops with advice.
##Returns list(test, plot).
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
          list(stats::t.test(df[[value]] ~ factor,
                             var.equal = TRUE,
                             paired = paired))
      } else {
        result["test"] <-
          list(stats::t.test(df[[value]] ~ factor,
                             paired = paired))
      }
    } else if (method == "wilcox") {
      result["test"] <-
        list(stats::wilcox.test(df[[value]] ~ factor,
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

    return(result)
  }

##multi.adonis: pairwise PERMANOVA (adonis2) across the groups of `factors`
##Usage: multi.adonis(x, factors, sim.method, p.adjust.m, by = "terms",
##                   strata = NULL)
##`by = "terms"` reproduces the sequential sums of squares of the retired
##  vegan::adonis; `by = "margin"` gives marginal tests instead.
multi.adonis <- function(x, factors, sim.method, p.adjust.m,
                         by = "terms", strata = NULL)
{
  need.packages("vegan")
  if (!(is.matrix(x) || is.data.frame(x))) {
    stop("x must be a community/profile matrix or data.frame", call. = FALSE)
  }
  x <- as.matrix(x)
  if (length(factors) != nrow(x)) {
    stop("factors must have length nrow(x)", call. = FALSE)
  }
  if (!is.null(by)) {
    by <- match.arg(by, c("terms", "margin"))
  }
  co = as.matrix(combn(unique(as.character(factors)), 2))
  pairs = c()
  F.Model = c()
  R2 = c()
  p.value = c()

  for (elem in seq_len(ncol(co))) {
    g1 <- as.character(co[1, elem])
    g2 <- as.character(co[2, elem])
    sel <- as.character(factors) %in% c(g1, g2)
    d <- data.frame(grp = droplevels(base::factor(factors[sel])))
    ad <- vegan::adonis2(x[sel, ] ~ grp, data = d, method = sim.method, by = by,
                         strata = if (is.null(strata)) NULL else strata[sel])
    pairs = c(pairs, paste(g1, 'vs', g2))
    F.Model = c(F.Model, ad["grp", "F"])
    R2 = c(R2, ad["grp", "R2"])
    p.value = c(p.value, ad["grp", "Pr(>F)"])
  }
  p.adjusted <- stats::p.adjust(p.value, method = p.adjust.m)
  pairw.res <- data.frame(pairs, F.Model, R2, p.value, p.adjusted)
  return(pairw.res)
}

##multi.co.adonis: pairwise PERMANOVA (adonis2) adjusted for `covariant`
##Usage: multi.co.adonis(x, covariant, factors, sim.method, p.adjust.m,
##                      by = "terms", strata = NULL)
##The covariate enters the model first, the factor is read from its term row.
multi.co.adonis <-
  function(x,
           covariant,
           factors,
           sim.method,
           p.adjust.m,
           by = "terms",
           strata = NULL)
  {
    need.packages("vegan")
    if (!(is.matrix(x) || is.data.frame(x))) {
      stop("x must be a community/profile matrix or data.frame", call. = FALSE)
    }
    x <- as.matrix(x)
    if (length(factors) != nrow(x) || length(covariant) != nrow(x)) {
      stop("covariant and factors must have length nrow(x)", call. = FALSE)
    }
    if (!is.null(by)) {
      by <- match.arg(by, c("terms", "margin"))
    }
    co = as.matrix(combn(unique(as.character(factors)), 2))
    pairs = c()
    F.Model = c()
    R2 = c()
    p.value = c()

    for (elem in seq_len(ncol(co))) {
      g1 <- as.character(co[1, elem])
      g2 <- as.character(co[2, elem])
      sel <- as.character(factors) %in% c(g1, g2)
      d <- data.frame(cov = covariant[sel],
                      grp = droplevels(base::factor(factors[sel])))
      ad <- vegan::adonis2(x[sel, ] ~ cov + grp, data = d, method = sim.method, by = by,
                           strata = if (is.null(strata)) NULL else strata[sel])
      pairs = c(pairs, paste(g1, 'vs', g2))
      F.Model = c(F.Model, ad["grp", "F"])
      R2 = c(R2, ad["grp", "R2"])
      p.value = c(p.value, ad["grp", "Pr(>F)"])
    }
    p.adjusted <- stats::p.adjust(p.value, method = p.adjust.m)
    pairw.res <- data.frame(pairs, F.Model, R2, p.value, p.adjusted)
    return(pairw.res)
  }

##multi.way.test: multi-group feature-wise test (Kruskal-Wallis)
##Usage: multi.way.test(df, factor, method = "kw", trim = TRUE)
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

  return(result)
}

##nmds.plot: NMDS ordination with confidence ellipses
##Usage: nmds.plot(df, color, shape, method = "bray", ...)
##Returns a ggplot object; `method` is the distance passed to metaMDS.
nmds.plot <-
  function(df,
           color,
           shape,
           method = "bray",
           shape_palette = c(10, 15),
           pal = "Dark2",
           conf = 0.95,
           alpha = 0.8,
           lab.shape = NULL,
           lab.color = NULL)
  {
    need.packages(c("vegan", "ggplot2"))
    check.profile(df)
    if (length(color) != nrow(df)) {
      stop("color must have length nrow(df)", call. = FALSE)
    }
    if (length(shape) != nrow(df)) {
      stop("shape must have length nrow(df)", call. = FALSE)
    }

    temp <- vegan::metaMDS(df, distance = method)
    mds <- as.data.frame(temp$points)
    mds$color <- color
    mds$shape <- shape
    result <- ggplot2::ggplot(mds,
                     ggplot2::aes(
                       x = MDS1,
                       y = MDS2,
                       color = color,
                       shape = shape
                     )) +
      ggplot2::scale_shape_manual(values = shape_palette) +
      ggplot2::scale_color_brewer(palette = pal) +
      ggplot2::geom_point(size = 2, alpha = alpha) +
      ggplot2::stat_ellipse(level = conf) +
      ggplot2::labs(
        x = "MDS1",
        y = "MDS2",
        color = lab.color,
        shape = lab.shape,
        title = paste("Stress =", round(temp$stress, 4))
      )
    return(result)
  }

##pathway.cov: fraction of each pathway's KO covered by ko_list
##Usage: pathway.cov(ko_list, pathway_list, ncore = ...)
##`pathway_list` is the pathway table of pathway.list.xlsx (map / ko_count / ko
##  / anno); the result follows its row order.
pathway.cov <- function(ko_list, pathway_list, ncore = default.ncore()) {
  if (!is.character(ko_list)) {
    stop("ko_list must be a character vector of KO identifiers", call. = FALSE)
  }
  if (!is.data.frame(pathway_list) || !all(c("ko_count", "ko") %in% colnames(pathway_list))) {
    stop("pathway_list must be a data.frame with columns map / ko_count / ko (see pathway.list.xlsx)",
         call. = FALSE)
  }
  cl <- make.cluster(ncore)
  on.exit(stop.cluster(cl), add = TRUE)
  `%dopar%` <- foreach::`%dopar%`
  result <-
    foreach::foreach(k = seq_len(nrow(pathway_list)), .combine = "c") %dopar% {
      ko <- strsplit(pathway_list$ko[k], split = ",", fixed = TRUE)[[1]]
      length(intersect(ko, ko_list)) / pathway_list$ko_count[k]
    }

  return(result)
}

##pcoa.plot: PCoA ordination with confidence ellipses
##Usage: pcoa.plot(df, color, shape, method = "bray", ...)
##Returns a ggplot object.
pcoa.plot <-
  function(df,
           color,
           shape,
           method = "bray",
           pal = "Dark2",
           shape_palette = c(10, 15),
           conf = 0.95,
           alpha = 0.8,
           lab.shape = NULL,
           lab.color = NULL)
  {
    need.packages(c("vegan", "ggplot2"))
    check.profile(df)
    if (length(color) != nrow(df)) {
      stop("color must have length nrow(df)", call. = FALSE)
    }
    if (length(shape) != nrow(df)) {
      stop("shape must have length nrow(df)", call. = FALSE)
    }

    dm <- vegan::vegdist(df, method = method)
    pco_list <- stats::cmdscale(dm, k = 2, eig = TRUE)
    eig <- signif(pco_list$eig / sum(pco_list$eig) * 100, 2)
    pco_label <- paste("PCo", 1:2, ": ", eig[1:2], "%", sep = "")
    pco <- data.frame(
      Dim1 = pco_list$points[, 1],
      Dim2 = pco_list$points[, 2],
      color = color,
      shape = shape
    )

    result <-
      ggplot2::ggplot(pco, ggplot2::aes(
        x = Dim1,
        y = Dim2,
        color = color,
        shape = shape
      )) +
      ggplot2::scale_shape_manual(values = shape_palette) +
      ggplot2::scale_color_brewer(palette = pal) +
      ggplot2::geom_point(size = 2, alpha = alpha) +
      ggplot2::stat_ellipse(level = conf) +
      ggplot2::labs(
        x = pco_label[1],
        y = pco_label[2],
        color = lab.color,
        shape = lab.shape
      )

    return(result)
  }

##two.way.test: two-group feature-wise test with FDR and log2 fold change
##Usage: two.way.test(df, factor, method = "wilcox", alt = "two.sided",
##                   paired = FALSE, trim = TRUE, ncore = ...)
##method: "wilcox", "t" or "perm" (permutation, needs the perm package).
####ATTENTION: the permutation test (method = "perm") ignores variables with a
##  prevalence of zeros above 0.9 in either group; such skips are counted in a
##  warning. `alt` is honoured by all three methods.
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
        temp <- stats::t.test(df[[i]] ~ factor,
                              var.equal = TRUE, paired = paired, alternative = alt)
        result$p.value[i] <- temp$p.value
      } else {
        temp <- stats::t.test(df[[i]] ~ factor,
                              paired = paired, alternative = alt)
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
        stats::wilcox.test(df[[i]] ~ factor, paired = paired, alternative = alt)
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

  return(result)
}

##unique.find: features present only in one group, with mean and prevalence
##Usage: unique.find(df, factor, subset)
##`subset` names the target group; a feature is unique when it is zero in all
##  other samples. Prevalence is the fraction of target samples with a value
##  above zero (1 when the target group has no zeros at all).
unique.find <- function(df, factor, subset) {
  check.profile(df)
  check.factor(factor, nrow(df))
  if (length(subset) != 1) {
    stop("subset must name exactly one level of factor", call. = FALSE)
  }
  result <- data.frame("ID" = character(0), "Mean" = numeric(0), "Prevalence" = numeric(0),
                       stringsAsFactors = FALSE)

  in.group <- !is.na(factor) & factor == subset
  out.group <- !is.na(factor) & factor != subset

  for (i in seq_len(ncol(df))) {
    x <- df[[i]]
    if (sum(x[out.group]) == 0) {
      in.values <- x[in.group]
      prev <- mean(in.values > 0)
      result <- rbind(result, data.frame(
        "ID" = colnames(df)[i],
        "Mean" = mean(in.values),
        "Prevalence" = prev,
        stringsAsFactors = FALSE
      ))
    }
  }

  return(result)
}

##z.score.rep: pathway-level Z-score enrichment of one-sided permutation tests
##Usage: z.score.rep(df, factor, pathway_list, cutoff = 0.95, cov = 0.5,
##                  n.perm = 1000, seed = 125, ncore = ...)
##`pathway_list` is the pathway table of pathway.list.xlsx (map / ko_count / ko
##  / anno). The zero model is reproducible through `seed`; results carry both
##  raw and FDR-adjusted p values derived from the adjusted Z scores.
z.score.rep <- function(df, factor, pathway_list, cutoff = 0.95, cov = 0.5,
                        n.perm = 1000, seed = 125, ncore = default.ncore()) {
  check.profile(df)
  check.factor(factor, nrow(df))
  if (!is.data.frame(pathway_list) || !all(c("map", "ko_count", "ko") %in% colnames(pathway_list))) {
    stop("pathway_list must be a data.frame with columns map / ko_count / ko (see pathway.list.xlsx)",
         call. = FALSE)
  }
  if (!is.numeric(cutoff) || length(cutoff) != 1 || cutoff <= 0 || cutoff >= 1) {
    stop("cutoff must be a single number in (0, 1)", call. = FALSE)
  }
  n.perm <- as.integer(n.perm)[1]
  if (is.na(n.perm) || n.perm < 1) {
    stop("n.perm must be a positive integer", call. = FALSE)
  }

  temp_test <- two.way.test(df,
                            factor,
                            method = "perm",
                            alt = "greater",
                            ncore = ncore)
  ##Truncate p = 0 so that the normal quantile stays finite
  temp_test$Z.score <- stats::qnorm(pmax(temp_test$p.value, .Machine$double.eps),
                                    lower.tail = FALSE)
  temp_test <- temp_test[!is.na(temp_test$Z.score) & temp_test$Z.score > -Inf, , drop = FALSE]

  ##Pathway coverage first (its cluster is closed before the next one opens)
  temp_cov <- pathway.cov(colnames(df), pathway_list, ncore = ncore)

  cl <- make.cluster(ncore)
  on.exit(stop.cluster(cl), add = TRUE)
  `%dopar%` <- foreach::`%dopar%`
  temp_z <-
    foreach::foreach (i = seq_len(nrow(pathway_list)), .combine = "c") %dopar% {
      sum(temp_test$Z.score[temp_test$ID %in% unlist(strsplit(pathway_list$ko[i], ","))]) / sqrt(pathway_list$ko_count[i])
    }
  names(temp_z) <- pathway_list$map
  ##Reproducible zero model: one seed per pathway drawn from `seed`
  seeds <- local({
    set.seed(seed)
    sample.int(.Machine$integer.max, nrow(pathway_list))
  })
  temp_z.adj <-
    foreach::foreach (i = seq_len(nrow(pathway_list)), .combine = "c") %dopar% {
      set.seed(seeds[i])
      temp = 0
      for (j in seq_len(n.perm)) {
        temp[j] <-
          sum(sample(temp_test$Z.score, pathway_list$ko_count[i])) / sqrt(pathway_list$ko_count[i])
      }
      (temp_z[i] - mean(temp)) / sd(temp)
    }

  result <- as.data.frame(cbind(temp_z, temp_z.adj, temp_cov))
  colnames(result) <- c("z.score", "z.score.adj", "pathway.cov")
  ##Two-sided p values from the adjusted Z scores, FDR-corrected over pathways
  result$p.value <- 2 * stats::pnorm(-abs(result$z.score.adj))
  result$Adj.p.value <- stats::p.adjust(result$p.value, method = "fdr")

  keep <- result$pathway.cov > cov &
    abs(result$z.score.adj) > stats::qnorm(1 - (1 - cutoff) / 2)
  result <- result[keep, , drop = FALSE]

  return(result)
}
