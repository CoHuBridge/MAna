##MAna module: features.R
##One of the R/ modules concatenated into the single-file distribution
##  func.R by tools/build_func.R; edit the modules, then rebuild.


##feature.filter: drop features below a prevalence threshold (B10)
##Usage: feature.filter(df, factor = NULL, min_prevalence = 0.1, min_abund = 0)
##A feature is present in a sample when its value is above `min_abund`; its
##  prevalence is the fraction of samples where it is present. With `factor`
##  a feature is kept only when its prevalence reaches `min_prevalence` in
##  every group (the same criterion as the prevalence filter of
##  two.way.test(method = "perm")); without `factor` the overall prevalence
##  decides. This helper is the documented precondition for the feature-wise
##  tests - nothing is filtered silently inside the test functions (B10).
##' Drop features below a prevalence threshold - the documented precondition
##' step for the feature-wise tests (nothing is filtered silently there).
##' @param df profile table (rows = samples, columns = features).
##' @param factor optional grouping factor: a feature is kept only when every
##'   group reaches `min_prevalence`; NULL decides on the overall prevalence.
##' @param min_prevalence minimum prevalence to keep (default 0.1).
##' @param min_abund value above which a sample counts as present (default 0).
##' @return The filtered profile table (same rows, kept columns).
##' @examples
##' ex <- mana_example()
##' feature.filter(ex$profile, ex$factor)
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

##unique.find: features present only in one group, with mean and prevalence
##Usage: unique.find(df, factor, subset)
##`subset` names the target group; a feature is unique when it is zero in all
##  other samples. Prevalence is the fraction of target samples with a value
##  above zero (1 when the target group has no zeros at all).
##' Features present in only one group, with mean and prevalence.
##' @param df profile table (rows = samples, columns = features).
##' @param factor grouping factor, one value per sample.
##' @param subset name of the target group (one level of `factor`).
##' @return A mana_test data.frame: ID / Mean / Prevalence.
##' @examples
##' ex <- mana_example()
##' unique.find(ex$profile, ex$factor, "Case")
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

  return(mana_test(result, method = "unique.find (group-unique features)", call = match.call()))
}
