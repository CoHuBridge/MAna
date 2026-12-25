##MAna module: beta-diversity.R
##One of the R/ modules concatenated into the single-file distribution
##  func.R by tools/build_func.R; edit the modules, then rebuild.


##b.diver: beta diversity with a significance test
##' Beta diversity between groups: a proper dispersion test by default
##' (vegan::betadisper + permutest on the distances to the group centroid),
##' or the legacy wilcox/kruskal on within-group pairwise distances.
##' @param df profile table (rows = samples, columns = features).
##' @param factor grouping factor, one value per sample.
##' @param method distance passed to vegan::vegdist (default "bray").
##' @param pal palette for the boxes (default "Dark2").
##' @param lab.x optional x axis label.
##' @param lab.legend optional legend label.
##' @param test "betadisper" (default since v0.2.0) or "pairwise".
##' @param n.perm permutations of the betadisper test (default 999).
##' @return list(test, plot) of class mana_test: `test` is the permutest
##'   object (betadisper) or the wilcox/kruskal htest (pairwise), `plot` the
##'   matching ggplot.
##' @details test = "pairwise" keeps the v0.1.x behaviour. Its pairwise
##'   distances share samples, so its p-values are anti-conservative
##'   (pseudoreplication) - kept for continuity only.
##' @examples
##' ex <- mana_example()
##' b.diver(ex$profile, ex$factor)
##' b.diver(ex$profile, ex$factor, test = "pairwise")
b.diver <-
  function(df,
           factor,
           method = "bray",
           pal = "Dark2",
           lab.x = NULL,
           lab.legend = NULL,
           test = "betadisper",
           n.perm = 999)
  {
    need.packages(c("vegan", "ggplot2", "ggpubr"))
    check.profile(df)
    check.factor(factor, nrow(df))
    test <- match.arg(test, c("betadisper", "pairwise"))
    if (!is.numeric(n.perm) || length(n.perm) != 1 || is.na(n.perm) || n.perm < 1) {
      stop("n.perm must be a positive number of permutations", call. = FALSE)
    }

    result <- list()

    if (test == "betadisper") {
      ##Dispersion test: distances to the group centroid, no pseudoreplication
      keep <- !is.na(factor)
      if (sum(!keep) > 0) {
        warning(sum(!keep), " sample(s) with NA factor dropped before betadisper",
                call. = FALSE)
      }
      df2 <- row.subset(df, keep)
      f2 <- droplevels(factor[keep])
      if (nlevels(f2) < 2) {
        stop("betadisper needs at least 2 groups of samples", call. = FALSE)
      }
      bd <- vegan::betadisper(vegan::vegdist(df2, method = method), f2)
      pt <- vegan::permutest(bd, permutations = n.perm)
      p <- pt$tab["Groups", "Pr(>F)"]
      dist_list <- data.frame(
        dist = as.numeric(bd$distances),
        group = f2,
        stringsAsFactors = FALSE
      )
      result["test"] <- list(pt)
      result["plot"] <- list(
        ggplot2::ggplot(dist_list, ggplot2::aes(x = group, y = dist)) +
          ggplot2::scale_fill_brewer(palette = pal) +
          ggplot2::geom_boxplot(ggplot2::aes(fill = group)) +
          ggplot2::labs(x = lab.x, y = "Distance to group centroid",
                        fill = lab.legend,
                        title = paste0("betadisper permutest: p = ", signif(p, 3),
                                       " ", p.signif(p)))
      )
      return(mana_test(result,
                       method = paste0("betadisper + permutest (", method, ")"),
                       call = match.call()))
    }

    ##test = "pairwise": within-group pairwise distances (v0.1.x behaviour)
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

    if (length(levels(factor)) == 2) {
      ##While there are two groups in the factor
      result["test"] <-
        list(stats::wilcox.test(dist ~ group, data = dist_list))
      annot <-
        data.frame(
          group1 = levels(factor)[1],
          group2 = levels(factor)[2],
          p = result$test$p.value,
          y.position = max(dist_list$dist) * 1.02,
          p.signif = NA_character_,
          stringsAsFactors = FALSE
        )
      annot$p.signif <- p.signif(annot$p)

      result["plot"] <- list(
        ggplot2::ggplot(dist_list, ggplot2::aes(x = group, y = dist)) +
          ggplot2::scale_fill_brewer(palette = pal) +
          ggplot2::geom_boxplot(ggplot2::aes(fill = group)) +
          ggplot2::labs(x = lab.x, y = "Beta Diversity", fill = lab.legend) +
          ggpubr::stat_pvalue_manual(annot, label = "p.signif", hide.ns = TRUE)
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

    return(mana_test(result,
                     method = "pairwise within-group distances (wilcox/kruskal)",
                     call = match.call()))
  }

##multi.adonis: pairwise PERMANOVA (adonis2) across the groups of `factors`
##Usage: multi.adonis(x, factors, sim.method, p.adjust.m, by = "terms",
##                   strata = NULL)
##`by = "terms"` reproduces the sequential sums of squares of the retired
##  vegan::adonis; `by = "margin"` gives marginal tests instead.
##' Pairwise PERMANOVA (vegan::adonis2) across the groups of `factors`.
##' @param x community/profile matrix or data.frame (rows = samples).
##' @param factors grouping factor, one value per sample.
##' @param sim.method distance passed to vegan::adonis2.
##' @param p.adjust.m p value adjustment for the pairwise tests.
##' @param by "terms" (default, sequential sums of squares) or "margin".
##' @param strata optional blocking factor for restricted permutations.
##' @return A mana_test data.frame: pairs / F.Model / R2 / p.value / p.adjusted.
##' @examples
##' ex <- mana_example()
##' multi.adonis(ex$profile, ex$factor, "bray", "BH")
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
  return(mana_test(pairw.res, method = paste0("pairwise PERMANOVA (adonis2, by = ", by, ")"), p.adjust = p.adjust.m, call = match.call()))
}

##multi.co.adonis: pairwise PERMANOVA (adonis2) adjusted for covariates
##' Pairwise PERMANOVA with the covariates entering the model first; the
##' factor is read from its term row.
##' @param x community/profile matrix or data.frame (rows = samples).
##' @param covariant covariate data.frame/matrix (any number of columns), a
##'   single vector (the v0.1.x form), or a character vector of names resolved
##'   in the calling environment - the same self-contained forms as
##'   ancova.test's `covar`.
##' @param factors grouping factor, one value per sample.
##' @param sim.method distance passed to vegan::adonis2.
##' @param p.adjust.m p value adjustment for the pairwise tests.
##' @param by "terms" (default, sequential sums of squares) or "margin".
##' @param strata optional blocking factor for restricted permutations.
##' @return A mana_test data.frame: pairs / F.Model / R2 / p.value / p.adjusted.
##' @examples
##' ex <- mana_example()
##' multi.co.adonis(ex$profile, ex$covariates, ex$factor, "bray", "BH")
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
    if (length(factors) != nrow(x)) {
      stop("factors must have length nrow(x)", call. = FALSE)
    }
    cv <- resolve.covar(covariant, n = nrow(x), df = NULL, env = parent.frame())
    cov_df <- cv$data
    cov_names <- colnames(cov_df)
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
      d <- data.frame(cov_df[sel, , drop = FALSE],
                      grp = droplevels(base::factor(factors[sel])),
                      check.names = FALSE)
      fml <- stats::as.formula(paste("x[sel, ] ~",
        paste(c(sprintf("`%s`", cov_names), "grp"), collapse = " + ")))
      ad <- vegan::adonis2(fml, data = d, method = sim.method, by = by,
                           strata = if (is.null(strata)) NULL else strata[sel])
      pairs = c(pairs, paste(g1, 'vs', g2))
      F.Model = c(F.Model, ad["grp", "F"])
      R2 = c(R2, ad["grp", "R2"])
      p.value = c(p.value, ad["grp", "Pr(>F)"])
    }
    p.adjusted <- stats::p.adjust(p.value, method = p.adjust.m)
    pairw.res <- data.frame(pairs, F.Model, R2, p.value, p.adjusted)
    return(mana_test(pairw.res,
                     method = paste0("covariate-adjusted PERMANOVA (adonis2, by = ",
                                     by, ")"),
                     p.adjust = p.adjust.m,
                     call = match.call()))
  }
