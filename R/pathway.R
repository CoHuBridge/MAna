##MAna module: pathway.R
##One of the R/ modules concatenated into the single-file distribution
##  func.R by tools/build_func.R; edit the modules, then rebuild.


##pathway.cov: fraction of each pathway's KO covered by ko_list
##Usage: pathway.cov(ko_list, pathway_list, ncore = ...)
##`pathway_list` is the pathway table of pathway.list.xlsx (map / ko_count / ko
##  / anno); the result follows its row order.
##' Fraction of each pathway's KO covered by `ko_list`.
##' @param ko_list character vector of KO identifiers.
##' @param pathway_list data.frame with columns map / ko_count / ko (see
##'   pathway.list.xlsx).
##' @param ncore worker count (default: all cores but one).
##' @return A numeric vector, one coverage value per pathway row (raw data,
##'   not a test result - it feeds straight into z.score.rep).
##' @examples
##' ex <- mana_example()
##' pathway.cov(ex$ko_list, ex$pathway_list, ncore = 1)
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

##z.score.rep: pathway-level Z-score enrichment of one-sided permutation tests
##Usage: z.score.rep(df, factor, pathway_list, cutoff = 0.95, cov = 0.5,
##                  n.perm = 1000, seed = 125, ncore = ...)
##`pathway_list` is the pathway table of pathway.list.xlsx (map / ko_count / ko
##  / anno). The zero model is reproducible through `seed`; results carry both
##  raw and FDR-adjusted p values derived from the adjusted Z scores.
##' Pathway-level Z-score enrichment of one-sided permutation tests.
##' @param df profile table (rows = samples, columns = features).
##' @param factor grouping factor, one value per sample.
##' @param pathway_list data.frame with columns map / ko_count / ko.
##' @param cutoff Z cutoff for keeping rows (default 0.95).
##' @param cov coverage threshold (default 0.5).
##' @param n.perm permutations per pathway (default 1000).
##' @param seed master seed; one derived seed per pathway (reproducible in
##'   parallel).
##' @param ncore worker count (default: all cores but one).
##' @return A mana_test data.frame of the kept pathways, with p.value /
##'   Adj.p.value columns appended.
##' @examples
##' ex <- mana_example()
##' z.score.rep(ex$profile, ex$factor, ex$pathway_list, n.perm = 50, ncore = 1)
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

  return(mana_test(result, method = "pathway Z-score enrichment (permutation)", p.adjust = "fdr", call = match.call()))
}
