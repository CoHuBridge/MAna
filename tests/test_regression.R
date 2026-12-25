##Regression tests for MAna (func.R)
##Run with: Rscript tests/run_tests.R   (from the repository root)
##Test blocks follow the defect IDs recorded in NEWS.md: A/B/C/D level bugs,
##the F1-F10 maintenance fixes and the P1-P11 conventions that must survive.

##---- synthetic fixtures --------------------------------------------------

set.seed(42)
n <- 12
prof <- as.data.frame(matrix(stats::rpois(n * 6, lambda = 8), nrow = n, ncol = 6))
colnames(prof) <- paste0("F", 1:6)
rownames(prof) <- paste0("S", seq_len(n))
prof$F1[7:12] <- prof$F1[7:12] + 25
grp <- base::factor(rep(c("A", "B"), each = 6))
grp3 <- base::factor(rep(c("A", "B", "C"), each = 4))
covariate <- stats::rnorm(n)

##---- internal helpers ----------------------------------------------------

test_that("p.signif maps thresholds and NA (D3)", {
  expect_identical(p.signif(c(0.2, 0.04, 0.005, 0.0002, NA)),
                   c("ns", "*", "**", "***", NA_character_))
})

test_that("check.factor rejects wrong types, lengths and collisions (F7)", {
  expect_error(check.factor(c("A", "B"), 2), "factor or ordered factor")
  expect_error(check.factor(grp, 3), "length")
  expect_error(check.factor(grp, 12, reserved = "A"), "collid")
  expect_true(is.factor(check.factor(grp, 12)))
})

test_that("check.profile validates the profile table (F7)", {
  expect_error(check.profile(matrix(1:4, 2)), "data.frame")
  bad <- prof
  colnames(bad)[2] <- colnames(bad)[1]
  expect_error(check.profile(bad), "unique")
})

test_that("group.means reports per-level means and NA for empty levels (D4)", {
  m <- group.means(prof$F1, grp)
  expect_identical(names(m), c("A", "B"))
  expect_equal(unname(m), c(mean(prof$F1[1:6]), mean(prof$F1[7:12])))
  f <- base::factor(c("A", "A", "B"), levels = c("A", "B", "C"))
  m2 <- group.means(c(1, 2, 3), f)
  expect_true(is.na(m2["C"]))
})

##---- feature-wise tests --------------------------------------------------

test_that("anova.test matches a manual ANOVA and names group columns (D4)", {
  res <- anova.test(prof, grp)
  manual <- stats::anova(stats::lm(prof[[1]] ~ grp))[["Pr(>F)"]][1]
  expect_equal(res$p.value[res$ID == "F1"], manual)
  expect_identical(colnames(res), c("ID", "p.value", "Adj.p.value", "A", "B"))
  expect_equal(res$A[res$ID == "F1"], mean(prof$F1[1:6]))
  expect_true(res$p.value[res$ID == "F1"] < 0.05)
})

test_that("ancova.test builds its formulas in the loop (D10)", {
  assign("cov.depth", stats::rnorm(n), envir = globalenv())
  res <- ancova.test(prof, grp, covar = "cov.depth")
  manual <- stats::anova(stats::lm(prof[[1]] ~ grp + cov.depth),
                         stats::lm(prof[[1]] ~ cov.depth))[["Pr(>F)"]][2]
  expect_equal(res$p.value[res$ID == "F1"], manual)
  expect_identical(colnames(res), c("ID", "p.value", "Adj.p.value", "A", "B"))
  rm("cov.depth", envir = globalenv())
})

test_that("ancova.test accepts a covariate data.frame (A6)", {
  cov_df <- data.frame(depth = stats::rnorm(n), pH = stats::runif(n, 5, 8))
  res <- ancova.test(prof, grp, covar = cov_df)
  manual <- stats::anova(stats::lm(prof[[1]] ~ grp + cov_df$depth + cov_df$pH),
                         stats::lm(prof[[1]] ~ cov_df$depth + cov_df$pH))[["Pr(>F)"]][2]
  expect_equal(res$p.value[res$ID == "F1"], manual)
  expect_identical(colnames(res), c("ID", "p.value", "Adj.p.value", "A", "B"))
})

test_that("ancova.test resolves covariate names from df columns (A6)", {
  prof2 <- prof
  prof2$depth <- stats::rnorm(n)
  expect_warning(res <- ancova.test(prof2, grp, covar = "depth"), "covariate")
  manual <- stats::anova(stats::lm(prof[[1]] ~ grp + prof2$depth),
                         stats::lm(prof[[1]] ~ prof2$depth))[["Pr(>F)"]][2]
  expect_equal(res$p.value[res$ID == "F1"], manual)
  ##the covariate column is consumed as a covariate, not tested as a feature
  expect_false("depth" %in% res$ID)
})

test_that("ancova.test keeps legacy global vectors working (A6)", {
  assign("cov.depth", stats::rnorm(n), envir = globalenv())
  res <- ancova.test(prof, grp, covar = "cov.depth")
  manual <- stats::anova(stats::lm(prof[[1]] ~ grp + cov.depth),
                         stats::lm(prof[[1]] ~ cov.depth))[["Pr(>F)"]][2]
  expect_equal(res$p.value[res$ID == "F1"], manual)
  rm("cov.depth", envir = globalenv())
})

test_that("ancova.test gives an actionable error for unresolvable covariates (A6)", {
  expect_error(ancova.test(prof, grp, covar = "no.such.covariate"),
               "data.frame")
  expect_error(ancova.test(prof, grp, covar = data.frame(a = 1:3)),
               "row")
})

test_that("multi.way.test matches kruskal.test and reports group means", {
  res <- multi.way.test(prof, grp)
  manual <- stats::kruskal.test(prof[[2]] ~ grp)$p.value
  expect_equal(res$p.value[res$ID == "F2"], manual)
  expect_identical(colnames(res), c("ID", "p.value", "Adj.p.value", "A", "B"))
})

test_that("all-zero features and trim leave a trace instead of failing (F5)", {
  z <- prof
  z$F6 <- 0
  w <- character(0)
  res <- withCallingHandlers(two.way.test(z, grp), warning = function(c) {
    w <<- c(w, conditionMessage(c))
    invokeRestart("muffleWarning")
  })
  expect_true(any(grepl("all-zero", w)))
  expect_true(any(grepl("trim = TRUE", w)))
  expect_false("F6" %in% res$ID)
  expect_warning(res2 <- two.way.test(z, grp, trim = FALSE), "all-zero")
  expect_true("F6" %in% res2$ID)
  expect_true(is.na(res2$p.value[res2$ID == "F6"]))
})

##---- two.way.test --------------------------------------------------------

test_that("two.way.test wilcox matches a manual test (B2)", {
  res <- two.way.test(prof, grp)
  manual <- stats::wilcox.test(prof[[3]][grp == "A"], prof[[3]][grp == "B"],
                               paired = FALSE,
                               alternative = "two.sided")$p.value
  expect_equal(res$p.value[res$ID == "F3"], manual)
  expect_identical(colnames(res), c("ID", "p.value", "Adj.p.value", "Fold.change.A/B"))
  fc <- log2(mean(prof$F1[1:6]) / mean(prof$F1[7:12]))
  expect_equal(res[["Fold.change.A/B"]][res$ID == "F1"], fc)
})

test_that("two.way.test t branch honours `alt` and `paired`", {
  res <- two.way.test(prof, grp, method = "t", alt = "less")
  manual <- stats::t.test(prof[[1]][grp == "A"], prof[[1]][grp == "B"],
                          paired = FALSE, alternative = "less")$p.value
  expect_equal(res$p.value[res$ID == "F1"], manual)
})

test_that("two.way.test paired wilcox/t match manual paired tests", {
  res <- two.way.test(prof, grp, method = "wilcox", paired = TRUE)
  manual <- stats::wilcox.test(prof[[3]][grp == "A"], prof[[3]][grp == "B"],
                               paired = TRUE)$p.value
  expect_equal(res$p.value[res$ID == "F3"], manual)
  res_t <- two.way.test(prof, grp, method = "t", paired = TRUE, alt = "less")
  manual_t <- stats::t.test(prof[[1]][grp == "A"], prof[[1]][grp == "B"],
                            paired = TRUE, alternative = "less")$p.value
  expect_equal(res_t$p.value[res_t$ID == "F1"], manual_t)
})

test_that("fold change handles zero means explicitly (B4)", {
  z <- data.frame(
    zero_B = c(1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0),
    zero_both = rep(0, 12),
    row.names = paste0("S", 1:12)
  )
  out <- suppressWarnings(log2.fold.change(z, grp))
  expect_true(is.infinite(out["zero_B"]))
  expect_true(out["zero_B"] > 0)
  expect_true(is.na(out["zero_both"]))
  expect_warning(log2.fold.change(z[, "zero_B", drop = FALSE], grp), "zero mean")
})

test_that("paired defaults to FALSE so unequal group sizes work (B8)", {
  expect_identical(formals(two.way.test)$paired, FALSE)
  uneq <- prof[1:10, ]
  g <- grp[1:10]
  res <- two.way.test(uneq, g)
  expect_identical(nrow(res), 6L)
})

test_that("feature.filter drops features sparse in any group (B10)", {
  sp <- data.frame(
    dense = c(2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13),
    mid = c(0, 0, 0, 0, 1, 2, 0, 0, 0, 0, 1, 2),
    sparse_a = c(rep(0, 6), 1:6),
    row.names = paste0("S", 1:12)
  )
  ##group-wise: sparse_a has prevalence 0 in group A -> dropped
  expect_warning(filtered <- feature.filter(sp, grp, min_prevalence = 0.1),
                 "drop")
  expect_identical(colnames(filtered), c("dense", "mid"))
  ##without a factor the overall prevalence decides: 6/12 for sparse_a
  filtered2 <- feature.filter(sp, factor = NULL, min_prevalence = 0.1)
  expect_identical(colnames(filtered2), c("dense", "mid", "sparse_a"))
  ##min_abund sets the presence threshold: mid is all values <= 2
  expect_warning(filtered3 <- feature.filter(sp, grp, min_prevalence = 0.1,
                                             min_abund = 2),
                 "drop")
  expect_identical(colnames(filtered3), "dense")
})

test_that("two.way.test warns about sparse features in t/wilcox branches (B10)", {
  sp <- data.frame(
    dense = c(2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13),
    mid = c(0, 0, 0, 0, 1, 2, 0, 0, 0, 0, 1, 2),
    sparse_a = c(rep(0, 6), 1:6),
    row.names = paste0("S", 1:12)
  )
  expect_warning(res <- two.way.test(sp, grp, method = "t"), "sparse")
  ##the sparse feature is NOT silently filtered: it stays in the result
  expect_identical(res$ID, c("dense", "mid", "sparse_a"))
  ##wilcox branch warns too (manual capture: the ties warning may co-occur)
  w <- character(0)
  res2 <- withCallingHandlers(two.way.test(sp, grp, method = "wilcox"),
    warning = function(wr) {
      w <<- c(w, conditionMessage(wr))
      invokeRestart("muffleWarning")
    })
  expect_true(any(grepl("sparse", w)))
  expect_true("sparse_a" %in% res2$ID)
  ##dense data triggers no sparsity warning
  w2 <- character(0)
  withCallingHandlers(two.way.test(sp[, c("dense", "mid"), drop = FALSE], grp,
                                   method = "t"),
    warning = function(wr) {
      w2 <<- c(w2, conditionMessage(wr))
      invokeRestart("muffleWarning")
    })
  expect_true(length(w2) == 0)
})

test_that("unknown method strings are rejected instead of ignored (rule 2)", {
  expect_error(two.way.test(prof, grp, method = "kruskal"), "should be one of")
  expect_error(metric.overall(prof, "F1", grp, method = "anova"), "should be one of")
})

##---- metric.* ------------------------------------------------------------

test_that("metric.overall runs method = 'kruskal' (A4)", {
  res <- metric.overall(prof, "F1", grp, method = "kruskal")
  manual <- stats::kruskal.test(prof$F1 ~ grp)$p.value
  expect_equal(res$test$p.value, manual)
  expect_true(inherits(res$plot, "ggplot"))
  expect_true(inherits(ggplot2::ggplot_build(res$plot), "ggplot_built"))
})

test_that("metric.overall paired kruskal needs a block and runs Friedman (A4)", {
  expect_error(metric.overall(prof, "F1", grp, method = "kruskal", paired = TRUE), "block")
  block <- base::factor(rep(1:6, 2))
  res <- metric.overall(prof, "F1", grp, method = "kruskal", paired = TRUE, block = block)
  expect_true(inherits(res$test, "htest"))
  expect_match(names(res$test$statistic), "Friedman")
})

test_that("metric.overall runs method = 'wilcox' with annotation (P4)", {
  res <- metric.overall(prof, "F2", grp)
  manual <- stats::wilcox.test(prof$F2 ~ grp)$p.value
  expect_equal(res$test$p.value, manual)
  expect_true(inherits(ggplot2::ggplot_build(res$plot), "ggplot_built"))
})

test_that("metric.individual returns per-group tests and a plot (P4)", {
  grouping <- base::factor(rep(c("X", "Y"), times = 6))
  res <- metric.individual(prof, grouping, "F1", grp)
  expect_identical(names(res$test), c("X", "Y"))
  manual <- stats::wilcox.test(prof$F1 ~ grp, subset = grouping == "X")$p.value
  expect_equal(res$test$X$p.value, manual)
  expect_true(inherits(res$plot, "ggplot"))
  expect_true(inherits(ggplot2::ggplot_build(res$plot), "ggplot_built"))
})

test_that("metric.overall paired wilcox/t match manual paired tests", {
  res <- metric.overall(prof, "F1", grp, method = "wilcox", paired = TRUE)
  manual <- stats::wilcox.test(prof$F1[grp == "A"], prof$F1[grp == "B"],
                              paired = TRUE)$p.value
  expect_equal(res$test$p.value, manual)
  expect_true(inherits(res$test, "htest"))
  res_t <- metric.overall(prof, "F1", grp, method = "t", paired = TRUE)
  manual_t <- stats::t.test(prof$F1[grp == "A"], prof$F1[grp == "B"],
                            paired = TRUE)$p.value
  expect_equal(res_t$test$p.value, manual_t)
})

test_that("metric.individual paired tests match manual paired tests", {
  grouping <- base::factor(rep(c("X", "Y"), times = 6))
  res <- metric.individual(prof, grouping, "F1", grp, paired = TRUE)
  manual <- stats::wilcox.test(prof$F1[grouping == "X" & grp == "A"],
                               prof$F1[grouping == "X" & grp == "B"],
                               paired = TRUE)$p.value
  expect_equal(res$test$X$p.value, manual)
  res_t <- metric.individual(prof, grouping, "F1", grp, method = "t", paired = TRUE)
  manual_t <- stats::t.test(prof$F1[grouping == "Y" & grp == "A"],
                            prof$F1[grouping == "Y" & grp == "B"],
                            paired = TRUE)$p.value
  expect_equal(res_t$test$Y$p.value, manual_t)
})

test_that("two.group.test pairs in row order and guards mismatched groups", {
  ##pairing follows row order within each level (the pre-R-4.4 formula result)
  v <- c(1, 3, 2, 5, 4, 6, 2, 4, 3, 6, 5, 7)
  g <- grp
  ht <- two.group.test(v, g, method = "wilcox", paired = TRUE)
  expect_equal(ht$p.value,
               stats::wilcox.test(v[g == "A"], v[g == "B"], paired = TRUE)$p.value)
  ##unequal group sizes cannot be paired and fail with an explicit message
  expect_error(two.group.test(v[1:10], g[1:10], method = "wilcox", paired = TRUE),
               "same number of rows")
  ##unpaired still works for unequal sizes
  expect_true(is.numeric(two.group.test(v[1:10], g[1:10], method = "wilcox")$p.value))
  ##rows with NA are dropped before pairing (no silent misalignment)
  v2 <- v
  v2[6] <- NA
  expect_error(two.group.test(v2, g, method = "wilcox", paired = TRUE),
               "same number of rows")
  expect_equal(two.group.test(v2, g, method = "wilcox")$p.value,
               stats::wilcox.test(v2[g == "A"], v2[g == "B"], paired = FALSE)$p.value)
})

##---- beta diversity / ordination -----------------------------------------

test_that("b.diver defaults to betadisper + permutest (B6)", {
  set.seed(1)
  res <- b.diver(prof, grp)
  expect_true(inherits(res$test, "permutest.betadisper"))
  expect_true(inherits(res$plot, "ggplot"))
  expect_true(inherits(ggplot2::ggplot_build(res$plot), "ggplot_built"))
  expect_true(is.numeric(res$test$tab["Groups", "Pr(>F)"]))
})

test_that("b.diver runs betadisper for three groups too (B6)", {
  res <- b.diver(prof, grp3)
  expect_true(inherits(res$test, "permutest.betadisper"))
  expect_true(inherits(ggplot2::ggplot_build(res$plot), "ggplot_built"))
})

test_that("b.diver(test = 'pairwise') keeps the v0.1.x behaviour (B6)", {
  res <- b.diver(prof, grp, test = "pairwise")
  expect_true(inherits(res$test, "htest"))
  d1 <- as.numeric(vegan::vegdist(prof[1:6, ]))
  d2 <- as.numeric(vegan::vegdist(prof[7:12, ]))
  manual <- stats::wilcox.test(c(d1, d2) ~
    base::factor(rep(c("A", "B"), c(15, 15))))$p.value
  expect_equal(res$test$p.value, manual)
  expect_true(inherits(ggplot2::ggplot_build(res$plot), "ggplot_built"))
  res3 <- b.diver(prof, grp3, test = "pairwise")
  expect_true(inherits(res3$test, "htest"))
  expect_error(b.diver(prof, grp, test = "dispersion"), "should be one of")
})

test_that("nmds.plot runs and builds; method reaches metaMDS (A2/B7)", {
  p <- nmds.plot(prof, color = grp3, shape = grp3, shape_palette = c(10, 15, 17))
  expect_true(inherits(p, "ggplot"))
  expect_match(p$labels$title, "Stress")
  expect_true(inherits(ggplot2::ggplot_build(p), "ggplot_built"))
})

test_that("pcoa.plot runs and builds (C2)", {
  p <- pcoa.plot(prof, color = grp3, shape = grp3, shape_palette = c(10, 15, 17))
  expect_match(p$labels$x, "PCo1")
  expect_match(p$labels$y, "PCo2")
  expect_true(inherits(ggplot2::ggplot_build(p), "ggplot_built"))
})

##---- network -------------------------------------------------------------

test_that("build.network maps ID1/ID2/cor/p correctly (A1)", {
  vars <- c("A", "B", "C", "D")
  cor_mat <- diag(4)
  dimnames(cor_mat) <- list(vars, vars)
  cor_mat["A", "B"] <- cor_mat["B", "A"] <- 0.8
  cor_mat["A", "C"] <- cor_mat["C", "A"] <- 0.7
  cor_mat["A", "D"] <- cor_mat["D", "A"] <- 0.75
  p_mat <- matrix(1, 4, 4, dimnames = list(vars, vars))
  p_mat["A", "B"] <- p_mat["B", "A"] <- 0.001
  p_mat["A", "C"] <- p_mat["C", "A"] <- 0.01
  p_mat["A", "D"] <- p_mat["D", "A"] <- 0.5

  res <- build.network(cor_mat, p_mat)
  ed <- igraph::as_data_frame(res$networkGraph, what = "edges")
  ab <- ed[(ed$from == "A" & ed$to == "B") | (ed$from == "B" & ed$to == "A"), ]
  ac <- ed[(ed$from == "A" & ed$to == "C") | (ed$from == "C" & ed$to == "A"), ]
  ad <- ed[(ed$from == "A" & ed$to == "D") | (ed$from == "D" & ed$to == "A"), ]
  expect_identical(nrow(ed), 2L)
  expect_equal(ab$weight, 0.8)
  expect_equal(ac$weight, 0.7)
  expect_identical(nrow(ad), 0L)
  expect_length(res$eig, 3L)
})

test_that("build.network validates its matrices and cutoffs (A1/B9)", {
  vars <- c("A", "B", "C")
  cor_mat <- diag(3)
  dimnames(cor_mat) <- list(vars, vars)
  cor_mat["A", "B"] <- cor_mat["B", "A"] <- 0.8
  p_mat <- matrix(1, 3, 3, dimnames = list(vars, vars))
  p_mat["A", "B"] <- p_mat["B", "A"] <- 0.001
  bad_names <- p_mat
  dimnames(bad_names) <- list(c("A", "B", "Z"), vars)
  expect_error(build.network(cor_mat, bad_names), "dimnames")
  expect_error(build.network(cor_mat, p_mat[1:2, 1:2]), "dimensions")
  expect_error(build.network(cor_mat, p_mat, cor.cutoff = 0.9), "no pair passes")
  res <- build.network(cor_mat, p_mat, cor.cutoff = 0.5, p.cutoff = 0.01)
  expect_identical(igraph::gsize(res$networkGraph), 1)
})

##---- dataset operations --------------------------------------------------

test_that("dataset.subset/trim filter rows of every table kind (A5)", {
  mat <- as.matrix(prof[, 1:3])
  fac <- data.frame(site = base::factor(rep(c("X", "Y"), each = 6)))
  ds <- list(prof = prof, mat = mat, fac = fac, nested = list(p1 = prof, p2 = mat))

  sub <- dataset.subset(ds, grp, "A")
  expect_identical(nrow(sub$prof), 6L)
  expect_identical(rownames(sub$prof), paste0("S", 1:6))
  expect_identical(dim(sub$mat), c(6L, 3L))
  expect_identical(nrow(sub$fac), 6L)
  expect_identical(nrow(sub$nested$p1), 6L)
  expect_identical(dim(sub$nested$p2), c(6L, 3L))
  expect_identical(names(sub$nested), c("p1", "p2"))

  g <- grp
  g[c(3, 9)] <- NA
  tr <- dataset.trim(ds, g)
  expect_identical(nrow(tr$prof), 10L)
  expect_identical(dim(tr$mat), c(10L, 3L))
  expect_identical(rownames(tr$prof), paste0("S", c(1:2, 4:8, 10:12)))

  expect_error(dataset.subset(ds, grp[1:5], "A"), "does not match")
})

##---- unique.find ---------------------------------------------------------

test_that("unique.find computes prevalence on the zero fraction (B1)", {
  u <- data.frame(
    only_A = c(1, 2, 3, 4, 0, 0, 0, 0, 0, 0, 0, 0),
    always_A = c(5, 5, 5, 5, 5, 5, 0, 0, 0, 0, 0, 0),
    everywhere = as.numeric(1:12),
    row.names = paste0("S", 1:12)
  )
  res <- unique.find(u, grp, "A")
  expect_identical(res$ID, c("only_A", "always_A"))
  expect_equal(res$Prevalence[res$ID == "always_A"], 1)
  expect_equal(res$Prevalence[res$ID == "only_A"], 4 / 6)
  expect_equal(res$Mean[res$ID == "only_A"], mean(c(1, 2, 3, 4, 0, 0)))
})

##---- permanova -----------------------------------------------------------

test_that("multi.adonis runs on modern vegan (B3)", {
  res <- multi.adonis(prof, grp3, "bray", "BH")
  expect_identical(colnames(res), c("pairs", "F.Model", "R2", "p.value", "p.adjusted"))
  expect_identical(nrow(res), 3L)
  expect_true(all(res$p.value >= 0 & res$p.value <= 1))
  expect_true(all(res$R2 >= 0 & res$R2 <= 1))
  expect_identical(res$pairs[1], "A vs B")
  res_m <- multi.adonis(prof, grp3, "bray", "BH", by = "margin")
  expect_identical(nrow(res_m), 3L)
})

test_that("multi.co.adonis runs with a covariate first (B3)", {
  res <- multi.co.adonis(prof, covariate, grp3, "bray", "BH")
  expect_identical(colnames(res), c("pairs", "F.Model", "R2", "p.value", "p.adjusted"))
  expect_identical(nrow(res), 3L)
  expect_true(all(res$p.value >= 0 & res$p.value <= 1))
})

test_that("multi.co.adonis accepts multiple covariates as a data.frame (D8)", {
  cov_df <- data.frame(depth = stats::rnorm(12), pH = stats::runif(12, 5, 8))
  set.seed(7)
  res <- multi.co.adonis(prof, cov_df, grp, "bray", "BH")
  set.seed(7)
  d <- data.frame(cov_df, grp = grp)
  ad <- vegan::adonis2(prof ~ depth + pH + grp, data = d, method = "bray", by = "terms")
  expect_identical(nrow(res), 1L)
  expect_equal(res$p.value[1], unname(ad["grp", "Pr(>F)"]))
  expect_equal(res$F.Model[1], unname(ad["grp", "F"]))
  expect_error(multi.co.adonis(prof, data.frame(a = 1:3), grp, "bray", "BH"),
               "row")
})

##---- pathway analysis ----------------------------------------------------

test_that("pathway.cov uses its pathway_list argument (A3)", {
  pl <- data.frame(
    map = c("map00010", "map00020"),
    ko_count = c(4, 2),
    ko = c("K1,K2,K3,K4", "K3,K9"),
    anno = c("Glycolysis", "TCA cycle"),
    stringsAsFactors = FALSE
  )
  ##No global pathway_list exists; the explicit argument must be enough
  cov_out <- pathway.cov(c("K1", "K3"), pl, ncore = 1)
  expect_equal(unname(cov_out), c(2 / 4, 1 / 2))
  expect_error(pathway.cov("K1", data.frame(x = 1)), "ko_count")
})

test_that("z.score.rep is reproducible and reports p values (B5)", {
  kp <- data.frame(
    map = c("map1", "map2", "map3"),
    ko_count = c(3, 2, 2),
    ko = c("F1,F2,F3", "F4,F5", "F1,F6"),
    stringsAsFactors = FALSE
  )
  r1 <- z.score.rep(prof, grp, kp, cutoff = 0.99, cov = 0,
                    n.perm = 50, seed = 7, ncore = 1)
  r2 <- z.score.rep(prof, grp, kp, cutoff = 0.99, cov = 0,
                    n.perm = 50, seed = 7, ncore = 1)
  expect_equal(r1, r2)
  expect_true(all(c("z.score", "z.score.adj", "pathway.cov",
                    "p.value", "Adj.p.value") %in% colnames(r1)))
  expect_true(all(rownames(r1) %in% kp$map))
  if (nrow(r1) > 0) {
    expect_true(all(r1$p.value >= 0 & r1$p.value <= 1))
    expect_true(all(r1$Adj.p.value >= 0 & r1$Adj.p.value <= 1))
  }
  expect_error(z.score.rep(prof, grp, data.frame(map = 1), ncore = 1), "ko_count")
})

##---- static guards against the "silent tolerance" traps -------------------

##---- return classes (D8) and example data (D9) ----------------------------

test_that("tidy test tables gain the mana_test class with metadata (D8)", {
  res <- two.way.test(prof, grp)
  expect_true(inherits(res, "mana_test"))
  expect_true(is.data.frame(res))
  expect_true(!is.null(attr(res, "method")))
  expect_true(is.numeric(res$Adj.p.value))
  plain <- as.data.frame(res)
  expect_false(inherits(plain, "mana_test"))
  expect_identical(colnames(plain), colnames(res))
})

test_that("test + plot bundles keep $test/$plot and gain the class (D8)", {
  res <- metric.overall(prof, "F1", grp)
  expect_true(inherits(res, "mana_test"))
  expect_true(all(c("test", "plot") %in% names(res)))
  expect_true(inherits(res$test, "htest"))
  tidy <- as.data.frame(res)
  expect_true(is.data.frame(tidy))
  expect_true("p.value" %in% colnames(tidy))
})

test_that("print() summarises a mana_test without altering it (D8)", {
  res <- two.way.test(prof, grp)
  out <- utils::capture.output(invisible(print(res)))
  expect_true(any(grepl("MAna", out)))
})

test_that("print()/plot() of a bundle draw the plot (v0.2.0 regression)", {
  ##before D8 a bare call drew the plot (printing the result list printed
  ##every element, ggplots included); the bundle print keeps that behaviour
  res <- metric.overall(prof, "F1", grp)
  f <- tempfile(fileext = ".png")
  grDevices::png(f)
  invisible(print(res))
  grDevices::dev.off()
  expect_true(file.exists(f) && file.size(f) > 0)
  ##plot() draws the plot component too
  f2 <- tempfile(fileext = ".png")
  grDevices::png(f2)
  invisible(plot(res))
  grDevices::dev.off()
  expect_true(file.exists(f2) && file.size(f2) > 0)
  ##a table-shaped mana_test has no plot and says so
  expect_error(plot(anova.test(prof, grp)), "no plot component")
})

test_that("ordinations stay ggplots and carry coordinates (D8)", {
  p <- pcoa.plot(prof, color = grp3, shape = grp3, shape_palette = c(10, 15, 17))
  expect_true(inherits(p, "mana_ordination") && inherits(p, "ggplot"))
  pts <- attr(p, "points")
  expect_true(is.data.frame(pts) && all(c("Dim1", "Dim2") %in% colnames(pts)))
  p2 <- p + ggplot2::theme_bw()
  expect_true(inherits(p2, "ggplot"))
  expect_true(inherits(ggplot2::ggplot_build(p2), "ggplot_built"))
})

test_that("build.network returns a mana_network with an edge table (D8)", {
  vars <- c("A", "B", "C")
  cor_mat <- diag(3)
  dimnames(cor_mat) <- list(vars, vars)
  cor_mat["A", "B"] <- cor_mat["B", "A"] <- 0.8
  p_mat <- matrix(1, 3, 3, dimnames = list(vars, vars))
  p_mat["A", "B"] <- p_mat["B", "A"] <- 0.001
  res <- build.network(cor_mat, p_mat)
  expect_true(inherits(res, "mana_network"))
  expect_true(is.data.frame(res$edges))
  expect_identical(colnames(res$edges), c("ID1", "ID2", "cor", "p"))
  expect_identical(nrow(res$edges), 1L)
})

test_that("as_dataset validates containers and [ subsets samples (D8)", {
  ds <- as_dataset(list(prof = prof, map = data.frame(depth = 1:12)), grp)
  expect_true(inherits(ds, "mana_dataset"))
  expect_error(as_dataset(list(1, 2)), "named")
  sub <- ds[1:6]
  expect_identical(nrow(sub$prof), 6L)
  expect_identical(nrow(sub$map), 6L)
  ##old functions stay compatible: plain list in, plain list out
  plain <- dataset.subset(list(prof = prof), grp, "A")
  expect_false(inherits(plain, "mana_dataset"))
  keep_ds <- dataset.subset(ds, grp, "A")
  expect_true(inherits(keep_ds, "mana_dataset"))
  expect_identical(nrow(keep_ds$prof), 6L)
  trim_ds <- dataset.trim(ds, grp)
  expect_true(inherits(trim_ds, "mana_dataset"))
})

test_that("mana_example returns a deterministic example dataset (D9)", {
  ex1 <- mana_example()
  ex2 <- mana_example()
  expect_equal(ex1, ex2)
  expect_true(is.data.frame(ex1$profile))
  expect_true(length(ex1$factor) == nrow(ex1$profile))
  expect_true(all(c("covariates", "ko_list", "pathway_list") %in% names(ex1)))
})

test_that("the documented example pipeline runs on mana_example (D9)", {
  ex <- mana_example()
  pr <- ex$profile
  f <- ex$factor
  expect_true(is.data.frame(anova.test(pr, f)))
  expect_true(is.data.frame(two.way.test(pr, f)))
  expect_true(is.data.frame(feature.filter(pr, f)))
  expect_true(is.data.frame(unique.find(pr, f, levels(f)[1])))
  expect_true(is.data.frame(ancova.test(pr, f, ex$covariates)))
  expect_true(is.data.frame(multi.way.test(pr, f)))
  expect_true(inherits(metric.overall(pr, colnames(pr)[1], f), "mana_test"))
  expect_true(inherits(b.diver(pr, f), "mana_test"))
  expect_true(inherits(nmds.plot(pr, color = f, shape = f), "ggplot"))
  expect_true(inherits(pcoa.plot(pr, color = f, shape = f), "ggplot"))
  expect_true(is.numeric(pathway.cov(ex$ko_list, ex$pathway_list, ncore = 1)))
  expect_true(is.data.frame(multi.adonis(pr, f, "bray", "BH")))
})

test_that("func.R keeps clear of the silent-tolerance traps (B2/F1/F2/C1)", {
  ##testthat runs this file with tests/ as working directory; the shim runs it
  ##from the repository root - accept both
  func_path <- if (file.exists("func.R")) "func.R" else file.path("..", "func.R")
  src <- readLines(func_path)
  ##B2: wilcox.test must not receive var.equal any more
  wl <- grep("wilcox.test", src, value = TRUE, fixed = TRUE)
  expect_false(any(grepl("var.equal", wl)))
  ##F2: no library() calls inside functions
  expect_false(any(grepl("library(", src, fixed = TRUE)))
  ##C1: no legacy makeCluster arguments
  expect_false(any(grepl("useXDR", src, fixed = TRUE)))
  ##B7: the distance method must reach metaMDS
  expect_true(any(grepl("metaMDS(df, distance = method)", src, fixed = TRUE)))
  ##F1: no T/F abbreviations as values
  expect_false(any(grepl("= T[,)]|= T$|= F[,)]|= F$", src)))
})

##---- v0.3.0: sample-level metadata, subset() NSE, data-raw, module build ----

test_that("sample-level metadata is subset together with the rows (v0.3.0)", {
  ds <- as_dataset(list(prof = prof), grp,
                   metadata = list(site = paste0("M", 1:12), study = "demo"))
  s <- ds[1:6]
  expect_identical(attr(s, "metadata")$site, paste0("M", 1:6))
  expect_identical(attr(s, "metadata")$study, "demo")
  s2 <- dataset.subset(ds, grp, "A")
  expect_identical(attr(s2, "metadata")$site, paste0("M", 1:6))
  s3 <- dataset.trim(ds, grp)
  expect_identical(attr(s3, "metadata")$site, paste0("M", 1:12))
  ##metadata elements that are not sample-level travel untouched
  ds2 <- as_dataset(list(prof = prof), grp,
                    metadata = list(tags = c("a", "b"), study = "demo"))
  expect_identical(attr(ds2[1:4], "metadata")$tags, c("a", "b"))
  ##sample-level tables inside metadata are row-subset too
  ds3 <- as_dataset(list(prof = prof), grp,
                    metadata = list(map = data.frame(depth = 1:12)))
  expect_identical(nrow(attr(ds3[1:5], "metadata")$map), 5L)
})

test_that("subset() filters a mana_dataset with a sample expression (v0.3.0)", {
  cov <- data.frame(depth = 1:12, row.names = rownames(prof))
  ds <- as_dataset(list(prof = prof, cov = cov), grp,
                   metadata = list(site = rep(c("N", "S"), each = 6)))
  ##subset: NSE over the sample variables (factor, metadata, table columns)
  s <- subset(ds, subset = factor == "A")
  expect_true(inherits(s, "mana_dataset"))
  expect_identical(nrow(s$prof), 6L)
  expect_identical(as.character(attr(s, "factor")), rep("A", 6))
  expect_identical(nrow(subset(ds, subset = depth > 6)$prof), 6L)
  expect_identical(nrow(subset(ds, subset = site == "S")$prof), 6L)
  expect_identical(nrow(subset(ds, subset = factor == "A" & depth <= 3)$prof), 3L)
  ##a missing subset keeps every sample
  expect_identical(nrow(subset(ds)$prof), 12L)
  ##select: keep or drop dataset elements by name
  expect_identical(names(subset(ds, select = prof)), "prof")
  expect_identical(names(subset(ds, select = -cov)), "prof")
  expect_identical(names(subset(ds, subset = site == "N", select = cov)), "cov")
  expect_identical(nrow(subset(ds, subset = site == "N", select = cov)$cov), 6L)
  ##errors stay explicit instead of silent
  expect_error(subset(ds, subset = rep(TRUE, 3)), "logical")
  expect_error(subset(ds, subset = depth), "logical")
  expect_error(subset(ds, subset = nope), "nope")
  expect_error(subset(ds, select = nope), "nope")
  expect_error(subset(ds, select = -c(prof, cov)), "at least one")
  ##NA in the expression drops the sample, as in base::subset
  expect_identical(nrow(subset(ds, subset = factor == "A" & depth > 2)$prof), 4L)
})

test_that("data/mana_example.rda holds the generator output (v0.3.0)", {
  path <- if (file.exists("data/mana_example.rda")) {
    "data/mana_example.rda"
  } else {
    file.path("..", "data", "mana_example.rda")
  }
  expect_true(file.exists(path))
  e <- new.env()
  load(path, envir = e)
  expect_true("mana_example" %in% ls(e))
  expect_equal(e$mana_example, mana_example())
})

test_that("func.R is built from the R/ modules and stays in sync (v0.3.0)", {
  root <- if (file.exists("func.R")) "." else ".."
  build <- file.path(root, "tools", "build_func.R")
  expect_true(file.exists(build))
  source(build)
  tmp <- tempfile(fileext = ".R")
  build_func(root = root, out = tmp, quiet = TRUE)
  expect_identical(readLines(tmp), readLines(file.path(root, "func.R")))
  unlink(tmp)
})
