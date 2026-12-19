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
  manual <- stats::wilcox.test(prof[[3]] ~ grp, paired = FALSE,
                               alternative = "two.sided")$p.value
  expect_equal(res$p.value[res$ID == "F3"], manual)
  expect_identical(colnames(res), c("ID", "p.value", "Adj.p.value", "Fold.change.A/B"))
  fc <- log2(mean(prof$F1[1:6]) / mean(prof$F1[7:12]))
  expect_equal(res[["Fold.change.A/B"]][res$ID == "F1"], fc)
})

test_that("two.way.test t branch honours `alt` and `paired`", {
  res <- two.way.test(prof, grp, method = "t", alt = "less")
  manual <- stats::t.test(prof[[1]] ~ grp, paired = FALSE, alternative = "less")$p.value
  expect_equal(res$p.value[res$ID == "F1"], manual)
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
  expect_true(is.list(ggplot2::ggplot_build(res$plot)))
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
  expect_true(is.list(ggplot2::ggplot_build(res$plot)))
})

test_that("metric.individual returns per-group tests and a plot (P4)", {
  grouping <- base::factor(rep(c("X", "Y"), times = 6))
  res <- metric.individual(prof, grouping, "F1", grp)
  expect_identical(names(res$test), c("X", "Y"))
  manual <- stats::wilcox.test(prof$F1 ~ grp, subset = grouping == "X")$p.value
  expect_equal(res$test$X$p.value, manual)
  expect_true(inherits(res$plot, "ggplot"))
  expect_true(is.list(ggplot2::ggplot_build(res$plot)))
})

##---- beta diversity / ordination -----------------------------------------

test_that("b.diver returns test + plot for two groups (P4)", {
  res <- b.diver(prof, grp)
  expect_true(inherits(res$test, "htest"))
  expect_true(inherits(res$plot, "ggplot"))
  expect_true(is.list(ggplot2::ggplot_build(res$plot)))
})

test_that("b.diver returns test + plot for three groups", {
  res <- b.diver(prof, grp3)
  expect_true(inherits(res$test, "htest"))
  expect_true(is.list(ggplot2::ggplot_build(res$plot)))
})

test_that("nmds.plot runs and builds; method reaches metaMDS (A2/B7)", {
  p <- nmds.plot(prof, color = grp3, shape = grp3, shape_palette = c(10, 15, 17))
  expect_true(inherits(p, "ggplot"))
  expect_match(p$labels$title, "Stress")
  expect_true(is.list(ggplot2::ggplot_build(p)))
})

test_that("pcoa.plot runs and builds (C2)", {
  p <- pcoa.plot(prof, color = grp3, shape = grp3, shape_palette = c(10, 15, 17))
  expect_match(p$labels$x, "PCo1")
  expect_match(p$labels$y, "PCo2")
  expect_true(is.list(ggplot2::ggplot_build(p)))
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
