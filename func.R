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
##
##GENERATED FILE - do not edit: built from the R/ modules by
##  tools/build_func.R (run `Rscript tools/build_func.R` after editing them).

##MAna module: utils.R
##One of the R/ modules concatenated into the single-file distribution
##  func.R by tools/build_func.R; edit the modules, then rebuild.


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

two.group.test <- function(value, factor, method = c("wilcox", "t"),
                           paired = FALSE, var.equal = FALSE,
                           alternative = "two.sided") {
  ##Two-group t/wilcox test of `value` split by the two levels of `factor`.
  ####ATTENTION: the formula methods of stats::t.test/wilcox.test reject the
  ##  `paired` argument since R 4.4.0 ("cannot use 'paired' in formula method",
  ##  PR#14359; passing paired = FALSE fails too). The two groups are therefore
  ##  always tested through the default (vector) interface, which behaves the
  ##  same on every R version. A paired test matches the groups in row order:
  ##  the i-th row of levels(factor)[1] with the i-th row of levels(factor)[2],
  ##  the pairing the formula interface used before R 4.4.0.
  ##Rows with NA in `value` or `factor` are dropped first (the formula
  ##  interface dropped them too), so pairs never fall out of alignment.
  method <- match.arg(method)
  if (length(value) != length(factor)) {
    stop("value and factor must have the same length", call. = FALSE)
  }
  if (!is.factor(factor)) {
    stop("factor must be a factor or ordered factor", call. = FALSE)
  }
  keep <- !is.na(value) & !is.na(factor)
  f <- droplevels(factor[keep])
  if (nlevels(f) != 2) {
    stop("grouping factor must have exactly 2 levels, got ", nlevels(f),
         call. = FALSE)
  }
  groups <- split(value[keep], f)
  x <- groups[[1L]]
  y <- groups[[2L]]
  if (paired && length(x) != length(y)) {
    stop("paired = TRUE needs the same number of rows in both groups (pairing ",
         "follows row order within each group), got ", length(x), " vs ",
         length(y), call. = FALSE)
  }
  if (method == "t") {
    stats::t.test(x, y, paired = paired, var.equal = var.equal,
                  alternative = alternative)
  } else {
    stats::wilcox.test(x, y, paired = paired, alternative = alternative)
  }
}

group.prevalence <- function(x, factor, min_abund = 0) {
  ##Fraction of samples with a value above `min_abund`, per factor level
  vapply(levels(factor), function(lv) {
    gv <- x[!is.na(factor) & factor == lv]
    if (length(gv) == 0) NA_real_ else mean(gv > min_abund)
  }, numeric(1))
}

resolve.covar <- function(covar, n, df = NULL, env = parent.frame()) {
  ##Normalize `covar` to a covariate data.frame (A6). Accepted forms: a
  ##  data.frame/matrix of covariates (one row per sample, any number of
  ##  columns), a single unnamed vector (wrapped as the column "cov"), or a
  ##  non-empty character vector of names. Names are taken from the columns
  ##  of `df` first (when `df` is given, the natural expectation) and
  ##  otherwise resolved in the calling environment (the legacy global
  ##  vector form). Returns list(data, from_df): the covariate table plus
  ##  the names consumed from `df` (those columns are covariates, not
  ##  features under test).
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
    if (!is.null(df)) {
      from_df <- intersect(covar, colnames(df))
    }
    cols <- lapply(covar, function(nm) {
      if (!is.null(df) && nm %in% colnames(df)) {
        return(df[[nm]])
      }
      val <- tryCatch(get(nm, envir = env, inherits = TRUE),
                      error = function(e) NULL)
      if (is.null(val)) {
        stop("covariate '", nm, "' is not a column of df and no object of that ",
             "name was found in the calling environment; pass a covariate ",
             "data.frame to `covar` instead", call. = FALSE)
      }
      if (length(val) != n) {
        stop("covariate '", nm, "' must have length ", n,
             " (one per row of the data), got ", length(val), call. = FALSE)
      }
      val
    })
    names(cols) <- covar
    cov_df <- data.frame(cols, check.names = FALSE, stringsAsFactors = FALSE)
  } else if (is.atomic(covar) && is.null(dim(covar)) && length(covar) >= 1) {
    ##single unnamed covariate (the v0.1.x multi.co.adonis form)
    cov_df <- data.frame(cov = covar, stringsAsFactors = FALSE)
  } else {
    stop("covar must be a data.frame/matrix of covariates, a single vector ",
         "or a non-empty character vector of names", call. = FALSE)
  }
  ##Shared validation of the covariate table
  if (nrow(cov_df) != n) {
    stop("covar must have ", n, " rows (one per row of the data), got ",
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

##MAna module: classes.R
##One of the R/ modules concatenated into the single-file distribution
##  func.R by tools/build_func.R; edit the modules, then rebuild.



mana_test <- function(x, method, p.adjust = NULL, call = NULL) {
  ##Wrap a test result (D8): a tidy data.frame (the feature-wise tables) or a
  ##  list(test = , plot = ) bundle. Old access patterns stay valid - column
  ##  access for tables, $test/$plot for bundles - and the statistics used
  ##  are recorded in attr(x, "method"), "p.adjust" and "call".
  if (is.data.frame(x)) {
    class(x) <- c("mana_test", "data.frame")
  } else if (is.list(x)) {
    class(x) <- c("mana_test", "list")
  } else {
    stop("mana_test needs a data.frame or a list(test, plot) result", call. = FALSE)
  }
  attr(x, "method") <- method
  attr(x, "p.adjust") <- p.adjust
  attr(x, "call") <- call
  x
}

mana_ordination <- function(p, points = NULL, eig = NULL, stress = NULL,
                            dist = NULL, method = NULL, call = NULL) {
  ##Wrap an ordination ggplot (D8). The object stays a plain ggplot (add
  ##  layers, print, ggsave as usual); the coordinates and eigenvalues travel
  ##  along as attributes ("points", "eig", "stress", "dist").
  if (!inherits(p, "ggplot")) {
    stop("mana_ordination needs a ggplot object", call. = FALSE)
  }
  attr(p, "points") <- points
  attr(p, "eig") <- eig
  attr(p, "stress") <- stress
  attr(p, "dist") <- dist
  attr(p, "method") <- method
  attr(p, "call") <- call
  class(p) <- c("mana_ordination", class(p))
  p
}

mana_network <- function(x, edges = NULL, topo = NULL, call = NULL) {
  ##Wrap a network result (D8): the list keeps networkGraph, eig, eigColor,
  ##  bet, betColor and gains the explicit edge table and topology table.
  if (!is.list(x)) {
    stop("mana_network needs a result list", call. = FALSE)
  }
  x$edges <- edges
  x$topo <- topo
  attr(x, "call") <- call
  class(x) <- c("mana_network", "list")
  x
}

print.mana_test <- function(x, ...) {
  ##Method summary first, then the result (tables truncated to 10 rows);
  ##  bundles also draw their plot component - before D8 a bare call drew
  ##  the plot because printing the result list printed every element
  ##  (ggplots included), and that behaviour is kept on purpose.
  cat("MAna test: ", attr(x, "method"), "\n", sep = "")
  if (!is.null(attr(x, "p.adjust"))) {
    cat("p adjust: ", attr(x, "p.adjust"), "\n", sep = "")
  }
  if (is.data.frame(x)) {
    out <- x
    class(out) <- "data.frame"
    shown <- utils::head(out, 10)
    print.data.frame(shown)
    if (nrow(out) > 10) {
      cat("... ", nrow(out) - 10, " more row(s)\n", sep = "")
    }
  } else if (!is.null(x$test)) {
    print(x$test)
  }
  if (!is.null(x$plot)) {
    print(x$plot)
  }
  invisible(x)
}

as.data.frame.mana_test <- function(x, row.names = NULL, optional = FALSE, ...) {
  ##Tidy table out: the table itself, or the test component of a bundle
  if (is.data.frame(x)) {
    out <- x
    class(out) <- "data.frame"
    attr(out, "method") <- NULL
    attr(out, "p.adjust") <- NULL
    attr(out, "call") <- NULL
    return(out)
  }
  tt <- x$test
  if (is.data.frame(tt)) {
    return(tt)
  }
  if (inherits(tt, "htest")) {
    return(data.frame(method = tt$method,
                      statistic = unname(tt$statistic[1]),
                      p.value = tt$p.value,
                      stringsAsFactors = FALSE))
  }
  if (inherits(tt, "permutest.betadisper")) {
    tab <- as.data.frame(tt$tab)
    tab$term <- rownames(tab)
    rownames(tab) <- NULL
    return(tab)
  }
  if (is.list(tt) && length(tt) > 0 && all(vapply(tt, inherits, logical(1), "htest"))) {
    ##named list of htest objects (metric.individual)
    rows <- lapply(names(tt), function(nm) {
      e <- tt[[nm]]
      data.frame(name = nm,
                 method = e$method,
                 statistic = unname(e$statistic[1]),
                 p.value = e$p.value,
                 stringsAsFactors = FALSE)
    })
    return(do.call(rbind, rows))
  }
  stop("cannot tidy this test component to a data.frame", call. = FALSE)
}

`[.mana_test` <- function(x, ...) {
  ##Subsetting a test table keeps the class and the metadata (D8)
  out <- NextMethod()
  if (is.data.frame(out)) {
    class(out) <- c("mana_test", "data.frame")
    for (a in c("method", "p.adjust", "call")) {
      attr(out, a) <- attr(x, a)
    }
  }
  out
}

plot.mana_ordination <- function(x, ...) {
  ##plot() shows the ordination; the object itself stays a ggplot (D8)
  print(x)
  invisible(x)
}

plot.mana_test <- function(x, ...) {
  ##plot() draws the plot component of a bundle (D8)
  if (is.null(x$plot)) {
    stop("this mana_test has no plot component", call. = FALSE)
  }
  print(x$plot)
  invisible(x)
}

##MAna module: example-data.R
##One of the R/ modules concatenated into the single-file distribution
##  func.R by tools/build_func.R; edit the modules, then rebuild.


mana_example <- function(n.samples = 24, n.features = 30, seed = 20261220) {
  ##A small synthetic dataset for the examples and the tests (D9): count-like
  ##  features (five differential between the groups, five sparse), sample
  ##  covariates, a KO list and a tiny pathway table. Deterministic for a
  ##  given seed and independent of the caller's RNG state; replace it with
  ##  your own de-identified data in real analyses.
  if (n.samples %% 2 != 0) {
    stop("n.samples must be even (two balanced groups)", call. = FALSE)
  }
  if (n.features < 10) {
    stop("n.features must be at least 10", call. = FALSE)
  }
  old.seed <- if (exists(".Random.seed", envir = globalenv())) {
    get(".Random.seed", envir = globalenv())
  } else {
    NULL
  }
  on.exit({
    if (is.null(old.seed)) {
      if (exists(".Random.seed", envir = globalenv())) {
        rm(".Random.seed", envir = globalenv())
      }
    } else {
      assign(".Random.seed", old.seed, envir = globalenv())
    }
  }, add = TRUE)
  set.seed(seed)
  factor <- base::factor(rep(c("Control", "Case"), each = n.samples / 2))
  counts <- matrix(stats::rpois(n.samples * n.features, lambda = 25),
                   nrow = n.samples)
  ##five features differ between the groups, five are sparse
  diff <- seq_len(5)
  counts[as.character(factor) == "Case", diff] <-
    counts[as.character(factor) == "Case", diff] + 30
  sparse <- seq(n.features - 4, n.features)
  for (j in sparse) {
    counts[, j] <- stats::rbinom(n.samples, size = 1, prob = 0.15) *
      stats::rpois(n.samples, lambda = 20)
  }
  profile <- as.data.frame(counts)
  colnames(profile) <- paste0("F", seq_len(n.features))
  rownames(profile) <- paste0("S", seq_len(n.samples))
  covariates <- data.frame(
    depth = round(stats::rnorm(n.samples, mean = 50, sd = 10), 2),
    pH = round(stats::runif(n.samples, 5, 8), 2),
    row.names = rownames(profile)
  )
  ko_list <- sprintf("K%05d", seq_len(20))
  pathway_list <- data.frame(
    map = c("map00010", "map00020", "map00030"),
    ko_count = c(5, 5, 4),
    ko = c(
      paste(sprintf("K%05d", 1:5), collapse = ","),
      paste(sprintf("K%05d", 6:10), collapse = ","),
      paste(sprintf("K%05d", 11:14), collapse = ",")
    ),
    stringsAsFactors = FALSE
  )
  list(profile = profile, factor = factor, covariates = covariates,
       ko_list = ko_list, pathway_list = pathway_list)
}

##MAna module: dataset.R
##One of the R/ modules concatenated into the single-file distribution
##  func.R by tools/build_func.R; edit the modules, then rebuild.


as_dataset <- function(dataset, factor = NULL, metadata = list()) {
  ##Validate and tag a dataset (D8): a named (possibly nested) list of
  ##  tables with the samples in the rows (the standard input convention).
  ##  The optional `factor` and `metadata` travel with the object so `[` can
  ##  subset them together with the tables: metadata entries with one value
  ##  (or one table row) per sample are subset like the tables themselves,
  ##  anything else travels unchanged (see dataset.meta.subset).
  if (!is.list(dataset) || length(dataset) == 0 ||
      is.null(names(dataset)) || any(names(dataset) == "")) {
    stop("dataset must be a named (possibly nested) list of tables", call. = FALSE)
  }
  n <- NULL
  for (nm in names(dataset)) {
    el <- dataset[[nm]]
    if (is.list(el) && !is.data.frame(el)) {
      next()
    }
    k <- if (is.data.frame(el) || is.matrix(el)) nrow(el) else length(el)
    if (is.null(n)) {
      n <- k
    } else if (k != n) {
      stop("dataset tables must share the same rows: '", nm, "' has ", k,
           ", expected ", n, call. = FALSE)
    }
  }
  if (!is.null(factor) && !is.null(n) && length(factor) != n) {
    stop("factor must have length ", n, " (the rows of the tables), got ",
         length(factor), call. = FALSE)
  }
  attr(dataset, "factor") <- factor
  attr(dataset, "metadata") <- metadata
  class(dataset) <- c("mana_dataset", "list")
  dataset
}

dataset.nrow <- function(dataset) {
  ##Number of samples (rows) of a dataset: the tagged factor or the first table
  f <- attr(dataset, "factor")
  if (!is.null(f)) {
    return(length(f))
  }
  for (el in dataset) {
    if (is.list(el) && !is.data.frame(el)) {
      if (length(el) == 0) {
        next()
      }
      el <- el[[1]]
    }
    return(if (is.data.frame(el) || is.matrix(el)) nrow(el) else length(el))
  }
  stop("dataset has no tables to count samples from", call. = FALSE)
}

dataset_rows <- function(dataset, keep) {
  ##Row-subset every table of a dataset (nested lists stay nested)
  result <- list()
  for (i in names(dataset)) {
    if (is.list(dataset[[i]]) && !is.data.frame(dataset[[i]])) {
      result[[i]] <- lapply(dataset[[i]], row.subset, keep = keep)
      names(result[[i]]) = names(dataset[[i]])
    } else {
      result[[i]] <- row.subset(dataset[[i]], keep = keep)
    }
  }
  result
}

`[.mana_dataset` <- function(x, i, ...) {
  ##Sample subsetting across every table (and the tagged factor): rows, not
  ##  list elements - use $ or [[ for the elements themselves (D8).
  n <- dataset.nrow(x)
  keep <- if (is.logical(i)) {
    if (length(i) != n) {
      stop("logical index must have length ", n, " (the number of samples), ",
           "got ", length(i), call. = FALSE)
    }
    !is.na(i) & i
  } else if (is.numeric(i)) {
    seq_len(n) %in% seq_len(n)[i]
  } else {
    stop("index the samples with a logical or numeric vector", call. = FALSE)
  }
  out <- dataset_rows(x, keep)
  f <- attr(x, "factor")
  if (!is.null(f)) {
    attr(out, "factor") <- f[keep]
  }
  attr(out, "metadata") <- dataset.meta.subset(attr(x, "metadata"), keep)
  class(out) <- c("mana_dataset", "list")
  out
}

dataset.meta.subset <- function(metadata, keep) {
  ##Row-subset the sample-level entries of a dataset's metadata: vectors with
  ##  one value per sample and tables with one row per sample are filtered
  ##  together with the tables of the dataset; anything else (study notes,
  ##  settings, ...) travels unchanged. One value per sample is what makes an
  ##  entry sample-level - as_dataset() leaves metadata free-form.
  if (length(metadata) == 0) {
    return(metadata)
  }
  n <- length(keep)
  for (i in seq_along(metadata)) {
    el <- metadata[[i]]
    if (is.data.frame(el) || is.matrix(el)) {
      if (nrow(el) == n) {
        metadata[[i]] <- row.subset(el, keep)
      }
    } else if (is.atomic(el) && length(el) == n) {
      metadata[[i]] <- el[keep]
    }
  }
  metadata
}

dataset.sample.vars <- function(dataset) {
  ##The sample-level variables of a dataset as a data.frame: the tagged
  ##  factor, the sample-level metadata entries and the columns of every
  ##  table. This is the environment in which subset() evaluates its `subset`
  ##  expression; a name shared by several sources is taken from the first
  ##  (factor, then metadata, then tables in their order).
  n <- dataset.nrow(dataset)
  columns <- list()
  push <- function(x, nm) {
    if (is.null(nm) || !nzchar(nm) || !is.null(columns[[nm]])) {
      return(invisible(NULL))
    }
    columns[[nm]] <<- x
    invisible(NULL)
  }
  push_table <- function(el) {
    if ((is.data.frame(el) || is.matrix(el)) && nrow(el) == n) {
      for (j in seq_len(ncol(el))) {
        push(el[, j], colnames(el)[j])
      }
    }
    invisible(NULL)
  }
  push(attr(dataset, "factor"), "factor")
  metadata <- attr(dataset, "metadata")
  meta_names <- names(metadata)
  for (i in seq_along(metadata)) {
    el <- metadata[[i]]
    nm <- if (is.null(meta_names)) "" else meta_names[i]
    if (is.data.frame(el) || is.matrix(el)) {
      push_table(el)
    } else if (is.atomic(el) && length(el) == n) {
      push(el, nm)
    }
  }
  for (nm in names(dataset)) {
    el <- dataset[[nm]]
    if (is.list(el) && !is.data.frame(el)) {
      for (sub in el) {
        push_table(sub)
      }
    } else {
      push_table(el)
    }
  }
  if (length(columns) == 0) {
    return(data.frame(row.names = seq_len(n)))
  }
  as.data.frame(columns, optional = TRUE, stringsAsFactors = FALSE)
}

##subset.mana_dataset: sample filtering with a sample-level expression
##Usage: subset(dataset, subset, select)
##`subset` is an expression over the sample variables - the tagged factor, the
##  sample-level metadata entries and the columns of every table - e.g.
##  subset(ds, factor == "Case" & depth > 40). `select` keeps or drops elements
##  (tables) of the dataset by name: select = profile, or select = -ko_list to
##  drop. As in base::subset, samples where the expression is NA are dropped.
##' Filter the samples of a mana_dataset with a sample-level expression, and
##' optionally keep only some of its tables.
##' @param x a mana_dataset (see as_dataset).
##' @param subset logical expression over the sample variables: the tagged
##'   `factor`, the sample-level metadata entries and the columns of every
##'   table of `x`. Missing keeps every sample. Samples where the expression
##'   is NA are dropped, as in base::subset.
##' @param select expression naming the elements (tables) of `x` to keep -
##'   `profile`, `c(a, b)` or their names/positions; a leading `-` drops them
##'   instead. Missing keeps every element.
##' @param ... unused; passing anything is an error.
##' @return A mana_dataset with the selected samples (and elements).
##' @examples
##' ex <- mana_example()
##' ds <- as_dataset(list(profile = ex$profile, covariates = ex$covariates),
##'                  factor = ex$factor)
##' subset(ds, subset = factor == "Case")
##' subset(ds, subset = depth > 50, select = profile)
subset.mana_dataset <- function(x, subset, select, ...) {
  extra <- list(...)
  if (length(extra) > 0) {
    stop("subset.mana_dataset takes no `...` arguments", call. = FALSE)
  }
  n <- dataset.nrow(x)
  keep <- rep(TRUE, n)
  if (!missing(subset)) {
    vars <- dataset.sample.vars(x)
    r <- eval(substitute(subset), vars, parent.frame())
    if (!is.logical(r)) {
      stop("subset must be a logical expression over the sample variables: ",
           paste(colnames(vars), collapse = ", "), call. = FALSE)
    }
    if (length(r) != n) {
      stop("subset must be logical of length ", n, " (the number of samples), ",
           "got ", length(r), call. = FALSE)
    }
    keep <- !is.na(r) & r
  }
  out <- x[keep]
  if (missing(select)) {
    return(out)
  }
  nl <- as.list(seq_along(x))
  names(nl) <- names(x)
  picked <- eval(substitute(select), nl, parent.frame())
  if (is.logical(picked)) {
    if (length(picked) != length(nl)) {
      stop("logical select must have length ", length(nl),
           " (the number of elements of the dataset)", call. = FALSE)
    }
    picked <- which(picked)
  }
  if (is.character(picked)) {
    want <- picked
    picked <- match(picked, names(x))
    if (anyNA(picked)) {
      stop("select names an element the dataset does not have: ",
           paste(want[is.na(picked)], collapse = ", "), call. = FALSE)
    }
  }
  if (!is.numeric(picked)) {
    stop("select must name the elements of the dataset", call. = FALSE)
  }
  picked <- as.integer(picked)
  picked <- picked[picked != 0L]
  if (any(picked < 0L)) {
    picked <- setdiff(seq_along(x), -picked)
  }
  if (length(picked) == 0) {
    stop("select must keep at least one element of the dataset", call. = FALSE)
  }
  if (any(picked < 1L) || any(picked > length(x))) {
    stop("select is out of range: the dataset has ", length(x), " element(s)",
         call. = FALSE)
  }
  res <- unclass(out)[picked]
  attr(res, "factor") <- attr(out, "factor")
  attr(res, "metadata") <- attr(out, "metadata")
  class(res) <- c("mana_dataset", "list")
  res
}

##dataset.subset: keep the samples where factor %in% subset, in every table
##Usage: dataset.subset(dataset, factor, subset)
##`dataset` is a named (possibly nested) list of tables (see as_dataset).
##  Plain lists in, plain lists out; mana_dataset in, mana_dataset out (D8).
##' Keep the samples where `factor` is in `subset`, in every table of the
##' dataset (rows = samples).
##' @param dataset named (possibly nested) list of tables; see as_dataset.
##' @param factor grouping factor, one value per sample.
##' @param subset group names to keep (levels of `factor`).
##' @return The filtered dataset: a plain list for plain lists, a mana_dataset
##'   for mana_datasets.
##' @examples
##' ex <- mana_example()
##' dataset.subset(list(profile = ex$profile), ex$factor, "Case")
dataset.subset <- function (dataset, factor, subset) {
  if (!is.list(dataset) || is.null(names(dataset)) || any(names(dataset) == "")) {
    stop("dataset must be a named (possibly nested) list of tables", call. = FALSE)
  }
  check.factor(factor)
  keep <- factor %in% subset

  result <- dataset_rows(dataset, keep)
  if (inherits(dataset, "mana_dataset")) {
    f <- attr(dataset, "factor")
    if (!is.null(f)) {
      attr(result, "factor") <- f[keep]
    }
    attr(result, "metadata") <- dataset.meta.subset(attr(dataset, "metadata"), keep)
    class(result) <- c("mana_dataset", "list")
  }

  return(result)
}

##dataset.trim: drop the samples whose factor is NA, in every table
##Usage: dataset.trim(dataset, factor)
##`dataset` is a named (possibly nested) list of tables (see as_dataset).
##  Plain lists in, plain lists out; mana_dataset in, mana_dataset out (D8).
##' Drop the samples whose `factor` is NA, in every table of the dataset.
##' @param dataset named (possibly nested) list of tables; see as_dataset.
##' @param factor grouping factor, one value per sample.
##' @return The filtered dataset: a plain list for plain lists, a mana_dataset
##'   for mana_datasets.
##' @examples
##' ex <- mana_example()
##' dataset.trim(list(profile = ex$profile), ex$factor)
dataset.trim <- function (dataset, factor) {
  if (!is.list(dataset) || is.null(names(dataset)) || any(names(dataset) == "")) {
    stop("dataset must be a named (possibly nested) list of tables", call. = FALSE)
  }
  check.factor(factor)
  keep <- !is.na(factor)

  result <- dataset_rows(dataset, keep)
  if (inherits(dataset, "mana_dataset")) {
    f <- attr(dataset, "factor")
    if (!is.null(f)) {
      attr(result, "factor") <- f[keep]
    }
    attr(result, "metadata") <- dataset.meta.subset(attr(dataset, "metadata"), keep)
    class(result) <- c("mana_dataset", "list")
  }

  return(result)
}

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

##MAna module: ordination.R
##One of the R/ modules concatenated into the single-file distribution
##  func.R by tools/build_func.R; edit the modules, then rebuild.


##nmds.plot: NMDS ordination with confidence ellipses
##Usage: nmds.plot(df, color, shape, method = "bray", ...)
##Returns a ggplot object; `method` is the distance passed to metaMDS.
##' NMDS ordination with confidence ellipses.
##' @param df profile table (rows = samples, columns = features).
##' @param color aesthetic: one value per sample.
##' @param shape aesthetic: one value per sample.
##' @param method distance passed to vegan::metaMDS (default "bray").
##' @param shape_palette point shapes (default c(10, 15)).
##' @param pal palette (default "Dark2").
##' @param conf confidence level of the ellipses (default 0.95).
##' @param alpha point transparency (default 0.8).
##' @param lab.shape optional legend label for shape.
##' @param lab.color optional legend label for color.
##' @return A mana_ordination (a ggplot with `points` and `stress` attributes).
##' @examples
##' ex <- mana_example()
##' nmds.plot(ex$profile, color = ex$factor, shape = ex$factor)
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
    return(mana_ordination(result, points = mds, stress = temp$stress, method = paste0("metaMDS (", method, ")"), call = match.call()))
  }

##pcoa.plot: PCoA ordination with confidence ellipses
##Usage: pcoa.plot(df, color, shape, method = "bray", ...)
##Returns a ggplot object.
##' PCoA ordination with confidence ellipses.
##' @param df profile table (rows = samples, columns = features).
##' @param color aesthetic: one value per sample.
##' @param shape aesthetic: one value per sample.
##' @param method distance passed to vegan::vegdist (default "bray").
##' @param pal palette (default "Dark2").
##' @param shape_palette point shapes (default c(10, 15)).
##' @param conf confidence level of the ellipses (default 0.95).
##' @param alpha point transparency (default 0.8).
##' @param lab.shape optional legend label for shape.
##' @param lab.color optional legend label for color.
##' @return A mana_ordination (a ggplot with `points` and `eig` attributes).
##' @examples
##' ex <- mana_example()
##' pcoa.plot(ex$profile, color = ex$factor, shape = ex$factor)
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

    return(mana_ordination(result, points = pco, eig = pco_list$eig, method = paste0("PCoA (", method, ")"), call = match.call()))
  }

##MAna module: network.R
##One of the R/ modules concatenated into the single-file distribution
##  func.R by tools/build_func.R; edit the modules, then rebuild.


##build.network: co-occurrence network from aligned correlation and p matrices
##Usage: build.network(cor_matrix, p_matrix, p.cutoff = 0.05, cor.cutoff = 0.6,
##                     cor.perfect = 0.9999, p.adjust.method = "BH")
##The two matrices must share the same square shape and dimnames; the upper
##  triangle is turned into an explicit edge table (ID1 / ID2 / cor / p).
##' Co-occurrence network from aligned correlation and p-value matrices.
##' @param cor_matrix square correlation matrix with dimnames.
##' @param p_matrix square p-value matrix with identical dimnames.
##' @param p.cutoff adjusted p cutoff for edges (default 0.05).
##' @param cor.cutoff minimum |cor| for edges (default 0.6).
##' @param cor.perfect exclude |cor| above this (default 0.9999).
##' @param p.adjust.method p value adjustment (default "BH").
##' @return A mana_network list: networkGraph (igraph), eig / eigColor / bet /
##'   betColor, the `edges` table (ID1 / ID2 / cor / p) and the `topo` table
##'   (ID / eig / bet).
##' @examples
##' cm <- stats::cor(mana_example()$profile[, 1:6])
##' pm <- matrix(0.001, 6, 6, dimnames = dimnames(cm))
##' build.network(cm, pm, cor.cutoff = 0.1)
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

  topo <- data.frame(
    ID = names(eig),
    eig = as.numeric(eig),
    bet = as.numeric(bet[names(eig)]),
    stringsAsFactors = FALSE
  )

  return(mana_network(result, edges = cor_p_table, topo = topo,
                      call = match.call()))
}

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
