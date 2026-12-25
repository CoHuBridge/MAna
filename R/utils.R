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
