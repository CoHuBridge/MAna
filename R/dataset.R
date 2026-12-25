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
