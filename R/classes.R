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
