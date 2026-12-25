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
