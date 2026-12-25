##MAna test runner
##Usage: Rscript tests/run_tests.R        (from the repository root)
##       Rscript run_tests.R              (from tests/)
##Uses testthat when it is installed and not disabled, otherwise a minimal
##expectation shim (tests/helper_shim.R) based on base R only.
##Set MANA_NO_TESTTHAT=1 to force the shim (used to self-check the shim).

if (file.exists("func.R")) {
  ##already at the repository root
} else if (file.exists(file.path("..", "func.R"))) {
  setwd("..")
} else {
  stop("func.R not found: run this script from the repository root (or from tests/)")
}

source("func.R")

use_testthat <- requireNamespace("testthat", quietly = TRUE) &&
  !nzchar(Sys.getenv("MANA_NO_TESTTHAT"))

if (use_testthat) {
  suppressMessages(library(testthat))
  res <- as.data.frame(test_file(file.path("tests", "test_regression.R"),
                                 reporter = "summary"))
  failed <- sum(res$failed) + sum(as.integer(res$error))
  cat("\ntestthat runner: ", sum(res$nb), " expectations, ",
      failed, " failed/errored, ", sum(res$warning), " warnings\n", sep = "")
  if (failed > 0) {
    quit(status = 1)
  }
} else {
  source(file.path("tests", "expectation_shim.R"))
  source(file.path("tests", "test_regression.R"))
  cat("\nshim runner: ", .shim$pass, " expectations passed, ",
      .shim$fail, " failed, ", .shim$skip, " skipped\n", sep = "")
  if (.shim$fail > 0) {
    cat("failures:\n")
    for (f in .shim$failures) cat("  - ", f, "\n", sep = "")
    quit(status = 1)
  }
}
