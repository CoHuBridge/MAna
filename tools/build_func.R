##tools/build_func.R - assemble the single-file distribution func.R from R/
##
##Usage: Rscript tools/build_func.R        (from the repository root)
##       Rscript tools/build_func.R out.R  (to another output file)
##
##func.R is a GENERATED file: it is what README.md tells users to source(), and
##  it is produced by concatenating the R/ modules below the header. Edit the
##  modules (or add one to `modules`), re-run this script and commit both the
##  modules and the rebuilt func.R. tests/test_regression.R checks that the
##  committed func.R matches this build.

func_header <- c(
  "##MAna - R functions for Metagenomic Analyses and visualization",
  "##Usage: source(\"func.R\")",
  "##",
  "##Standard input of the analysis functions is a profile table (rows = samples,",
  "##  columns = variables, rows/columns named) plus a factor of the same length,",
  "##  the profile being a data.frame and the categorical variables factor/ordered.",
  "####ATTENTION: formal arguments such as `factor` and `subset` deliberately share",
  "##  names with base R functions (classic ecological stack convention, see",
  "##  README.md). Every call to a function that could be shadowed is explicitly",
  "##  qualified with base::/stats::, so nothing here depends on the function",
  "##  lookup rules.",
  "####ATTENTION: required libraries (vegan, ggplot2, ggpubr, igraph, foreach,",
  "##  doParallel, perm) are checked at call time with requireNamespace(); only",
  "##  install what the functions you use actually need.",
  "##",
  "##GENERATED FILE - do not edit: built from the R/ modules by",
  "##  tools/build_func.R (run `Rscript tools/build_func.R` after editing them)."
)

##Build order of the modules (a definition is visible to every module in the
##  sourced single file, so this order only shapes the generated text)
modules <- c(
  "utils.R",
  "classes.R",
  "example-data.R",
  "dataset.R",
  "features.R",
  "test-stats.R",
  "beta-diversity.R",
  "ordination.R",
  "network.R",
  "pathway.R"
)

build_func <- function(root = ".", out = file.path(root, "func.R"),
                       quiet = FALSE) {
  module_dir <- file.path(root, "R")
  missing <- modules[!file.exists(file.path(module_dir, modules))]
  if (length(missing) > 0) {
    stop("missing module(s) in ", module_dir, ": ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  pieces <- lapply(modules, function(m) readLines(file.path(module_dir, m)))
  names(pieces) <- modules
  n_code <- sum(vapply(pieces, length, integer(1)))
  lines <- c(func_header, "")
  for (m in modules) {
    lines <- c(lines, pieces[[m]], "")
  }
  while (length(lines) > 0 && lines[length(lines)] == "") {
    lines <- lines[-length(lines)]
  }
  writeLines(lines, out)
  if (!quiet) {
    cat("build_func: ", length(modules), " modules (", n_code,
        " lines) -> ", out, " (", length(lines), " lines)\n", sep = "")
  }
  invisible(out)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  root <- if (dir.exists("R") && file.exists("func.R")) {
    "."
  } else if (dir.exists(file.path("..", "R"))) {
    ".."
  } else {
    stop("run this script from the repository root (or from tools/)")
  }
  out <- if (length(args) >= 1) args[1] else file.path(root, "func.R")
  build_func(root = root, out = out)
}
