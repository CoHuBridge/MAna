##data-raw/mana_example.R - build data/mana_example.rda
##
##Usage: Rscript data-raw/mana_example.R   (from the repository root)
##
##The example dataset is the output of the deterministic generator
##  R/example-data.R (mana_example()), so the file in data/ is always in sync
##  with the generator. `data(mana_example)` loads it; when the functions are
##  already loaded (source("func.R")) the generator is all you need and this
##  file adds nothing - see README.md ("Example data") for the name clash.

if (file.exists("func.R")) {
  ##already at the repository root
} else if (file.exists(file.path("..", "func.R"))) {
  setwd("..")
} else {
  stop("func.R not found: run this script from the repository root")
}

source("func.R")

dir.create("data", showWarnings = FALSE)
mana_example <- mana_example()   #nolint: the dataset carries the function name
save(mana_example, file = file.path("data", "mana_example.rda"), version = 2)
cat("data-raw: data/mana_example.rda written (",
    nrow(mana_example$profile), " samples x ",
    ncol(mana_example$profile), " features)\n", sep = "")
