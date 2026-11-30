# Sourced at the top of every R script: settings, core packages and helpers.

source("config.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
})

for (f in list.files("R/helpers", pattern = "\\.R$", full.names = TRUE)) source(f)

# brms fits are rstan objects; loading rstan up front avoids a module-loading
# error when summary methods dispatch to it lazily
invisible(requireNamespace("rstan", quietly = TRUE))

set.seed(SEED)
