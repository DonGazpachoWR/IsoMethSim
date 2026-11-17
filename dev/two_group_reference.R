# File: two_group_reference.R
# Purpose: Datasets of the two-group design of the three simulators for
#   a fixed set of seeds and options. Saved before the new designs were
#   added (0.99.0, commit 11acbee), they are the reference of the
#   invariant: with the same seed, the two-group design must give
#   identical() datasets in every later version.
#   Usage: Rscript two_group_reference.R PKG_DIR SIZE OUT_RDS
#   SIZE is "small" (the fixture of the tests) or "full" (default
#   sizes, checked once by hand).
#   The settings are in tests/testthat/helper-two-group-reference.R.
#   The collation is set to C, as testthat does, because the order of
#   the feature classes follows sort().
# Version: 1.1
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 3) {
    stop("Usage: Rscript two_group_reference.R PKG_DIR SIZE OUT_RDS")
  }
  Sys.setlocale("LC_COLLATE", "C")
  suppressPackageStartupMessages(pkgload::load_all(args[1], quiet = TRUE))
  source(file.path(args[1], "tests", "testthat",
                   "helper-two-group-reference.R"))
  datasets <- reference_datasets(args[2])
  saveRDS(datasets, args[3], compress = "xz")
  cat("datasets", length(datasets), "\n")
}

main()
