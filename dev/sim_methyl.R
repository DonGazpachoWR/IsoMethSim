# File: sim_methyl.R
# Purpose: Command-line front end of SimMethylCounts for the equivalence
#   runs of WP19; writes the WP18p tables.
#   Usage: Rscript sim_methyl.R OUT_DIR N REGIME PROFILE SEED
# Version: 1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

suppressPackageStartupMessages(library(IsoMethSim))

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 5) {
    stop("Usage: Rscript sim_methyl.R OUT_DIR N REGIME PROFILE SEED")
  }
  dataset <- run_simulation(
    sim_methyl_counts(regime = args[3], profile = args[4]),
    two_group_experiment(as.numeric(args[2]), seed = as.numeric(args[5]))
  )
  cat("cpgs", write_methylation_dataset(dataset, args[1]), "\n")
}

main()
