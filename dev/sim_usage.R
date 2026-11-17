# File: sim_usage.R
# Purpose: Command-line front end of SimIsoUsage with the options of
#   wp08_sim.py, for the equivalence runs of WP19 on Garnatxa.
#   Usage: Rscript sim_usage.R OUT_DIR N DISP AMB SEED
#   (DISP: var or const; AMB: amb or none)
# Version: 1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

suppressPackageStartupMessages(library(IsoMethSim))

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 5 || !args[3] %in% c("var", "const") ||
      !args[4] %in% c("amb", "none")) {
    stop("Usage: Rscript sim_usage.R OUT_DIR N var|const amb|none SEED")
  }
  simulator <- sim_iso_usage(dispersion = args[3],
                             ambiguity = args[4] == "amb")
  dataset <- run_simulation(
    simulator, two_group_experiment(as.numeric(args[2]),
                                    seed = as.numeric(args[5]))
  )
  n_tx <- write_usage_dataset(dataset, args[1])
  cat("transcripts", n_tx, "\n")
}

main()
