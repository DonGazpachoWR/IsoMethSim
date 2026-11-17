# File: sim_paired.R
# Purpose: Command-line front end of the paired design for the
#   equivalence runs of WP19 against wp18pp_sim.py: SimMethylCounts with
#   the classes profile, constant rho and no signal; writes the
#   successes, totals and samples that paired_equiv.py reads.
#   Usage: Rscript sim_paired.R OUT_DIR DONORS TYPES RHO SEED UNITS
# Version: 1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

suppressPackageStartupMessages(library(IsoMethSim))

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 6) {
    stop("Usage: Rscript sim_paired.R OUT_DIR DONORS TYPES RHO SEED UNITS")
  }
  values <- as.numeric(args[-1])
  simulator <- sim_methyl_counts(
    regime = "bb", profile = "classes", log_rho_mean = log(values[3]),
    log_rho_sd = 0, dmc_share = 0, n_units = values[5], min_coverage = 1
  )
  dataset <- run_simulation(
    simulator, paired_experiment(values[1], seed = values[4],
                                 conditions = LETTERS[seq_len(values[2])])
  )
  dir.create(args[1], recursive = TRUE, showWarnings = FALSE)
  for (assay in c("methylated", "coverage")) {
    connection <- gzfile(file.path(args[1], paste0(assay, ".tsv.gz")), "w")
    utils::write.table(SummarizedExperiment::assay(dataset, assay),
                       connection, sep = "\t", quote = FALSE,
                       col.names = NA)
    close(connection)
  }
  samples <- as.data.frame(SummarizedExperiment::colData(dataset))
  utils::write.table(data.frame(sample = rownames(samples), samples),
                     file.path(args[1], "samples.tsv"), sep = "\t",
                     quote = FALSE, row.names = FALSE)
  cat("units", nrow(dataset), "\n")
}

main()
