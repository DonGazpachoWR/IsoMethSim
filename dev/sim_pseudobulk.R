# File: sim_pseudobulk.R
# Purpose: Command-line front end of SimPseudobulk for the equivalence
#   runs of WP19: writes the cell counts (Matrix Market), the cell table
#   and the transcript truth.
#   Usage: Rscript sim_pseudobulk.R OUT_DIR DONORS SEED
# Version: 1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

suppressPackageStartupMessages(library(IsoMethSim))

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 3) {
    stop("Usage: Rscript sim_pseudobulk.R OUT_DIR DONORS SEED")
  }
  dataset <- run_simulation(
    sim_pseudobulk(), two_group_experiment(as.numeric(args[2]),
                                           seed = as.numeric(args[3]))
  )
  dir.create(args[1], recursive = TRUE, showWarnings = FALSE)
  counts <- SummarizedExperiment::assay(dataset, "counts")
  Matrix::writeMM(counts, file.path(args[1], "counts.mtx"))
  cells <- SummarizedExperiment::colData(dataset)
  utils::write.table(data.frame(cell = rownames(cells),
                                sample = cells$donor),
                     file.path(args[1], "cells.tsv"), sep = "\t",
                     quote = FALSE, row.names = FALSE)
  row_data <- SummarizedExperiment::rowData(dataset)
  utils::write.table(data.frame(tx = rownames(counts),
                                gene = row_data$gene_id,
                                prop = row_data$prop_a,
                                prop2 = row_data$prop_b),
                     file.path(args[1], "tx.tsv"), sep = "\t",
                     quote = FALSE, row.names = FALSE)
  cat("cells", ncol(counts), "\n")
}

main()
