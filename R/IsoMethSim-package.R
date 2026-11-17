# File: IsoMethSim-package.R
# Purpose: Package-level documentation of IsoMethSim.
# Version: 0.0.0.9000
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

#' IsoMethSim: count-level simulation and semi-simulation
#'
#' Simulates count matrices with their ground truth for benchmarking
#' differential isoform usage (bulk and pseudobulk) and differential
#' methylation. Every data type is a set of binary units, a number of
#' successes `y` out of a total `m` per sample, generated from a depth
#' model, a biological variation model and an experimental design. The
#' simulator classes follow the `MOSimulator` interface of MOSim
#' (`initializeData`, `simulateParams`, `postSimulation`).
#'
#' @keywords internal
"_PACKAGE"
